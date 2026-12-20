r""".. _step_scan_archive:

Scan the archive
================

Finds the waveform files of the stations in the local archives and records
what each holds (station, channel, start, end, sampling rate, gaps) in the
:term:`data availability` table. New or modified files are flagged so that
``msnoise new-jobs`` creates their jobs. FDSN / EIDA :term:`data sources
<data source>` are not scanned (their data are fetched by the preprocessing).

Run
---

.. code-block:: sh

    msnoise scan-archive --init          # first time: every file
    msnoise -t 2 scan-archive            # then (e.g. nightly): files modified
                                         # in the last crondays, 2 processes

In a terminal, a bar shows the folders scanned; the log goes to
``logs/scan_archive_<time>.log``.

Options: ``--crondays`` overrides :confval:`global.crondays` for one run
(a number of days, or ``'Xw Xd Xh'``); ``--path DIR`` scans a folder instead
of the archives (``-r``: its subfolders too).

Parameters
----------

.. msnoise-params:: global
   :only: crondays, startdate, enddate

The archive of each data source: ``msnoise datasource`` (path, structure such
as SDS, format).

Outputs
-------

Rows of the ``data_availability`` table, flagged ``N`` (new) or ``M``
(modified); ``new-jobs`` sets them to ``A`` (archived) once jobs exist.

Check
-----

- ``msnoise plot data-availability``: data per station and day
  (:mod:`msnoise.plots.data_availability`).

How it works
------------

.. msnoise-flow:: msnoise.s01_scan_archive._main
   :caption: The scan, drawn from the ``# flow:`` comments in the code.

.. msnoise-flow:: msnoise.s01_scan_archive.scan_data_files
   :title: files of a folder
   :caption: What is done with each file.

Only the headers are read (``headonly``), so a scan is fast. Files are
selected by their modification time (``mtime``): a file of a station that was
offline can bring data for a month ago, and is still found the next night.

.. _scan-archive-expert:

Scanning any folder
~~~~~~~~~~~~~~~~~~~

To process a few files that are not in an archive structure:

.. code-block:: sh

    msnoise scan-archive --path /path/to/files --init
    msnoise scan-archive --path /path/to/archive --recursively --init

Any file ObsPy reads works, if its headers have the network, station and
channel codes. Then add the stations from the data availability
(:ref:`"populate from DataAvailability" <populate-expert>`).
"""

from .core import log as _log
import logging as _logging
import datetime
import glob
import math
import multiprocessing
import os
import random
import re
import sys
import traceback

from os import scandir, walk

import obspy

from . import api
from . import FatalError
from .core.stations import ARCHIVE_STRUCTURES


# Module-level logger used by helper functions (update_availability, etc.)
# that are called before main() has a chance to configure a logger.
logger = api.get_logger('msnoise.scan_archive', loglevel="INFO")

# Module-level DataSource context — set by main() before spawning workers,
# passed to them explicitly (spawn_processes).
_data_source_root = ""   # DataSource.uri (absolute path); used to make DA paths relative
_data_source_id   = None # DataSource.ref; stored on DA rows
_warned_locs = set()     # (net, sta, loc) not used: warned once per process
_bar_log = None          # log file while a progress bar is drawn (main(progress=True))


def _rel_path(folder):
    """Folder path as stored: relative to ``DataSource.uri`` when inside it."""
    abs_path = folder.replace('\\', '/')
    if _data_source_root and abs_path.startswith(_data_source_root):
        return abs_path[len(_data_source_root):].lstrip('/')
    return abs_path  # fallback: store as-is (forced_path or unmapped root)


def update_availability(db, folder, basename, data, existing=None):
    """
    Updates the availability of data in the database from a miniseed data
    stream. Returns the return code for the update.

    :param db: the sqlalchemy session object
    :param folder: the directory where lies the miniseed file
    :param basename: the basename of the miniseed file to read data from
    :param data: obspy.core.stream.Stream object for the channel
    """
    # gaps_duration is stored but never read by any processing step —
    # skip the expensive get_gaps() merge+sort.
    gaps_duration = 0
    if not len(data):
        return 0

    data_duration = 0
    start = datetime.datetime(year=2100, month=1, day=1)
    stop = datetime.datetime(year=1900, month=1, day=1)
    for trace in data:
        data_duration += trace.stats.delta * trace.stats.npts
        if trace.stats.starttime.datetime < start:
            starttime = trace.stats.starttime
            start = trace.stats.starttime.datetime
        if trace.stats.endtime.datetime > stop:
            endtime = trace.stats.endtime
            stop = trace.stats.endtime.datetime
    net = trace.stats.network.upper()
    loc = trace.stats.location
    if loc == "":
        loc = "--"
    sta = trace.stats.station.upper()
    chan = trace.stats.channel.upper()
    # Store path relative to DataSource.uri so archives are portable
    path = _rel_path(folder)
    starttime = starttime.datetime.replace(microsecond=0)
    endtime = endtime.datetime.replace(microsecond=0)

    return api.update_data_availability(db, net, sta, loc, chan, path, basename,
                                        starttime, endtime, data_duration,
                                        gaps_duration,
                                        data[0].stats.sampling_rate,
                                        data_source_id=_data_source_id,
                                        existing=existing,
                                        commit=existing is None)


def process_stream(db, folder, basename, stream, id_, startdate, enddate,
                   goal_sampling_rate, existing=None):
    """
    Reads a data stream from an archive file and update the availability in the
    database. Returns the return code of the update_availability function.

    :param db: the sqlalchemy session object
    :param folder: the directory where lies the miniseed file
    :param basename: the basename of the miniseed file to read data from
    :param stream: unfiltered obspy.core.stream.Stream object
    :param id_: the id of the stream to read
    :param startdate: the startdate configuration value
    :param enddate: the enddate configuration value
    :param goal_sampling_rate: the sampling rate
    """
    data = stream.select(id=id_)
    if data[-1].stats.endtime.date < startdate:
        logger.debug('ignoring %s: before start date!' % id_)
        return 0
    if data[0].stats.starttime.date > enddate:
        logger.debug('ignoring %s: after end date!' % id_)
        return 0
    if data[0].stats.sampling_rate < goal_sampling_rate:
        logger.debug('ignoring %s: sampling rate smaller than '
                     'CC sampling rate' % id_)
        return 0
    return update_availability(db, folder, basename, data, existing)


def scan_data_files(db, folder, files, startdate, enddate, goal_sampling_rate,
                    archive_format, logger, stations=None, station_map=None):
    """
    Processes a list of files from a folder, and update the data availability
    table in the database whenever their data matches our dates and sampling
    rate parameters.

    :param stations: pre-fetched station list (avoids per-folder DB query).
    :param station_map: pre-built ``{(net, sta): Station}`` dict for O(1) lookup.
    """
    added = 0
    modified = 0
    unchanged = 0
    if stations is None:
        stations = api.get_stations(db)
    if station_map is None:
        station_map = {(s.net.upper(), s.sta.upper()): s for s in stations}
    # the folder's rows in one query, one commit at the end: per-file queries
    # and commits cost a round trip (and a new connection) on a server
    existing = api.folder_availability(db, _rel_path(folder))
    # flow: ? each file (in parallel processes with -t)
    for basename in files:
        pathname = os.path.join(folder, basename)
        try:
            # Note: if format is None or unknown, obspy will use auto-detection.
            # flow: Read the headers only
            stream = obspy.core.read(pathname, headonly=True,
                                     format=archive_format or None)
            # flow: ? each trace id
            for id in set([t.id for t in stream]):
                net, sta, loc, chan = id.split('.')
                logger.debug("read file %s, id: %s" % (pathname, id))
                tmp = station_map.get((net.upper(), sta.upper()))
                if tmp is not None:
                    if tmp.used_location_codes is None:
                        location_codes = ["*"]
                    elif tmp.used_location_codes.count(","):
                        location_codes = tmp.used_location_codes.split(",")
                    elif len(tmp.used_location_codes):
                        location_codes = [tmp.used_location_codes]
                    else:
                        location_codes = ["*"]
                    if "--" in location_codes:
                        location_codes.append("")
                    # flow: ? location not used by the station?
                    if location_codes != ["*"] and loc not in location_codes:
                        key = (net, sta, loc)
                        if key not in _warned_locs:
                            _warned_locs.add(key)
                            logger.warning(
                                "%s.%s: location %r is not in the station's "
                                "used_location_codes, its files are skipped "
                                "(msnoise station set %s.%s used_location_codes=…)."
                                % (net, sta, loc or "--", net, sta))
                        continue


                # flow: Insert or update its data availability row; flag N(ew) or M(odified)
                update_rv = process_stream(db, folder, basename, stream, id,
                                           startdate, enddate,
                                           goal_sampling_rate, existing)
                if update_rv == 1:
                    added += 1
                elif update_rv == -1:
                    modified += 1
                else:
                    unchanged += 1
        except obspy.io.mseed.ObsPyMSEEDFilesizeTooSmallError as e:
            logger.warning("Ignoring possible empty file '%s'."
                           ' Got error %s: %s' %
                           (pathname, e.__class__.__name__, str(e)))
        except OSError as e:
            # This should catch errors about file accesses
            logger.error("Error while processing file '%s': %s" %
                         (pathname, str(e)))
        except Exception as e:  # noqa: BLE001 (logged)
            traceback.print_exc()
            logger.error("Error while processing file '%s': %s" %
                         (pathname, str(e)))
        if (added + modified) and (added + modified) % 500 == 0:
            db.commit()
    db.commit()
    logger.info('%s: Added %i | Modified %i | Unchanged %i' %
                (folder, added, modified, unchanged))


def list_directory(folder, mintime):
    """
    Builds and returns a list of files from a given directory that were
    modified after the mintime epoch (or all file in this directory if mintime
    is None).

    :param folder: the directory where lies the miniseed files
    :param mintime: the datetime.datetime object representing the minimal
        modification time of miniseed files that should be analysed
    """
    files = []
    try:
        for entry in scandir(folder):
            if not entry.is_file() or entry.name.startswith('.'):
                # silently ignore directories and files starting with '.'
                continue
            if mintime is None or entry.stat().st_mtime >= mintime:
                files.append(entry.name)
    except OSError as e:
        logger.error('Error while reading folder %s (%s)'
                     % (folder, str(e)))
        # Re-raise the exception to end the scan
        # raise
    except Exception as e:  # noqa: BLE001 (logged)
        logger.error('Error while reading folder %s (%s)'
                     % (folder, str(e)))
        # Re-raise the exception to end the scan
    return files


def scan_folders(folders, mintime, startdate, enddate, goal_sampling_rate,
                 archive_format, loglevel=None, on_folder=None):
    """Read the files of *folders* and update their data availability
    (non-matching files and empty folders are ignored).

    :param mintime: only files modified since this epoch (seconds); ``None``:
        all files.
    :param startdate, enddate: configured period.
    :param goal_sampling_rate: the sampling rate.
    :param archive_format: ObsPy format ("" or ``None``: autodetect).
    :param loglevel: log level of the child processes (``None``: the global one).
    :param on_folder: called after each folder (progress bar).
    """
    global logger
    # Reconfigure logger to show the pid number in log records
    logger = api.get_logger('msnoise.scan_archive', loglevel or _logging.getLevelName(
        _logging.getLogger("msnoise").getEffectiveLevel()), with_pid=True)
    db = api.connect()
    # Fetch stations once per worker — avoids a DB round-trip per folder.
    stations = api.get_stations(db)
    station_map = {(s.net.upper(), s.sta.upper()): s for s in stations}
    for folder in folders:
        try:
            _scan_folder(db, folder, mintime, startdate, enddate,
                         goal_sampling_rate, archive_format, stations, station_map)
        finally:
            if on_folder is not None:
                on_folder()
    db.close()


def _scan_folder(db, folder, mintime, startdate, enddate, goal_sampling_rate,
                 archive_format, stations, station_map):
    """Update the data availability of the files of one folder."""
    logger.debug('scanning dir %s' % folder)
    if not os.path.isdir(folder):
        logger.warning('Ignoring untidy file %s' % folder)
        return
    files = list_directory(folder, mintime)
    if mintime is not None:
        logger.debug('Found %d files with mtime >= %d in %s'
                     % (len(files), mintime, folder))
    else:
        logger.debug('Found %d files in %s' % (len(files), folder))
    if files:
        scan_data_files(db, folder, files, startdate, enddate,
                        goal_sampling_rate, archive_format, logger,
                        stations=stations, station_map=station_map)


def get_archives_folders(data_folder, data_structure,
                         years, stations, channels):
    """
    Builds and returns the list of directories of the archive to scan for data.

    Uses the data_structure description string (in the form
    'NET/STA/YEAR/NET.STA.YEAR.DAY.MSEED') and replaces each element to build
    the directory list.

    :param data_folder: the top directory of the data files
    :param data_structure: the data_structure format string
    :param years: the years to process
    :param stations: the stations to process
    :param channels: the channel to process
    """
    folders = []
    for year in years:
        stafolder = os.path.dirname(data_structure) \
                    .replace('YEAR', '%04i' % year) \
                    .replace('DAY', '*') \
                    .replace('HOUR', '*') \
                    .replace('TYPE', 'D')
        for sta in stations:
            # check if the station overrides the global config
            if sta.used_channel_names is None:
                channel_names = channels
            elif sta.used_channel_names.count(","):
                channel_names = sta.used_channel_names.split(",")
            elif len(sta.used_channel_names):
                channel_names = [sta.used_channel_names]
            else:
                channel_names = channels

            # not useful to check LOC here for SDS, but could be for others
            if sta.used_location_codes is None:
                location_codes = ["*"]
            elif sta.used_location_codes.count(","):
                location_codes = sta.used_location_codes.split(",")
            elif len(sta.used_location_codes):
                location_codes = [sta.used_location_codes]
            else:
                location_codes = ["*"]

            for channel in channel_names:
                for loc in location_codes:
                    folders.append(os.path.join(
                        data_folder,
                        stafolder.replace('NET', sta.net)
                                 .replace('STA', sta.sta)
                                 .replace('LOC', loc))
                                 .replace('CHAN', channel))

    # returns a set to make sure we only get unique folder globs
    # (to be verified: could there really be duplicates?)
    return set(folders)


def get_data_structure(config_data_st):
    """Data structure description string of the ``data_structure`` setting:
    a template name of ``data_structures.py``, or the description itself
    (``'YEAR/NET/STA/CHAN.TYPE/NET.STA.LOC.CHAN.TYPE.YEAR.DAY'``). Otherwise
    ``rawpath`` of a ``custom.py`` module in the current directory.

    :returns: the string, or ``None`` if none is found.
    """
    if config_data_st in ARCHIVE_STRUCTURES:
        return ARCHIVE_STRUCTURES[config_data_st]

    if config_data_st.count('/') != 0:
        return config_data_st

    logger.info("Can't parse the archive for format %s !" % config_data_st)
    logger.info('trying to import local parser (should return a station list)')
    # Try to load custom.py
    # warning: this could lead to load any 'custom' module on sys.path...
    if os.path.isfile(os.path.join(os.getcwd(), 'custom.py')):
        try:
            sys.path.insert(0, os.getcwd())
            from custom import data_structure as rawpath
            return rawpath
        except ImportError:
            pass
    return None


def worker(queue, scan_func, scan_args, data_source=("", None), counter=None,
           logfile=None):
    """Process: scan folder slices from *queue* until a ``None`` sentinel.

    *data_source* ``(root, id)`` is set in the process: the module globals
    are inherited only by forked processes (not on macOS, Windows, or Linux
    from Python 3.14).
    """
    global _data_source_root, _data_source_id
    _data_source_root, _data_source_id = data_source
    if logfile:   # a progress bar is drawn: log into a file, not on screen
        # one file per worker, appended to *logfile* by await_children:
        # appends to one file from several processes lose lines on Windows
        _log.setup(scan_args[-1], stream=open(f"{logfile}.w{os.getpid()}", "a",
                                              buffering=1, encoding="utf-8"))
    while True:
        folder_slice = queue.get()
        if folder_slice is None:  # Sentinel value to signal the worker to exit
            break
        scan_func([folder_slice], *scan_args)
        if counter is not None:
            with counter.get_lock():
                counter.value += 1


def spawn_processes(queue, nproc, scan_func, scan_args, counter=None):
    """Start *nproc* :func:`worker` processes; return them."""
    children = []
    for _ in range(nproc):
        p = multiprocessing.Process(
            target=worker, args=(queue, scan_func, scan_args,
                                 (_data_source_root, _data_source_id),
                                 counter, _bar_log))
        p.start()
        children.append(p)
    return children


def await_children(children):
    """Wait for every worker process to finish; merge their log files."""
    for child in children:
        child.join()
    if _bar_log:
        with open(_bar_log, "a", encoding="utf-8") as out:
            for fn in sorted(glob.glob(glob.escape(_bar_log) + ".w*")):
                with open(fn, encoding="utf-8") as f:
                    out.write(f.read())
                os.remove(fn)


def scan_archive(folder_globs, nproc, mintime, startdate, enddate,
                 goal_sampling_rate, archive_format):
    """Update the data availability of the files of the archive folders, in
    up to *nproc* processes.

    :param folder_globs: glob strings of the folders to scan.
    :param mintime: only files modified since this epoch (seconds); ``None``:
        all files.
    :param startdate, enddate: configured period.
    :param goal_sampling_rate: the sampling rate.
    :param archive_format: ObsPy format ("" or ``None``: autodetect).
    """
    # develop the list of directories matching the globs
    logger.debug('Building directory list from archive folders {}...'
                 .format(', '.join(folder_globs)))
    dir_list = []
    for f in sorted(folder_globs):
        dir_list.extend(glob.glob(f))

    logger.info('Scanning {} directories...'.format(len(dir_list)))
    bar = _ProgressBar(len(dir_list)) if _bar_log else None
    if nproc == 1:
        # In single process mode, we simply call scan_folder()
        scan_folders(dir_list, mintime, startdate, enddate, goal_sampling_rate,
                     archive_format, on_folder=bar.advance if bar else None)
        if bar:
            bar.close()
    else:
        scan_func = scan_folders
        scan_args = (mintime, startdate, enddate, goal_sampling_rate, archive_format,
                     _logging.getLevelName(_logging.getLogger("msnoise").getEffectiveLevel()))
        # Shuffle directories and put them in a queue
        random.shuffle(dir_list)
        queue = multiprocessing.Queue()
        for folder in dir_list:
            queue.put(folder)

        # Add a sentinel value for each worker
        for _ in range(nproc):
            queue.put(None)

        counter = multiprocessing.Value("i", 0) if bar else None
        children = spawn_processes(queue, nproc, scan_func, scan_args, counter)
        if bar:
            while any(c.is_alive() for c in children):
                bar.update(counter.value)
                for c in children:
                    c.join(timeout=0.5)
            bar.update(counter.value)
            bar.close()
        await_children(children)


class _ProgressBar:
    """Folders scanned out of *total* (rich), drawn on the terminal."""

    def __init__(self, total):
        from rich.progress import (BarColumn, MofNCompleteColumn, Progress,
                                   TextColumn, TimeElapsedColumn,
                                   TimeRemainingColumn)
        self.progress = Progress(TextColumn("scan-archive"), BarColumn(),
                                 MofNCompleteColumn(), TextColumn("folders"),
                                 TimeElapsedColumn(), TimeRemainingColumn(),
                                 transient=False)
        self.task = self.progress.add_task("scan", total=total)
        self.progress.start()

    def advance(self):
        self.progress.advance(self.task)

    def update(self, done):
        self.progress.update(self.task, completed=done)

    def close(self):
        self.progress.stop()


def parse_crondays(crondays):
    """
    Parse the 'crondays' option and return it as a datetime.timedelta object.
    """
    text = "" if crondays is None else str(crondays).strip()
    if not text:
        raise FatalError("crondays is empty: give days (e.g. 1.5) or "
                         "'1w 2d 3h'")
    try:
        crondays = float(text)
    except ValueError:
        # The provided value is not a float: it must match '[Xw][Xd][Xh]'
        # (with optional blank characters between groups)
        match = re.search(r'^(?:(\d+)w\s*)?(?:(\d+)d\s*)?(?:(\d+)h\s*)?$',
                          text)
        if not match:
            raise FatalError("Unrecognized format for "
                             "configuration parameter 'crondays'")
        delta_days = 7 * int(match.group(1) or 0) + int(match.group(2) or 0)
        delta_seconds = 3600 * int(match.group(3) or 0)
    else:
        if not math.isfinite(crondays) or crondays < 0:
            raise FatalError("crondays must be positive (days, or e.g. "
                             "'1w 2d 3h')")
        delta_days = crondays
        delta_seconds = 0
    return datetime.timedelta(days=delta_days, seconds=delta_seconds)


def main(init=False, threads=1, crondays=None, forced_path=None,
         forced_path_recursive=True, progress=False):
    """
    Update data availibility information from modified miniseed files.

    Scans the archives for miniseed files recently modified (or all if init is
    true) and updates data availaibility information in the database.

    :param init: scan all files in the archive, disregarding their modification
        time (if not None, crondays is ignored).
    :param threads: the maximum number of threads/processes to use while
        scanning the files.
    :para crondays: override the 'crondays' configuration value for this run to
        limit the scan to files modified since the designated relative date in
        the past (according to the file's modification time); if None, use the
        value from the configuration.
    :para forced_path: scan files from this path instead of the configured
        archive path.
    :para forced_path_recursive: whether to also scan files from subdirectories
        of forced_path.
    :param progress: draw a progress bar of the folders scanned; the log
        goes to ``logs/scan_archive_<time>.log`` meanwhile.
    """
    global _bar_log
    if progress:
        from .core import progress as _progress
        _bar_log = _progress.log_path("scan_archive")
        _log.setup(_logging.getLevelName(logger.getEffectiveLevel()),
                   stream=open(_bar_log, "a", buffering=1, encoding="utf-8"))
    try:
        _main(init, threads, crondays, forced_path, forced_path_recursive)
    finally:
        if progress:
            _log.setup(stream=sys.stdout)
            _bar_summary(_bar_log)
            _bar_log = None


def _bar_summary(path):
    """After a progress bar: the errors of the log, the number of warnings."""
    from .core.progress import LogTail
    tail = LogTail(path)
    lines = tail.new_lines()
    for ln in lines:
        if " WARNING " not in ln:
            print(ln)  # noqa: T201 (console summary)
    n = tail.reset()
    print(f"log: {path}" + (f" ({n} warning(s))" if n else ""))  # noqa: T201


def _main(init, threads, crondays, forced_path, forced_path_recursive):
    """:func:`main` without the progress bar set-up."""
    _log.start(logger, 'scan_archive')
    db = api.connect()

    logger.info('Will work on %i thread(s)' % threads)

    # flow: ? --init?
    if init:
        # flow: Scan every file
        logger.info('Initializing: updating availability using the whole'
                    ' archive (should be run only once)')
        modification_delta = 0
    else:
        # flow: Only files modified in the last crondays
        if crondays is None:
            crondays = api.get_config(db, 'crondays')
        modification_delta = parse_crondays(crondays)
        logger.info('Updating availability: scanning the archive for files'
                    ' modified {} ago or less.'.format(modification_delta))

    startdate = datetime.datetime.strptime(
            api.get_config(db, 'startdate', category='global', set_number=1),'%Y-%m-%d').date()
    enddate = datetime.datetime.strptime(
            api.get_config(db, 'enddate', category='global', set_number=1), '%Y-%m-%d').date()
    archive_format = ""  # overridden from DataSource below if local path

    # Scanning is agnostic of downstream sampling rate — files that don't meet
    # the target rate are filtered at preprocessing time, not here. Using 0.0
    # accepts all files regardless of their sampling rate.
    goal_sampling_rate = 0.0

    search_info_log = 'Will search for files between {} and {}'\
                      .format(startdate, enddate)
    if archive_format:
        search_info_log += ", forcing format '{}'".format(archive_format)
    logger.info(search_info_log + '.')

    if init:
        mintime = None

    else:
        # Note: avoid datetime.timestamp() below as it is python3 only *and*
        # does not work correctly with naive datetime representing UTC.
        # (See the official doc for datetime.timestamp())
        mintime = (datetime.datetime.now(datetime.timezone.utc) - modification_delta
                   - datetime.datetime(1970, 1, 1, 0, 0, tzinfo=datetime.timezone.utc)).total_seconds()
    # flow: ? archives of the data sources (no --path)?
    if forced_path is None:
        # Multi-DataSource scan
        # Iterate over ALL local (non-remote) DataSources, not just ref=1.
        # Workers get _data_source_root/_data_source_id from spawn_processes,
        # so we run scan_archive() once per DataSource sequentially.
        from .core.stations import list_data_sources, resolve_data_source
        from .core.fdsn import is_remote_source

        all_ds       = list_data_sources(db)
        local_ds     = [ds for ds in all_ds if not is_remote_source(ds.uri or "")]
        all_stations = api.get_stations(db, all=False)

        if not local_ds:
            logger.warning("No local DataSources found. Nothing to scan.")
            db.close()
        else:
            # Map each station to its effective DataSource in one pass
            ds_stations_map = {ds.ref: [] for ds in local_ds}
            for s in all_stations:
                eff = resolve_data_source(db, s)
                if eff.ref in ds_stations_map:
                    ds_stations_map[eff.ref].append(s)

            years = range(startdate.year,
                          min(datetime.datetime.now(datetime.timezone.utc).year,
                              enddate.year) + 1)

            # Build scan plan for each local DataSource while db is still open
            scan_plans = []   # list of (ds, data_folder, archive_format, folders)
            # flow: List the station folders of each local data source (startdate…enddate)
            for ds in local_ds:
                ds_uri       = ds.uri or ""
                data_folder  = os.path.realpath(ds_uri) if ds_uri else os.getcwd()
                if not ds_uri:
                    logger.warning(
                        "DataSource %r has no URI: scanning the current folder "
                        "%s. Set the archive path with 'msnoise datasource set "
                        "%s --uri /path/to/archive'." % (ds.name, data_folder, ds.name))
                ds_structure = ds.data_structure or "SDS"
                ds_format    = ds.archive_format or ""
                ds_channels  = [c.strip() for c in (ds.channels or "*").split(',')]
                ds_stns      = ds_stations_map.get(ds.ref, [])

                if not ds_stns:
                    logger.warning("DataSource %r: no stations use it, skipping. "
                                   "Add stations with 'msnoise utils import-stationxml' "
                                   "or 'msnoise populate'." % ds.name)
                    continue
                rawpath = get_data_structure(ds_structure)
                if rawpath is None:
                    logger.error("DataSource %r: unknown data_structure %r, skipping."
                                 % (ds.name, ds_structure))
                    continue
                if not os.path.isdir(data_folder):
                    logger.warning("DataSource %r: folder %r not found, skipping."
                                   % (ds.name, data_folder))
                    continue
                folders = get_archives_folders(data_folder, rawpath, years,
                                               ds_stns, ds_channels)
                scan_plans.append((ds, data_folder, ds_format, folders))
                logger.info("DataSource %r (%s): %d directories to scan"
                            % (ds.name, data_folder, len(folders)))
                if not folders:
                    logger.warning(
                        "DataSource %r: no directory matches the %s layout "
                        "<root>/%s under %s for the stations/years/channels in "
                        "the project (check uri, data_structure, startdate/"
                        "enddate and station codes)."
                        % (ds.name, ds_structure, rawpath, data_folder))

            db.close()

            global _data_source_root, _data_source_id
            # flow: ? each data source
            for ds, data_folder, ds_format, folders_to_glob in scan_plans:
                # Update globals before forking — workers inherit correct values
                _data_source_root = data_folder
                _data_source_id   = ds.ref
                logger.info("Scanning DataSource %r ..." % ds.name)
                try:
                    # flow: Read the files, update the data availability (scan_data_files)
                    scan_archive(folders_to_glob, threads, mintime, startdate,
                                 enddate, goal_sampling_rate, ds_format)
                except Exception as e:  # noqa: BLE001 (logged)
                    logger.critical("Scan aborted for DataSource %r: %s"
                                    % (ds.name, e))
                    traceback.print_exc()

    elif forced_path_recursive:
        # flow: Scan the files under --path (and subfolders with -r)
        # flow: Read the files, update the data availability (scan_data_files)
        db.close()
        folders_to_glob = [d[0] for d in walk(forced_path)]
        try:
            scan_archive(folders_to_glob, threads, mintime, startdate, enddate,
                         goal_sampling_rate, archive_format)
        except Exception as e:  # noqa: BLE001 (logged)
            logger.critical('Scan aborted: %s' % e)
            traceback.print_exc()
    else:
        db.close()
        try:
            scan_archive([forced_path], threads, mintime, startdate, enddate,
                         goal_sampling_rate, archive_format)
        except Exception as e:  # noqa: BLE001 (logged)
            logger.critical('Scan aborted: %s' % e)
            traceback.print_exc()

    _log.end(logger, 'scan_archive')
