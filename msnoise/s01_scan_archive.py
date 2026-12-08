r""".. _step_scan_archive:

Scan the archive
================

Finds the waveform files of the stations in the local archives and records
what each holds (station, channel, start, end, sampling rate, gaps) in the
:term:`data availability` table. New or modified files are flagged so that
``msnoise new_jobs`` creates their jobs. FDSN / EIDA :term:`data sources
<data source>` are not scanned (their data are fetched by the preprocessing).

Run
---

.. code-block:: sh

    msnoise scan_archive --init          # first time: every file
    msnoise -t 2 scan_archive            # then (e.g. nightly): files modified
                                         # in the last crondays, 2 processes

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
(modified); ``new_jobs`` sets them to ``A`` (archived) once jobs exist.

Check
-----

- ``msnoise plot data_availability``: data per station and day
  (:mod:`msnoise.plots.data_availability`).

How it works
------------

.. msnoise-flow:: msnoise.s01_scan_archive.main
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

    msnoise scan_archive --path /path/to/files --init
    msnoise scan_archive --path /path/to/archive --recursively --init

Any file ObsPy reads works, if its headers have the network, station and
channel codes. Then add the stations from the data availability
(:ref:`"populate from DataAvailability" <populate-expert>`).
"""

from .core import log as _log
import logging as _logging
import datetime
import glob
import multiprocessing
import os
import random
import re
import sys
import time
import traceback

# Use the built-in version of scandir/walk if possible,
# otherwise use the scandir module version
try:
    from os import scandir, walk
except ImportError:
    from scandir import scandir, walk

import obspy

from . import api
from . import FatalError
from .core.stations import ARCHIVE_STRUCTURES


# Module-level logger used by helper functions (update_availability, etc.)
# that are called before main() has a chance to configure a logger.
logger = api.get_logger('msnoise.scan_archive', loglevel="INFO")

# Module-level DataSource context — set by main() before spawning workers.
# Workers inherit these via fork so no serialisation needed.
_data_source_root = ""   # DataSource.uri (absolute path); used to make DA paths relative
_data_source_id   = None # DataSource.ref; stored on DA rows


def update_availability(db, folder, basename, data):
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
    abs_path = folder.replace('\\', '/')
    # Store path relative to DataSource.uri so archives are portable
    if _data_source_root and abs_path.startswith(_data_source_root):
        path = abs_path[len(_data_source_root):].lstrip('/')
    else:
        path = abs_path  # fallback: store as-is (forced_path or unmapped root)
    starttime = starttime.datetime.replace(microsecond=0)
    endtime = endtime.datetime.replace(microsecond=0)

    return api.update_data_availability(db, net, sta, loc, chan, path, basename,
                                        starttime, endtime, data_duration,
                                        gaps_duration,
                                        data[0].stats.sampling_rate,
                                        data_source_id=_data_source_id)


def process_stream(db, folder, basename, stream, id_, startdate, enddate,
                   goal_sampling_rate):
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
    return update_availability(db, folder, basename, data)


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
    # flow: ? each file (in parallel processes with -t)
    for basename in files:
        pathname = os.path.join(folder, basename)
        # logger.debug('reading file %s' % pathname)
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
                        logger.debug("%s not desired, from station configuration" % id)
                        continue


                # flow: Insert or update its data availability row (start, end, sampling rate, gaps); flag N(ew) or M(odified)
                update_rv = process_stream(db, folder, basename, stream, id,
                                           startdate, enddate,
                                           goal_sampling_rate)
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
            # db.close()
            # Re-raise the exception to end the scan
            # raise
        except Exception as e:
            traceback.print_exc()
            logger.error("Error while processing file '%s': %s" %
                         (pathname, str(e)))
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
    except Exception as e:
        logger.error('Error while reading folder %s (%s)'
                     % (folder, str(e)))
        # Re-raise the exception to end the scan
    return files


def scan_folders(folders, mintime, startdate, enddate, goal_sampling_rate,
                 archive_format, loglevel=None):
    """
    Reads files in a list of folders and updates their data availability in
    database, silently ignoring non-matching files and empty folders.
    If mintime is not None, only files modified since the mintime epoch will be
    considered.

    :param db: the sqlalchemy session object.
    :param folder: the directory where lies the miniseed files.
    :param files: the list of files of the folder to read.
    :param stream: unfiltered obspy.core.stream.Stream object.
    :param id_: the id of the stream to read.
    :param startdate: the startdate configuration value.
    :param enddate: the enddate configuration value.
    :param goal_sampling_rate: the sampling rate.
    :param loglevel: the loglevel to use in the children processes (if None,
        use the global logger instance).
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
        logger.debug('scanning dir %s' % folder)
        if not os.path.isdir(folder):
            logger.warning('Ignoring untidy file %s' % folder)
            continue

        # Get the files of the directory matching our requirements
        files = list_directory(folder, mintime)
        if mintime is not None:
            debug_msg = 'Found %d files with mtime >= %d in %s' \
                            % (len(files), mintime, folder)
        else:
            debug_msg = 'Found %d files in %s' % (len(files), folder)
        logger.debug(debug_msg)
        if files:
            scan_data_files(db, folder, files, startdate, enddate,
                            goal_sampling_rate, archive_format, logger,
                            stations=stations, station_map=station_map)
        # else: no matching files found in this directory, nothing to do
    db.close()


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
    """
    Returns the data structure description string according to the
    'data_structure' configuration variable.

    This variable holds either a pre-defined template name (defined in the
    data_structures.py module), or the description string itself (in a form
    similar to 'YEAR/NET/STA/CHAN.TYPE/NET.STA.LOC.CHAN.TYPE.YEAR.DAY').

    If none of these formats are found, and attempt is made to read the
    'rawpath' variable from a 'custom.py' module in the current directory.

    :param config_sta_st: the value of the data_structure setting in the
        configuration

    Returns None if the description string cannot be found.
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


def worker(queue, scan_func, scan_args):
    """Process: scan folder slices from *queue* until a ``None`` sentinel."""
    while True:
        folder_slice = queue.get()
        if folder_slice is None:  # Sentinel value to signal the worker to exit
            break
        scan_func([folder_slice], *scan_args)


def spawn_processes(queue, nproc, scan_func, scan_args):
    """Start *nproc* :func:`worker` processes; return them."""
    children = []
    for _ in range(nproc):
        p = multiprocessing.Process(target=worker, args=(queue, scan_func, scan_args))
        p.start()
        children.append(p)
    return children


def await_children(children):
    """Wait for every worker process to finish."""
    for child in children:
        child.join()


def scan_archive(folder_globs, nproc, mintime, startdate, enddate,
                 goal_sampling_rate, archive_format):
    """
    For each files in the archive folders, fork a process to read its data, and
    updates the availibility in the database. If mintime is not None, only
    consider files whose 'mtime' timestamp is equal of older than mintime (in
    seconds since 01/01/1970).

    :param folder_globs: the glob string designating the folders to scan
    :param nproc: the maximum number of concurrent process to spawn to scan the
        files
    :param mintime: the datetime.datetime object representing the minimal
        modification time of miniseed files that should be analysed
    :param startdate: the startdate configuration value
    :param enddate: the enddate configuration value
    :param goal_sampling_rate: the sampling rate
    """
    # develop the list of directories matching the globs
    logger.debug('Building directory list from archive folders {}...'
                 .format(', '.join(folder_globs)))
    dir_list = []
    for f in sorted(folder_globs):
        dir_list.extend(glob.glob(f))

    logger.info('Scanning {} directories...'.format(len(dir_list)))
    if nproc == 1:
        # In single process mode, we simply call scan_folder()
        scan_folders(dir_list, mintime, startdate, enddate, goal_sampling_rate,
                     archive_format)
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

        children = spawn_processes(queue, nproc, scan_func, scan_args)
        await_children(children)


def parse_crondays(crondays):
    """
    Parse the 'crondays' option and return it as a datetime.timedelta object.
    """
    try:
        crondays = float(crondays)
    except ValueError:
        # The provided value is not a float: it must match '[Xw][Xd][Xh]'
        # (with optional blank characters between groups)
        match = re.search(r'^(?:(\d+)w\s*)?(?:(\d+)d\s*)?(?:(\d+)h\s*)?$',
                          crondays)
        if not match:
            raise FatalError("Unrecognized format for "
                             "configuration parameter 'crondays'")
        delta_days = 7 * int(match.group(1) or 0) + int(match.group(2) or 0)
        delta_seconds = 3600 * int(match.group(3) or 0)
    else:
        if crondays < 0:
            raise FatalError("crondays must be positive (days, or e.g. "
                             "'1w 2d 3h')")
        delta_days = crondays
        delta_seconds = 0
    return datetime.timedelta(days=delta_days, seconds=delta_seconds)


def main(init=False, threads=1, crondays=None, forced_path=None,
         forced_path_recursive=True):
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
    """
    scanning_starttime = time.time()
    _log.start(logger, 'scan_archive')
    db = api.connect()

    # if api.read_db_inifile().tech == 1 and threads != 1:
    #     logger.warning('You can not work on %i threads because SQLite only'
    #                    ' supports 1 connection at a time. Continuing with '
    #                    ' 1 process only.' % threads)
    #     threads = 1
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
        # ── Multi-DataSource scan ─────────────────────────────────────────
        # Iterate over ALL local (non-remote) DataSources, not just ref=1.
        # Workers inherit _data_source_root/_data_source_id at fork time, so
        # we run scan_archive() once per DataSource sequentially.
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
            # flow: List the station folders of each local data source (archive structure SDS, BUD…; years of startdate…enddate)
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
                except Exception as e:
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
        except Exception as e:
            logger.critical('Scan aborted: %s' % e)
            traceback.print_exc()
    else:
        db.close()
        try:
            scan_archive([forced_path], threads, mintime, startdate, enddate,
                         goal_sampling_rate, archive_format)
        except Exception as e:
            logger.critical('Scan aborted: %s' % e)
            traceback.print_exc()

    _log.end(logger, 'scan_archive')
    logger.info('It took %.2f seconds' % (time.time() - scanning_starttime))
