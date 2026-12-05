"""
Waveform Pre-processing
-----------------------
Pairs are first split and a station list is created. The database is then
queried to get file paths. For each station, all files potentially containing
data for the day are opened. The traces are then merged and split, to obtain
the most continuous chunks possible. If a chunk is not aligned on the
sampling grid (its start is not a whole multiple of the sample spacing), it
is shifted by the fraction of a sample in the frequency domain, without
taper or demean (:func:`~msnoise.core.signal.check_and_phase_shift`), so the
chunks join without notches or offset steps. If the gap between two chunks is
small, compared to
``preprocess_max_gap``, the gap is filled with interpolated values.
Larger gaps will not be filled with interpolated values.

Each 1-day long trace is then high-passed (at ``preprocess_highpass`` Hz), then
if needed, low-passed (at ``preprocess_lowpass`` Hz) and decimated/downsampled.
Decimation/Downsampling are configurable (``resampling_method``) and users are
advised testing Decimate. One advantage of Downsampling over Decimation is that
it is able to downsample the data by any factor, not only integer factors.
``Resample`` uses libsamplerate's ``sinc_fastest`` converter
(:footcite:t:`DeCastroLopo2013`, through ``scikits.samplerate``); ``Decimate``
low-passes and keeps every n-th sample (integer factors only).

If configured, each 1-day long trace is corrected for its instrument response.
Currently, only dataless seed and inventory XML are supported.


.. image:: /.static/preprocessing.png
    :align: center


As from MSNoise 1.5, the preprocessing routine is separated from the compute_cc
and can be used by plugins with their own parameters. The routine returns a
Stream object containing all the traces for all the stations/components.

.. footbibliography::
"""

__all__ = [
    "apply_preprocessing_to_stream",
    "preprocess",
]


import traceback

from obspy.core import UTCDateTime, Stream, read
from .stations import get_waveform_path

try:
    from scikits.samplerate import resample
except Exception:   # optional: only for resampling_method = Resample
    resample = None

from .db import connect, get_logger
import logging as _logging
from .stations import get_data_availability
from .signal import check_and_phase_shift, getGaps
import datetime
import glob

import numpy as np
from scipy.signal import iirfilter as _iirfilter, zpk2sos as _zpk2sos, sosfiltfilt as _sosfiltfilt
logger = _logging.getLogger("msnoise.preprocessing")


def apply_preprocessing_to_stream(stream, params, responses=None, logger=None):
    """Apply MSNoise signal-processing pipeline to a raw ObsPy Stream.

    This is the core preprocessing logic extracted from :func:`preprocess` so
    it can be used for both local-archive and FDSN/EIDA data paths.

    Operations applied (in order):

    1. Phase-shift alignment
    2. Gap detection and filling (up to ``preprocess_max_gap`` samples)
    3. Sampling-rate check and down-sampling (Resample / Decimate / Lanczos)
    4. Detrend, taper, highpass / lowpass filter
    5. Instrument response removal (if ``remove_response`` is set)

    :param stream: Raw :class:`~obspy.core.stream.Stream` for **one station**.
    :param params: :class:`~msnoise.params.MSNoiseParams` for this lineage.
    :param responses: ObsPy :class:`~obspy.core.inventory.Inventory` for
        instrument response removal, or ``None``.
    :param logger: Python logger (defaults to ``msnoise.preprocessing``).
    :returns: Processed :class:`~obspy.core.stream.Stream`, or an empty stream
        if the data could not be processed.
    """
    import numpy as np
    from obspy import Stream as _Stream
    
    if logger is None:
        logger = get_logger("msnoise.preprocessing", "INFO")

    if not stream:
        return _Stream()

    # Cache config attributes — avoids repeated attribute-chain traversal
    pp             = params.preprocess
    highpass       = float(pp.preprocess_highpass)
    lowpass        = float(pp.preprocess_lowpass)
    cc_sr          = float(pp.cc_sampling_rate)
    taper_length   = float(pp.preprocess_taper_length)
    max_gap_s      = float(pp.preprocess_max_gap)
    resamp_method  = pp.resampling_method
    do_response    = pp.remove_response

    # 1. Phase-shift alignment
    for i, trace in enumerate(stream):
        stream[i] = check_and_phase_shift(trace)

    # 2. Gap detection and filling
    gaps = getGaps(stream)
    if gaps:
        logger.debug(f" found {len(gaps)} gap(s)")
        max_gap = max_gap_s * stream[0].stats.sampling_rate
        while gaps:
            too_long = 0
            for gap in gaps:
                if int(gap[-1]) <= max_gap:
                    try:
                        stream[gap[0]] = stream[gap[0]].__add__(
                            stream[gap[1]], method=1,
                            fill_value="interpolate")
                        stream.remove(stream[gap[1]])
                    except Exception:
                        stream.remove(stream[gap[1]])
                    break
                else:
                    too_long += 1
            if too_long == len(gaps):
                break
            gaps = getGaps(stream)

    stream = stream.split()

    # 3. Sampling-rate check
    for tr in list(stream):
        if tr.stats.sampling_rate < (cc_sr - 1):
            logger.warning(
                f"Trace {tr.id} sampling rate {tr.stats.sampling_rate} < "
                f"cc_sampling_rate {cc_sr}, removing")
            stream.remove(tr)

    for tr in list(stream):
        if tr.stats.npts < (4 * taper_length * tr.stats.sampling_rate):
            stream.remove(tr)
        else:
            # detrend("linear") removes mean + trend in one pass;
            # a prior detrend("demean") would be redundant.
            tr.detrend(type="linear")
            tr.taper(max_percentage=None, max_length=taper_length)

    if not stream:
        return _Stream()

    # 4. Filter and downsample
    # Pre-compute SOS once per call — constant for all traces at the same
    # native sampling rate.  Avoids iirfilter+zpk2sos inside the trace loop.
    # SOS designed once per native sampling rate (traces may differ).
    _sos_cache = {}

    def _sos_for(sr):
        if sr not in _sos_cache:
            _nyq = 0.5 * sr
            _z, _p, _k = _iirfilter(4, highpass / _nyq, btype='highpass',
                                     ftype='butter', output='zpk')
            hp = _zpk2sos(_z, _p, _k)
            lp = None
            if sr != cc_sr:
                _z, _p, _k = _iirfilter(8, lowpass / _nyq, btype='lowpass',
                                         ftype='butter', output='zpk')
                lp = _zpk2sos(_z, _p, _k)
            _sos_cache[sr] = (hp, lp)
        return _sos_cache[sr]

    bad_traces = []
    for trace in stream:
        _sos_hp, _sos_lp = _sos_for(trace.stats.sampling_rate)
        trace.data = _sosfiltfilt(_sos_hp, trace.data)
        if trace.stats.sampling_rate != cc_sr:
            trace.data = _sosfiltfilt(_sos_lp, trace.data)
            if resamp_method == "Resample":
                if resample is None:
                    raise RuntimeError(
                        "resampling_method = Resample needs the "
                        "scikits.samplerate package; install it or use "
                        "Lanczos or Decimate.")
                trace.data = resample(
                    trace.data, cc_sr / trace.stats.sampling_rate,
                    "sinc_fastest")
            elif resamp_method == "Decimate":
                factor = trace.stats.sampling_rate / cc_sr
                if int(factor) != factor:
                    # skip only this trace, not the whole station/day job
                    logger.error(
                        f"{trace.id}: cannot decimate by non-integer factor "
                        f"{factor} (sr={trace.stats.sampling_rate} -> "
                        f"cc_sampling_rate={cc_sr}); skipping this trace. "
                        f"Use Resample or Lanczos instead."
                    )
                    bad_traces.append(trace)
                    continue
                trace.data = trace.data[::int(factor)]
            elif resamp_method == "Lanczos":
                trace.data = np.array(trace.data)
                trace.interpolate(method="lanczos", sampling_rate=cc_sr, a=1.0)
            trace.stats.sampling_rate = cc_sr

    if bad_traces:
        stream = Stream([tr for tr in stream if tr not in bad_traces])

    # 4b. Samples on the cc_sampling_rate grid. Step 1 aligned the NATIVE
    # samples; decimating or resampling keeps the start time, so a trace
    # starting at .01 s gives 20 Hz samples at .01, .06, ... while another
    # starts at .00: the CC (sample by sample) then carries a hidden
    # sub-sample delay, which changes when a gap or restart changes the
    # start, and a through-origin dt/t fit reads it as dv/v.
    for i, trace in enumerate(stream):
        stream[i] = check_and_phase_shift(trace)

    # 5. Instrument response removal
    if do_response and responses is not None:
        try:
            stream.attach_response(responses)
            stream.remove_response(
                pre_filt=params.preprocess.response_prefilt, taper=False)
        except Exception as exc:
            logger.error(
                f"No usable instrument response for {stream[0].id} "
                f"(response_path={getattr(params.global_, 'response_path', '?')!r}): "
                f"{exc}. Import the StationXML with 'msnoise utils "
                f"import-stationxml FILE', or set "
                f"'msnoise config set preprocess.remove_response N'.")
            return _Stream()

    for tr in stream:
        if tr.data.dtype != np.float32:
            tr.data = tr.data.astype(np.float32)
        if tr.stats.location == "":
            tr.stats.location = "--"

    return stream

def preprocess(stations, comps, goal_day, params, responses=None, loglevel="INFO", logger='msnoise.compute_cc_norot_child'):
    """
    Fetches data for each ``stations`` and each ``comps`` using the
    data_availability table in the database.

    To correct for instrument responses, make sure to set ``remove_response``
    to "Y" in the config and to provide the ``responses`` DataFrame.

    :Example:

    >>> from msnoise.api import connect, get_params
    >>> from msnoise.core.preprocessing import preprocess
    >>> db = connect()
    >>> params = get_params(db)
    >>> responses = preload_instrument_responses(db)
    >>> st = preprocess(db, ["YA.UV06","YA.UV10"], ["Z",], "2010-09-01", params, responses, loglevel="INFO")
    >>> st
     2 Trace(s) in Stream:
    YA.UV06.00.HHZ | 2010-09-01T00:00:00.000000Z - 2010-09-01T23:59:59.950000Z | 20.0 Hz, 1728000 samples
    YA.UV10.00.HHZ | 2010-09-01T00:00:00.000000Z - 2010-09-01T23:59:59.950000Z | 20.0 Hz, 1728000 samples

    :type db: :class:`sqlalchemy.orm.session.Session`
    :param db: A :class:`~sqlalchemy.orm.session.Session` object, as
        obtained by :func:`msnoise.api.connect`.
    :type stations: list of str
    :param stations: a list of station names, in the format NET.STA.LOC
    :type comps: list of str
    :param comps: a list of component names, in Z,N,E,1,2.
    :type goal_day: str
    :param goal_day: the day of data to load, ISO 8601 format: e.g. 2016-12-31.
    :type params: class
    :param params: an object containing the config parameters, as obtained by
        :func:`msnoise.api.get_params`.
    :type responses: :class:`pandas.DataFrame`
    :param responses: a DataFrame containing the instrument responses, as
        obtained by :func:`msnoise.api.preload_instrument_responses`.
    :rtype: :class:`obspy.core.stream.Stream`
    :return: A Stream object containing all traces.
    """
    logger = get_logger(logger, loglevel or "INFO",
                        with_pid=True)
    logger.debug('*** Starting: preprocessing ***')
    datafiles = {}
    output = Stream()
    MULTIPLEX_files = {}
    db = connect()
    gd = datetime.datetime.strptime(goal_day, '%Y-%m-%d')
    for station in stations:
        datafiles[station] = {}
        net, sta, loc = station.split('.')
        files = get_data_availability(
            db, net=net, sta=sta, loc=loc, starttime=gd, endtime=gd + datetime.timedelta(seconds=86401))
        for comp in comps:
            datafiles[station][comp] = []
        for file in files:
            if file.sta != "MULTIPLEX":
                if file.chan[-1] not in comps:
                    continue
                fullpath = get_waveform_path(db, file)
                datafiles[station][file.chan[-1]].append(fullpath)
            else:
                logger.debug("Mutliplex mode, reading the files")
                fullpath = get_waveform_path(db, file)
                multiplexed = sorted(glob.glob(fullpath))
                for comp in comps:
                    for fn in multiplexed:
                        if fn in MULTIPLEX_files:
                            _ = MULTIPLEX_files[fn]
                        else:
                            # print("Reading %s" % fn)
                            _ = read(fn, format=getattr(params.global_, 'archive_format', None) or None)
                            traces = []
                            for tr in _:
                                if "%s.%s" % (tr.stats.network, tr.stats.station) in stations and tr.stats.channel[-1] in comps:
                                    traces.append(tr)
                            del _
                            _ = Stream(traces=traces)
                            MULTIPLEX_files[fn] = _
                        datafiles[station][comp].append(_)
    db.close()
    for istation, station in enumerate(stations):
        net, sta, loc = station.split(".")
        for comp in comps:
            files = datafiles[station][comp]
            if len(files) != 0:
                logger.debug("%s.%s Reading %i Files" %
                              (station, comp, len(files)))
                traces = []
                for file in files:
                    if isinstance(file, Stream):
                        st = file.select(network=net, station=sta, component=comp).copy()
                    else:
                        try:
                            # print("Reading %s" % file)
                            # t=  time.time()
                            st = read(file,
                                      starttime=UTCDateTime(gd),
                                      endtime=UTCDateTime(gd)+86400,
                                      station=sta,
                                      format=getattr(params.global_, 'archive_format', None) or None)
                            # print("done in", time.time()-t)
                        except Exception:
                            logger.debug("ERROR reading file %s" % file)
                            traceback.print_exc()
                            # TODO add traceback (optional?)
                            continue
                    for tr in st:
                        if len(tr.stats.channel) == 2:
                            tr.stats.channel += tr.stats.location
                            tr.stats.location = "00"
                    tmp = st.select(network=net, station=sta, component=comp)
                    if not len(tmp):
                        for tr in st:
                            tr.stats.network = net
                        st = st.select(network=net, station=sta, component=comp)
                    else:
                        st = tmp
                    for tr in st:
                        tr.data = tr.data.astype(np.float32)
                        tr.stats.network = tr.stats.network.upper()
                        tr.stats.station = tr.stats.station.upper()
                        tr.stats.channel = tr.stats.channel.upper()

                        traces.append(tr)
                    del st
                stream = Stream(traces=traces)
                del traces
                if not(len(stream)):
                    continue
                try:
                    # merge overlapping/adjacent traces only — do NOT fill gaps here.
                    # The gap-filling loop below (getGaps) handles interpolation up
                    # to preprocess_max_gap; larger gaps are intentionally kept split
                    # so the CC step can detect and remove gapped windows.
                    stream.merge(method=1, fill_value=None)
                except Exception:
                    logger.debug("Error while merging, continuing anyway")
                    traceback.print_exc()
                stream = stream.split()
                stream.sort()
                if not len(stream):
                    continue
                stream = apply_preprocessing_to_stream(
                    stream, params, responses=responses, logger=logger)
                if not len(stream):
                    logger.debug(" has only too small traces, skipping...")
                    continue
                output += stream
                del stream
            del files

    del MULTIPLEX_files
    logger.info("Finished preprocessing")
    return output
