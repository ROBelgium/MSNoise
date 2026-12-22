"""Waveform preprocessing routine (one day, all stations).

See :mod:`msnoise.s02_preprocessing` for what it does and its parameters.
"""

__all__ = [
    "apply_preprocessing_to_stream",
    "apply_station_steps",
    "needs_inventory",
    "preprocess",
]


import traceback

from obspy.core import UTCDateTime, Stream, read
from .stations import get_waveform_path

from .db import connect, get_logger
import logging as _logging
from .stations import get_data_availability
from .signal import check_and_phase_shift, detrend_linear, getGaps
import datetime
import glob

import numpy as np
from scipy.signal import iirfilter as _iirfilter, zpk2sos as _zpk2sos, sosfiltfilt as _sosfiltfilt
logger = _logging.getLogger("msnoise.preprocessing")


def apply_preprocessing_to_stream(stream, params, responses=None, logger=None,
                                  station_steps=True):
    """Preprocess a raw Stream of one station (archive or FDSN path).

    Sub-sample alignment, gap filling (``preprocess_max_gap``), resampling,
    detrend, taper, high/low-pass, response removal (``remove_response``),
    then the steps that need all components of the station
    (:func:`apply_station_steps`: ``obs_clean``, ``rotate_to_zne``) unless
    *station_steps* is False (the archive path preprocesses one component at
    a time and applies them once the station is complete).
    Returns an empty Stream if the data cannot be processed.
    """
    import numpy as np
    from obspy import Stream as _Stream
    
    if logger is None:
        logger = get_logger("msnoise.preprocessing")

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

    # 1. Phase-shift alignment, before any merge: obspy's merge snaps a chunk
    # to the sample grid of the first one, up to half a sample off
    # flow: Shift each trace onto the sample grid (sub-sample, frequency domain)
    for i, trace in enumerate(stream):
        stream[i] = check_and_phase_shift(trace)
    # flow: Merge overlapping and adjacent traces, split at gaps
    stream = _merge_chunks(stream)

    # 2. Gap detection and filling
    gaps = getGaps(stream)
    # flow: ? gaps?
    if gaps:
        # flow: Interpolate gaps up to preprocess_max_gap, keep longer ones
        logger.debug(f" found {len(gaps)} gap(s)")
        max_gap = max_gap_s * stream[0].stats.sampling_rate
        while gaps:
            too_long = 0
            for gap in gaps:
                same_rate = (stream[gap[0]].stats.sampling_rate
                             == stream[gap[1]].stats.sampling_rate)
                if same_rate and int(gap[-1]) <= max_gap:
                    try:
                        stream[gap[0]] = stream[gap[0]].__add__(
                            stream[gap[1]], method=1,
                            fill_value="interpolate")
                        stream.remove(stream[gap[1]])
                    except Exception as e:  # noqa: BLE001 (fallback)
                        # the chunk after the gap is dropped: say so
                        logger.warning(f"{stream[gap[1]].id}: gap of "
                                       f"{gap[-1]:.0f} samples not filled ({e}); "
                                       f"chunk from {stream[gap[1]].stats.starttime} dropped")
                        stream.remove(stream[gap[1]])
                    break
                else:
                    too_long += 1
            if too_long == len(gaps):
                break
            gaps = getGaps(stream)

    stream = stream.split()

    # 3. Sampling-rate check
    # flow: Drop traces below cc_sampling_rate or too short; detrend and taper the others
    for tr in list(stream):
        # a rounding tolerance (19.9999 Hz is 20 Hz), not 1 Hz: 19.5 Hz
        # was kept and upsampled
        if tr.stats.sampling_rate < cc_sr * (1 - 1e-4):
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
            # closed-form line (obspy/scipy detrend solves a least-squares
            # system: 0.17 s per day at 40 Hz)
            tr.data = detrend_linear(tr.data)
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
    # flow: High-pass (preprocess_highpass)
    for trace in stream:
        _sos_hp, _sos_lp = _sos_for(trace.stats.sampling_rate)
        trace.data = _sosfiltfilt(_sos_hp, trace.data)
        # flow: ? sampling rate != cc_sampling_rate?
        if trace.stats.sampling_rate != cc_sr:
            # flow: Low-pass (preprocess_lowpass), then resample (resampling_method)
            trace.data = _sosfiltfilt(_sos_lp, trace.data)
            if resamp_method == "Decimate":
                factor = trace.stats.sampling_rate / cc_sr
                # a header rate of 100.0001 Hz is 100 Hz: tolerate 1e-4
                if abs(factor - round(factor)) <= 1e-4 * factor:
                    factor = round(factor)
                if int(factor) != factor:
                    # skip only this trace, not the whole station/day job
                    logger.error(
                        f"{trace.id}: cannot decimate by non-integer factor "
                        f"{factor} (sr={trace.stats.sampling_rate} -> "
                        f"cc_sampling_rate={cc_sr}); skipping this trace. "
                        f"Set preprocess.resampling_method to Lanczos."
                    )
                    bad_traces.append(trace)
                    continue
                trace.data = trace.data[::int(factor)]
            elif resamp_method == "Lanczos":
                trace.data = np.array(trace.data)
                # a = 20 lobes (a = 1 left ~13 % error and aliases at 50 -> 20 Hz)
                trace.interpolate(method="lanczos", sampling_rate=cc_sr, a=20)
            trace.stats.sampling_rate = cc_sr

    if bad_traces:
        stream = Stream([tr for tr in stream if tr not in bad_traces])

    # 4b. Samples on the cc_sampling_rate grid. Step 1 aligned the NATIVE
    # samples; decimating or resampling keeps the start time, so a trace
    # starting at .01 s gives 20 Hz samples at .01, .06, ... while another
    # starts at .00: the CC (sample by sample) then carries a hidden
    # sub-sample delay, which changes when a gap or restart changes the
    # start, and a through-origin dt/t fit reads it as dv/v.
    # flow: Shift again onto the cc_sampling_rate grid
    for i, trace in enumerate(stream):
        stream[i] = check_and_phase_shift(trace)

    # 5. Instrument response removal
    # flow: ? remove_response?
    if do_response and responses is not None:
        # flow: Remove the instrument response (response_prefilt)
        try:
            stream.remove_response(
                inventory=responses, pre_filt=params.preprocess.response_prefilt,
                taper=False)
        except Exception as exc:  # noqa: BLE001 (logged)
            logger.error(
                f"No usable instrument response for {stream[0].id} "
                f"(response_path={getattr(params.global_, 'response_path', '?')!r}): "
                f"{exc}. Import the StationXML with 'msnoise utils "
                f"import-stationxml FILE', or set "
                f"'msnoise config set preprocess.remove_response N'.")
            return _Stream()

    if station_steps:
        return apply_station_steps(stream, params, responses, logger)
    return stream


def _merge_chunks(stream):
    """Join overlapping and adjacent traces, without filling gaps.

    One data type first (a sub-sample shift returns floats, untouched traces
    can be integers: obspy refuses to join them). Traces whose header
    sampling rates differ stay separate.
    """
    if len(stream) > 1 and len({tr.data.dtype for tr in stream}) > 1:
        for tr in stream:
            tr.data = tr.data.astype(np.float64)
    out = Stream()
    for sr in sorted({tr.stats.sampling_rate for tr in stream}):
        part = Stream([tr for tr in stream if tr.stats.sampling_rate == sr])
        if len(part) > 1:
            part.merge(method=1, fill_value=None)
        out += part.split()
    out.sort()
    return out


def _finalise(stream):
    for tr in stream:
        if tr.data.dtype != np.float32:
            tr.data = tr.data.astype(np.float32)
        if tr.stats.location == "":
            tr.stats.location = "--"
    return stream


def needs_inventory(params):
    """True when a preprocessing option reads the StationXML.

    ``obs_clean`` takes the water depth from it.
    """
    pp = params.preprocess
    return any(str(getattr(pp, k, False)).upper() in ("Y", "TRUE")
               for k in ("remove_response", "rotate_to_zne", "obs_clean"))


def apply_station_steps(stream, params, responses=None, logger=None):
    """Preprocessing steps that need all components of one station.

    Tilt and compliance removal (``obs_clean``) and rotation to Z, N, E
    (``rotate_to_zne``), on the preprocessed traces of one station-day.
    """
    from obspy import Stream as _Stream
    if logger is None:
        logger = get_logger("msnoise.preprocessing")
    pp = params.preprocess
    do_rotate = bool(getattr(pp, "rotate_to_zne", False))
    # 5b. Tilt and compliance noise removal (ocean-bottom stations)
    # flow: ? obs_clean?
    if bool(getattr(pp, "obs_clean", False)) and len(stream) > 1:
        # flow: Clean Z with the horizontals and pressure (transfer functions)
        stream = _obs_clean_stream(stream, pp, responses, logger)

    # 6. Rotation to Z, N, E with the channel orientations of the StationXML
    # flow: ? rotate_to_zne?
    if do_rotate and responses is not None and len(stream) > 1:
        # flow: Rotate to ZNE (azimuth and dip of each channel's epoch)
        sid = stream[0].id   # obspy may empty the stream before raising
        try:
            stream.rotate("->ZNE", inventory=responses,
                          components=("ZNE", "Z12", "123"))
        except Exception as exc:  # noqa: BLE001 (logged)
            logger.error(f"Could not rotate {sid} to ZNE: {exc}. The "
                         f"day is skipped (rotate_to_zne = Y).")
            return _Stream()
        left = sorted({tr.stats.channel for tr in stream if tr.stats.channel[-1] in "123"})
        if left:
            logger.warning(f"{sid}: {','.join(left)} not rotated (a component is "
                           f"missing that day); kept as recorded.")

    return _finalise(stream)


def _obs_clean_stream(stream, pp, responses, logger):
    """Tilt/compliance cleaning of the Z traces of one station's day.

    :func:`msnoise.core.obs_clean.clean_vertical`, segment by segment where Z
    and the other channels overlap for at least two windows."""
    from .obs_clean import clean_vertical
    window = float(getattr(pp, "obs_clean_window", 7200.0))
    fmax_t = float(getattr(pp, "obs_clean_fmax_tilt", 0.1))
    fmax_c = float(getattr(pp, "obs_clean_fmax_compliance", 0.0)) or None
    depth = None
    if responses is not None:
        try:
            tr0 = stream[0]
            coo = responses.get_coordinates(tr0.id, tr0.stats.starttime)
            # water depth: the sensor's elevation. Not its local depth, the
            # burial below the sea floor (StationXML)
            depth = -float(coo.get("elevation", 0.0))
            depth = depth if depth > 10 else None
        except Exception:  # noqa: BLE001
            depth = None
    for z in [tr for tr in stream if tr.stats.channel[-1] == "Z"]:
        t0, t1 = z.stats.starttime, z.stats.endtime
        if (t1 - t0) < 2 * window:
            continue
        def _pick(letters):
            for L in letters:
                for tr in stream:
                    if tr.stats.channel[-1] == L and tr.stats.starttime <= t0 + 1 \
                            and tr.stats.endtime >= t1 - 1:
                        # samples missing at an end: zeros, like the tapered data
                        return tr.slice(t0, t1).trim(t0, t1, pad=True, fill_value=0)
            return None
        h1, h2, p = _pick("1N"), _pick("2E"), _pick("HGF")
        if h1 is None and h2 is None and p is None:
            continue
        n = z.stats.npts
        arrs = [None if c is None else c.data[:n] for c in (h1, h2, p)]
        if any(a is not None and len(a) < n for a in arrs):
            logger.warning(f"obs_clean: {z.id} {t0} not cleaned, channels of different lengths")
            continue
        try:
            z.data = clean_vertical(z.data, *arrs, fs=z.stats.sampling_rate,
                                    window_s=window, fmax_tilt=fmax_t,
                                    fmax_compliance=fmax_c, depth_m=depth).astype(z.data.dtype)
        except Exception as exc:  # noqa: BLE001 (logged)
            logger.warning(f"obs_clean failed for {z.id} {t0}: {exc}")
    return stream


def one_channel(stream):
    """Keep one channel code in *stream* (the traces of one station and component).

    Several (HHZ and BHZ at the same location) would all become the same
    component and overwrite each other in the CC step. The choice is the same
    every day: highest sampling rate, then the channel code.

    :returns: ``(stream, channel codes found, channel kept)``.
    """
    chans = sorted({tr.stats.channel for tr in stream})
    if len(chans) <= 1:
        return stream, chans, chans[0] if chans else None
    best = sorted(chans, key=lambda c: (
        -max(tr.stats.sampling_rate for tr in stream if tr.stats.channel == c),
        c))[0]
    return Stream([tr for tr in stream if tr.stats.channel == best]), chans, best


def preprocess(stations, comps, goal_day, params, responses=None, loglevel="INFO", logger='msnoise.compute_cc_norot_child'):
    """Read and preprocess one day of *stations*.

    *goal_day* ``YYYY-MM-DD``, components *comps* (``Z``, ``N``, ``E``, ``1``,
    ``2``) of *stations* (``NET.STA.LOC``), from the files of the data
    availability table.

    :param responses: inventory for ``remove_response``
        (:func:`~msnoise.core.signal.preload_instrument_responses`).
    :returns: Stream of all traces.
    """
    logger = get_logger(logger)
    datafiles = {}
    output = Stream()
    MULTIPLEX_files = {}
    db = connect()
    gd = datetime.datetime.strptime(goal_day, '%Y-%m-%d')
    # ObsPy format of each data source (DataSource.archive_format, as
    # scan-archive); None: autodetect
    _fmt = {}

    def source_format(file):
        if file.data_source_id not in _fmt:
            from .stations import get_data_source, get_default_data_source
            ds = (get_data_source(db, id=file.data_source_id)
                  if file.data_source_id is not None else get_default_data_source(db))
            _fmt[file.data_source_id] = (ds.archive_format or None) if ds else None
        return _fmt[file.data_source_id]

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
                datafiles[station][file.chan[-1]].append((fullpath, source_format(file)))
            else:
                logger.debug("Mutliplex mode, reading the files")
                fullpath = get_waveform_path(db, file)
                multiplexed = sorted(glob.glob(fullpath))
                for comp in comps:
                    for fn in multiplexed:
                        if fn in MULTIPLEX_files:
                            _ = MULTIPLEX_files[fn]
                        else:
                            _ = read(fn, format=source_format(file))
                            traces = []
                            for tr in _:
                                # stations are NET.STA.LOC: compare the NET.STA. prefix
                                _ns = "%s.%s." % (tr.stats.network, tr.stats.station)
                                if any(s_.startswith(_ns) for s_ in stations) and tr.stats.channel[-1] in comps:
                                    traces.append(tr)
                            del _
                            _ = Stream(traces=traces)
                            MULTIPLEX_files[fn] = _
                        datafiles[station][comp].append(_)
    db.close()
    # flow: Find the files of each station and component (data availability table)
    # flow: ? each station and component
    for istation, station in enumerate(stations):
        net, sta, loc = station.split(".")
        sta_out = Stream()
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
                        file, fmt = file
                        try:
                            st = read(file,
                                      starttime=UTCDateTime(gd),
                                      endtime=UTCDateTime(gd)+86400,
                                      station=sta,
                                      format=fmt)
                        except Exception:  # noqa: BLE001 (logged)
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
                # flow: Read the day from the files
                stream = Stream(traces=traces)
                del traces
                # several channels for this component (HHZ and BHZ)?
                stream, chans, best = one_channel(stream)
                if len(chans) > 1:
                    logger.warning(
                        "%s.%s %s: several channels (%s), using %s only. Set "
                        "the station's used_channel_names or the data "
                        "source's channels to choose." % (
                            station, comp, goal_day, ",".join(chans), best))
                # flow: ? no data?
                if not(len(stream)):
                    continue
                # flow: > msnoise.core.preprocessing.apply_preprocessing_to_stream
                stream = apply_preprocessing_to_stream(
                    stream, params, responses=responses, logger=logger,
                    station_steps=False)
                if not len(stream):
                    logger.debug(" has only too small traces, skipping...")
                    continue
                sta_out += stream
                del stream
            del files
        # flow: Station-level steps on all components (obs_clean, rotate_to_zne)
        if len(sta_out):
            output += apply_station_steps(sta_out, params, responses=responses, logger=logger)

    del MULTIPLEX_files
    logger.debug("Finished preprocessing")
    return output


def preprocess_day(db, jobs, goal_day, params, responses=None, client_cache=None,
                   loglevel="INFO", logger=None):
    """Read and preprocess one day of the stations of *jobs*.

    *jobs*: objects with a ``pair`` attribute ``NET.STA.LOC``, each from its
    own DataSource: a local archive (:func:`preprocess`) or FDSN/EIDA
    (:func:`~msnoise.core.fdsn.fetch_and_preprocess`, one retry after a lost
    connection). Used by the preprocess step, and by the CC step when
    :confval:`preprocess.preprocess_store` is N.

    :param client_cache: ``{DataSource.ref: client}``, reused across days.
    :returns: ``(stream, done_jobs, failed_jobs)``.
    """
    from collections import defaultdict
    from obspy import Stream as _Stream
    from .stations import resolve_data_source, get_station
    from .fdsn import (is_remote_source, fetch_and_preprocess, build_client,
                       FDSNConnectionError, parse_datasource_scheme)
    if logger is None:
        logger = _logging.getLogger("msnoise.preprocess")
    if client_cache is None:
        client_cache = {}
    raw = params.preprocess.preprocess_components
    components = raw.split(',') if isinstance(raw, str) else (list(raw) if raw else ['Z'])

    # a batch may hold stations of several DataSources (local and remote)
    jobs_by_ds = defaultdict(list)
    for job in jobs:
        net, sta, _ = job.pair.split(".")
        ds = resolve_data_source(db, get_station(db, net, sta))
        jobs_by_ds[(ds.ref, is_remote_source(ds.uri), ds)].append(job)

    stream, done_jobs, failed_jobs = _Stream(), [], []
    # flow: ? each data source
    for (_ref, remote, ds), ds_jobs in jobs_by_ds.items():
        # flow: ? remote source (FDSN / EIDA)?
        if remote:
            # flow: Fetch and preprocess with get_waveforms_bulk (one retry on connection loss)
            logger.info(f"DataSource {ds.name!r} is remote ({ds.uri}) — "
                        f"fetching {len(ds_jobs)} station(s) ({parse_datasource_scheme(ds.uri)})")
            if ds.ref not in client_cache:
                client_cache[ds.ref] = build_client(ds)
            for attempt in range(2):
                try:
                    st, done, failed = fetch_and_preprocess(
                        db, ds_jobs, goal_day, params, responses=responses,
                        loglevel=loglevel, client=client_cache[ds.ref])
                    break
                except FDSNConnectionError as e:
                    if attempt == 0:
                        logger.warning(f"FDSN connection lost for {ds.name!r} ({e}), "
                                       f"rebuilding client and retrying.")
                        client_cache[ds.ref] = build_client(ds)
                    else:
                        logger.error(f"FDSN connection failed again after rebuild "
                                     f"for {ds.name!r} on {goal_day} — marking jobs Failed.")
                        st, done, failed = _Stream(), [], ds_jobs
            stream += st
            done_jobs += done
            failed_jobs += failed
        else:
            # flow: > msnoise.core.preprocessing.preprocess
            st = preprocess([j.pair for j in ds_jobs], components, goal_day, params,
                            responses=responses, loglevel=loglevel)
            ids = {f"{tr.stats.network}.{tr.stats.station}.{tr.stats.location}" for tr in st}
            done_jobs += [j for j in ds_jobs if j.pair in ids]
            failed_jobs += [j for j in ds_jobs if j.pair not in ids]
            stream += st
    return stream, done_jobs, failed_jobs
