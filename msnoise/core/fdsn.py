"""FDSN/EIDA fetching and bulk SDS download."""

__all__ = [
    "build_client",
    "fetch_and_preprocess",
    "fetch_raw_waveforms",
    "fetch_waveforms_bulk",
    "is_remote_source",
    "parse_datasource_scheme",
    "get_auth",
    "mass_download",
    "FDSNConnectionError",
]


import logging
import contextlib
import os
import time
from pathlib import Path

logger = logging.getLogger("msnoise.fdsn")


# Custom exceptions

class FDSNConnectionError(OSError):
    """Raised when an FDSN request fails due to a connection-level error.

    Distinct from :class:`~obspy.clients.fdsn.header.FDSNNoDataException`
    (no matching data) and auth errors (wrong credentials).  Callers that
    cache client objects should catch this, invalidate the cache, rebuild
    the client, and retry.
    """


def _is_connection_error(exc) -> bool:
    """Return True for errors that indicate a stale or broken connection."""
    msg = str(exc)
    # requests-level
    try:
        import requests.exceptions as _re
        if isinstance(exc, (_re.ConnectionError, _re.Timeout,
                            _re.ChunkedEncodingError)):
            return True
    except ImportError:
        pass
    # HTTP 503 / 504 from FDSN server
    if any(code in msg for code in ("503", "504", "timed out", "reset", "broken pipe",
                                     "RemoteDisconnected", "IncompleteRead")):
        return True
    return False


# URI scheme detection

def parse_datasource_scheme(uri: str) -> str:
    """Return the scheme of a DataSource URI.

    :param uri: DataSource.uri string.
    :returns: One of ``"local"``, ``"sds"``, ``"fdsn"``, ``"eida"``, ``"s3"``.
    """
    if not uri:
        return "local"
    from urllib.parse import urlsplit
    scheme = urlsplit(uri).scheme.lower()
    if scheme in ("", "sds"):
        return "sds" if scheme == "sds" else "local"
    if scheme == "fdsn":
        return "fdsn"
    if scheme == "eida":
        return "eida"
    if scheme == "s3":
        return "s3"
    return "local"


def is_remote_source(uri: str) -> bool:
    """Return True if the DataSource URI points to a remote service."""
    return parse_datasource_scheme(uri) in ("fdsn", "eida", "s3")


# Auth resolution

def get_auth(auth_env: str) -> dict:
    """Read credentials from environment variables for the given prefix.

    Looks up:
    - ``{auth_env}_FDSN_USER``
    - ``{auth_env}_FDSN_PASSWORD``
    - ``{auth_env}_FDSN_TOKEN``  (path to EIDA token file, or token string)

    :param auth_env: Env var prefix (e.g. ``"MSNOISE"``, ``"IRIS"``).
    :returns: Dict with keys ``user``, ``password``, ``token`` (any may be None).
    """
    prefix = auth_env.upper()
    return {
        "user":     os.environ.get(f"{prefix}_FDSN_USER"),
        "password": os.environ.get(f"{prefix}_FDSN_PASSWORD"),
        "token":    os.environ.get(f"{prefix}_FDSN_TOKEN"),
    }


# Client construction

def build_client(ds):
    """Build an ObsPy client for the given DataSource.

    :param ds: :class:`~msnoise.msnoise_table_def.DataSource` ORM object.
    :returns: An ObsPy client with a ``get_waveforms_bulk`` method.
    """
    scheme = parse_datasource_scheme(ds.uri)
    auth = get_auth(ds.auth_env or "MSNOISE")

    if scheme == "fdsn":
        from obspy.clients.fdsn import Client
        # Strip "fdsn://" prefix — handle both fdsn://http://... and fdsn:///http://...
        raw = ds.uri[len("fdsn://"):]
        base_url = raw.lstrip("/")  # remove any leading slashes from triple-slash forms
        kwargs = {}
        if auth["user"] and auth["password"]:
            kwargs["user"] = auth["user"]
            kwargs["password"] = auth["password"]
        if auth["token"]:
            kwargs["eida_token"] = auth["token"]
        return Client(base_url, **kwargs)

    if scheme == "eida":
        from obspy.clients.fdsn import RoutingClient
        raw = ds.uri[len("eida://"):]
        base_url = raw.lstrip("/")
        kwargs = {}
        if auth["token"]:
            kwargs["eida_token"] = auth["token"]
        return RoutingClient(base_url, **kwargs)

    if scheme == "s3":
        from .s3 import S3Client
        return S3Client(ds.uri)

    raise ValueError(f"build_client called for non-remote DataSource: {ds.uri!r}")


# Bulk fetch with retry + per-station error handling

def fetch_waveforms_bulk(client, bulk_request, retries=3):
    """Issue a bulk waveform request with retry logic.

    :param client: ObsPy FDSN/EIDA client.
    :param bulk_request: List of ``(net, sta, loc, chan, t1, t2)`` tuples.
    :param retries: Number of retry attempts for transient errors.
    :returns: :class:`~obspy.core.stream.Stream`.
    :raises: auth errors and no-data exceptions immediately;
        :class:`FDSNConnectionError` or the last error after *retries*
        attempts (it returned an empty Stream: the day was then marked
        Done without data after a transient server error).
    """
    from obspy.clients.fdsn.header import FDSNNoDataException

    last_exc = None
    last_is_conn = False
    for attempt in range(1, retries + 1):
        try:
            return client.get_waveforms_bulk(bulk_request)
        except FDSNNoDataException:
            raise  # not transient — re-raise immediately
        except Exception as exc:
            last_exc = exc
            err_str = str(exc)
            # Auth failures are not transient
            if "401" in err_str or "403" in err_str or "Unauthorized" in err_str:
                raise
            last_is_conn = _is_connection_error(exc)
            wait = 2 ** attempt
            logger.warning(
                f"FDSN bulk request failed (attempt {attempt}/{retries}): "
                f"{exc}. Retrying in {wait}s."
            )
            time.sleep(wait)

    if last_is_conn:
        raise FDSNConnectionError(
            f"FDSN connection lost after {retries} attempts: {last_exc}"
        ) from last_exc
    logger.error(f"FDSN bulk request failed after {retries} attempts: {last_exc}")
    raise last_exc


# High-level: fetch + optional raw cache + per-station result

def _bulk_request(db, jobs, components, t1, t2):
    """``(net, sta, loc, chan, t1, t2)`` rows for the stations of *jobs*.

    Only the wanted components (a Z-only project fetched and preprocessed
    every channel otherwise).
    """
    from .stations import get_station
    if isinstance(components, str):
        components = [c.strip() for c in components.split(",") if c.strip()]
    comps = set(components or [])
    bulk = []
    for job in jobs:
        net, sta, loc = job.pair.split(".")
        fdsn_loc = "" if loc == "--" else loc
        station_obj = get_station(db, net, sta)
        chans = [c for c in (station_obj.chans() if station_obj and station_obj.chans() else []) if c]
        if comps:
            chans = [c for c in chans if c[-1] in comps]
        if chans:
            bulk += [(net, sta, fdsn_loc, chan, t1, t2) for chan in chans]
        elif comps:            # no channel list: wildcard per wanted component
            bulk += [(net, sta, fdsn_loc, "??" + c, t1, t2) for c in sorted(comps)]
        else:                  # fallback: wildcard per station
            bulk.append((net, sta, fdsn_loc, "*", t1, t2))
    return bulk


def fetch_raw_waveforms(db, jobs, goal_day, params, t_start=None, t_end=None,
                        client=None, components=None):
    """Raw waveforms of the stations of *jobs* for *goal_day*.

    One DataSource; ``get_waveforms_bulk`` requests of at most
    ``global.fdsn_bulk_channels`` channels; cached on disk with
    ``fdsn_keep_raw``. No data: empty Stream. Any other server error raises
    (the batch is marked Failed and can be retried), instead of returning
    an empty Stream that marked the stations' day Done without data.

    :param t_start, t_end: window (default: the day).
    :param components: component letters to fetch (``"Z"``, ``["E", "N", "Z"]``);
        ``None``: every channel of the station.
    :returns: Stream, empty on failure.
    """
    from obspy import UTCDateTime, Stream
    from obspy.clients.fdsn.header import FDSNNoDataException
    from .stations import resolve_data_source, get_station

    log = logging.getLogger("msnoise.fdsn.fetch_raw")

    first_job = jobs[0]
    net0, sta0, _ = first_job.pair.split(".")
    ds = resolve_data_source(db, get_station(db, net0, sta0))

    fdsn_keep_raw = params.global_.fdsn_keep_raw
    retries       = int(params.global_.fdsn_retries or 3)
    output_folder = params.global_.output_folder
    step_name     = getattr(params, "step_name", goal_day)

    t1 = t_start if t_start is not None else UTCDateTime(goal_day)
    t2 = t_end   if t_end   is not None else t1 + 86400

    bulk = _bulk_request(db, jobs, components, t1, t2)

    log.info(
        f"FDSN raw fetch: {len(jobs)} station(s), {len(bulk)} channel(s), "
        f"day={goal_day}, source={ds.name!r}, window={t1}–{t2}"
    )

    keep = fdsn_keep_raw in ("Y", "y", True)
    cached, windows = (_read_raw_cache(output_folder, goal_day, bulk, t1, t2) if keep
                       else (None, [(t1, t2)]))
    if cached is not None:
        log.info(f"FDSN raw cache: {len(bulk)} channel(s), day={goal_day}, "
                 f"{len(windows)} window(s) still to download")
        if not windows:
            return cached
    # only what the cache lacks (e.g. the PSD margins before midnight)
    bulk = [(n, s, lo, c, a, b) for a, b in windows for n, s, lo, c, *_ in bulk]
    nmax = params.global_.fdsn_bulk_channels
    parts = [bulk[i:i + nmax] for i in range(0, len(bulk), nmax)] if nmax > 0 else [bulk]
    try:
        if client is None:
            client = build_client(ds)
        raw_stream = Stream()
        for part in parts:     # requests of at most fdsn_bulk_channels
            try:
                raw_stream += fetch_waveforms_bulk(client, part, retries=retries)
            except FDSNNoDataException:
                continue
        if not raw_stream and cached is None:
            log.warning(f"No data from {ds.name!r} for {goal_day}")
            return Stream()
    except FDSNConnectionError:
        raise  # let caller invalidate the client cache and rebuild
    except Exception as exc:  # noqa: BLE001 (logged, re-raised)
        if "401" in str(exc) or "403" in str(exc) or "Unauthorized" in str(exc):
            log.error(
                f"Auth failure for DataSource {ds.name!r}. "
                f"Check {ds.auth_env}_FDSN_USER / {ds.auth_env}_FDSN_TOKEN. "
                f"Error: {exc}"
            )
        else:
            log.error(f"FDSN raw fetch failed for {ds.name!r} on {goal_day}: {exc}")
        raise

    if keep and raw_stream:
        _write_raw_cache(raw_stream, output_folder, step_name, goal_day)
    if cached is not None:
        raw_stream += cached
        raw_stream.merge(method=1)
        raw_stream = raw_stream.split()
    return raw_stream


def fetch_and_preprocess(
    db, jobs, goal_day, params, responses=None, loglevel="INFO", client=None
):
    """Fetch waveforms from FDSN/EIDA for a batch of stations on one day.

    Groups jobs by DataSource (all jobs in a batch share the same
    ``data_source_id`` when ``group_by="day_lineage_datasource"`` is used),
    issues one ``get_waveforms_bulk`` call, splits the result by station,
    and optionally writes raw files.

    :param db: SQLAlchemy session.
    :param jobs: List of Job ORM objects (all same day, same DataSource).
    :param goal_day: Date string ``YYYY-MM-DD``.
    :param params: :class:`~msnoise.params.MSNoiseParams` for this lineage.
    :param responses: ObsPy Inventory for instrument response removal, or None.
    :param loglevel: Logging level string.
    :returns: Tuple ``(stream, done_jobs, failed_jobs)`` where stream contains
        preprocessed traces for all successfully fetched stations.
    """
    from obspy import UTCDateTime, Stream
    from .preprocessing import apply_preprocessing_to_stream, one_channel

    log = logging.getLogger("msnoise.fdsn.fetch")

    min_coverage = float(params.global_.fdsn_min_coverage or 0.5)
    t1 = UTCDateTime(goal_day)
    t2 = t1 + 86400

    # Delegate the actual FDSN fetch (+ optional raw cache) to fetch_raw_waveforms
    raw_stream = fetch_raw_waveforms(db, jobs, goal_day, params, t_start=t1, t_end=t2,
                                     client=client,
                                     components=params.preprocess.preprocess_components)

    if not raw_stream:
        return Stream(), [], jobs

    # Build station_map for splitting the combined stream per job
    station_map = {job.pair: job for job in jobs}

    # Split by station, check coverage, apply preprocessing
    done_jobs, failed_jobs = [], []
    out_stream = Stream()

    for sid, job in station_map.items():
        net, sta, loc = sid.split(".")
        fdsn_loc = "" if loc == "--" else loc
        sta_stream = raw_stream.select(network=net, station=sta, location=fdsn_loc)
        # an empty location stays "" for the StationXML lookups of the
        # preprocessing, which names it "--" in its output

        if not sta_stream:
            log.warning(f"Station {sid} absent from FDSN bulk response — marking Failed")
            failed_jobs.append(job)
            continue
        # one channel per component (HHZ and BHZ would overwrite each other)
        kept = Stream()
        for comp in sorted({tr.stats.channel[-1] for tr in sta_stream}):
            part, chans, best = one_channel(Stream(
                [tr for tr in sta_stream if tr.stats.channel[-1] == comp]))
            if len(chans) > 1:
                log.warning(f"{sid} {comp}: several channels ({','.join(chans)}), "
                            f"using {best} only. Set the data source's channels "
                            f"to choose.")
            kept += part
        sta_stream = kept

        # Coverage check
        total = sum(tr.stats.delta * tr.stats.npts for tr in sta_stream)
        if total < min_coverage * 86400:
            log.warning(
                f"{sid}: coverage {total/86400:.1%} < {min_coverage:.0%} — "
                f"proceeding with available data"
            )

        # Apply the full preprocessing pipeline (taper, filter, resample,
        # optional response removal) — same as the local-archive path.
        processed = apply_preprocessing_to_stream(
            sta_stream, params, responses=responses, logger=log
        )
        if processed:
            out_stream += processed
            done_jobs.append(job)
        else:
            log.warning(f"{sid}: preprocessing produced empty stream — marking Failed")
            failed_jobs.append(job)

    return out_stream, done_jobs, failed_jobs


def _raw_cache_dir(output_folder, goal_day):
    """Return ``<output_folder>/_raw/<date>/``.

    One cache for every step (preprocess, psd, amplitude): a day is
    downloaded once.
    """
    return os.path.join(output_folder, "_raw", goal_day)


def _write_raw_cache(stream, output_folder, step_name, goal_day):
    """Write the raw fetched stream to ``_raw/<date>/<NET.STA.LOC.CHAN>.mseed``.

    A channel already cached is extended (merged) with the new samples.
    """
    from obspy import Stream as _Stream, read as _read

    raw_dir = _raw_cache_dir(output_folder, goal_day)
    os.makedirs(raw_dir, exist_ok=True)
    by_id = {}
    for tr in stream:
        by_id.setdefault(tr.id, _Stream()).append(tr.copy())
    for sid, st in by_id.items():
        fpath = os.path.join(raw_dir, f"{sid}.mseed")
        if os.path.exists(fpath):
            with contextlib.suppress(Exception):   # a broken cache file is rewritten
                st += _read(fpath)
            for tr in st:
                tr.data = tr.data.astype("float64")
                tr.stats.pop("mseed", None)       # re-encoded as FLOAT64
            st.merge(method=1)
            st = st.split()
        tmp = fpath + ".part"
        st.write(tmp, format="MSEED")
        os.replace(tmp, fpath)
        logger.debug(f"Raw cache written: {fpath}")


def _read_raw_cache(output_folder, goal_day, bulk, t1, t2):
    """Cached raw data of *bulk* and the windows still to download.

    *bulk*: ``(net, sta, loc, chan, t1, t2)`` rows. The span cached on every
    channel serves its part of [t1, t2]; the rest (before or after it) is
    returned as windows to fetch.

    :returns: ``(Stream or None, [(start, end), ...])``; wildcard channels
        (``*``, ``??Z``) or no cache: ``(None, [(t1, t2)])``.
    """
    from obspy import Stream as _Stream, read as _read
    none = (None, [(t1, t2)])
    raw_dir = _raw_cache_dir(output_folder, goal_day)
    if not os.path.isdir(raw_dir):
        return none
    out, starts, ends, dt = _Stream(), [], [], 0.0
    for net, sta, loc, chan, *_ in bulk:
        fpath = os.path.join(raw_dir, f"{net}.{sta}.{loc}.{chan}.mseed")
        if "*" in chan or "?" in chan or not os.path.exists(fpath):
            return none
        try:
            st = _read(fpath, starttime=t1, endtime=t2)
        except Exception:  # noqa: BLE001 (unreadable cache: fetch again)
            return none
        if not st:
            return none
        dt = max(dt, st[0].stats.delta)
        starts.append(min(tr.stats.starttime for tr in st))
        ends.append(max(tr.stats.endtime for tr in st))
        out += st
    cs, ce = max(starts), min(ends)
    if cs >= ce:
        return none
    missing = ([(t1, cs)] if cs > t1 + dt else []) + ([(ce, t2)] if ce < t2 - 2 * dt else [])
    return out.trim(t1, t2), missing


# MassDownloader — bulk SDS population

_DEFAULT_SDS = Path("SDS")


def _resolve_sds_root(session, schema, sds_root: Path | None) -> Path:
    """Return the SDS write root, with fallback heuristic and logging.

    Resolution order:

    1. Explicit *sds_root* argument (from ``--sds-path`` CLI option).
    2. Exactly one local SDS DataSource (``data_structure="SDS"``, non-remote
       URI): its URI.
    3. Fall back to ``./SDS`` with a warning.

    :param schema: Declared schema object.
    :param sds_root: Explicit path from caller, or ``None``.
    :returns: Resolved :class:`~pathlib.Path`.
    """
    if sds_root is not None:
        logger.info("SDS root (explicit): %s", sds_root)
        return sds_root

    all_sources = session.query(schema.DataSource).all()
    local_sds = [
        ds for ds in all_sources
        if not is_remote_source(ds.uri) and ds.uri
        and ds.data_structure == "SDS"
    ]

    if len(local_sds) == 1:
        resolved = Path(local_sds[0].uri)
        logger.info("SDS root (from DataSource %r): %s", local_sds[0].name, resolved)
        return resolved

    if len(local_sds) > 1:
        logger.warning(
            "Multiple local SDS DataSources found (%s) — cannot pick one "
            "automatically.  Defaulting to %s.  Use --sds-path to override.",
            ", ".join(repr(ds.name) for ds in local_sds),
            _DEFAULT_SDS,
        )
    else:
        logger.warning(
            "No local SDS DataSource found.  Defaulting to %s.  "
            "Use --sds-path to override.",
            _DEFAULT_SDS,
        )
    return _DEFAULT_SDS


def _sds_mseed_storage(sds_root: Path):
    """``mseed_storage`` callable: route traces into day-aligned SDS files.

    Returns ``True`` (skip) for files that already exist.

    :param sds_root: Root of the SDS archive.
    """
    def fn(network, station, location, channel, starttime, _endtime):
        loc = "" if (location is None or location == "--") else location
        fname = (
            f"{network}.{station}.{loc}.{channel}.D"
            f".{starttime.year}.{starttime.julday:03d}"
        )
        dest = (
            sds_root
            / str(starttime.year)
            / network
            / station
            / f"{channel}.D"
            / fname
        )
        if dest.exists():
            return True
        dest.parent.mkdir(parents=True, exist_ok=True)
        return str(dest)
    return fn


def _stationxml_storage(xml_root: Path):
    """``stationxml_storage`` callable of the MassDownloader.

    One ``NET.STA.xml`` per station in *xml_root*; an existing file is kept.
    """
    xml_root.mkdir(parents=True, exist_ok=True)

    def fn(network, station, channels, starttime, endtime):
        dest = xml_root / f"{network}.{station}.xml"
        if dest.exists():  # nothing missing: ObsPy downloads nothing
            return {"available_channels": channels, "missing_channels": [],
                    "filename": str(dest)}
        return str(dest)
    return fn


def mass_download(session, schema, sds_root=None,
                  startdate_override=None, enddate_override=None, connections=3):
    """Download waveforms for all remote DataSources into an SDS archive.

    Builds an ObsPy :class:`~obspy.core.inventory.Inventory` from the station
    table and passes it as ``limit_stations_to_inventory``: the
    MassDownloader gates at station level server-side, avoiding any NSLC
    cartesian blowup.  Channel codes are the union of all ``Station.chans()``.

    ``chunklength_in_sec=86400`` produces day-aligned SDS files.  StationXML
    is stored under ``<sds_root>/../stationxml/`` and never overwritten.
    ``sanitize=False`` prevents discarding traces for missing response.

    :param schema: Declared schema object (from ``declare_tables()``).
    :param sds_root: SDS write root as :class:`~pathlib.Path`, or ``None``
        to auto-resolve (see :func:`_resolve_sds_root`).
    :param startdate_override: Override project startdate (``YYYY-MM-DD``).
    :param enddate_override: Override project enddate (``YYYY-MM-DD``).
    :param connections: parallel connections per data source
        (``threads_per_client`` of the MassDownloader).
    :returns: the SDS root written to.
    :raises ValueError: If no remote DataSource or no valid stations found.
    """
    from collections import defaultdict

    from obspy import UTCDateTime
    from obspy.core.inventory import Inventory, Network
    from obspy.core.inventory import Station as OBStation
    from obspy.clients.fdsn.mass_downloader import (
        GlobalDomain, MassDownloader, Restrictions,
    )
    from .config import get_config

    # date range
    startdate = startdate_override or get_config(
        session, "startdate", category="global", set_number=1)
    enddate = enddate_override or get_config(
        session, "enddate", category="global", set_number=1)
    t_start = UTCDateTime(startdate)
    t_end   = UTCDateTime(enddate) + 86400

    # remote providers
    all_sources    = session.query(schema.DataSource).all()
    remote_sources = [ds for ds in all_sources if is_remote_source(ds.uri)]
    if not remote_sources:
        raise ValueError(
            "No remote (FDSN/EIDA/S3) DataSource found.  "
            "`msnoise utils download` requires at least one fdsn://, eida:// "
            "or s3:// source."
        )

    # SDS + StationXML paths
    sds_root = _resolve_sds_root(session, schema, sds_root)
    xml_root = sds_root.parent / "stationxml"
    logger.info("StationXML: %s", xml_root)

    # inventory from station table
    stations = (
        session.query(schema.Station)
        .filter(schema.Station.used == True)  # noqa: E712
        .all()
    )
    nets: dict = defaultdict(list)
    for sta in stations:
        locs  = sta.locs()
        chans = sta.chans()
        if not locs:
            logger.warning("%s.%s has no used_location_codes — skipping.", sta.net, sta.sta)
            continue
        if not chans:
            logger.warning("%s.%s has no used_channel_names — skipping.", sta.net, sta.sta)
            continue
        nets[sta.net].append(OBStation(
            code=sta.sta,
            latitude=sta.Y or 0.0,
            longitude=sta.X or 0.0,
            elevation=sta.altitude or 0.0,
            creation_date=UTCDateTime(0),
        ))
    if not nets:
        raise ValueError(
            "No valid stations found.  Run `msnoise populate` before downloading."
        )
    inv = Inventory(
        networks=[Network(code=net, stations=stas) for net, stas in nets.items()],
        source="MSNoise",
    )
    n_sta = sum(len(s) for s in nets.values())
    logger.info("Inventory: %d network(s), %d station(s).", len(nets), n_sta)

    # only the components the project preprocesses (a Z-only project
    # downloaded every channel: 3-6x the files and the time)
    comps = {c.strip().upper()
             for (v,) in session.query(schema.Config.value)
             .filter(schema.Config.category == "preprocess",
                     schema.Config.name == "preprocess_components")
             for c in str(v or "").split(",") if c.strip()}
    chan_set = {c for sta in stations for c in sta.chans() if c}
    if comps:
        chan_set = {c for c in chan_set if c[-1].upper() in comps}
    all_chans = ",".join(sorted(chan_set))
    logger.info("Channel union: %s (components %s)", all_chans,
                ",".join(sorted(comps)) or "all")

    # single MassDownloader call
    restr = Restrictions(
        starttime=t_start,
        endtime=t_end,
        network="*",
        station="*",
        channel=all_chans,
        limit_stations_to_inventory=inv,
        chunklength_in_sec=86400,
        reject_channels_with_gaps=False,
        minimum_length=0.0,
        sanitize=False,
    )
    s3_sources = [ds for ds in remote_sources if parse_datasource_scheme(ds.uri) == "s3"]
    remote_sources = [ds for ds in remote_sources if ds not in s3_sources]
    for ds in s3_sources:
        _s3_download(session, schema, ds, stations, chan_set, t_start, t_end, sds_root)
    if not remote_sources:
        logger.info("Download complete (S3).")
        return sds_root
    mdl = MassDownloader(providers=[build_client(ds) for ds in remote_sources])
    logger.info("Starting MassDownload: %s → %s, %d source(s), %d connection(s) "
                "each, SDS: %s", startdate, enddate, len(remote_sources),
                connections, sds_root)
    mdl.download(
        GlobalDomain(), restr,
        mseed_storage=_sds_mseed_storage(sds_root),
        stationxml_storage=_stationxml_storage(xml_root),
        threads_per_client=connections,
    )
    logger.info("MassDownload complete.")
    return sds_root


def _s3_download(session, schema, ds, stations, chan_set, t_start, t_end, sds_root):
    """Copy the S3 station-days of *ds* into the SDS archive.

    One bulk request per station-day; existing SDS files are kept. Station
    metadata (StationXML) is not on S3: use the FDSN station service.
    """
    from obspy import UTCDateTime
    from obspy.clients.fdsn.header import FDSNNoDataException
    from .stations import resolve_data_source

    client = build_client(ds)
    store = _sds_mseed_storage(sds_root)
    mine = [s for s in stations if resolve_data_source(session, s).ref == ds.ref]
    day = UTCDateTime(t_start.date)
    n_files = 0
    while day < t_end:
        for sta in mine:
            loc = [lo for lo in (sta.locs() or [""])][0]
            loc = "" if loc == "--" else loc
            chans = [c for c in sta.chans() if c in chan_set] or ["*"]
            todo = chans if chans == ["*"] else [
                c for c in chans
                if store(sta.net, sta.sta, loc, c, day, day + 86400) is not True]
            if not todo:
                continue
            try:
                st = client.get_waveforms_bulk(
                    [(sta.net, sta.sta, loc, c, day, day + 86400) for c in todo])
            except FDSNNoDataException:
                continue
            for cha in sorted({tr.stats.channel for tr in st}):
                dest = store(sta.net, sta.sta, loc, cha, day, day + 86400)
                if dest is True:
                    continue
                st.select(channel=cha).write(dest, format="MSEED")
                n_files += 1
        day += 86400
    logger.info("S3 %r: %d SDS file(s) written to %s", ds.name, n_files, sds_root)
