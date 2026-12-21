"""Estimates of the disk volume and database rows of a project.

And the free space where they go (``msnoise config check`` and the web
overview).

Upper bounds: float32 values, no compression (NetCDF zlib and MiniSEED
compression make the files smaller, rarely larger).
"""
import os
import shutil

import numpy as np
import contextlib

_F32 = 4
_FILE = 25e3        # NetCDF4/HDF5 overhead per file (UnderVolc: 45 kB daily CCF files for 19 kB of data)
_ROW = 150          # bytes per job row with its indexes (SQLite, MySQL ~ same)
_NETWORK_FS = ("nfs", "nfs4", "cifs", "smb", "smbfs", "fuse.sshfs", "lustre",
               "gpfs", "beegfs", "fuse.glusterfs", "ceph", "9p", "afs")


def _days(gp, session):
    """Days of the processing period that hold data.

    Without data availability yet: the whole period (0 when left at its
    defaults).  With it: the days covered by at least one file inside the
    period, so that short or scattered datasets over a long period are not
    counted as continuous.
    """
    import datetime
    import pandas as pd
    from sqlalchemy import func
    from ..msnoise_table_def import DataAvailability
    t0, t1 = pd.Timestamp(str(gp.startdate)), pd.Timestamp(str(gp.enddate))
    rows = (session.query(func.date(DataAvailability.starttime),
                          func.date(DataAvailability.endtime))
            .distinct().all())
    if not rows:
        if t0.year <= 1970 or t1.year >= 2100:
            return 0
        return max(0, (t1.normalize() - t0.normalize()).days + 1)
    lo, hi = t0.date(), t1.date()
    if all(a is None or b is None for a, b in rows):
        # dates not parsed by the database: period clipped to the availability
        lo_, hi_ = session.query(func.min(DataAvailability.starttime),
                                 func.max(DataAvailability.endtime)).first()
        t0, t1 = max(t0, pd.Timestamp(lo_)), min(t1, pd.Timestamp(hi_))
        return max(0, (t1.normalize() - t0.normalize()).days + 1)
    days = set()
    one = datetime.timedelta(days=1)
    for a, b in rows:
        if a is None or b is None:
            continue
        a, b = pd.Timestamp(str(a)).date(), pd.Timestamp(str(b)).date()
        d, b = max(a, lo), min(b, hi)
        while d <= b:
            days.add(d)
            d += one
    return len(days)


def _stations(session):
    """``[(id, lon, lat)]`` of the used stations, one per location code."""
    from ..msnoise_table_def import Station
    out = []
    for s in session.query(Station).filter(Station.used == True):  # noqa: E712
        for loc in (s.locs() or ["--"]):
            out.append((f"{s.net}.{s.sta}.{loc}", s.X or 0.0, s.Y or 0.0,
                        str(getattr(s, "coordinates", "DEG") or "DEG").upper()))
    return out


def _n_pairs(stas, cc):
    """Cross-station pairs kept by max/min_distance and virtual_sources."""
    n = len(stas)
    dmax = float(getattr(cc, "max_distance", 0) or 0)
    dmin = float(getattr(cc, "min_distance", 0) or 0)
    vs = [v.strip() for v in str(getattr(cc, "virtual_sources", "") or "").split(",") if v.strip()]
    if not (dmax or dmin or vs) or n < 2 or stas[0][1] is None:   # simulated: no coordinates
        return n * (n - 1) // 2
    ids = [s[0] for s in stas]
    xy = np.array([(s[1], s[2]) for s in stas], float)
    if all(len(s) > 3 and s[3] == "UTM" for s in stas):
        # metres, as select_pairs (hypot)
        km = np.hypot(xy[:, 0][:, None] - xy[:, 0][None, :],
                      xy[:, 1][:, None] - xy[:, 1][None, :]) / 1000.0
    else:
        lat = np.radians(xy[:, 1])
        dlat = lat[:, None] - lat[None, :]
        dlon = np.radians(xy[:, 0])[:, None] - np.radians(xy[:, 0])[None, :]
        a = (np.sin(dlat / 2) ** 2
             + np.cos(lat)[:, None] * np.cos(lat)[None, :] * np.sin(dlon / 2) ** 2)
        km = 2 * 6371.0 * np.arcsin(np.sqrt(np.clip(a, 0, 1)))
    keep = np.triu(np.ones((n, n), bool), 1)
    if dmax:
        keep &= km <= dmax
    if dmin:
        keep &= km >= dmin
    if vs:
        src = np.array([any(v in (i.rsplit(".", 1)[0], i) for v in vs) for i in ids])
        keep &= src[:, None] | src[None, :]
    return int(keep.sum())


def _comps(v):
    return [c.strip() for c in str(v or "").split(",") if c.strip()]


def _per_day(sample):
    import pandas as pd
    try:
        return max(86400.0 / pd.to_timedelta(sample).total_seconds(), 1e-9)
    except (ValueError, TypeError):
        return 1.0


def estimate(session, overrides=None, n_stations=None, days=None):
    """Estimated volume per step and job rows of the project.

    :param overrides: unsaved values ``{(category, set_number): {name: (raw,
        param_type)}}`` (as :func:`~msnoise.core.checks.check_project`).
    :param n_stations: simulate this many stations (no coordinates: every
        pair kept) instead of the used ones.
    :param days: simulate this many days instead of the processing period.

    :returns: dict ``days``, ``stations``, ``pairs``, ``steps`` (list of
        ``{"step", "category", "bytes", "rows", "files"}``), ``bytes``,
        ``rows``, ``db_bytes``, ``files`` (CC files: the bulk of the count),
        ``memory`` (peak memory of the dv/v aggregation, bytes). Each step
        also has ``memory``: peak memory of one job (CC and dv/v steps
        only, 0 otherwise; :func:`_cc_memory`, :func:`_dvv_memory`).
    """
    from .config import get_params, get_merged_params_for_lineage, cast_config_value
    from .workflow import get_lineages_to_step_id
    from ..msnoise_table_def import WorkflowStep
    gp_all = get_params(session)
    gp = gp_all.global_
    for name, (raw, ptype) in (overrides or {}).get(("global", 1), {}).items():
        with contextlib.suppress(ValueError, SyntaxError, TypeError):
            gp[name] = cast_config_value(raw, ptype)
    D = int(days) if days is not None else _days(gp, session)
    stas = ([(f"XX.S{i:05d}.--", None, None) for i in range(int(n_stations))]
            if n_stations is not None else _stations(session))
    N = len(stas)
    fs_raw = None if n_stations is not None else _raw_rate(session)
    steps = []
    pairs_seen = 0
    for st in (session.query(WorkflowStep).filter(WorkflowStep.is_active == True)  # noqa: E712
               .order_by(WorkflowStep.step_id)):
        if st.category in ("global", "filter"):
            continue
        total_b = total_r = total_f = 0.0
        mem = 0.0
        bands = _filter_bands(session, gp_all, st, overrides) if st.category == "cc" else []
        paths = get_lineages_to_step_id(session, st.step_id, include_self=True, max_paths=200) or []
        # a path contained in a longer one is the same jobs (stack -> mwcs and
        # stack -> refstack -> mwcs: the jobs carry the longer lineage)
        names = [[x.step_name for x in pth] for pth in paths]
        paths = [pth for pth, nm in zip(paths, names)
                 if not any(len(o) > len(nm) and _subseq(nm, o) for o in names)]
        for path in paths:
            try:
                _, _, p = get_merged_params_for_lineage(session, gp_all, None, path,
                                                        overrides=overrides)
            except Exception:  # noqa: S112, BLE001 (estimate only)
                continue
            b, r, npairs = _step_volume(st.category, p, D, stas, N)
            pairs_seen = max(pairs_seen, npairs)
            total_b += b
            total_r += r
            if st.category == "cc":
                total_f += _cc_files(p, D, stas, N)
            if st.category.endswith("_dvv"):
                mem = max(mem, _dvv_memory(p, D, stas))
            elif st.category == "cc":
                mem = max(mem, _cc_memory(p, stas, N, bands, fs_raw))
        if st.category == "cc":
            # one set of CCFs per filter after this CC step (the lineages
            # end at cc: no filter in them)
            from .workflow import get_step_successors
            nflt = sum(1 for x in get_step_successors(session, st.step_id)
                       if x.category == "filter")
            total_b *= max(nflt, 1)
            total_f *= max(nflt, 1)
        steps.append({"step": st.step_name, "category": st.category,
                      "bytes": int(total_b), "rows": int(total_r),
                      "files": int(total_f), "memory": int(mem)})
    rows = sum(s["rows"] for s in steps)
    return {"days": D, "stations": N, "pairs": pairs_seen, "steps": steps,
            "memory": max((s["memory"] for s in steps if s["category"].endswith("_dvv")),
                          default=0),
            "bytes": sum(s["bytes"] for s in steps), "rows": rows,
            "db_bytes": int(rows * _ROW),
            "files": sum(s["files"] for s in steps)}


def _cc_files(p, D, stas, N):
    """Daily CC files (``keep_days``, ``keep_all``) of one lineage.

    The file count that matters (inode quotas); the other steps write a few per
    pair.
    """
    cc = getattr(p, "cc", None)
    if cc is None:
        return 0
    P = _n_pairs(stas, cc)
    comps = _comps(getattr(cc, "components_to_compute", "ZZ"))
    single = _comps(getattr(cc, "components_to_compute_single_station", ""))
    nser = P * len(comps) + N * len(single)
    tile = str(getattr(cc, "output_layout", "pair")).lower() == "tile"
    B = int(getattr(cc, "tile_blocks", 16) or 16)
    per_day = min(B * (B + 1) // 2, nser) * (len(comps) or 1) if tile else nser
    kinds = sum(str(getattr(cc, k, "N")).upper() in ("Y", "TRUE", "1")
                for k in ("keep_days", "keep_all"))
    return per_day * D * kinds


_BASE_MEM = 250e6     # Python + NumPy/SciPy/ObsPy/xarray of a worker (measured 145-280 MB)


def _raw_rate(session):
    """Highest sampling rate in the data availability (Hz), ``None`` if empty."""
    from sqlalchemy import func
    from ..msnoise_table_def import DataAvailability
    with contextlib.suppress(Exception):
        r = session.query(func.max(DataAvailability.samplerate)).scalar()
        return float(r) if r else None
    return None


def _filter_bands(session, gp_all, step, overrides=None):
    """``[(freqmin, freqmax)]`` of the filters after a CC step."""
    from .config import get_merged_params_for_lineage
    from .workflow import get_lineages_to_step_id, get_step_successors
    out = []
    for f in get_step_successors(session, step.step_id):
        if f.category != "filter":
            continue
        with contextlib.suppress(Exception):
            path = (get_lineages_to_step_id(session, f.step_id, include_self=True,
                                            max_paths=1) or [None])[0]
            _, _, p = get_merged_params_for_lineage(session, gp_all, None, path,
                                                    overrides=overrides)
            out.append((float(p.filter.freqmin), float(p.filter.freqmax)))
    return out


def _cc_memory(p, stas, N, bands, fs_raw=None):
    """Peak memory of one CC job (one day, all pairs), bytes.

    Worker base + the day of every station (float64; raw read one channel
    at a time at *fs_raw*) + the window copies and FFTs + what the day accumulates per
    pair: the cross-spectra of each band (linear stack, no ``keep_all``) or
    every window's CCF (``keep_all``, pws), and the daily CCFs.

    Checked on synthetic days (20 Hz, ZZ, 2 filters): 40 stations 982 MB
    for 892 measured, 80 stations 1.95 GB for 1.49 GB, 40 stations with
    ``keep_all`` 5.1 GB for 5.0 GB. ``msnoise cc compute-cc --chunk-size``
    divides the per-pair terms.
    """
    from scipy.fft import next_fast_len
    cc = getattr(p, "cc", None)
    if cc is None:
        return 0.0
    pre = getattr(p, "preprocess", None)
    nc = len(_comps(getattr(pre, "preprocess_components", "Z"))) or 1
    fs = float(cc.cc_sampling_rate)
    cd = float(cc.corr_duration)
    L = int(2 * float(cc.maxlag) * fs) + 1
    nfft = next_fast_len(int(cd * fs))
    nb = nfft // 2 + 1
    comps = _comps(getattr(cc, "components_to_compute", "ZZ"))
    single = _comps(getattr(cc, "components_to_compute_single_station", ""))
    nser = _n_pairs(stas, cc) * len(comps) + N * len(single)
    bands = bands or [(0.0, fs / 2)]
    nflt = len(bands)
    day = N * nc * 86400 * fs
    stored = str(getattr(pre, "preprocess_store", "N")).upper() in ("Y", "TRUE", "1")
    # raw read one channel at a time (int32 + float32) when not stored
    read = 0 if stored else 86400 * (fs_raw or fs) * 12
    win = N * nc * nfft * 8 * (1 + nflt)          # band-passed window copies
    b = _BASE_MEM + read + day * 8 + win + N * nc * nb * 16 * (2 + nflt)
    keep_all = str(getattr(cc, "keep_all", "N")).upper() in ("Y", "TRUE", "1")
    linear = str(getattr(cc, "stack_method", "linear")).lower() == "linear"
    if linear and not keep_all:
        white = str(getattr(cc, "whitening", "A")).upper() != "N"
        bins = [min(nb, int((hi - lo) / fs * nfft) + 2) if white else nb
                for lo, hi in bands]
        b += nser * (sum(bins) + max(bins)) * 16
    else:
        ov = float(getattr(cc, "overlap", 0) or 0)
        W = 86400.0 / (cd * (1 - ov))
        # x 1.5: one array per window and pair (Python objects, allocator):
        # measured 4.99 GB for 3.7 GB without it (40 stations, 2 filters)
        b += nser * (1.5 * nflt * W + 1) * L * 8
    return b + nser * nflt * L * 8


def _dvv_memory(p, D, stas):
    """Peak memory of one dv/v aggregation.

    Every pair series of the largest group (one moving stack; all components
    when they are pooled), dv/v and error held about three times (read,
    aligned, written), float64.
    """
    cc = getattr(p, "cc", None)
    if cc is None:
        return 0.0
    P = _n_pairs(stas, cc)
    comps = _comps(getattr(cc, "components_to_compute", "ZZ")) or ["ZZ"]
    try:
        lay = p.category_layer
    except Exception:  # noqa: BLE001 (estimate only)
        lay = None
    split = str(getattr(lay, "dvv_split_components", "Y")).upper() in ("Y", "TRUE", "1")
    mov = list(getattr(getattr(p, "stack", None), "mov_stack", []) or [("1D", "1D")])
    T = max(D * _per_day(m[1]) for m in mov)
    return P * (1 if split else len(comps)) * T * 2 * 3 * 8.0


def _subseq(a, b):
    it = iter(b)
    return all(x in it for x in a)


def _step_volume(cat, p, D, stas, N):
    """``(bytes, job rows, pairs)`` of one lineage of a step."""
    cc = getattr(p, "cc", None)
    if cat == "preprocess":
        pre = p.preprocess
        nc = len(_comps(getattr(pre, "preprocess_components", "Z"))) or 1
        fs = float(getattr(pre, "cc_sampling_rate", 20.0))
        store = str(getattr(pre, "preprocess_store", "Y")).upper() not in ("N", "FALSE", "0")
        return (N * nc * D * 86400 * fs * _F32 if store else 0.0), N * D, 0
    if cc is None:
        return 0.0, 0.0, 0
    fs = float(cc.cc_sampling_rate)
    L = int(2 * float(cc.maxlag) * fs) + 1
    P = _n_pairs(stas, cc)
    single = _comps(getattr(cc, "components_to_compute_single_station", ""))
    comps = _comps(getattr(cc, "components_to_compute", "ZZ"))
    nser = P * len(comps) + N * len(single)        # pair x component series
    npair_jobs = P + (N if single else 0)
    if cat == "cc":
        tile = str(getattr(cc, "output_layout", "pair")).lower() == "tile"
        B = int(getattr(cc, "tile_blocks", 16) or 16)
        nfiles = (min(B * (B + 1) // 2, nser) * (len(comps) or 1) if tile else nser) * D
        b = 0.0
        if str(cc.keep_days).upper() in ("Y", "TRUE", "1"):
            b += nser * D * L * _F32 + nfiles * _FILE
        if str(cc.keep_all).upper() in ("Y", "TRUE", "1"):
            ov = float(getattr(cc, "overlap", 0) or 0)
            W = 86400.0 / (float(cc.corr_duration) * (1 - ov))
            b += nser * D * W * L * _F32 + nfiles * _FILE
        return b, npair_jobs * D, P
    mov = list(getattr(getattr(p, "stack", None), "mov_stack", []) or [("1D", "1D")])
    T = sum(D * _per_day(m[1]) for m in mov)       # moving-stack samples, all windows
    if cat == "stack":
        return nser * T * L * _F32, npair_jobs * D, P
    if cat == "refstack":
        return nser * L * _F32, npair_jobs, P
    if cat == "mwcs":
        m = p.mwcs
        nwin = max(1, int((2 * float(cc.maxlag) - float(m.mwcs_wlen)) / float(m.mwcs_step)) + 1)
        return nser * T * nwin * 17 * _F32, npair_jobs * D, P   # MWCS 3 + phase test GRE, GIM 7 each
    if cat in ("mwcs_dtt", "stretching", "spectro"):
        return nser * T * 10 * _F32, npair_jobs * D, P
    if cat in ("wavelet", "wavelet_dtt"):
        w = p.wavelet
        nf = max(1, int(np.log2(float(w.wct_freqmax) / float(w.wct_freqmin)) * float(w.wct_vpo)))
        fused = str(getattr(w, "wct_compute_dtt", "Y")).upper() in ("Y", "TRUE", "1")
        if cat == "wavelet":
            # fused mode (default): no WCT file, the dt/t is the wavelet_dtt output
            return (0.0 if fused else nser * T * nf * L * 3 * _F32), npair_jobs * D, P
        return nser * T * nf * 3 * _F32, npair_jobs * D, P     # dt/t, error, coherence per frequency
    if cat.endswith("_dvv"):
        return T * len(comps) * 20 * _F32 * 3, 1, P
    return 0.0, 0.0, P


def _mount(path):
    """``(mount point, fs type)`` holding *path* (Linux ``/proc/mounts``)."""
    path = os.path.realpath(path)
    best, fstype = "/", ""
    try:
        with open("/proc/mounts") as f:
            for line in f:
                parts = line.split()
                if len(parts) < 3:
                    continue
                mnt = parts[1].replace("\\040", " ")
                if (path == mnt or path.startswith(mnt.rstrip("/") + "/")) and len(mnt) >= len(best):
                    best, fstype = mnt, parts[2]
    except OSError:
        pass
    return best, fstype


def disk_status(path):
    """Free space and file system of the device holding *path* (its first existing parent).

    Dict ``path``, ``free``, ``total``, ``used_by`` (bytes already under
    *path*), ``mount``, ``fstype``, ``network``.
    """
    q = os.path.abspath(path)
    while not os.path.exists(q) and os.path.dirname(q) != q:
        q = os.path.dirname(q)
    du = shutil.disk_usage(q)
    mnt, fstype = _mount(q)
    return {"path": os.path.abspath(path), "free": du.free, "total": du.total,
            "mount": mnt, "fstype": fstype,
            "network": fstype.lower() in _NETWORK_FS or fstype.lower().startswith("nfs")}


def human(n):
    """``1.2 GB``-style size."""
    if n is None:
        return "?"
    for u in ("B", "kB", "MB", "GB", "TB", "PB"):
        if abs(n) < 1000 or u == "PB":
            return f"{n:.0f} {u}" if u == "B" else f"{n:.1f} {u}"
        n /= 1000.0


def remaining(session, est):
    """Bytes still to write.

    Each step's estimate times its share of jobs not Done (all of it for a step
    without jobs yet).
    """
    from .workflow import get_workflow_job_counts
    counts = get_workflow_job_counts(session, by_step=True) or {}
    left = 0.0
    for s in est["steps"]:
        c = counts.get(s["step"], {}) if isinstance(counts, dict) else {}
        tot = sum(c.get(k, 0) for k in "TIDF")
        frac = 1.0 if not tot else (tot - c.get("D", 0)) / tot
        left += s["bytes"] * frac
    return int(left)


def db_path(session):
    """Path of the SQLite file of *session*, or ``None`` (server database)."""
    url = session.get_bind().url
    return url.database if url.get_backend_name() == "sqlite" and url.database else None


def project_status(session, output_folder):
    """Volume estimate, free space and bytes still to write.

    Free space of the output and database devices (overview card and config
    check).
    """
    est = estimate(session)
    out = disk_status(output_folder)
    dbp = db_path(session)
    dbs = disk_status(os.path.dirname(os.path.abspath(dbp))) if dbp else None
    return {"estimate": est, "output": out, "db": dbs, "db_path": dbp,
            "db_size": os.path.getsize(dbp) if dbp and os.path.exists(dbp) else None,
            "remaining": remaining(session, est)}
