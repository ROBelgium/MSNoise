"""Reading and writing results (NetCDF via xarray)."""

__all__ = [
    "NoDvvData",
    "aggregate_dvv_pairs",
    "psd_ppsd_to_dataset",
    "save_daily_ccf",
    "xr_get_ccf",
    "xr_get_ccf_all",
    "xr_get_ccf_daily",
    "xr_get_dtt",
    "xr_get_dvv_agg",
    "xr_get_dvv_pairs",
    "xr_get_mwcs",
    "xr_get_ref",
    "xr_get_wct_dtt",
    "xr_load_ccf_for_stack",
    "xr_load_psd",
    "xr_load_rms",
    "xr_load_wct",
    "xr_save_ccf",
    "xr_save_ccf_all",
    "xr_save_ccf_daily",
    "xr_save_dtt",
    "xr_save_dvv_agg",
    "xr_save_dvv_pairs",
    "xr_save_mwcs",
    "xr_save_psd",
    "xr_save_ref",
    "xr_save_rms",
    "xr_save_stretching",
    "xr_save_wct",
    "xr_save_wct_dtt",
]

import logging
import os

import numpy as np
import pandas as pd
import xarray as xr
import contextlib

logger = logging.getLogger("msnoise")

# NetCDF encoding presets
#
# Float data variables are stored as float32 (~7 significant digits, far
# above the noise of ambient-noise data), compressed with zstd level 1 and
# byte shuffle; float coordinates (lag axis) keep their dtype and are
# compressed too. Measured on UnderVolc files (a 560 x 4801 moving stack):
# zlib level 4 wrote 8.5 MB in 165 ms, zstd level 1 10.1 MB in 19 ms; a daily
# CCF went from 64 kB (uncompressed float64 lag axis) to 34 kB.
#
# global.netcdf_compression: zstd (default) | zlib | none; zstd falls back to
# zlib level 1 when the HDF5 zstd plugin is missing (netCDF4 wheels have it).
# global.netcdf_bitround: keep that many mantissa bits (0: lossless; 16:
# relative error < 1e-5, files ~15 % smaller than zstd alone).
# Exports for other tools (results bundles) always use zlib (portable).

_COMPRESSION = {"method": "zstd", "bitround": 0}


_ZSTD_OK = None


def _zstd_available():
    """True if zstd-compressed variables can be written and read back here.

    Probed once per process: netCDF4 can be built with zstd support
    (``__has_zstandard_support__``) and still not find the HDF5 plugin at
    run time ("undefined filter")."""
    global _ZSTD_OK
    if _ZSTD_OK is None:
        _ZSTD_OK = False
        try:
            import tempfile
            import netCDF4
            if getattr(netCDF4, "__has_zstandard_support__", False):
                with tempfile.TemporaryDirectory() as d:
                    fn = os.path.join(d, "probe.nc")
                    with netCDF4.Dataset(fn, "w") as ds:
                        ds.createDimension("x", 64)
                        v = ds.createVariable("v", "f4", ("x",), compression="zstd")
                        v[:] = np.arange(64, dtype="f4")
                    with netCDF4.Dataset(fn) as ds:
                        _ZSTD_OK = bool(ds["v"][:].sum() == 2016)
        except Exception:  # noqa: BLE001 - any failure: use zlib
            _ZSTD_OK = False
    return _ZSTD_OK


def configure_compression(method="zstd", bitround=0):
    """Set the NetCDF compression of the outputs.

    From the global config: :func:`msnoise.core.config.get_params` calls it.
    """
    method = str(method or "zstd").lower()
    if method not in ("zstd", "zlib", "none"):
        raise ValueError(f"netcdf_compression must be zstd, zlib or none, not {method!r}")
    _COMPRESSION["method"] = method
    _COMPRESSION["bitround"] = int(bitround or 0)


def _compression_opts(portable=False):
    m = "zlib" if portable else _COMPRESSION["method"]
    if m == "zstd" and not _zstd_available():
        m = "zlib"
    if m == "zstd":
        return {"compression": "zstd", "complevel": 1, "shuffle": True}
    if m == "zlib":
        return {"zlib": True, "complevel": 1 if not portable else 4, "shuffle": True}
    return {}


_NO_BITROUND = {"STR"}


def _f32_encoding(ds, portable=False):
    """NetCDF encoding of *ds*.

    float32 + compression for the float data variables, compression for the
    float coordinates and integer variables.

    :param portable: zlib whatever the setting (files for other tools).
    """
    opts = _compression_opts(portable)
    br = 0 if portable else _COMPRESSION["bitround"]
    enc = {}
    for var in ds.variables:
        da = ds[var]
        if da.dtype.kind == "f":
            if var in ds.data_vars:
                enc[var] = dict(opts, dtype="float32")
                # STR holds Delta = 1 + dv/v: rounding bits of a number near 1
                # rounds dv/v (12 bits: steps of 0.012 %), so it stays exact
                if br and opts and var not in _NO_BITROUND:
                    enc[var].update(quantize_mode="BitRound", significant_digits=br)
            elif da.ndim:          # lag axis, frequencies: keep the dtype
                enc[var] = dict(opts)
        elif da.dtype.kind in ("i", "u") and var in ds.data_vars and da.ndim:
            enc[var] = dict(opts)
    return enc



# Core helpers


_TEMPLATE_KEYS = {"CCF": None, "REF": None, "MWCS": ["M", "EM", "MCOH"],
                  "STR": ["Delta", "Coeff", "Error"],
                  "DTT": ["m", "em", "a", "ea", "m0", "em0"]}


def _xr_create_or_open(fn, taxis=[], name="CCF", lazy=False):
    """Open a NetCDF file, or an empty template Dataset.

    The template (zero time steps, coordinates of *name*) is returned if the
    file does not exist.

    ``lazy=False`` (write path): loads the file and closes the handle; on GPFS
    an open read handle (xarray's file cache) blocks the later write with a
    spurious ``PermissionError``. ``lazy=True`` (read path): lazily
    memory-mapped; an unreadable file raises (only the write path deletes it).
    """
    if os.path.isfile(fn):
        try:
            if lazy:
                return xr.open_dataset(fn)
            # Use a context manager so xarray closes the file handle
            # (including any LRU-cached descriptor) before we return the
            # in-memory dataset.  Without explicit close, the CachingFileManager
            # keeps the handle open; on GPFS that blocks the write token needed
            # by _xr_save_and_close, causing PermissionError on the same node.
            with xr.open_dataset(fn) as ds:
                return ds.load()
        except (ValueError, OverflowError, OSError) as e:
            if lazy:
                raise  # a reader never deletes data; the caller decides
            # Write path: the file is corrupt or has time values outside the
            # range of the current xarray/pandas (e.g. INT64_MIN sentinel
            # written by an older run). Delete and recreate fresh.
            import logging as _log
            _log.getLogger("msnoise").warning(
                f"Corrupt/unreadable NetCDF file {fn!r}: {e}. "
                "Deleting and recreating."
            )
            with contextlib.suppress(OSError):
                os.remove(fn)
            # Fall through to the empty-template branch below

    # empty template: the coordinates of *name*, zero time steps
    times = pd.DatetimeIndex([])
    if name == "WCT":   # WCT dt/t: DTT, ERR, COH over (times, frequency)
        empty = np.zeros((0, len(taxis)), dtype="float32")
        return xr.Dataset({v: xr.DataArray(empty, coords=[times, taxis],
                                           dims=["times", "frequency"])
                           for v in ("DTT", "ERR", "COH")})
    if name not in _TEMPLATE_KEYS:
        raise ValueError(f"_xr_create_or_open: unsupported name={name!r}. "
                         f"Expected one of {', '.join(_TEMPLATE_KEYS)}, WCT.")
    keys = _TEMPLATE_KEYS[name]
    coords, dims = ([], [])
    if name != "REF":
        coords, dims = [times], ["times"]
    if name in ("CCF", "REF", "MWCS"):
        coords, dims = coords + [taxis], dims + ["taxis"]
    if keys:
        coords, dims = coords + [keys], dims + ["keys"]
    shape = [len(c) for c in coords]
    dr = xr.DataArray(np.zeros(shape, dtype="float32"), coords=coords, dims=dims)
    dr.name = name
    return dr.to_dataset()



def _grid_changed(dataset, new):
    """True if a numeric axis other than ``times`` differs.

    ``taxis``, ``frequency``, … of *dataset* against *new*.
    """
    for dim in new.dims:
        if dim == "times" or dim not in dataset.dims:
            continue
        a, b = dataset[dim].values, new[dim].values
        if not (np.issubdtype(a.dtype, np.number)
                and np.issubdtype(b.dtype, np.number)):
            continue          # labels (pairs, keys): merged, not a grid
        if a.shape != b.shape:
            return True
        # tolerance: a millionth of the grid spacing (float rounding of an
        # axis built another way is not a grid change)
        step = np.abs(np.diff(a.astype(float))).max() if a.size > 1 else 1.0
        if not np.allclose(a, b, rtol=0, atol=1e-6 * step):
            return True
    return False


def _xr_insert_or_update(dataset, new):
    """Insert or update the *new* times in the stored *dataset*.

    When a numeric axis changed (other lag axis or frequency grid after a
    parameter change), the stored values are on another grid: they are
    dropped, not merged (an outer join kept them at the old lags or
    frequencies, interleaved with the new ones).
    """
    if dataset.sizes.get("times", 0) == 0:
        return new            # new file (empty template): nothing to merge
    if _grid_changed(dataset, new):
        logger.warning("Stored output on another lag/frequency grid "
                       "(parameter change): replaced, not merged. Recompute "
                       "every day of this step (msnoise reset <step> -a).")
        return new
    # same grid up to float rounding (axis built another way): use the
    # stored values, or the outer join below keeps both sets of lags
    snap = {d: dataset[d].values for d in new.dims
            if d != "times" and d in dataset.dims
            and np.issubdtype(new[d].dtype, np.number)
            and not np.array_equal(new[d].values, dataset[d].values)}
    if snap:
        new = new.assign_coords(snap)
    # recomputed times take the new values, NaN included (combine_first
    # refilled a NaN with the old value); the stored values fill only the
    # times not recomputed
    t_new = new["times"].values
    out = new.reindex(times=np.union1d(dataset["times"].values, t_new))
    old = ~out["times"].isin(t_new)
    for v in out.data_vars:
        if "times" in out[v].dims and v in dataset.data_vars:
            out[v] = out[v].where(~old, dataset[v].reindex(times=out["times"]))
    # stored variables the new batch does not write (e.g. TEFF after a
    # reference change) are kept, NaN at the recomputed times, not dropped
    for v in dataset.data_vars:
        if v in out.data_vars or "times" not in dataset[v].dims:
            continue
        if any(d not in out.dims or out.sizes[d] != dataset.sizes[d]
               for d in dataset[v].dims if d != "times"):
            continue
        out[v] = dataset[v].reindex(times=out["times"]).where(old)
    return out



# What the variables of the CC to dv/v files hold, written in their attributes
_WINDOW_END = {"long_name": "end of the time window", "time_label": "window_end"}
_LAG = {"units": "s", "long_name": "lag time; positive: propagation from the "
                                   "first to the second station"}
_FRACTION = "1 (fraction)"
_VAR_ATTRS = {
    "CCF": {"long_name": "correlation function; amplitude set by "
                         "cc.cc_normalisation and the whitening"},
    "REF": {"long_name": "reference correlation function"},
    "MWCS": {"long_name": "delay of each lag window, current minus reference",
             "units_by_key": "M: s, EM: s, MCOH: 1"},
    "TEFF": {"long_name": "effective lag of each window", "units": "s"},
    "DTT": {"long_name": "dt/t against the reference; dv/v = -dt/t", "units": _FRACTION},
    "ERR": {"long_name": "standard error of dt/t", "units": _FRACTION},
    "COH": {"long_name": "mean coherence", "units": "1"},
    "STR": {"long_name": "stretching or spectroscopy; dv/v = Delta - 1",
            "units_by_key": "Delta: 1, Coeff: 1, Error: fraction of dv/v"},
    "WXamp": {"long_name": "log amplitude of the cross-wavelet spectrum"},
    "Wcoh": {"long_name": "wavelet coherence", "units": "1"},
    "WXdt": {"long_name": "delay, current minus reference", "units": "s"},
}
_MWCS_DTT_KEYS = {"long_name": "fit of dt = m t + a; dv/v = -m",
                  "units_by_key": "m, em, m0, em0: fraction; a, ea: s"}


def _describe(dataset):
    """Units and conventions of *dataset*, in its attributes (kept if set)."""
    known = [v for v in dataset.data_vars if v in _VAR_ATTRS]
    for v in known:
        att = _MWCS_DTT_KEYS if v == "DTT" and "keys" in dataset[v].dims else _VAR_ATTRS[v]
        dataset[v].attrs = {**att, **dataset[v].attrs}
    if known:
        for c, att in (("taxis", _LAG), ("times", _WINDOW_END),
                       ("frequency", {"units": "Hz"}), ("freqs", {"units": "Hz"})):
            if c in dataset.coords:
                dataset[c].attrs = {**att, **dataset[c].attrs}


def _xr_save_and_close(dataset, fn, encoding=None):
    """Write *dataset* to *fn* with :func:`_f32_encoding` by default."""
    import time
    _describe(dataset)
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    enc = encoding if encoding is not None else _f32_encoding(dataset)
    # On GPFS, creating a new file in a directory whose write token is held
    # by another client (e.g. another worker that just created the dir or
    # another file in it) raises PermissionError.  Retry with backoff until
    # the token is released — typically within a second.
    for _attempt in range(8):
        try:
            dataset.to_netcdf(fn, mode="w", encoding=enc, engine="netcdf4")
            break
        except PermissionError:
            if _attempt == 7:
                raise
            time.sleep(0.3 * (1 + _attempt))
    dataset.close()
    del dataset







def _pair_output_path(root, lineage, step_name, mov_stack, components,
                      station1, station2):
    """Build the canonical per-pair NetCDF file path.

    Saves include *step_name* (callers pass ``lineage_names`` which is the
    full path including the current step).  Gets omit it (callers pass
    ``lineage_names_upstream`` which excludes the current step: the path
    therefore points to where the save wrote the file).

    :param step_name: Step name string for save paths, or ``None`` for get
        paths (the step is already excluded from *lineage* by the caller).
    """
    ms = f"{mov_stack[0]}_{mov_stack[1]}"
    parts = [root, *lineage]
    if step_name is not None:
        parts.append(step_name)
    parts += ["_output", ms, components, f"{station1}_{station2}.nc"]
    return os.path.join(*parts)

def _save_pair(root, lineage, step_name, station1, station2, components,
               mov_stack, new, name, taxis=()):
    """Merge *new* into the per-pair file.

    New times replace stored ones (NaN included), stored times not in *new* are
    kept. A file of another grid is replaced. *name* picks the empty template
    (``None``: no template, *new* is written as is when the file does not
    exist).
    """
    fn = _pair_output_path(root, lineage, step_name, mov_stack, components,
                           station1, station2)
    if name is None and not os.path.isfile(fn):
        _xr_save_and_close(new, fn)
        return new
    stored = _xr_create_or_open(fn, taxis=np.asarray(taxis), name=name or "WCT")
    merged = _xr_insert_or_update(stored, new)
    _xr_save_and_close(merged, fn)
    return merged


def _open_pair(root, lineage, station1, station2, components, mov_stack,
               name="CCF", taxis=()):
    """Open a per-pair file written by :func:`_save_pair` (lazy).

    *lineage* excludes the step that wrote it (the file sits in its folder).

    :raises FileNotFoundError: if the file does not exist.
    """
    fn = _pair_output_path(root, lineage, None, mov_stack, components,
                           station1, station2)
    if not os.path.isfile(fn):
        raise FileNotFoundError(fn)
    return _xr_create_or_open(fn, taxis=np.asarray(taxis), name=name, lazy=True)


def xr_save_ccf(root, lineage, step_name, station1, station2, components, mov_stack, taxis, new, overwrite=False):
    """Write (or merge into) the moving-stack CCFs of one pair and component.

    File: ``<root>/<lineage>/<step_name>/_output/<win>_<step>/<comp>/<sta1>_<sta2>.nc``.
    New times replace existing ones unless ``overwrite`` (whole file
    replaced).

    :param new: :class:`xarray.DataArray` ``(times, taxis)`` named ``CCF``.
    :returns: the merged data (``None`` with ``overwrite``).
    """
    if overwrite:
        _xr_save_and_close(new, _pair_output_path(root, lineage, step_name, mov_stack,
                                                  components, station1, station2))
        return None
    return _save_pair(root, lineage, step_name, station1, station2, components,
                      mov_stack, new, "CCF", taxis)


def xr_get_ccf(root, lineage, station1, station2, components, mov_stack, taxis):
    """Moving-stack CCFs of one pair.

    :class:`xarray.DataArray` ``(times, taxis)``, lazily memory-mapped (the
    writer, s04, is another step, so the lazy handle is safe).

    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    return _open_pair(root, lineage, station1, station2, components, mov_stack,
                      "CCF", taxis).CCF


def xr_save_ccf_daily(root, lineage, step_name, station1, station2, components, date, taxis, corr):
    """Save a single daily-stacked CCF as a per-day NetCDF file.

    One file per calendar day: safe for concurrent workers since each worker
    owns exactly one day.

    Path layout::

        <root>/<lineage>/<step_name>/_output/daily/<components>/<sta1>_<sta2>/<YYYY-MM-DD>.nc

    :param corr: 1-D numpy array of the stacked CCF.
    :param taxis: 1-D lag-time axis array.
    :param date: ``datetime.date`` or ISO string ``"YYYY-MM-DD"``.
    """
    _refuse_pair_write(os.path.join(root, *lineage, step_name, "_output"))
    path = os.path.join(root, *lineage, step_name, "_output",
                        "daily", components,
                        f"{station1}_{station2}")
    os.makedirs(path, exist_ok=True)
    fn = os.path.join(path, f"{date}.nc")
    da = xr.DataArray(corr, coords=[taxis], dims=["taxis"], name="CCF")
    _xr_save_and_close(da.to_dataset(name=da.name or "CCF"), fn)



def xr_get_ccf_daily(root, lineage, step_name, station1, station2, components, date):
    """Load a single daily-stacked CCF written by :func:`xr_save_ccf_daily`.

    :returns: :class:`xarray.DataArray` with dim ``taxis``.
    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    base = os.path.join(root, *lineage, step_name, "_output")
    B = tile_blocks(base)
    if B is not None:
        return _tile_get(base, "daily", components, station1, station2, date, B)
    fn = os.path.join(base, "daily", components,
                      f"{station1}_{station2}", f"{date}.nc")
    if not os.path.isfile(fn):
        raise FileNotFoundError(fn)
    ds = xr.open_dataset(fn)
    da = ds["CCF"].load()   # materialise into RAM before closing the file handle
    ds.close()
    return da



def xr_save_ref(root, lineage, step_name, station1, station2, components, taxis, new, overwrite=False):
    """Write (or merge into) the reference CCF of one pair and component.

    File: ``<root>/<lineage>/<step_name>/_output/REF/<comp>/<sta1>_<sta2>.nc``.
    """
    path = os.path.join(root, *lineage, step_name, "_output",
                        "REF", "%s" % components)
    fn = "%s_%s.nc" % (station1, station2)
    fullpath = os.path.join(path, fn)
    if overwrite:
        _xr_save_and_close(new, fullpath)
    else:
        dr = _xr_create_or_open(fullpath, taxis, name="REF")
        dr = _xr_insert_or_update(dr, new)
        _xr_save_and_close(dr, fullpath)
        # _xr_save_and_close closes and deletes dr; callers never used the
        # return value (xr_save_ref is write-only from s04_refstack).



def xr_get_ref(root, lineage, station1, station2, components, taxis):
    """Load the reference CCF of one pair and component.

    :returns: :class:`xarray.DataArray` ``(taxis,)``.
    :raises FileNotFoundError: no reference file (run ``msnoise cc
        refstack`` first, or ``cc rotate`` for R/T components).
    """
    fullpath = os.path.join(root, *lineage, "_output", "REF", "%s" % components,
                            "%s_%s.nc" % (station1, station2))
    if not os.path.isfile(fullpath):
        raise FileNotFoundError(fullpath)
    ds = _xr_create_or_open(fullpath, taxis, name="REF", lazy=True)
    # xr_save_ref (writer: s04_refstack) and xr_get_ref (readers: s05/s08/s10)
    # operate on strictly disjoint workflow steps — no concurrent access, lazy is safe.
    # Returns DataArray directly: all callers immediately do .REF.values anyway.
    return ds.REF


def _ccf_dates(root, cc_lineage, filter_step, station1, station2, components, kind):
    """Dates with a CCF file of the pair, from one folder listing.

    ``kind``: ``"all"`` or ``"daily"``. The stack and reference steps loop over
    long date lists (a reference period of years) where most days have no file.
    """
    base = os.path.join(root, *cc_lineage, filter_step, "_output")
    B = tile_blocks(base)
    if B is not None:
        d = _tile_dir(base, kind, components, pair_tile(f"{station1}_{station2}", B))
        return set(_tile_parts(d))
    try:
        return {n[:-3] for n in os.listdir(os.path.join(
            base, kind, components, f"{station1}_{station2}")) if n.endswith(".nc")}
    except FileNotFoundError:
        return set()


def xr_load_ccf_for_stack(root, lineage_names, station1, station2, components, dates,
                          keep_times=None, daily_fallback=True):
    """CCFs of one pair and component for *dates*, for the stack step.

    Per-window files (``_output/all/``) or, with *daily_fallback*, daily stacks
    (``_output/daily/``), as float32.

    :param lineage_names: lineage up to the stack, e.g.
        ``["preprocess_1", "cc_1", "filter_1", "stack_1"]``.
    :param keep_times: keep only these window times (rotation:
        :func:`ccf_common_times`).
    :returns: Dataset ``CCF`` (times × taxis) sorted by time; empty if no data.
    """
    import logging
    import numpy as np

    # Derive cc_lineage and filter_step from lineage_names
    cc_idx = next(
        (i for i, n in enumerate(lineage_names) if n.startswith("cc_")), None
    )
    if cc_idx is None or cc_idx + 1 >= len(lineage_names):
        return xr.Dataset()
    cc_lineage = lineage_names[:cc_idx + 1]   # e.g. ['preprocess_1', 'cc_1']
    filter_step = lineage_names[cc_idx + 1]   # e.g. 'filter_1'

    # Collect raw numpy arrays + timestamps to avoid the double-copy that
    # xr.concat causes (das list + combined array both live simultaneously).
    # Each DataArray is deleted immediately after value extraction.
    times_list = []   # list of 1-D numpy datetime64 arrays
    data_list  = []   # list of 2-D numpy float32 arrays (n_windows, n_taxis)
    taxis_vals = None
    dates = [d if isinstance(d, str) else d.strftime('%Y-%m-%d') for d in dates]
    have = {k: _ccf_dates(root, cc_lineage, filter_step, station1, station2,
                          components, k) for k in ("all", "daily")}

    for date in [d for d in dates if d in have["all"]]:
        date_str = date if isinstance(date, str) else date.strftime('%Y-%m-%d')
        try:
            da = xr_get_ccf_all(root, cc_lineage, filter_step,
                                station1, station2, components, date_str)
            if taxis_vals is None:
                taxis_vals = da.coords["taxis"].values.copy()
            times_list.append(da.coords["times"].values)
            data_list.append(da.values.astype(np.float32))
            del da   # free float64 DataArray — numpy copy is all we need
        except FileNotFoundError:
            pass
        except OSError as e:
            logging.getLogger("msnoise.io").warning(
                f"Skipping corrupt CCF file for {station1}/{station2} "
                f"{components} {date_str}: {e}"
            )

    if not times_list and daily_fallback:
        # Fallback: daily stacks from keep_days (xr_save_ccf_daily)
        for date in [d for d in dates if d in have["daily"]]:
            date_str = date if isinstance(date, str) else date.strftime('%Y-%m-%d')
            try:
                da = xr_get_ccf_daily(root, cc_lineage, filter_step,
                                      station1, station2, components, date_str)
                t = pd.Timestamp(date_str)
                da = da.expand_dims({"times": [t]})
                if taxis_vals is None:
                    taxis_vals = da.coords["taxis"].values.copy()
                times_list.append(da.coords["times"].values)
                data_list.append(da.values.astype(np.float32))
                del da
            except FileNotFoundError:
                pass
            except OSError as e:
                logging.getLogger("msnoise.io").warning(
                    f"Skipping corrupt daily CCF for {station1}/{station2} "
                    f"{components} {date_str}: {e}"
                )

    if not times_list:
        return xr.Dataset()

    # Single numpy concatenation — peak RAM here is:
    #   data_list (N × float32) + combined (N × float32) = 2 × N × float32
    # = 1 × N × float64 (vs 2 × N × float64 with xr.concat)
    all_times = np.concatenate(times_list)
    del times_list
    all_data = np.concatenate(data_list, axis=0)
    del data_list

    if keep_times is not None:
        keep = np.isin(all_times.astype("datetime64[ns]"),
                       np.asarray(keep_times, dtype="datetime64[ns]"))
        all_times, all_data = all_times[keep], all_data[keep]
        if not len(all_times):
            return xr.Dataset()

    # Sort by time (stable to preserve intra-day window order)
    if not np.all(all_times[1:] >= all_times[:-1]):    # else no copy
        order = np.argsort(all_times, kind="stable")
        all_times = all_times[order]
        all_data  = all_data[order]
        del order

    return xr.Dataset(
        {"CCF": (["times", "taxis"], all_data)},
        coords={"times": all_times, "taxis": taxis_vals},
    )


def ccf_common_times(root, lineage_names, station1, station2, components_list, dates):
    """Times present for every component of *components_list*.

    CCF windows (``keep_all``) or days (``keep_days``), read from the file
    coordinates only (no data).

    Rotation combines the nine Z/E/N components linearly: their stacks must
    average the same windows, or a gap on one component (e.g. E down for a
    day) makes the rotated tensor mix different time spans.

    :returns: sorted ``datetime64[ns]`` array (empty if none in common).
    """
    cc_idx = next((i for i, n in enumerate(lineage_names) if n.startswith("cc_")), None)
    if cc_idx is None or cc_idx + 1 >= len(lineage_names):
        return np.array([], dtype="datetime64[ns]")
    cc_lineage, filter_step = lineage_names[:cc_idx + 1], lineage_names[cc_idx + 1]
    common = None
    for comp in components_list:
        times = []
        base = os.path.join(root, *cc_lineage, filter_step, "_output")
        B = tile_blocks(base)
        for date in dates:
            ds_ = date if isinstance(date, str) else date.strftime('%Y-%m-%d')
            if B is not None:
                t = _tile_times(base, comp, station1, station2, ds_, B)
                if t is not None:
                    times.append(t)
                elif _tile_has_daily(base, comp, station1, station2, ds_, B):
                    times.append(np.array([np.datetime64(pd.Timestamp(ds_), "ns")]))
                continue
            fn = os.path.join(base, "all", comp, f"{station1}_{station2}", f"{ds_}.nc")
            if os.path.isfile(fn):
                try:
                    with xr.open_dataset(fn) as ds:
                        times.append(ds["times"].values.astype("datetime64[ns]"))
                except OSError:
                    pass
                continue
            fn = os.path.join(base, "daily", comp, f"{station1}_{station2}", f"{ds_}.nc")
            if os.path.isfile(fn):
                times.append(np.array([np.datetime64(pd.Timestamp(ds_), "ns")]))
        t = np.unique(np.concatenate(times)) if times else np.array([], dtype="datetime64[ns]")
        common = t if common is None else np.intersect1d(common, t)
        if not len(common):
            break
    return common if common is not None else np.array([], dtype="datetime64[ns]")




# MWCS


_MWCS_SCALARS = ("wl", "padd", "st", "df", "cfac")


def mwcs_phase_vars(extra, times, taxis):
    """Variables of the MWCS file for the phase test of ``mwcs_dtt``.

    From the dict of :func:`~msnoise.core.compute.mwcs_windows`
    (``return_gamma=True``): ``GRE``/``GIM`` (coherency, ``times, taxis,
    gbin``), ``RRE``/``RIM`` (reference spectrum, ``[times,] taxis, rbin``),
    ``PREF`` (reference power), ``GWIN`` and the scalars ``MW_*``.
    """
    G = np.asarray(extra["gamma"])
    R = np.asarray(extra["rspec"])
    P = np.asarray(extra["pref"], dtype="float32")
    gb, rb = np.asarray(extra["gbin"]), np.asarray(extra["rbin"])
    tdims = ["times", "taxis"] if R.ndim == 3 else ["taxis"]
    tcoord = {"times": times, "taxis": taxis} if R.ndim == 3 else {"taxis": taxis}
    out = {
        "GRE": xr.DataArray(G.real.astype("float32"), dims=["times", "taxis", "gbin"],
                            coords={"times": times, "taxis": taxis, "gbin": gb}),
        "GIM": xr.DataArray(G.imag.astype("float32"), dims=["times", "taxis", "gbin"],
                            coords={"times": times, "taxis": taxis, "gbin": gb}),
        "RRE": xr.DataArray(R.real.astype("float32"), dims=tdims + ["rbin"],
                            coords=dict(tcoord, rbin=rb)),
        "RIM": xr.DataArray(R.imag.astype("float32"), dims=tdims + ["rbin"],
                            coords=dict(tcoord, rbin=rb)),
        "PREF": xr.DataArray(P, dims=tdims + ["gbin"], coords=dict(tcoord, gbin=gb)),
        "GWIN": xr.DataArray(np.asarray(extra["gwin"], dtype="float64"), dims=["gwin"]),
    }
    for k in _MWCS_SCALARS:
        out["MW_" + k.upper()] = xr.DataArray(float(extra[k]))
    return out


def mwcs_phase_from_dataset(ds):
    """The dict of :func:`mwcs_phase_vars` read back from an MWCS dataset.

    ``None`` if the file has no phase-test variables.
    """
    if "GRE" not in ds:
        return None
    d = {"gamma": ds["GRE"].values + 1j * ds["GIM"].values,
         "rspec": ds["RRE"].values + 1j * ds["RIM"].values,
         "pref": ds["PREF"].values, "gbin": ds["gbin"].values.astype(int),
         "rbin": ds["rbin"].values.astype(int), "gwin": ds["GWIN"].values}
    for k in _MWCS_SCALARS:
        d[k] = float(ds["MW_" + k.upper()].values)
    return d


def xr_save_mwcs(root, lineage, step_name, station1, station2, components, mov_stack, taxis, dataset):
    """Merge MWCS results into the pair's file.

    ``MWCS`` ``(times, taxis, keys)``, from :mod:`~msnoise.s05_compute_mwcs`.
    """
    _save_pair(root, lineage, step_name, station1, station2, components, mov_stack,
               dataset, "MWCS", dataset.coords.get("taxis", taxis))


def xr_get_mwcs(root, lineage, station1, station2, components, mov_stack):
    """MWCS results of one pair (``MWCS`` ``(times, taxis, keys)``).

    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    return _open_pair(root, lineage, station1, station2, components, mov_stack, "MWCS")


def xr_save_dtt(root, lineage, step_name, station1, station2, components, mov_stack, dataset):
    """Merge MWCS dt/t results into the pair's file.

    ``DTT`` ``(times, keys)``, from :mod:`~msnoise.s06_compute_mwcs_dtt`.
    """
    _save_pair(root, lineage, step_name, station1, station2, components, mov_stack,
               dataset, "DTT")


def xr_get_dtt(root, lineage, station1, station2, components, mov_stack):
    """MWCS dt/t results of one pair (``DTT`` ``(times, keys)``).

    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    return _open_pair(root, lineage, station1, station2, components, mov_stack, "DTT")


def xr_save_stretching(root, lineage, step_name, station1, station2,
                        components, mov_stack, dataset):
    """Merge stretching results into the pair's file.

    ``STR`` ``(times, keys)``, keys ``Delta``, ``Coeff``, ``Error``, from
    :mod:`~msnoise.s10_stretching`.
    """
    _save_pair(root, lineage, step_name, station1, station2, components, mov_stack,
               dataset, "STR")


def _xr_get_stretching(root, lineage, station1, station2, components, mov_stack):
    """Stretching results of one pair (``STR`` ``(times, keys)``).

    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    return _open_pair(root, lineage, station1, station2, components, mov_stack, "STR")


def xr_save_wct(root, lineage, step_name, station1, station2, components,
                mov_stack, dataset):
    """Merge WCT results into the pair's file.

    ``WXamp``, ``Wcoh``, ``WXdt`` ``(times, freqs, taxis)``, from
    :mod:`~msnoise.s08_compute_wct`. (It was overwritten: a batch of new days
    dropped the earlier ones.)
    """
    _save_pair(root, lineage, step_name, station1, station2, components, mov_stack,
               dataset, None)


def xr_load_wct(root, lineage, station1, station2, components, mov_stack):
    """WCT results of one pair (``WXamp``, ``Wcoh``, ``WXdt``).

    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    return _open_pair(root, lineage, station1, station2, components, mov_stack, "WCT")


def xr_save_wct_dtt(root, lineage, step_name, station1, station2, components, mov_stack, taxis, dataset):
    """Merge WCT dt/t results into the pair's file.

    ``DTT``, ``ERR``, ``COH`` ``(times, frequency)``, from
    :mod:`~msnoise.s09_compute_wct_dtt`.
    """
    _save_pair(root, lineage, step_name, station1, station2, components, mov_stack,
               dataset, "WCT")


def xr_get_wct_dtt(root, lineage, station1, station2, components, mov_stack):
    """WCT dt/t results of one pair (``DTT``, ``ERR``, ``COH``).

    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    return _open_pair(root, lineage, station1, station2, components, mov_stack, "WCT")


def xr_save_ccf_all(root, lineage, step_name, station1, station2,
                    components, date, window_times, taxis, corrs):
    """Save all windowed CCFs for one day as a single NetCDF file.

    Replaces the legacy HDF5-based ``export_allcorr``.  One file per calendar
    day: safe for concurrent workers since each worker owns exactly one day.

    Path layout::

        <root>/<lineage>/<step_name>/_output/all/<components>/<sta1>_<sta2>/<date>.nc

    :param window_times: 1-D array of window end times (datetime strings or
        datetime objects): the ``times`` dimension.
    :param taxis: 1-D lag-time axis array: the ``taxis`` dimension.
    :param corrs: 2-D numpy array ``(n_windows, n_taxis)`` of CCF data.
    """
    _refuse_pair_write(os.path.join(root, *lineage, step_name, "_output"))
    path = os.path.join(root, *lineage, step_name, "_output",
                        "all", components,
                        f"{station1}_{station2}")
    os.makedirs(path, exist_ok=True)
    fn = os.path.join(path, f"{date}.nc")
    times = pd.to_datetime(window_times, format="ISO8601")
    da = xr.DataArray(
        corrs,
        coords=[times, taxis],
        dims=["times", "taxis"],
        name="CCF",
    )
    _xr_save_and_close(da.to_dataset(name=da.name or "CCF"), fn)



def xr_get_ccf_all(root, lineage, step_name, station1, station2,
                   components, date):
    """Load all windowed CCFs for one day written by :func:`xr_save_ccf_all`.

    :returns: :class:`xarray.DataArray` with dims ``(times, taxis)``.
    :raises FileNotFoundError: if the NetCDF file does not exist.
    """
    base = os.path.join(root, *lineage, step_name, "_output")
    B = tile_blocks(base)
    if B is not None:
        return _tile_get(base, "all", components, station1, station2, date, B)
    fn = os.path.join(base, "all", components,
                      f"{station1}_{station2}", f"{date}.nc")
    if not os.path.isfile(fn):
        raise FileNotFoundError(fn)
    ds = xr.open_dataset(fn)
    da = ds["CCF"].load()   # materialise into RAM before closing the file handle
    ds.close()
    return da




def save_daily_ccf(root, lineage, step_name, station1, station2,
                   components, date, corr, taxis):
    """Save a daily-stacked CCF of one pair and day.

    *corr* on the lag axis *taxis*, at
    ``<root>/<lineage>/<step_name>/_output/daily/<components>/<sta1>_<sta2>/<date>.nc``
    (:func:`xr_save_ccf_daily`).
    """
    xr_save_ccf_daily(root, lineage, step_name, station1, station2,
                      components, date, taxis, corr)


# Tile layout (cc.output_layout = tile)
#
# Stations are hashed into B blocks; a tile (bi, bj), bi <= bj, holds every
# pair between blocks bi and bj. CC writes one file per tile, day, component
# and filter:
#
#   <cc>/<filter>/_output/tiles/layout.json
#   <cc>/<filter>/_output/tiles/<daily|all>/<comp>/T<bi>_<bj>/<day>__<part>.nc
#
# Files are written once (temp file + atomic rename) and never modified: a
# re-run of some pairs writes a new part, the newest part holding a pair wins,
# and older parts whose pairs are all in the new one are removed. Two workers
# never write the same file, so nothing needs a lock.

_TILE_VERSION = 1


def station_block(station, blocks):
    """Block of a ``NET.STA.LOC`` station.

    CRC-32 of the id modulo *blocks*: stable across processes and runs; adding
    stations moves none.
    """
    import zlib
    return zlib.crc32(station.encode()) % int(blocks)


def pair_tile(pair, blocks):
    """Tile name ``T<bi>_<bj>`` (bi <= bj) of a ``STA1:STA2`` (or ``STA1_STA2``) pair."""
    a, b = pair.replace(":", "_").split("_")[:2]
    i, j = sorted((station_block(a, blocks), station_block(b, blocks)))
    return f"T{i:03d}_{j:03d}"


def _atomic_netcdf(ds, fn, encoding):
    """Write *ds* to a temp file next to *fn*, then rename it to *fn*.

    Atomic: readers see the old file or the complete new one; a killed writer
    leaves only the temp file.
    """
    import time
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    tmp = f"{fn}.tmp-{os.getpid()}"
    for _attempt in range(8):    # GPFS: see _xr_save_and_close
        try:
            ds.to_netcdf(tmp, mode="w", encoding=encoding, engine="netcdf4")
            break
        except PermissionError:
            if _attempt == 7:
                raise
            time.sleep(0.3 * (1 + _attempt))
    os.replace(tmp, fn)


_LAYOUT_CACHE = {}


def tile_blocks(base):
    """Number of station blocks of the tile layout under *base*.

    *base*: ``<cc>/<filter>/_output``; ``None`` for the pair layout.
    """
    import json
    fn = os.path.join(base, "tiles", "layout.json")
    if base in _LAYOUT_CACHE:
        if os.path.isfile(fn):       # removed since (the documented reset)
            return _LAYOUT_CACHE[base]
        del _LAYOUT_CACHE[base]
    B = None
    if os.path.isfile(fn):
        with open(fn) as f:
            B = int(json.load(f)["blocks"])
        _LAYOUT_CACHE[base] = B      # only cached once found
    return B


def _refuse_pair_write(base):
    """Refuse a pair-layout CC write into a folder that holds tiles.

    The readers would keep serving the tiles (old data) and never see the
    new files.
    """
    if tile_blocks(base) is not None:
        raise ValueError(
            f"{base} holds CCFs in the tile layout (tiles/layout.json) but "
            f"cc.output_layout is pair: reset the CC step and remove the "
            f"tiles folder, or set output_layout back to tile")


def write_tile_layout(base, blocks):
    """Create ``tiles/layout.json`` under *base*, or check it.

    :raises ValueError: the folder holds tiles of another ``tile_blocks``
        (the stations would be looked up in the wrong tiles).
    """
    import json
    B = tile_blocks(base)
    if B is not None:
        if B != int(blocks):
            raise ValueError(
                f"{base} holds tiles of tile_blocks={B}, the config says "
                f"{blocks}: set it back, or reset the CC step and remove "
                f"the folder")
        return
    for kind in ("daily", "all"):
        d = os.path.join(base, kind)
        if os.path.isdir(d) and any(os.scandir(d)):
            raise ValueError(
                f"{d} holds CCFs in the pair layout; cc.output_layout = tile "
                f"would hide them: reset the CC step and remove the folder, or "
                f"set output_layout back to pair")
    fn = os.path.join(base, "tiles", "layout.json")
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    tmp = f"{fn}.tmp-{os.getpid()}"
    with open(tmp, "w") as f:
        json.dump({"blocks": int(blocks), "hash": "crc32(NET.STA.LOC)",
                   "version": _TILE_VERSION}, f)
    os.replace(tmp, fn)     # concurrent writers write the same content


def _tile_dir(base, kind, components, tile):
    return os.path.join(base, "tiles", kind, components, tile)


def xr_save_ccf_tile(root, lineage, step_name, components, tile, date,
                     pairs, taxis, data, window_times=None, valid=None,
                     blocks=None):
    """Write the CCFs of the pairs of one tile for one day (a new part).

    :param pairs: pair keys ``STA1_STA2``.
    :param data: ``(pair, taxis)`` daily CCFs, or with *window_times*
        ``(pair, times, taxis)`` per-window CCFs (``keep_all``).
    :param valid: ``(pair, times)`` bool, windows each pair has (others are
        NaN fill).
    :returns: the path written.
    """
    import time
    base = os.path.join(root, *lineage, step_name, "_output")
    if blocks is not None:
        write_tile_layout(base, blocks)
    kind = "daily" if window_times is None else "all"
    d = _tile_dir(base, kind, components, tile)
    fn = os.path.join(d, f"{date}__{time.time_ns():020d}-{os.getpid()}.nc")
    coords = {"pair": np.asarray(pairs, dtype=str), "taxis": taxis}
    if window_times is None:
        ds = xr.Dataset({"CCF": (["pair", "taxis"], np.asarray(data, np.float32))},
                        coords=coords)
    else:
        coords["times"] = pd.to_datetime(window_times, format="ISO8601")
        ds = xr.Dataset({"CCF": (["pair", "times", "taxis"], np.asarray(data, np.float32)),
                         "VALID": (["pair", "times"], np.asarray(valid, np.uint8))},
                        coords=coords)
    # contiguous float32: one pair = one contiguous block (fast row reads,
    # no compression cost)
    enc = {v: {"dtype": ds[v].dtype, "contiguous": True} for v in ds.data_vars}
    _atomic_netcdf(ds, fn, enc)
    _PARTS_CACHE.pop(d, None)
    _prune_parts(d, date, fn, set(coords["pair"]))
    _remove_stale_tmp(d)
    return fn


def _remove_stale_tmp(d, age_s=6 * 3600):
    """Remove the temp files of killed writers in *d*.

    Only those older than *age_s*: a running writer's temp file is never
    that old.
    """
    import time
    now = time.time()
    for n in os.listdir(d):
        if ".tmp-" in n:
            f = os.path.join(d, n)
            try:
                if now - os.stat(f).st_mtime > age_s:
                    os.remove(f)
            except FileNotFoundError:
                pass


_PARTS_CACHE = {}
_OPEN_TILES = {}     # path -> (dataset, {pair: index}), LRU by insertion
_OPEN_MAX = 64


def _tile_parts(d, date=None):
    """Parts of *date* in tile folder *d*, newest first.

    The listing is cached while the folder is unchanged; without *date*:
    ``{date: parts}``.
    """
    try:
        mt = os.stat(d).st_mtime_ns
    except FileNotFoundError:
        return {} if date is None else []
    hit = _PARTS_CACHE.get(d)
    if hit is None or hit[0] != mt:
        names = {}
        for n in os.listdir(d):
            if n.endswith(".nc") and "__" in n:
                names.setdefault(n.split("__")[0], []).append(n)
        hit = (mt, {k: [os.path.join(d, n) for n in sorted(v, reverse=True)]
                    for k, v in names.items()})
        _PARTS_CACHE[d] = hit
    if date is None:
        return hit[1]
    return hit[1].get(str(date), [])


def tile_cache_size(n_files):
    """Keep at least *n_files* tile files open.

    A batch reads each of its days for every pair; within the process's
    open-file limit.
    """
    global _OPEN_MAX
    try:
        import resource
        lim = resource.getrlimit(resource.RLIMIT_NOFILE)[0] // 2
    except Exception:  # pragma: no cover - no resource module  # noqa: BLE001
        lim = 256
    _OPEN_MAX = max(64, min(int(n_files) + 8, lim))


def _open_tile(fn):
    hit = _OPEN_TILES.pop(fn, None)
    if hit is None:
        ds = xr.open_dataset(fn, engine="netcdf4", cache=False)
        hit = (ds, {p: i for i, p in enumerate(ds["pair"].values.tolist())})
        while len(_OPEN_TILES) >= _OPEN_MAX:
            old = next(iter(_OPEN_TILES))
            _OPEN_TILES.pop(old)[0].close()
    _OPEN_TILES[fn] = hit          # most recent last
    return hit


def _close_tile(fn):
    hit = _OPEN_TILES.pop(fn, None)
    if hit is not None:
        hit[0].close()


def _prune_parts(d, date, keep, pairs):
    """Remove the older parts of *date* whose pairs are all in *pairs*."""
    for fn in _tile_parts(d, date):
        if fn == keep or os.path.basename(fn) > os.path.basename(keep):
            continue
        try:
            with xr.open_dataset(fn, engine="netcdf4", cache=False) as ds:
                old = set(ds["pair"].values.tolist())
        except (OSError, KeyError):
            continue
        if old <= pairs:
            _close_tile(fn)
            # removed by another writer, or open elsewhere (Windows): a
            # superseded part left behind only costs space
            with contextlib.suppress(OSError):
                os.remove(fn)


def _tile_lookup(base, kind, components, station1, station2, date, blocks,
                 what="data"):
    """The newest part holding the pair: ``(dataset, index)``.

    :raises FileNotFoundError: no part holds the pair.
    """
    d = _tile_dir(base, kind, components,
                  pair_tile(f"{station1}_{station2}", blocks))
    key = f"{station1}_{station2}"
    for _retry in range(2):        # a part removed since the listing: relist
        try:
            for fn in _tile_parts(d, date):
                ds, idx = _open_tile(fn)
                if key in idx:
                    return ds, idx[key]
            break
        except FileNotFoundError:
            _PARTS_CACHE.pop(d, None)
    raise FileNotFoundError(os.path.join(d, f"{date}__*.nc [{key}]"))


def _tile_get(base, kind, components, station1, station2, date, blocks):
    """DataArray of one pair from the tile files.

    ``taxis``, or ``times, taxis`` for ``kind="all"`` (only the windows the
    pair has).
    """
    ds, i = _tile_lookup(base, kind, components, station1, station2, date, blocks)
    da = ds["CCF"][i].load()
    if kind == "all":
        ok = ds["VALID"][i].values.astype(bool)
        da = da[ok] if not ok.all() else da
    return da.drop_vars("pair").rename("CCF")


def _tile_times(base, components, station1, station2, date, blocks):
    """Window times of one pair (``keep_all`` tiles), or ``None``."""
    try:
        ds, i = _tile_lookup(base, "all", components, station1, station2, date, blocks)
    except FileNotFoundError:
        return None
    ok = ds["VALID"][i].values.astype(bool)
    return ds["times"].values[ok].astype("datetime64[ns]")


def tile_inventory(base, kind, blocks, components=None, pair=None, date=None):
    """CCFs stored in the tile files under *base*.

    ``[(comp, "STA1:STA2", date)]`` (``kind``: ``"daily"`` or ``"all"``),
    optionally for one component, pair (``STA1:STA2``) or date.
    """
    root = os.path.join(base, "tiles", kind)
    comps = [components] if components else sorted(
        c for c in os.listdir(root) if os.path.isdir(os.path.join(root, c))) \
        if os.path.isdir(root) else []
    out = set()
    for comp in comps:
        cdir = os.path.join(root, comp)
        tiles = [pair_tile(pair, blocks)] if pair else (
            sorted(os.listdir(cdir)) if os.path.isdir(cdir) else [])
        for tile in tiles:
            d = os.path.join(cdir, tile)
            parts = _tile_parts(d)
            for day in ([str(date)] if date else sorted(parts)):
                for fn in parts.get(day, []):
                    try:
                        _ds, idx = _open_tile(fn)
                    except FileNotFoundError:
                        continue
                    for key in idx:
                        k = key.replace("_", ":", 1)
                        if pair is None or k == pair:
                            out.add((comp, k, day))
    return sorted(out)


def _tile_has_daily(base, components, station1, station2, date, blocks):
    try:
        _tile_lookup(base, "daily", components, station1, station2, date, blocks)
        return True
    except FileNotFoundError:
        return False



def _classify_pair_type(sta1: str, sta2: str, component: str = "") -> str:
    """Pair type: ``"AC"``, ``"SC"`` or ``"CC"``.

    ``AC``: same station, same component letters; ``SC``: same station,
    different components; ``CC``: different stations. Without a two-letter
    *component*, from the station ids only.
    """
    if sta1 != sta2:
        return "CC"
    # Same NET.STA.LOC — distinguish by component
    if len(component) >= 2 and component[0] == component[-1]:
        return "AC"
    return "SC"



def _dvv_column_spec(parent_category: str, pair_type: str, params) -> tuple:
    """Return ``(dv_col, err_col, quality_col)`` for the given parent category.

    For ``mwcs_dtt``, the columns depend on the pair type and user config
    (smart defaults: CC→free-intercept m/em, SC/AC→forced-zero m0/em0).
    For ``stretching`` and ``wct_dtt`` the columns are fixed.

    :param parent_category: ``"mwcs_dtt"``, ``"stretching"``, or ``"wavelet_dtt"``.
    :param pair_type: ``"CC"``, ``"SC"``, ``"AC"``, or ``"ALL"``.
    :param params: Params object from :func:`get_params`.
    :returns: Tuple ``(dv_col, err_col, quality_col)`` where any of the
        quality columns may be ``None`` if not available.
    """
    if parent_category == "mwcs_dtt":
        pt = pair_type if pair_type in ("CC", "SC", "AC") else "CC"
        pt_lower = pt.lower()
        dv_col  = getattr(params.category_layer, f"dvv_{pt_lower}_value",  "m" if pt == "CC" else "m0")
        err_col = "e" + dv_col  # em for m, em0 for m0
        return dv_col, err_col, "mcoh"
    if parent_category in ("stretching", "spectro"):
        return "Delta", "Error", "Coeff"
    if parent_category == "wavelet_dtt":
        # WCT stores DTT/ERR/COH per frequency; scalar extracted separately
        return "DTT", "ERR", "COH"
    raise ValueError(f"Unknown parent_category: {parent_category!r}")



def _wct_ns(params):
    """``wct_ns_octaves`` of the wavelet step of this lineage (0.6 if not found)."""
    for name in ("wavelet", "category_layer"):
        lay = getattr(params, name, None)
        v = getattr(lay, "wct_ns_octaves", None) if lay is not None else None
        if v is not None:
            try:
                return float(v)
            except (TypeError, ValueError):
                pass
    return 0.6


def _weighted_median(d, w):
    """Weighted median of each row of *d* (weights *w*, 0 = unused); NaN if none."""
    o = np.argsort(np.where(w > 0, d, np.inf), axis=1)
    ds_ = np.take_along_axis(d, o, axis=1)
    c = np.cumsum(np.take_along_axis(w, o, axis=1), axis=1)
    half = c[:, -1:] / 2.0
    k = np.minimum((c < half).sum(axis=1), d.shape[1] - 1)
    out = ds_[np.arange(d.shape[0]), k]
    return np.where(c[:, -1] > 0, out, np.nan)


def _wct_shared_errors(ds, min_times=10):
    """``ERR`` steadied by the other times and frequencies of the pair.

    The lag window holds a few independent delays per frequency: ``ERR`` is
    right on average but scatters by a factor 2, and the frequencies with a
    small residual by chance take the weight of the band value and shrink its
    error. ``ERR²`` is close to a level per time times a level per frequency;
    each error is replaced by the geometric mean of itself and of that
    product. With fewer than *min_times* times the errors are left as they are,
    too small (by 1.3 to 4 in synthetics).
    """
    err = ds["ERR"].transpose("times", "frequency")
    v = np.where(np.isfinite(err.values) & (err.values > 0), err.values ** 2, np.nan)
    ok = np.isfinite(v)
    if ok.any(axis=1).sum() < min_times or ok.sum() < 2 * sum(v.shape):
        return ds
    vz = np.where(ok, v, 0.0)
    level_t, level_f = np.ones(v.shape[0]), np.ones(v.shape[1])
    with np.errstate(invalid="ignore", divide="ignore"):
        for _ in range(20):
            level_f = (vz / level_t[:, None]).sum(axis=0) / ok.sum(axis=0)
            level_f = np.where(level_f > 0, level_f, 1.0)
            level_t = (vz / level_f).sum(axis=1) / ok.sum(axis=1)
            level_t = np.where(level_t > 0, level_t, 1.0)
        new = np.where(ok, (v * level_t[:, None] * level_f) ** 0.25, err.values)
    return ds.assign(ERR=err.copy(data=new))


def _freq_average_wct(ds, freqmin: float, freqmax: float,
                       quality_min: float, freq_agg: str = "mean", ns: float = 0.0):
    """Collapse WCT dt/t ``(times, frequency)`` to time series.

    Band ``[freqmin, freqmax]``, ``COH < quality_min`` masked, *freq_agg* over
    frequency: ``wmedian`` / ``wmean`` (1/ERR² weights), ``median``, ``mean``. The error is divided by the square root of the
    number of independent frequencies
    (:func:`~msnoise.core.signal.wct_independent_frequencies`, *ns*).

    :returns: ``(dv, err)``. :raises ValueError: no frequency in the band.
    """
    freqs = ds.coords["frequency"].values
    mask_freq = (freqs >= freqmin) & (freqs <= freqmax)
    if not mask_freq.any():
        raise ValueError(
            f"No frequencies in [{freqmin}, {freqmax}] Hz in WCT-DTT output. "
            f"Available: {freqs.min():.3f}–{freqs.max():.3f} Hz"
        )
    dtt_sel = ds["DTT"].isel(frequency=mask_freq)
    err_sel = ds["ERR"].isel(frequency=mask_freq)
    coh_sel = ds["COH"].isel(frequency=mask_freq)

    # dv/v = -dt/t.  compute_wct_dtt returns the slope of WXdt against lag,
    # i.e. dt/t, in the same sign convention as compute_mwcs_dtt: both use
    # ref * conj(cur), so a delayed current trace gives a positive delay.
    # The mwcs_dtt branch of aggregate_dvv_pairs negates; this branch did not,
    # so wavelet_dtt_dvv came out with the opposite sign to mwcs_dtt_dvv and
    # stretching_dvv.  Verified on a synthetic -1 % stretch: MWCS dt/t =
    # +0.00995 and WCT dt/t = +0.00977, so both must be negated.
    dtt_sel = -1 * dtt_sel

    # Mask low-coherence cells
    bad = coh_sel < quality_min
    dtt_sel = dtt_sel.where(~bad)
    err_sel = err_sel.where(~bad)

    # Collapse frequency axis
    if freq_agg == "octave":
        bands, dv_b, err_b = _wct_octave_series(ds, freqmin, freqmax,
                                                quality_min, ns)
        dv, err = _octave_combine(dv_b, err_b)
        dims = {"dims": "times", "coords": {"times": ds["times"]}}
        return xr.DataArray(dv, **dims), xr.DataArray(err, **dims)
    if freq_agg in ("wmedian", "wmean"):
        # 1/ERR² weights: on a log grid the low frequencies (few cycles in
        # the window, large errors) are half of 0.1-1 Hz; unweighted they
        # dominate the band value
        d = dtt_sel.transpose("times", "frequency").values
        w = 1.0 / err_sel.transpose("times", "frequency").values ** 2
        w = np.where(np.isfinite(d) & np.isfinite(w), w, 0.0)
        sw = w.sum(axis=1)
        if freq_agg == "wmean":
            dv = np.divide((np.nan_to_num(d) * w).sum(axis=1), sw,
                           out=np.full(sw.shape, np.nan), where=sw > 0)
        else:
            dv = _weighted_median(d, w)
        # 1/sqrt(sum w) for independent values; the frequencies are
        # correlated: times sqrt(n measured / n independent), below
        err = np.divide(1.0, np.sqrt(sw), out=np.full(sw.shape, np.nan),
                        where=sw > 0) * np.sqrt(np.maximum((w > 0).sum(axis=1), 1))
        dims = {"dims": "times", "coords": {"times": dtt_sel["times"]}}
        dv_da, err_da = xr.DataArray(dv, **dims), xr.DataArray(err, **dims)
    elif freq_agg == "median":
        dv_da  = dtt_sel.median(dim="frequency")
        err_da = err_sel.median(dim="frequency")
    else:
        dv_da  = dtt_sel.mean(dim="frequency")
        err_da = err_sel.mean(dim="frequency")
    # The per-frequency values are correlated (wavelet bandwidth and scale
    # smoothing): the band average holds ln(fmax/fmin)/sqrt(0.46² + (ns ln 2)²)
    # independent frequencies, over the frequencies measured at each time.
    from .signal import wct_independent_frequencies
    fr = dtt_sel["frequency"].values
    ok = np.isfinite(dtt_sel.transpose("times", "frequency").values)
    f_lo = np.where(ok, fr[None, :], np.inf).min(axis=1)
    f_hi = np.where(ok, fr[None, :], -np.inf).max(axis=1)
    n_ind = wct_independent_frequencies(np.where(ok.any(1), f_lo, 1.0),
                                        np.where(ok.any(1), f_hi, 1.0), ns)
    # Never more independent values than frequencies actually measured.
    n_ind = np.minimum(n_ind, np.maximum(ok.sum(axis=1), 1))
    if freq_agg in ("median", "wmedian"):
        # Standard error of a median is sqrt(pi/2) that of a mean.
        n_ind = n_ind / (np.pi / 2)
    err_da = err_da / np.sqrt(xr.DataArray(n_ind, dims="times",
                                           coords={"times": err_da["times"]}))

    return dv_da, err_da


def octave_edges(freqmin: float, freqmax: float):
    """Edges of the frequency bins of the per-octave WCT dv/v.

    ``max(1, round(log2(fmax/fmin)))`` bins of equal width in log frequency
    over ``[freqmin, freqmax]``: 2–8 Hz gives 2–4, 4–8 Hz. Bins are 0.75 to
    1.25 octaves wide for bands that are not a whole number of octaves.
    """
    n = max(1, int(round(np.log2(float(freqmax) / float(freqmin)))))
    return float(freqmin) * (float(freqmax) / float(freqmin)) ** (
        np.arange(n + 1) / n)


def _wct_octave_series(ds, freqmin, freqmax, quality_min, ns=0.0):
    """dv/v of each octave bin of ``[freqmin, freqmax]`` (1/ERR² mean).

    The band is first clipped to the frequencies of *ds*, so no bin is empty
    because the requested band is wider than the grid.

    :returns: ``(bands, dv, err)``: *bands* ``(n, 2)`` edges, *dv* and *err*
        ``(times, n)``; NaN for a bin without frequency.
    """
    fr = ds.coords["frequency"].values
    in_band = (fr >= freqmin) & (fr <= freqmax)
    if not in_band.any():
        raise ValueError(
            f"No frequencies in [{freqmin}, {freqmax}] Hz in WCT-DTT output. "
            f"Available: {fr.min():.3f}–{fr.max():.3f} Hz")
    lo_, hi_ = fr[in_band].min(), fr[in_band].max()
    edges = octave_edges(lo_, hi_) if hi_ > lo_ else np.array([lo_, hi_])
    nt = ds.sizes["times"]
    nb = len(edges) - 1
    dv = np.full((nt, nb), np.nan)
    err = np.full((nt, nb), np.nan)
    for k in range(nb):
        lo, hi = edges[k], edges[k + 1]
        # half-open bins; the last one keeps the top frequency
        m = (fr >= lo) & ((fr < hi) if k < nb - 1 else (fr <= hi))
        if not m.any():
            continue
        sub = ds.isel(frequency=m)
        d, e = _freq_average_wct(sub, fr[m].min(), fr[m].max(), quality_min,
                                 "wmean", ns=ns)
        dv[:, k] = d.transpose("times").values
        err[:, k] = e.transpose("times").values
    return np.column_stack([edges[:-1], edges[1:]]), dv, err


def _octave_combine(dv_b, err_b):
    """Equal weight per octave: mean of the bins, NaN unless all measured.

    A time with one octave missing would otherwise jump between the mean of
    the bins and one bin alone (a false step when dv/v depends on
    frequency). Errors add as independent, ``sqrt(sum err²) / n``. Adjacent
    bins are correlated (r ≈ 0.2, Morlet ω0 = 6) but each bin error is
    about 15 % too large (a bin holds about one independent frequency): the
    two cancel, scatter/error 0.91–1.04 on synthetics.
    """
    ok = (np.isfinite(dv_b) & np.isfinite(err_b)).all(axis=1)
    n = dv_b.shape[1]
    dv = np.where(ok, np.where(np.isfinite(dv_b), dv_b, 0).sum(axis=1) / n,
                  np.nan)
    err = np.where(ok, np.sqrt((np.where(np.isfinite(err_b), err_b, 0) ** 2)
                               .sum(axis=1)) / n, np.nan)
    return dv, err


#: smallest gain (or 1/gain) reported as frequency dependence
OCT_GAIN_MIN = 1.25


def _mov_stack_rows(mov_stack):
    """Rows of a moving stack per window (``window / step``, at least 1)."""
    try:
        return max(1.0, pd.to_timedelta(mov_stack[0]) / pd.to_timedelta(mov_stack[1]))
    except Exception:
        return 1.0


def _lag_pairs(times, ok, mov_stack):
    """Index pairs ``(i, j)``, ``t_j = t_i + window``, both rows usable.

    At a lag of one moving-stack window the stacks share no day: their
    noise is independent, a common signal is not.
    """
    t = np.asarray(times, dtype="datetime64[ns]")
    try:
        lag = np.timedelta64(pd.to_timedelta(mov_stack[0]).value, "ns")
    except Exception:
        lag = None
    if lag is None or lag <= np.timedelta64(0, "ns"):
        i = np.arange(len(t) - 1)
        j = i + 1
    else:
        j = np.searchsorted(t, t + lag)
        i = np.arange(len(t))
        keep = j < len(t)
        i, j = i[keep], j[keep]
        exact = t[j] == t[i] + lag
        i, j = i[exact], j[exact]
    keep = ok[i] & ok[j]
    return i[keep], j[keep]


def _lag_stats(y, x, i, j):
    """Lagged (co)variances ``(S_yy, S_xx, S_xy)``, symmetrised in time."""
    return ((y[i] * y[j]).sum(), (x[i] * x[j]).sum(),
            0.5 * ((y[i] * x[j]).sum() + (x[i] * y[j]).sum()))


def octave_gain(dv_b, times, mov_stack, n_boot=200, seed=0):
    """Frequency dependence of one pair: amplitude of each octave on the others.

    Use the series as measured (before any reconstruction: a reconstructed
    series is red). For octave *k* and the mean *o* of the other octaves
    (demeaned, times where all are measured), (co)variances at a lag of one
    moving-stack window, where the stacks share no data: the measurement
    noise drops out without using the errors, and a common signal
    ``a_k s(t)`` gives ``S_kk / S_oo = a_k² / a_o²`` whatever *s*.

    - gain ``g = sqrt(S_kk / S_oo)``: ratio of the amplitudes of the time
      variation (2 octaves: ``g_lo = 1/g_hi`` exactly). 1: same dv/v
      variation at all frequencies.
    - coherence ``c = S_ko / sqrt(S_kk S_oo)``: 1 for a scaled copy.
    - common signal: ``S_ko`` more than 3σ above 0 and both variances > 0;
      otherwise the gain is NaN (no common signal, not frequency
      dependence).

    Values beyond 5 MAD of each octave are clipped first (spikes). Errors
    from a moving-block bootstrap (blocks of 2 windows).

    :returns: ``(gain, ln_gain_err, coherence, common)``, one value per bin
        (NaN / False with fewer than 2 bins).
    """
    nt, nb = dv_b.shape
    g = np.full(nb, np.nan)
    lge = np.full(nb, np.nan)
    coh = np.full(nb, np.nan)
    common = np.zeros(nb, dtype=bool)
    if nb < 2:
        return g, lge, coh, common
    o = np.argsort(times)
    dv_b, times = dv_b[o], np.asarray(times)[o]
    ok = np.isfinite(dv_b).all(axis=1)
    i, j = _lag_pairs(times, ok, mov_stack)
    n = len(i)
    blk = int(np.ceil(2 * _mov_stack_rows(mov_stack)))
    if n < max(10, 3 * blk):
        return g, lge, coh, common
    # clip spikes at 5 MAD (a few bad stacks dominate lagged products)
    med = np.median(dv_b[ok], axis=0)
    mad = 1.4826 * np.median(np.abs(dv_b[ok] - med), axis=0)
    dc = np.clip(dv_b, med - 5 * mad, med + 5 * mad)
    d = np.where(ok[:, None], dc - dc[ok].mean(axis=0), 0.0)
    rng = np.random.default_rng(seed)
    nblk = int(np.ceil(n / blk))
    starts = rng.integers(0, n, size=(n_boot, nblk))
    idx = ((starts[:, :, None] + np.arange(blk)) % n).reshape(n_boot, -1)[:, :n]
    for k in range(nb):
        others = [m for m in range(nb) if m != k]
        y = d[:, k]
        x = d[:, others].mean(axis=1)
        skk, soo, sko = _lag_stats(y, x, i, j)
        bs = np.array([_lag_stats(y, x, i[b], j[b]) for b in idx])
        z = sko / max(bs[:, 2].std(), 1e-300)
        if not (skk > 0 and soo > 0 and z > 3):
            continue
        common[k] = True
        g[k] = np.sqrt(skk / soo)
        coh[k] = sko / np.sqrt(skk * soo)
        good = (bs[:, 0] > 0) & (bs[:, 1] > 0)
        if good.mean() > 0.5:
            lge[k] = np.std(0.5 * np.log(bs[good, 0] / bs[good, 1]))
    return g, lge, coh, common


def _add_octaves(ds_pairs, ds_out, pair_dvv, pair_oct, pair_oct_meas, bands,
                 times_all, mov_stack, labels):
    """Write the per-octave dv/v and the frequency-dependence diagnostic.

    ``ds_pairs``: ``dvv_oct``, ``err_oct`` (pair, fband, times; reconstructed
    like ``dvv``), ``oct_gain``, ``oct_gain_lnerr``, ``oct_coherence``,
    ``oct_common_signal`` (pair, fband; from the measured series,
    :func:`octave_gain`). ``ds_out`` attrs: network gains (1/σ² mean of
    ln g over the pairs with a common signal, σ inflated by the Birge ratio).
    Warns when a network gain is beyond 3σ and beyond :data:`OCT_GAIN_MIN`,
    or when no pair has a common signal between the octaves.
    """
    n_p, n_b, n_t = len(pair_oct), len(bands), len(times_all)
    dm = np.full((n_p, n_b, n_t), np.nan)
    em = np.full((n_p, n_b, n_t), np.nan)
    gain = np.full((n_p, n_b), np.nan)
    lge = np.full((n_p, n_b), np.nan)
    coh = np.full((n_p, n_b), np.nan)
    com = np.zeros((n_p, n_b), dtype=bool)
    for p, ((times, _, _), (ob, oe), (mt, mb)) in enumerate(
            zip(pair_dvv, pair_oct, pair_oct_meas)):
        j = np.searchsorted(times_all, np.asarray(times, dtype="datetime64[ns]"))
        dm[p][:, j] = ob.T
        em[p][:, j] = oe.T
        gain[p], lge[p], coh[p], com[p] = octave_gain(mb, mt, mov_stack)
    fc = np.sqrt(bands[:, 0] * bands[:, 1])
    co = {"pair": np.array(labels, dtype=str), "fband": fc,
          "times": times_all}
    unit = ds_pairs["dvv"].attrs.get("units", "")
    ds_pairs["dvv_oct"] = xr.DataArray(
        dm, dims=["pair", "fband", "times"], coords=co,
        attrs={"long_name": "dv/v per pair and octave (1/ERR² mean "
                            "within the octave)", "units": unit})
    ds_pairs["err_oct"] = xr.DataArray(
        em, dims=["pair", "fband", "times"], coords=co,
        attrs={"long_name": "error of dvv_oct", "units": unit})
    co2 = {"pair": co["pair"], "fband": fc}
    ds_pairs["oct_gain"] = xr.DataArray(
        gain, dims=["pair", "fband"], coords=co2,
        attrs={"long_name": "amplitude of the octave's dv/v variation over "
                            "that of the other octaves (1: same at all "
                            "frequencies; NaN: no common signal)"})
    ds_pairs["oct_gain_lnerr"] = xr.DataArray(
        lge, dims=["pair", "fband"], coords=co2,
        attrs={"long_name": "standard error of ln(oct_gain), block bootstrap"})
    ds_pairs["oct_coherence"] = xr.DataArray(
        coh, dims=["pair", "fband"], coords=co2,
        attrs={"long_name": "correlation of the octave's dv/v with the other "
                            "octaves, noise corrected (1: scaled copy)"})
    ds_pairs["oct_common_signal"] = xr.DataArray(
        com.astype("int8"), dims=["pair", "fband"], coords=co2)
    ds_pairs["fband_min"] = xr.DataArray(bands[:, 0], dims=["fband"])
    ds_pairs["fband_max"] = xr.DataArray(bands[:, 1], dims=["fband"])

    lg = np.log(gain)
    ok = com & np.isfinite(lg) & np.isfinite(lge) & (lge > 0)
    w = np.where(ok, 1.0 / np.where(ok, lge, 1.0) ** 2, 0.0)
    sw = w.sum(axis=0)
    lg_net = np.divide((np.where(ok, lg, 0.0) * w).sum(axis=0), sw,
                       out=np.full(n_b, np.nan), where=sw > 0)
    se = np.divide(1.0, np.sqrt(sw), out=np.full(n_b, np.nan), where=sw > 0)
    nok = ok.sum(axis=0)
    chi2 = (w * (np.where(ok, lg, 0.0) - lg_net[None, :]) ** 2).sum(axis=0)
    birge = np.sqrt(np.divide(chi2, nok - 1, out=np.ones(n_b),
                              where=nok > 1))
    se = se * np.maximum(birge, 1.0)
    ds_out.attrs["oct_fband_min"] = bands[:, 0]
    ds_out.attrs["oct_fband_max"] = bands[:, 1]
    ds_out.attrs["oct_gain"] = np.exp(lg_net)
    ds_out.attrs["oct_gain_lnerr"] = se
    ds_out.attrs["oct_common_signal"] = com.sum(axis=0).astype(int)
    bad = (np.isfinite(lg_net) & (np.abs(lg_net) > 3 * se)
           & (np.abs(lg_net) > np.log(OCT_GAIN_MIN)))
    ds_out.attrs["oct_frequency_dependent"] = int(bad.any())
    tag = "dv/v %s %s" % (ds_out.attrs.get("parent_step", ""),
                          ds_out.attrs.get("mov_stack", ""))
    if not com.any():
        logger.info("%s: no common dv/v signal between the octaves of the "
                    "band (noise dominated); no gain computed." % tag)
    elif bad.any():
        txt = ", ".join("%.3g-%.3g Hz: %.2f (×/÷ %.2f)"
                        % (bands[k, 0], bands[k, 1], np.exp(lg_net[k]),
                           np.exp(se[k]))
                        for k in range(n_b) if np.isfinite(lg_net[k]))
        logger.warning(
            "%s: dv/v depends on frequency (amplitude of each octave over "
            "the others, 1 = none: %s). The band value mixes them; see "
            "dvv_oct in the per-pair file, or dvv_freq_agg=octave."
            % (tag, txt))



def xr_save_dvv_agg(root, lineage, step_name, mov_stack,
                    pair_type: str, component: str, dataset):
    """Save a DVV aggregate result to a NetCDF file.

    Path layout::

        <root>/<lineage>/<step_name>/_output/<mov_stack>/dvv_<pair_type>_<component>.nc

    :param dataset: :class:`xarray.Dataset` with dim ``times`` and stat
        variables as built by :func:`aggregate_dvv_pairs`.
    """
    ms_str = "%s_%s" % (mov_stack[0], mov_stack[1])
    fn = os.path.join(root, *lineage, step_name, "_output",
                      ms_str, f"dvv_{pair_type}_{component}.nc")
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    _xr_save_and_close(dataset, fn)



def xr_get_dvv_agg(root, lineage, step_name, mov_stack,
                   pair_type: str, component: str):
    """Load a DVV aggregate result from a NetCDF file.

    :returns: :class:`xarray.Dataset` (lazy).
    :raises FileNotFoundError: if the file does not exist.
    """
    ms_str = "%s_%s" % (mov_stack[0], mov_stack[1])
    fn = os.path.join(root, *lineage, step_name, "_output",
                      ms_str, f"dvv_{pair_type}_{component}.nc")
    if not os.path.isfile(fn):
        raise FileNotFoundError(fn)
    return xr.open_dataset(fn)



def xr_save_dvv_pairs(root, lineage, step_name, mov_stack,
                      pair_type: str, component: str, dataset):
    """Save per-pair dv/v time series to a NetCDF file.

    Path layout::

        <root>/<lineage>/<step_name>/_output/<mov_stack>/dvv_pairs_<pair_type>_<component>.nc

    :param dataset: :class:`xarray.Dataset` with dims ``(pair, times)`` and
        variables ``dvv`` and ``err``, as built by :func:`aggregate_dvv_pairs`
        (wavelet: also ``dvv_oct``/``err_oct`` per octave, ``oct_gain``).
    """
    ms_str = "%s_%s" % (mov_stack[0], mov_stack[1])
    fn = os.path.join(root, *lineage, step_name, "_output",
                      ms_str, f"dvv_pairs_{pair_type}_{component}.nc")
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    _xr_save_and_close(dataset, fn)


def xr_get_dvv_pairs(root, lineage, step_name, mov_stack,
                     pair_type: str, component: str):
    """Load per-pair dv/v time series from a NetCDF file.

    :returns: :class:`xarray.Dataset` with dims ``(pair, times)`` and
        variables ``dvv`` and ``err``.
    :raises FileNotFoundError: if the file does not exist.
    """
    ms_str = "%s_%s" % (mov_stack[0], mov_stack[1])
    fn = os.path.join(root, *lineage, step_name, "_output",
                      ms_str, f"dvv_pairs_{pair_type}_{component}.nc")
    if not os.path.isfile(fn):
        raise FileNotFoundError(fn)
    return xr.open_dataset(fn)




# small-sample consistency factors of the MAD (Croux & Rousseeuw 1992)
_MAD_BN = {2: 1.196, 3: 1.495, 4: 1.363, 5: 1.206, 6: 1.200, 7: 1.140,
           8: 1.129, 9: 1.107}


def _is_yes(value):
    """True for config booleans, whether parsed (``True``) or raw ("Y")."""
    if isinstance(value, bool):
        return value
    return str(value).strip().upper() in ("Y", "YES", "TRUE", "1")


def _reconstruct_mode(params):
    """``(mode, description)`` of the rolling-reference reconstruction.

    *mode* is ``None`` (fixed reference, or ``dvv_reconstruct=N``), ``"Y"``
    or ``"deconvolve"``; *description* goes to the ``dvv_reference``
    attribute of the outputs.
    """
    try:
        rb = str(params.refstack.ref_begin).strip()
        re_ = str(params.refstack.ref_end).strip()
    except (AttributeError, KeyError):
        return None, "fixed"
    if not rb.startswith("-"):
        return None, f"fixed ({rb} to {re_})"
    v = str(params.category_layer.dvv_reconstruct).strip()
    rolling = f"rolling (rows {rb} to {re_})"
    if v.lower() == "deconvolve":
        return "deconvolve", rolling + ", reconstructed and moving stack deconvolved"
    if _is_yes(v):
        return "Y", rolling + ", reconstructed"
    return None, rolling + ", relative to the rolling reference (not reconstructed)"


class NoDvvData(ValueError):
    """No dt/t result for a dv/v aggregate (nothing to write, not an error)."""


def _random_effects_weights(dv, w):
    """1 / (err² + τ²) weights, columns = times (DerSimonian & Laird 1986).

    τ² is the variance of the pairs beyond their errors at that time, 0 when
    the errors explain the scatter.

    :param w: 1/err² (0: no value).
    """
    x = np.nan_to_num(dv)
    with np.errstate(invalid="ignore", divide="ignore"):
        sw = w.sum(axis=0)
        q = np.sum(w * (x - (w * x).sum(axis=0) / sw) ** 2, axis=0)
        n = (w > 0).sum(axis=0)
        tau2 = np.maximum((q - (n - 1)) / (sw - (w ** 2).sum(axis=0) / sw), 0.0)
        tau2 = np.where((n > 1) & np.isfinite(tau2), tau2, 0.0)
        return np.where(w > 0, 1.0 / (1.0 / w + tau2), 0.0)


def _covered(series, begin=None, end=None):
    """Values of each pair (between two dates), over those of the best covered pair."""
    n = []
    for times, dv, _ in series:
        t = np.asarray(times, dtype="datetime64[ns]")
        ok = np.isfinite(dv)
        if begin is not None:
            ok &= (t >= begin) & (t <= end)
        n.append(ok.sum())
    n = np.array(n, dtype=float)
    return n / n.max() if len(n) and n.max() > 0 else np.zeros(len(n))


def _align_late_pairs(series, covered, labels=None, unit="", min_rows=10):
    """Put the pairs that miss a part of the reference period at the level of the others.

    A dv/v curve is zero on average over the stacks its reference was made of. A
    station installed after a change has its zero after it: in the network
    mean that is a step on the day it starts. Each pair with *covered* < 0.9
    is shifted by its median difference with the mean of the other pairs, over
    the times they share (the error of the shift is not added to *err*).

    :param series: list of ``(times, dv, err)``.
    :returns: ``(series, shifts)``; NaN shift: fewer than *min_rows* common
        times, pair unchanged.
    """
    full = np.asarray(covered) >= 0.9
    shifts = np.zeros(len(series))
    if full.all() or not full.any():
        return series, shifts
    import warnings
    grid = np.array(sorted({t for times, _, _ in series for t in times}), dtype="datetime64[ns]")
    level = np.full((int(full.sum()), len(grid)), np.nan)
    for k, p in enumerate(np.flatnonzero(full)):
        times, dv, _ = series[p]
        level[k, np.searchsorted(grid, np.asarray(times, dtype="datetime64[ns]"))] = dv
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)         # no pair at that time
        level = np.nanmean(level, axis=0)
    out, common = list(series), {}
    for p in np.flatnonzero(~full):
        times, dv, err = series[p]
        diff = level[np.searchsorted(grid, np.asarray(times, dtype="datetime64[ns]"))] - dv
        diff = diff[np.isfinite(diff)]
        common[p] = len(diff)
        shifts[p] = np.median(diff) if len(diff) >= min_rows else np.nan
        if np.isfinite(shifts[p]):
            out[p] = (times, dv + shifts[p], err)
    if labels is not None:
        log = logging.getLogger("msnoise")
        moved = [f"{labels[p]} {shifts[p]:+.3g}{unit} ({common[p]} times)" for p in np.flatnonzero(~full)
                 if np.isfinite(shifts[p])]
        lost = [labels[p] for p in np.flatnonzero(np.isnan(shifts))]
        if moved:
            log.info("dv/v: %d pair(s) without data in a part of the reference period, "
                     "shifted to the level of the others: %s." % (len(moved), ", ".join(moved[:10])))
        if lost:
            log.warning("dv/v: %d pair(s) share no period with the others (fewer than %d times), "
                        "their zero is their own: %s." % (len(lost), min_rows,
                                                          ", ".join(lost[:10])))
    return out, shifts


def aggregate_dvv_pairs(root, parent_lineage, parent_step_name,
                        parent_category: str, mov_stack, component: str,
                        pair_type: str, pairs, params,
                        components=None) -> xr.Dataset:
    """Network dv/v of one ``(mov_stack, component)``.

    Read the per-pair results of the parent step (``mwcs_dtt``, ``stretching``
    or ``wavelet_dtt``), keep the pairs of *pair_type* that pass the quality
    limits, and compute the statistics across pairs at each time.

    :param parent_lineage: lineage up to the parent step.
    :param component: e.g. ``"ZZ"``, or ``"ALL"``: pool *components* (pairs
        labelled ``sta1:sta2:comp``).
    :param pair_type: ``"CC"``, ``"SC"``, ``"AC"`` or ``"ALL"``.
    :returns: Dataset with dim ``times``. :raises ValueError: no data file.
    """
    if component == "ALL":
        if not components:
            raise ValueError("component='ALL' needs the list of components")
        comps = list(components)
        # Rotated components (R/T) are linear combinations of the Z/E/N
        # ones: pooling both counts the same data twice. Keep one basis.
        rotated = [c for c in comps if set(c) & {"R", "T"}]
        base = [c for c in comps if c not in rotated]
        if rotated and base:
            logger.warning(
                "dv/v pooling over ALL components: using %s only; rotated "
                "%s are combinations of the same data (set "
                "dvv_split_components=Y to get them separately)."
                % (",".join(base), ",".join(rotated)))
            comps = base
    else:
        comps = [component]

    # All xr_get_* functions expect *lineage to already end with the step name,
    # e.g. [..., "mwcs_dtt_1"].  parent_lineage = lineage_names_upstream of the
    # DVV job, which strips the DVV step and ends with the DTT step name —
    # exactly what the getters need.  No adjustment required.
    dtt_lineage = list(parent_lineage)

    quality_min    = params.category_layer.dvv_quality_min
    do_weighted    = _is_yes(params.category_layer.dvv_weighted_mean)
    do_trimmed     = _is_yes(params.category_layer.dvv_trimmed_mean)
    trim_sigma     = params.category_layer.dvv_trim_limit
    out_percent    = _is_yes(params.category_layer.dvv_output_percent)
    percentile_str = params.category_layer.dvv_percentiles
    percentiles    = [float(p) for p in str(percentile_str).split(",") if p.strip()]

    # WCT-specific params
    if parent_category == "wavelet_dtt":
        # Empty dvv band: the band of the WCT dt/t step
        wct_freqmin = params.category_layer.dvv_freqmin
        wct_freqmax = params.category_layer.dvv_freqmax
        if wct_freqmin is None:
            wct_freqmin = float(params.wavelet_dtt.wct_dtt_freqmin)
        if wct_freqmax is None:
            wct_freqmax = float(params.wavelet_dtt.wct_dtt_freqmax)
        wct_freq_agg = str(params.category_layer.dvv_freq_agg)

    # 1. Collect per-pair 1-D time series
    pair_dvv    = []   # list of (times_array, dv_array, err_array)
    pair_labels = []   # list of "sta1:sta2" strings
    pair_coeff  = []   # stretching: Coeff of each value, else None
    pair_oct    = []   # wavelet: per-octave (dv, err), (times, n_bands)
    oct_bands   = None
    oct_ref     = None   # octave bins of the first pair
    oct_mismatch = False  # pairs on different WCT grids: no octave output

    _missing = []   # (pair/comp) without a dt/t file: reported once below
    _seen_sc = set()  # single-station ZE and EZ are one measurement
    # flow: ? each pair and component of the group
    for comp, sta1, sta2 in [(c, s1, s2) for c in comps for s1, s2 in pairs]:
        # Filter by pair_type (classified with the actual component)
        pt = _classify_pair_type(sta1, sta2, comp)
        if pair_type != "ALL" and pt != pair_type:
            continue
        if pt == "SC" and sta1 == sta2:
            _key = (sta1, frozenset(comp))
            if _key in _seen_sc:
                continue
            _seen_sc.add(_key)
        # dv/v and error columns depend on the actual pair type (AC/SC
        # default to the origin-forced m0 column, CC to m)
        # flow: Read its dv/v and error; drop values below dvv_quality_min
        dv_col, err_col, quality_col = _dvv_column_spec(
            parent_category, pt, params)

        try:
            if parent_category in ("mwcs_dtt", "stretching", "spectro"):
                # MWCS: dv/v = -dt/t; stretching: dv/v = Delta - 1 (the
                # reference is stretched, not the current CCF)
                get, var, sign, off = ((xr_get_dtt, "DTT", -1, 0)
                                       if parent_category == "mwcs_dtt"
                                       else (_xr_get_stretching, "STR", 1, -1))
                with get(root, dtt_lineage, sta1, sta2, comp, mov_stack) as ds:
                    da = ds[var]
                    coeff = (da.sel(keys="Coeff").values.astype(float)
                             if parent_category == "stretching" else None)
                    da_dv = sign * da.sel(keys=dv_col) + off
                    da_err = da.sel(keys=err_col)
                    if quality_col in da.coords["keys"].values:
                        bad = (da.sel(keys=quality_col) < quality_min).values
                        da_dv = da_dv.copy(data=np.where(bad, np.nan, da_dv.values))
                        da_err = da_err.copy(data=np.where(bad, np.nan, da_err.values))
                    da_dv, da_err = da_dv.load(), da_err.load()
            elif parent_category == "wavelet_dtt":
                coeff = None
                with xr_get_wct_dtt(root, dtt_lineage, sta1, sta2, comp, mov_stack) as ds:
                    ds = _wct_shared_errors(ds.load())
                    # per-octave dv/v (1/ERR² mean within each octave)
                    oct_bands, ob_dv, ob_err = _wct_octave_series(
                        ds, wct_freqmin, wct_freqmax, quality_min,
                        ns=_wct_ns(params))
                    if wct_freq_agg == "octave":
                        dv_, err_ = _octave_combine(ob_dv, ob_err)
                        da_dv = xr.DataArray(dv_, dims="times",
                                             coords={"times": ds["times"]})
                        da_err = da_dv.copy(data=err_)
                    else:
                        # _freq_average_wct already returns dv/v (= -dt/t)
                        da_dv, da_err = _freq_average_wct(
                            ds, wct_freqmin, wct_freqmax, quality_min,
                            wct_freq_agg, ns=_wct_ns(params))
                    da_dv, da_err = da_dv.load(), da_err.load()
                    if out_percent:
                        ob_dv, ob_err = ob_dv * 100.0, ob_err * 100.0
                    if oct_ref is None:
                        oct_ref = oct_bands
                    if (oct_ref.shape != oct_bands.shape
                            or not np.allclose(oct_ref, oct_bands)):
                        oct_mismatch = True
                    pair_oct.append((ob_dv, ob_err))
        except FileNotFoundError as e:
            logging.getLogger("msnoise").debug(f"DTT file not found: {e}")
            _missing.append(f"{sta1}:{sta2}/{comp}")
            continue
        # any other error raises: a pair silently left out biases the mean

        if out_percent:
            da_dv = da_dv * 100.0
            da_err = da_err * 100.0

        times = da_dv.coords["times"].values
        dv    = da_dv.values.astype(float)
        err   = da_err.values.astype(float)
        pair_dvv.append((times, dv, err))
        pair_coeff.append(coeff)
        pair_labels.append(f"{sta1}:{sta2}" if len(comps) == 1
                           else f"{sta1}:{sta2}:{comp}")

    if _missing:
        logging.getLogger("msnoise").info(
            f"dv/v {parent_step_name} {mov_stack} {component} {pair_type}: "
            f"{len(_missing)} pair/component(s) without dt/t results, skipped "
            f"(e.g. {', '.join(_missing[:3])}).")

    if not pair_dvv:
        raise NoDvvData(
            f"No data found for parent={parent_category} "
            f"step={parent_step_name} mov_stack={mov_stack} "
            f"component={component} pair_type={pair_type} "
            f"in folder={dtt_lineage}"
        )

    # 1b. Rolling reference: relative measurements → dv/v series
    recon_mode, recon_desc = _reconstruct_mode(params)
    pair_rel = None
    if oct_mismatch:
        logging.getLogger("msnoise").warning(
            "dv/v %s %s: the pairs have different WCT frequency grids (files "
            "from another run?); no per-octave output." % (parent_step_name,
                                                         mov_stack))
    if oct_mismatch or oct_ref is None or len(oct_ref) < 2:
        pair_oct = []   # nothing to write: skip the per-octave work
    # octave gains use the series as measured (a reconstructed series is red)
    pair_oct_meas = [(t_, ob[0]) for (t_, _, _), ob in zip(pair_dvv, pair_oct)]
    # flow: ? rolling reference and dvv_reconstruct?
    if recon_mode:
        # flow: Reconstruct each pair's dv/v series (anchor: dvv_reconstruct_anchor)
        from .dvv_reconstruct import reconstruct, parse_anchor
        b, e = params.refstack.ref_begin, params.refstack.ref_end
        smooth = float(getattr(params.category_layer,
                               "dvv_reconstruct_smooth", 0.01))
        anchor = parse_anchor(getattr(params.category_layer,
                                      "dvv_reconstruct_anchor", ""))
        robust = str(getattr(params.category_layer, "dvv_reconstruct_robust",
                             "Y")).strip().upper() not in ("N", "NO", "FALSE", "0")
        if anchor is None and len(pair_dvv) > 1:
            # one datum for all pairs: the period they all measured. Each
            # pair anchored on its own coverage adds its own constant to the
            # network mean (12 % of a step for a pair starting later)
            # (a pair with few values does not choose it: aligned below)
            spans = [(t[np.isfinite(d)].min(), t[np.isfinite(d)].max())
                     for (t, d, _), c in zip(pair_dvv, _covered(pair_dvv))
                     if np.isfinite(d).any() and c >= 0.5]
            if spans:
                a0 = max(s for s, _ in spans)
                a1 = min(e for _, e in spans)
                if a0 < a1:
                    anchor = (np.datetime64(a0, "ns"), np.datetime64(a1, "ns"))
                    logging.getLogger("msnoise").info(
                        f"dv/v reconstruction: anchored on the period common "
                        f"to all pairs, {a0} – {a1}.")
                else:
                    logging.getLogger("msnoise").warning(
                        "dv/v reconstruction: the pairs have no period in "
                        "common; each is anchored on its own series, so the "
                        "network statistics mix different constants. Set "
                        "dvv_reconstruct_anchor.")
        pair_rel, rec, rec_oct = [], [], []
        _rk = dict(smooth=smooth, anchor=anchor, mov_stack=mov_stack,
                   deconvolve=recon_mode == "deconvolve", robust=robust)
        for p, (times, dv, err) in enumerate(pair_dvv):
            o = np.argsort(times)
            times, dv, err = times[o], dv[o], err[o]
            pair_rel.append((times, dv, err))
            cf = pair_coeff[p]
            x, xe = reconstruct(times, dv, err, b, e, coeff=None if cf is None else cf[o], **_rk)
            rec.append((times, x, xe))
            if pair_oct:
                # each octave reconstructed on its own
                ob_dv, ob_err = pair_oct[p][0][o], pair_oct[p][1][o]
                xo = np.full_like(ob_dv, np.nan)
                xoe = np.full_like(ob_err, np.nan)
                for k in range(ob_dv.shape[1]):
                    if np.isfinite(ob_dv[:, k]).sum() >= 2:
                        xo[:, k], xoe[:, k] = reconstruct(
                            times, ob_dv[:, k], ob_err[:, k], b, e, **_rk)
                rec_oct.append((xo, xoe))
        pair_dvv = rec
        if pair_oct:
            pair_oct = rec_oct

    # 1c. one zero for all the pairs
    shifts = np.zeros(len(pair_dvv))
    fixed = recon_desc.startswith("fixed (")
    if _is_yes(getattr(params.category_layer, "dvv_align_pairs", "Y")) and (recon_mode or fixed):
        # flow: Late pairs: to the level of the others (dvv_align_pairs)
        if recon_mode:
            covered = np.where(_covered(pair_dvv) >= 0.5, 1.0, 0.0)
            if anchor is not None:      # no value there: zero on its own mean
                covered[_covered(pair_dvv, *anchor) == 0] = 0.0
        else:
            covered = _covered(pair_dvv, np.datetime64(pd.Timestamp(params.refstack.ref_begin), "ns"),
                               np.datetime64(pd.Timestamp(params.refstack.ref_end)
                                             + pd.Timedelta("1D"), "ns"))
        if pair_oct:
            for k in range(pair_oct[0][0].shape[1]):
                band, _ = _align_late_pairs([(t_, ob[:, k], None) for (t_, _, _), (ob, _)
                                             in zip(pair_dvv, pair_oct)], covered)
                for p, (_, d_, _) in enumerate(band):
                    pair_oct[p][0][:, k] = d_
        pair_dvv, shifts = _align_late_pairs(pair_dvv, covered, pair_labels,
                                             " %" if out_percent else "")

    # 2. Build (pairs × times) arrays on a common time axis
    all_times_sorted = np.array(sorted({t for times, _, _ in pair_dvv
                                         for t in times}),
                                dtype="datetime64[ns]")
    n_t = len(all_times_sorted)
    n_p = len(pair_dvv)

    def _to_mat(series):
        dm = np.full((n_p, n_t), np.nan)
        em = np.full((n_p, n_t), np.nan)
        for p, (times, dv, err) in enumerate(series):
            j = np.searchsorted(all_times_sorted, np.asarray(times, dtype="datetime64[ns]"))
            dm[p, j] = dv
            em[p, j] = err
        return dm, em

    dv_mat, err_mat = _to_mat(pair_dvv)

    # 3. Compute statistics across pairs at each time step
    # n_pairs: count of non-NaN pairs per time step
    n_pairs = np.sum(~np.isnan(dv_mat), axis=0).astype(float)

    import warnings as _w
    with _w.catch_warnings():
        # a time with no valid pair: NaN statistics, as intended
        _w.filterwarnings("ignore", "Mean of empty slice", RuntimeWarning)
        _w.filterwarnings("ignore", "All-NaN slice encountered", RuntimeWarning)
        mean_dv   = np.nanmean(dv_mat, axis=0)
        median_dv = np.nanmedian(dv_mat, axis=0)
    n_fin     = np.isfinite(dv_mat).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        std_dv = np.full(dv_mat.shape[1], np.nan)
        many = n_fin > 1                       # std of one pair: undefined
        if many.any():
            std_dv[many] = np.nanstd(dv_mat[:, many], axis=0, ddof=1)

    # error of the mean, if the pairs were independent (they are not when
    # they share stations, or for several components of one pair): a lower
    # bound. std is the spread of the pairs, not an error.
    with np.errstate(invalid="ignore", divide="ignore"):
        mean_err = std_dv / np.sqrt(n_fin)
    data_vars = {
        "mean":     ("times", mean_dv),
        "mean_err": ("times", mean_err),
        "std":      ("times", std_dv),
        "median":   ("times", median_dv),
        "n_pairs":  ("times", n_pairs),
    }

    # Percentiles
    # flow: Across pairs at each time: mean, std, n_pairs, percentiles
    for pct in percentiles:
        key = f"q{pct:02g}"      # q05, q2.5
        pct_vals = np.nanpercentile(dv_mat, pct, axis=0)
        data_vars[key] = ("times", pct_vals)

    # Weighted mean/std
    # flow: ? dvv_weighted_mean?
    if do_weighted:
        # a pair without a dv/v at that time has no weight (a NaN dv/v with a
        # finite error counted as 0 with full weight before)
        w_mat = np.where((err_mat > 0) & np.isfinite(dv_mat), 1.0 / err_mat**2, 0.0)
        if str(getattr(params.category_layer, "dvv_weights", "error")).strip().lower() == "random":
            w_mat = _random_effects_weights(dv_mat, w_mat)
        w_sum = np.nansum(w_mat, axis=0)
        w_sum_safe = np.where(w_sum > 0, w_sum, np.nan)
        wmean = np.nansum(w_mat * np.nan_to_num(dv_mat), axis=0) / w_sum_safe
        # flow: Weighted mean and std (weights 1/err²)
        # weighted std
        wvar  = np.nansum(w_mat * (np.nan_to_num(dv_mat) - wmean[None, :])**2,
                           axis=0) / w_sum_safe
        wstd  = np.sqrt(wvar)
        # error of the weighted mean: 1/sqrt(sum w), times the Birge ratio
        # sqrt(chi2/(n-1)) when the pairs scatter more than their errors
        # say (same independence caveat as mean_err)
        with np.errstate(invalid="ignore", divide="ignore"):
            chi2 = np.nansum(w_mat * (np.nan_to_num(dv_mat) - wmean[None, :])**2, axis=0)
            nw = (w_mat > 0).sum(axis=0)
            birge = np.sqrt(np.where(nw > 1, chi2 / np.maximum(nw - 1, 1), 1.0))
            werr = np.where(w_sum > 0, 1.0 / np.sqrt(w_sum_safe), np.nan) * np.maximum(1.0, birge)
        data_vars["weighted_mean"] = ("times", wmean)
        data_vars["weighted_mean_err"] = ("times", werr)
        data_vars["weighted_std"]  = ("times", wstd)

    # Trimmed mean/std: robust sigma-clipping around the median, with the
    # scaled median absolute deviation (1.4826·MAD ≈ σ for Gaussian data) so
    # that a single outlier can be rejected even in small networks (a
    # mean ± k·std clip can never reject anything when n ≤ k² + 1).
    # flow: ? dvv_trimmed_mean?
    if do_trimmed:
        tmean = np.full(n_t, np.nan)
        tstd  = np.full(n_t, np.nan)
        for j in range(n_t):
            col = dv_mat[:, j]
            # flow: Trimmed mean: reject pairs beyond dvv_trim_limit robust sigmas
            valid = col[~np.isnan(col)]
            if len(valid) < 2:
                tmean[j] = np.nan if len(valid) == 0 else valid[0]
                tstd[j]  = np.nan
                continue
            med = np.median(valid)
            n_v = len(valid)
            # small-sample MAD correction (Croux & Rousseeuw 1992)
            b_n = _MAD_BN.get(n_v, n_v / (n_v - 0.8))
            sigma = b_n * 1.4826 * np.median(np.abs(valid - med))
            if n_v < 5 or sigma == 0:
                # too few pairs (or a tie at the median) for a robust
                # spread: no rejection
                kept = valid
            else:
                kept = valid[np.abs(valid - med) <= trim_sigma * sigma]
            tmean[j] = np.mean(kept) if len(kept) > 0 else np.nan
            tstd[j]  = np.std(kept, ddof=1) if len(kept) > 1 else np.nan
        data_vars["trimmed_mean"] = ("times", tmean)
        data_vars["trimmed_std"]  = ("times", tstd)

    # 4. Build output Dataset
    unit = "percent" if out_percent else "fraction"
    ds_out = xr.Dataset(
        {k: xr.DataArray(v[1], dims=["times"],
                          coords={"times": all_times_sorted},
                          attrs={"units": "1" if k == "n_pairs" else unit})
         for k, v in data_vars.items()},
        attrs={
            "parent_category": parent_category,
            "parent_step":     parent_step_name,
            "pair_type":       pair_type,
            "component":       component,
            "mov_stack":       "%s_%s" % (mov_stack[0], mov_stack[1]),
            "dvv_unit":        "percent" if out_percent else "fraction",
            "dvv_reference":   recon_desc,
            # a time is the END of its moving-stack window
            # (guide: concepts_time_labels; 1.x: the first day of it)
            "time_label":      "window_end",
            "created":         str(np.datetime64("now")),
        }
    )
    # 5. Build per-pair Dataset
    pair_coords = np.array(pair_labels, dtype=str)
    ds_pairs = xr.Dataset(
        {
            "dvv": xr.DataArray(
                dv_mat, dims=["pair", "times"],
                coords={"pair": pair_coords, "times": all_times_sorted},
                attrs={"long_name": "dv/v per pair",
                       "units": "percent" if out_percent else "fraction"},
            ),
            "err": xr.DataArray(
                err_mat, dims=["pair", "times"],
                coords={"pair": pair_coords, "times": all_times_sorted},
                attrs={"long_name": "dv/v error per pair", "units": unit},
            ),
            "zero_shift": xr.DataArray(
                shifts, dims=["pair"], coords={"pair": pair_coords},
                attrs={"long_name": "added to dvv: level of the other pairs (dvv_align_pairs)"},
            ),
        },
        attrs={
            "parent_category": parent_category,
            "parent_step":     parent_step_name,
            "pair_type":       pair_type,
            "component":       component,
            "mov_stack":       "%s_%s" % (mov_stack[0], mov_stack[1]),
            "dvv_unit":        "percent" if out_percent else "fraction",
            "dvv_reference":   recon_desc,
            # a time is the END of its moving-stack window
            # (guide: concepts_time_labels; 1.x: the first day of it)
            "time_label":      "window_end",
            "created":         str(np.datetime64("now")),
        },
    )
    if pair_oct:
        _add_octaves(ds_pairs, ds_out, pair_dvv, pair_oct, pair_oct_meas,
                     oct_ref, all_times_sorted, mov_stack, pair_labels)
    if pair_rel is not None:
        rel_mat, rel_err = _to_mat(pair_rel)
        ds_pairs["dvv_relative"] = xr.DataArray(
            rel_mat, dims=["pair", "times"],
            coords={"pair": pair_coords, "times": all_times_sorted},
            attrs={"long_name": "dv/v per pair, measured against the rolling "
                                "reference (before reconstruction)",
                   "units": unit})
        ds_pairs["err_relative"] = xr.DataArray(
            rel_err, dims=["pair", "times"],
            coords={"pair": pair_coords, "times": all_times_sorted},
            attrs={"long_name": "error of dvv_relative", "units": unit})
    return ds_out, ds_pairs





def psd_ppsd_to_dataset(ppsd):
    """Convert an ObsPy PPSD object to an :class:`xarray.Dataset`.

    Returns an
    ``xr.Dataset`` with a ``PSD`` variable of dims ``(times, periods)``:
    ready to pass directly to :func:`xr_save_psd` without a DataFrame
    round-trip.

    :param ppsd: :class:`~obspy.signal.spectral_estimation.PPSD` object.
    :returns: :class:`xarray.Dataset`.
    """
    from obspy import UTCDateTime
    times = np.array([UTCDateTime(t).datetime for t in ppsd.current_times_used])
    periods = np.asarray(ppsd.period_bin_centers, dtype=float)
    data = np.asarray(ppsd._binned_psds, dtype=float)
    da = xr.DataArray(
        data,
        coords=[times, periods],
        dims=["times", "periods"],
        name="PSD",
    )
    return da.to_dataset()



def xr_save_psd(root, lineage, step_name, seed_id, day, dataset):
    """Save a daily PSD result to a NetCDF file.

    Path layout::

        <root>/<lineage>/<step_name>/_output/daily/<seed_id>/<YYYY-MM-DD>.nc

    :param dataset: :class:`xarray.Dataset` with a ``PSD`` variable and
        dims ``(times, periods)``, as built by :func:`psd_ppsd_to_dataset`.
    """
    day_str = day if isinstance(day, str) else day.strftime("%Y-%m-%d")
    fn = os.path.join(
        root, *lineage, step_name, "_output", "daily",
        seed_id, f"{day_str}.nc",
    )
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    _xr_save_and_close(dataset, fn)



def xr_load_psd(root, lineage, step_name, seed_id, day):
    """Load a daily PSD NetCDF written by :func:`xr_save_psd`.

    Only the windows starting in *day* (start rounded to 1 s) are returned:
    each window comes from one file.

    Returns
    -------
    :class:`xarray.Dataset` or None
        The stored dataset, or ``None`` if the file does not exist or holds
        no window of *day*.
    """
    import pandas as pd
    day_str = day if isinstance(day, str) else day.strftime("%Y-%m-%d")
    fn = os.path.join(
        root, *lineage, step_name, "_output", "daily",
        seed_id, f"{day_str}.nc",
    )
    if not os.path.isfile(fn):
        return None
    ds = xr.open_dataset(fn)
    if "times" not in ds.dims:
        return ds
    t = pd.DatetimeIndex(ds["times"].values).round("1s")
    d0 = pd.Timestamp(day_str)
    inside = (t >= d0) & (t < d0 + pd.Timedelta("1D"))
    if not inside.any():
        ds.close()
        return None
    return ds if inside.all() else ds.isel(times=np.flatnonzero(inside))


def amplitude_path(root, step_name, kind, seed_id, day):
    """``<root>/<step_name>/_output/<kind>/<seed_id>/<YYYY-MM-DD>.nc``.

    *kind*: ``envelope`` or ``distribution``.
    """
    if kind not in ("envelope", "distribution"):
        raise ValueError(f"kind must be envelope or distribution, not {kind!r}")
    day_str = day if isinstance(day, str) else day.strftime("%Y-%m-%d")
    return os.path.join(root, step_name, "_output", kind, seed_id, f"{day_str}.nc")


def xr_save_amplitude(root, step_name, kind, seed_id, day, dataset):
    """Save one channel-day of the amplitude step (see :func:`amplitude_path`)."""
    fn = amplitude_path(root, step_name, kind, seed_id, day)
    os.makedirs(os.path.dirname(fn), exist_ok=True)
    _xr_save_and_close(dataset, fn)


def xr_save_rms(root, lineage, step_name, seed_id, ds, days=None):
    """Save PSD RMS results, one NetCDF per station-channel and day.

    Path: ``<root>/<lineage>/<step_name>/_output/<seed_id>/<YYYY-MM-DD>.nc``.
    Each window goes to the UTC day of its time; a day file is replaced
    whole (one writer per station-day: no file shared between workers).

    :param ds: :class:`xarray.Dataset` with a ``RMS`` variable and dims
        ``(times, bands)`` (from :func:`~msnoise.core.signal.psd_df_rms`).
    :param days: write only these days (``YYYY-MM-DD``); None: every day in *ds*.
    """
    import pandas as pd
    base = os.path.join(root, *lineage, step_name, "_output", seed_id)
    os.makedirs(base, exist_ok=True)
    keys = np.asarray(pd.DatetimeIndex(ds["times"].values).strftime("%Y-%m-%d"))
    want = None if days is None else {str(d)[:10] for d in days}
    for day in sorted(set(keys)):
        if want is not None and day not in want:
            continue
        _xr_save_and_close(ds.isel(times=np.flatnonzero(keys == day)),
                           os.path.join(base, f"{day}.nc"))


def xr_load_rms(root, lineage, step_name, seed_id):
    """Load the PSD RMS of a station-channel (all its day files, in time order).

    Returns
    -------
    :class:`xarray.Dataset` or None
        The stored dataset, or ``None`` if there is no file.
    """
    import glob
    base = os.path.join(root, *lineage, step_name, "_output", seed_id)
    files = sorted(glob.glob(os.path.join(base, "????-??-??.nc")))
    if not files:
        return None
    ds = xr.concat([xr.load_dataset(f) for f in files], dim="times")
    return ds.sortby("times")
