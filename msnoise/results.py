"""Read computed results: :class:`MSNoiseResult` (guide: :ref:`msnoise_result`)."""

from __future__ import annotations

import logging
import glob
import os
import warnings

import numpy as np

# Step prefix registry, derived from the workflow order.

def _get_step_prefixes():
    from .core.workflow import get_workflow_order
    return get_workflow_order()

_PREFIX_TO_KWARG = {p: p for p in _get_step_prefixes()}

logger = logging.getLogger(__name__)


def _step_prefix(step_name: str) -> str:
    """Return the category prefix of a step name, e.g. 'mwcs_dtt_1' -> 'mwcs_dtt'."""
    for prefix in sorted(_get_step_prefixes(), key=len, reverse=True):
        if step_name.startswith(prefix + "_"):
            return prefix
    raise ValueError(f"Cannot determine category prefix for step name {step_name!r}")


# Dynamic method gating

# Registry: method_name -> required category (str) or frozenset of alternatives
_METHOD_CATEGORIES: dict = {}


def _lineage_method(category):
    """Decorator: register a method as requiring *category* in the lineage.

    Pass a list to mean "any of these categories satisfies the requirement"
    (used for get_dvv which serves three DVV step types).
    """
    required = frozenset(category) if isinstance(category, list) else category

    def decorator(fn):
        _METHOD_CATEGORIES[fn.__name__] = required
        return fn

    return decorator


def _category_present(required, present: frozenset) -> bool:
    """Return True if *required* is satisfied by the *present* category set."""
    if isinstance(required, frozenset):
        return bool(required & present)
    return required in present


# MSNoiseResult

class MSNoiseResult:
    """A resolved branch of the workflow and its data.

    Branch: :attr:`lineage_names`, e.g. ``['preprocess_1', 'cc_1', 'filter_1',
    'stack_1', 'refstack_1']``. Only the ``get_*`` methods of the steps in the
    lineage exist (others raise ``AttributeError`` and are hidden from
    ``dir()``).

    Build with :meth:`from_ids`, :meth:`from_names` or :meth:`list` (or
    :class:`~msnoise.project.MSNoiseProject` without a database). Attributes: ``lineage_names``, ``category`` (last
    step), ``params`` (merged :class:`~msnoise.params.MSNoiseParams`),
    ``output_folder``.
    """

    def __init__(self, db, lineage_names: list, _params=None):
        self._db = db  # None without a database (project archives)
        self.lineage_names: list = list(lineage_names)
        if _params is not None:
            self.params = _params
        else:
            from .core.workflow import resolve_lineage_params
            _, _, self.params = resolve_lineage_params(db, lineage_names)
        self.output_folder: str = self.params.global_.output_folder
        self.category: str = _step_prefix(lineage_names[-1]) if lineage_names else ""
        self._present_categories: frozenset = frozenset(
            _step_prefix(n) for n in lineage_names
        )

    # constructors

    @classmethod
    def from_names(cls, db, names: list) -> "MSNoiseResult":
        """Build from an explicit list of step-name strings."""
        return cls(db, names)

    @classmethod
    def from_ids(cls, db, preprocess=None, cc=None, psd=None, psd_rms=None,
                 filter=None, stack=None, refstack=None, mwcs=None,
                 mwcs_dtt=None, mwcs_dtt_dvv=None, stretching=None,
                 stretching_dvv=None, wavelet=None, wavelet_dtt=None,
                 wavelet_dtt_dvv=None, amplitude=None, spectro=None,
                 spectro_dvv=None) -> "MSNoiseResult":
        """Build from integer configset IDs in canonical workflow order."""
        kwargs = dict(preprocess=preprocess, cc=cc, psd=psd, psd_rms=psd_rms,
                      amplitude=amplitude,
                      filter=filter, stack=stack, refstack=refstack, mwcs=mwcs,
                      mwcs_dtt=mwcs_dtt, mwcs_dtt_dvv=mwcs_dtt_dvv,
                      stretching=stretching, stretching_dvv=stretching_dvv,
                      wavelet=wavelet, wavelet_dtt=wavelet_dtt,
                      wavelet_dtt_dvv=wavelet_dtt_dvv, spectro=spectro,
                      spectro_dvv=spectro_dvv)
        parts = [f"{p}_{v}" for p in _get_step_prefixes() if (v := kwargs.get(p)) is not None]
        if not parts:
            raise ValueError("At least one step ID must be provided.")
        return cls(db, parts)

    @classmethod
    def list(cls, db, category: str) -> list:
        """Return all done MSNoiseResult objects for a step category.

        ``cc`` and ``filter``: the CC outputs are stored per frequency band,
        so one result per (cc lineage, filter_N) is returned, with the filter
        in the lineage (ready for :meth:`get_ccf_raw`).
        """
        from .core.workflow import (get_done_lineages_for_category,
                                    get_workflow_links, get_workflow_steps)
        if category in ("cc", "filter"):
            steps = {s.step_id: s for s in get_workflow_steps(db)}
            children = {}
            for lnk in get_workflow_links(db):
                children.setdefault(lnk.from_step_id, []).append(lnk.to_step_id)
            by_name = {s.step_name: s for s in steps.values()}
            results = []
            for names in get_done_lineages_for_category(db, "cc"):
                cc = by_name.get(names[-1])
                if cc is None:
                    continue
                for sid in sorted(children.get(cc.step_id, [])):
                    st = steps.get(sid)
                    if st is not None and st.category == "filter":
                        results.append(cls(db, names + [st.step_name]))
            return results
        return [cls(db, names)
                for names in get_done_lineages_for_category(db, category)]

    # dynamic gating

    def __dir__(self) -> list:
        base = super().__dir__()
        return [
            name for name in base
            if name not in _METHOD_CATEGORIES
            or _category_present(_METHOD_CATEGORIES[name], self._present_categories)
        ]

    def __getattribute__(self, name: str):
        """Gate registered methods whose required category is absent from the lineage.

        Must use __getattribute__ (not __getattr__) because the get_* methods
        ARE defined on the class: __getattr__ is only the fallback for missing
        attributes and would never be called for them.
        """
        if name in _METHOD_CATEGORIES:
            present = object.__getattribute__(self, "_present_categories")
            required = _METHOD_CATEGORIES[name]
            if not _category_present(required, present):
                req_str = (" or ".join(sorted(required))
                           if isinstance(required, frozenset) else repr(required))
                present_str = ", ".join(sorted(present)) or "(none)"
                raise AttributeError(
                    f"{name!r} requires category {req_str} in the lineage, "
                    f"but this result only covers: {present_str}. "
                    f"Use .branches() to navigate to a downstream step."
                )
        return object.__getattribute__(self, name)

    # navigation

    def _station_map(self) -> dict:
        """Return ``{'NET.STA': AttribDict}`` parsed from project.yaml.

        Used by :meth:`get_distance` in DB-free
        archive mode.  Result is cached on the instance after first call.
        """
        if hasattr(self, "_cached_station_map"):
            return self._cached_station_map
        import yaml
        from pathlib import Path
        from obspy.core.util.attribdict import AttribDict

        # project.yaml sits next to the output folder in an archive
        # (<project>/project.yaml, <project>/OUTPUT/...)
        candidates = [Path(self.output_folder) / "project.yaml",
                      Path(self.output_folder).parent / "project.yaml"]
        yaml_path = next((c for c in candidates if c.exists()), None)
        if yaml_path is None:
            raise FileNotFoundError(
                f"project.yaml not found in {self.output_folder} or its parent. "
                "Cannot resolve station coordinates without a DB."
            )
        with open(yaml_path, encoding="utf-8") as fh:
            doc = yaml.safe_load(fh)
        self._cached_station_map = {
            f"{s['net']}.{s['sta']}": AttribDict(s)
            for s in doc.get("stations", [])
        }
        return self._cached_station_map

    def get_distance(self, pair: str) -> float:
        """Return interstation distance in km for *pair*.

        Works with a live DB (via :attr:`_db`) or in DB-free archive mode
        (reads station coordinates from ``project.yaml``).

        :param pair: ``"NET.STA.LOC:NET.STA.LOC"`` formatted pair string.
        :returns: Distance in kilometres.
        """
        from msnoise.core.stations import get_interstation_distance

        sta1_id, sta2_id = pair.split(":")
        n1, s1 = sta1_id.split(".")[:2]
        n2, s2 = sta2_id.split(".")[:2]

        if self._db is not None:
            from msnoise.api import get_station
            st1 = get_station(self._db, n1, s1)
            st2 = get_station(self._db, n2, s2)
        else:
            smap = self._station_map()
            key1, key2 = f"{n1}.{s1}", f"{n2}.{s2}"
            if key1 not in smap:
                raise KeyError(f"Station {key1!r} not found in project.yaml")
            if key2 not in smap:
                raise KeyError(f"Station {key2!r} not found in project.yaml")
            st1, st2 = smap[key1], smap[key2]

        coords = getattr(st1, "coordinates", "DEG")
        return get_interstation_distance(st1, st2, coordinates=coords)

    def _pair_geometry(self, pair: str):
        """``(distance_km, azimuth_1to2, azimuth_2to1)`` of *pair* (DB or archive)."""
        from msnoise.core.stations import get_azimuth, get_interstation_distance

        sta1_id, sta2_id = pair.split(":")
        n1, s1 = sta1_id.split(".")[:2]
        n2, s2 = sta2_id.split(".")[:2]
        if self._db is not None:
            from msnoise.api import get_station
            st1 = get_station(self._db, n1, s1)
            st2 = get_station(self._db, n2, s2)
        else:
            smap = self._station_map()
            st1, st2 = smap[f"{n1}.{s1}"], smap[f"{n2}.{s2}"]
        coords = getattr(st1, "coordinates", "DEG")
        return (get_interstation_distance(st1, st2, coordinates=coords),
                get_azimuth(st1, st2, coordinates=coords) % 360.0,
                get_azimuth(st2, st1, coordinates=coords) % 360.0)

    def _station_altitude(self, station):
        """Altitude (m) of *station* (``NET.STA[.LOC]``) from the DB, or None."""
        n, st = station.split(".")[:2]
        try:
            if self._db is not None:
                from msnoise.api import get_station
                return float(get_station(self._db, n, st).altitude)
            return float(self._station_map()[f"{n}.{st}"].altitude)
        except Exception:  # noqa: BLE001
            return None

    @_lineage_method("stack")
    def get_clock(self, components=None, mov_stack=("10D", "1D"), fmin=0.1, fmax=0.3,
                  vmin=1.0, vmax=4.5, min_lag=10.0, mode="lapse", reference=None,
                  stations=None, min_coh=0.0, jump_threshold=None, iterations=2,
                  reference_qc=True, reference_max_drift=1e-4, jumps=None):
        """Station clock errors from the moving stacks (OBS, free-running clocks).

        Per pair and component, measures the shift common to the causal and
        acausal sides (:mod:`msnoise.core.clock`) in the window of group
        velocities [*vmin*, *vmax*] km/s (at least *min_lag* s), then inverts
        all pairs for station clock errors.

        :param mode: ``"lapse"`` (each stack against the reference stack, or
            the mean of all stacks when there is no refstack: clock changes
            only; any component) or ``"symmetry"`` (causal against
            time-reversed acausal: absolute, needs symmetric illumination on
            average; only ZZ, HH, EE, NN, RR, TT are used, the others are not
            even functions of the lag).
        :param reference: stations held at zero (GPS-timed land stations),
            ``"NET.STA.LOC"`` or ``"NET.STA"``; none: mean-zero solution.
        :param components: component pairs to use.  Default: every computed
            pair except those involving pressure (H, G, F): hydrophones are
            often faulty and their phase near the low-frequency corner
            drifts (RHUM-RUM: dead hydrophones biased drifts by up to 1 s).
            Give them explicitly after checking them with
            :func:`msnoise.core.obs_clean.pressure_coherence`.
        :param stations: restrict to pairs between these stations.
        :param reference_qc: free each reference in turn
            (:func:`msnoise.core.clock.check_references`) and drop those that
            drift more than *reference_max_drift* (s/day); the result lists
            the check under ``reference_qc``.
        :param jump_threshold: s, for jump detection in the per-station fit
            (on the stacks; prefer :meth:`get_clock_jumps` on daily
            correlations, then pass its jumps as *jumps*).
        :param jumps: ``{station: [times]}`` known jumps: the fit is split
            there and the epochs whose stack straddles a jump are dropped.
        :param iterations: ``"lapse"`` without refstack: the reference (mean
            stack) is rebuilt after aligning the stacks with the clock model
            of the previous iteration, so that a drift does not blur it
            (Hable et al. 2018 iterate the same way).
        :returns: dict ``obs`` (one row per pair, component and time),
            ``delta`` and ``sigma`` (clock error per epoch and station, s),
            ``fit`` (per station: drift s/day, offset s, jumps, residual std),
            ``reference`` (references used) and ``reference_qc``.
        """
        import pandas as pd
        from .core import clock as ck
        from .core.workflow import get_t_axis

        taxis = np.asarray(get_t_axis(self.params))
        fs = float(self.params.cc.cc_sampling_rate)
        comps = ([components] if isinstance(components, str) else components)
        if mode == "symmetry":
            # only same-type pairs have an even Green's function (ZZ, HH,
            # EE, NN, RR, TT); Z-horizontal and Z-pressure pairs are not
            # symmetric even without clock errors.
            sym = {"ZZ", "HH", "GG", "FF", "EE", "NN", "RR", "TT"}
            comps = [c for c in (comps or sorted(sym)) if c in sym]
        data = self.get_ccf(mov_stack=mov_stack)
        items = []
        for (pair, comp, ms), da in data.items():
            if comps is not None and comp not in comps:
                continue
            if comps is None and any(ch in "HGF" for ch in comp):
                continue
            s1, s2 = pair.split(":")
            if s1 == s2 or (stations is not None and not (_in(s1, stations) and _in(s2, stations))):
                continue
            dist = self.get_distance(pair)
            tmin = max(min_lag, dist / vmax)
            tmax = min(taxis.max() * 0.95, max(dist / vmin, tmin + 4.0 / fmin))
            if tmax <= tmin:
                continue
            df = da.to_pandas() if hasattr(da, "to_pandas") else da
            ref0 = None
            if mode == "lapse" and "refstack" in self._present_categories:
                try:
                    ref0 = np.asarray(self.get_ref(pair=pair, components=comp))
                except Exception:  # noqa: BLE001
                    ref0 = None
            items.append((pair, comp, s1, s2, dist, tmin, tmax, df, ref0))
        if not items:
            raise ValueError("no stack found for get_clock (check components, mov_stack)")
        allsta = sorted({it[2] for it in items} | {it[3] for it in items})
        ref_ids = [s for s in allsta if reference and _in(s, reference)]
        delta = None
        nit = max(1, int(iterations)) if mode == "lapse" else 1
        for it_ in range(nit):
            rows = []
            for pair, comp, s1, s2, dist, tmin, tmax, df, ref0 in items:
                if mode == "lapse":
                    ref = ref0
                    if ref is None or ref.shape != taxis.shape:
                        arr = df.values
                        if delta is not None:
                            # align the stacks with the current clock model
                            # before averaging them into the reference
                            dd = (delta[s2] - delta[s1]).reindex(df.index).fillna(0.0).values
                            arr = np.array([_shift_line(line, -d, fs) for line, d in zip(arr, dd)])
                        ref = np.nanmean(arr, axis=0)
                    sh = ck.pair_shifts(df, ref, taxis, fs, fmin, fmax, tmin, tmax, "lapse")
                else:
                    sh = ck.pair_shifts(df, None, taxis, fs, fmin, fmax, tmin, tmax, "symmetry")
                sh = sh.reset_index().rename(columns={sh.index.name or "index": "time"})
                sh["sta1"], sh["sta2"], sh["comp"], sh["dist"] = s1, s2, comp, dist
                rows.append(sh)
            obs = pd.concat(rows, ignore_index=True)
            if it_ == 0 and reference_qc and len(ref_ids) >= 2:
                ref_qc = ck.check_references(obs, ref_ids, allsta,
                                             max_drift=reference_max_drift, min_coh=min_coh)
                bad = [r_ for r_ in ref_ids if not ref_qc.loc[r_, "ok"]]
                if bad and len(bad) < len(ref_ids):
                    logger.warning(f"get_clock: reference(s) {bad} drift against the "
                                   f"others; treated as unknowns")
                    ref_ids = [r_ for r_ in ref_ids if r_ not in bad]
            delta, sigma = ck.invert_epochs(obs, allsta, reference=ref_ids, min_coh=min_coh)
        fits = {s_: _fit_clock_series(delta[s_], sigma[s_], mov_stack, jump_threshold, jumps)
                for s_ in allsta if s_ not in ref_ids}
        fit = pd.DataFrame(fits).T
        return {"obs": obs, "delta": delta, "sigma": sigma, "fit": fit,
                "reference": ref_ids,
                "reference_qc": locals().get("ref_qc")}

    @_lineage_method("stack")
    def get_clock_jumps(self, station, components=("ZZ", "1Z", "2Z", "Z1", "Z2"),
                        fmin=0.05, fmax=0.3, vmin=1.0, vmax=4.5, min_lag=10.0,
                        threshold=0.3, max_lag=3.0, min_side=5, min_cc=0.2,
                        window="velocity", ref_period=None):
        """Clock jumps of one station from the daily correlations.

        Each daily correlation of every pair with *station* is compared with
        the mean of all days by the lag of the time-domain cross-correlation
        maximum (:func:`msnoise.core.clock.lag_td`, robust to large shifts and
        to waveform changes); the daily median over pairs and components is
        searched for steps (:func:`msnoise.core.clock.detect_steps`).  On
        RHUM-RUM this located a 1.10 s jump of RR07 to the day, which 10-day
        stacks measured as 0.55 s a week late.

        Needs ``keep_days`` in the CC step.

        :param window: ``"velocity"``: the lags of group velocities
            [*vmin*, *vmax*] on both sides; ``"full"``: the whole correlation.
            Jumps larger than the window (GPS failures of land stations reach
            minutes: +145 s on MAID, RHUM-RUM) are only found with ``"full"``
            and *max_lag* of that size (smaller than ``cc.maxlag``).
        :param ref_period: ``(start, end)`` of the days averaged into the
            reference; default: all days (a large jump mixes two states).
        :returns: dict ``daily`` (DataFrame, one column per pair/component,
            s, sign: change of *station*'s clock), ``median`` (Series) and
            ``jumps`` (list of ``(day, size)``).
        """
        import glob as _glob
        import os
        import pandas as pd
        from .core import clock as ck
        from .core.workflow import get_t_axis

        taxis = np.asarray(get_t_axis(self.params))
        fs = float(self.params.cc.cc_sampling_rate)
        cc_idx = next(i for i, n in enumerate(self.lineage_names) if n.startswith("cc_"))
        base = os.path.join(self.output_folder, *self.lineage_names[:cc_idx + 2],
                            "_output", "daily")
        cols = {}
        for comp in components:
            for pdir in sorted(_glob.glob(os.path.join(base, comp, "*"))):
                s1, s2 = os.path.basename(pdir).split("_", 1)
                if not (_in(s1, [station]) or _in(s2, [station])) or s1 == s2:
                    continue
                pair = f"{s1}:{s2}"
                days = self.get_ccf_raw(pair=pair, components=comp, kind="daily")
                if not days:
                    continue
                df = pd.DataFrame({pd.Timestamp(k): np.asarray(v).ravel()
                                   for k, v in days.items()}).T.sort_index()
                df = df.dropna()
                if len(df) < 2 * min_side:
                    continue
                dist = self.get_distance(pair)
                tmin = max(min_lag, dist / vmax)
                tmax = min(taxis.max() * 0.95, max(dist / vmin, tmin + 4.0 / fmin))
                w = ((np.abs(taxis) >= tmin) & (np.abs(taxis) <= tmax)
                     if window == "velocity" else None)
                band = lambda x: ck._bandpass(x, fs, fmin, fmax)  # noqa: E731
                rdf = df if ref_period is None else df.loc[ref_period[0]:ref_period[1]]
                if not len(rdf):
                    continue
                ref = band(rdf.values.mean(axis=0))
                sign = 1.0 if _in(s2, [station]) else -1.0
                lags = {}
                for t, line in df.iterrows():
                    lag, cc = ck.lag_td(band(line.values), ref, fs, max_lag=max_lag, window=w)
                    if np.isfinite(lag) and cc >= min_cc:
                        lags[t] = sign * lag
                if lags:
                    cols[f"{pair}/{comp}"] = pd.Series(lags)
        if not cols:
            raise ValueError(f"no daily correlations found for {station} (keep_days?)")
        daily = pd.DataFrame(cols).sort_index()
        med = daily.median(axis=1)
        return {"daily": daily, "median": med,
                "jumps": ck.detect_steps(med, threshold, min_side=min_side)}

    @_lineage_method("mwcs_dtt")
    def get_clock_mwcs(self, components=None, mov_stack=None, reference=None,
                       stations=None, max_err=None, reference_qc=True,
                       reference_max_drift=1e-4, jump_threshold=None, jumps=None):
        """Station clock errors from the intercept of the MWCS dt/t fit.

        :mod:`msnoise.s06_compute_mwcs_dtt` fits :math:`\\delta t = a + m\\,t`
        over the lags of both sides. A clock error moves the whole
        correlation, so it is the same delay at every lag: the intercept
        :math:`a` of pair *ij* is :math:`\\Delta_{ij} = \\delta_j - \\delta_i`
        minus its value in the reference stack; a velocity change goes into
        the slope. The intercepts of all pairs and components are inverted
        per epoch for station clock errors (:func:`msnoise.core.clock.invert_epochs`)
        with the reference check of :meth:`get_clock`. Clock errors thus come
        with any dv/v run, at no extra cost.

        The intercept is relative to the reference stack, and source changes
        that shift the coda also enter it: check the result against
        :meth:`get_clock` (time-lapse on the direct waves) when it matters.

        :param components: component pairs (default: all but pressure).
        :param mov_stack: ``(window, step)``; default: the first one found.
        :param reference: stations held at zero (GPS-timed land stations).
        :param max_err: drop intercepts with an error ``ea`` above this (s).
        :returns: as :meth:`get_clock`.
        """
        import pandas as pd
        from .core import clock as ck
        data = self.get_mwcs_dtt(mov_stack=mov_stack)
        if mov_stack is None and data:
            ms0 = sorted({k[2] for k in data})[0]
            data = {k: v for k, v in data.items() if k[2] == ms0}
            mov_stack = ms0
        rows = []
        comps = [components] if isinstance(components, str) else components
        for (pair, comp, ms), ds in data.items():
            if comps is not None and comp not in comps:
                continue
            if comps is None and any(ch in "HGF" for ch in comp):
                continue
            s1, s2 = pair.split(":")
            if s1 == s2 or (stations is not None and not (_in(s1, stations) and _in(s2, stations))):
                continue
            da = ds["DTT"] if hasattr(ds, "data_vars") else ds
            df = da.to_pandas()
            sh = pd.DataFrame({"time": df.index, "shift": df["a"].values,
                               "err": df["ea"].values})
            if max_err is not None:
                sh = sh[sh["err"] <= max_err]
            sh["sta1"], sh["sta2"], sh["comp"] = s1, s2, comp
            rows.append(sh)
        if not rows:
            raise ValueError("no MWCS dt/t result found for get_clock_mwcs")
        obs = pd.concat(rows, ignore_index=True).dropna(subset=["shift", "err"])
        allsta = sorted(set(obs.sta1) | set(obs.sta2))
        ref_ids = [s for s in allsta if reference and _in(s, reference)]
        ref_qc = None
        if reference_qc and len(ref_ids) >= 2:
            ref_qc = ck.check_references(obs, ref_ids, allsta, max_drift=reference_max_drift)
            bad = [r_ for r_ in ref_ids if not ref_qc.loc[r_, "ok"]]
            if bad and len(bad) < len(ref_ids):
                logger.warning(f"get_clock_mwcs: reference(s) {bad} drift against the "
                               f"others; treated as unknowns")
                ref_ids = [r_ for r_ in ref_ids if r_ not in bad]
        delta, sigma = ck.invert_epochs(obs, allsta, reference=ref_ids)
        fits = {s_: _fit_clock_series(delta[s_], sigma[s_], mov_stack, jump_threshold, jumps)
                for s_ in allsta if s_ not in ref_ids}
        return {"obs": obs, "delta": delta, "sigma": sigma, "fit": pd.DataFrame(fits).T,
                "reference": ref_ids, "reference_qc": ref_qc}

    @_lineage_method("stack")
    def get_orientation(self, station, mov_stack=("30D", "1D"), fmin=None, fmax=None,
                        vmin=2.0, vmax=5.0, h1="1", h2="2", min_rrz=0.5, min_snr=3.0,
                        nboot=500, prograde=False):
        """Azimuth of a station's horizontal channel *h1* from noise.

        Zha et al. (2013), :mod:`msnoise.core.orientation`.

        Needs the stacks of ``ZZ`` and of *h1*/*h2* against the partners'
        Z (``1Z, 2Z`` when the station is first in the pair, ``Z1, Z2`` when
        it is second).  Every pair and moving-stack window gives one
        estimate; they are combined with a weighted circular mean.

        :param fmin, fmax: band (Hz).  Default:
            :func:`msnoise.core.orientation.default_band` for the station's
            depth (negative altitude), where the fundamental mode is
            retrograde: 0.05–0.15 Hz on land, 0.05–0.08 Hz at 4.5 km.
        :param prograde: assume prograde particle motion in the band (the
            deep-water microseism band; combine with a retrograde-band
            estimate through :func:`msnoise.core.orientation.resolve_180`).
        :returns: dict ``theta`` (azimuth of *h1*, degrees from North),
            ``ci95``, ``R``, ``n``, ``handedness`` and ``estimates`` (one row
            per partner and window).
        """
        import pandas as pd
        from .core.orientation import pair_orientation, orient_station
        from .core.workflow import get_t_axis

        taxis = np.asarray(get_t_axis(self.params))
        fs = float(self.params.cc.cc_sampling_rate)
        if fmin is None or fmax is None:
            from .core.orientation import default_band
            alt = self._station_altitude(station)
            dfmin, dfmax = default_band(-alt if alt is not None and alt < 0 else None)
            fmin = dfmin if fmin is None else fmin
            fmax = dfmax if fmax is None else fmax
        data = self.get_ccf(mov_stack=mov_stack)
        pairs = {k[0] for k in data if _in(k[0].split(":")[0], [station])
                 or _in(k[0].split(":")[1], [station])}
        rows = []
        for pair in sorted(pairs):
            s1, s2 = pair.split(":")
            first = _in(s1, [station])
            if s1 == s2:
                continue
            k1 = (pair, (h1 + "Z") if first else ("Z" + h1))
            k2 = (pair, (h2 + "Z") if first else ("Z" + h2))
            kz = (pair, "ZZ")
            ms = tuple(mov_stack)
            try:
                x = data[k1 + (ms,)].to_pandas()
                y = data[k2 + (ms,)].to_pandas()
                z = data[kz + (ms,)].to_pandas()
            except KeyError:
                continue
            dist, az12, az21 = self._pair_geometry(pair)
            az = az12 if first else az21
            other = s2 if first else s1
            for t in x.index.intersection(y.index).intersection(z.index):
                a, b, c = x.loc[t].values, y.loc[t].values, z.loc[t].values
                if not (np.all(np.isfinite(a)) and np.all(np.isfinite(b)) and np.all(np.isfinite(c))):
                    continue
                if not first:
                    a, b, c = a[::-1], b[::-1], c[::-1]
                r = pair_orientation(a, b, c, taxis, fs, fmin, fmax, dist, vmin, vmax, az,
                                     prograde=prograde)
                rl = pair_orientation(a, b, c, taxis, fs, fmin, fmax, dist, vmin, vmax, az,
                                      left_handed=True, prograde=prograde)
                r.update(partner=other, time=t, dist=dist, azimuth=az,
                         theta_left=rl["theta"], rrz_left=rl["rrz"])
                rows.append(r)
        est = pd.DataFrame(rows)
        if est.empty:
            raise ValueError(f"no {h1}Z/{h2}Z/ZZ stacks found for {station}")
        res = orient_station(est, min_rrz=min_rrz, min_snr=min_snr, nboot=nboot)
        res["estimates"] = est
        res["band"] = (fmin, fmax)
        return res

    def branches(self, include_empty: bool = False) -> list:
        """Return downstream MSNoiseResult objects one step below this lineage.

        Without a database (``_db is None``) the DAG topology is taken
        from :func:`~msnoise.core.workflow.get_workflow_chains` and child
        directories are checked for the presence of an ``_output`` subdirectory
        to confirm they were actually computed.
        """
        if self._db is None:
            return self._branches_from_folders(include_empty=include_empty)

        from .msnoise_table_def import declare_tables
        schema = declare_tables()
        Job = schema.Job
        WorkflowStep = schema.WorkflowStep
        WorkflowLink = schema.WorkflowLink

        terminal_step = (
            self._db.query(WorkflowStep)
            .filter(WorkflowStep.step_name == self.lineage_names[-1])
            .first()
        )
        if terminal_step is None:
            return []

        links = (
            self._db.query(WorkflowLink)
            .filter(WorkflowLink.from_step_id == terminal_step.step_id)
            .filter(WorkflowLink.is_active.is_(True))
            .all()
        )
        # When branching from a refstack result to mwcs/stretching/wavelet, the
        # actual job lineage encodes both parents: …/stack_N/refstack_M/dvv_step.
        # (lineage convention A1 — refstack and stack are siblings, both children
        # of filter, but the mwcs lineage string contains both to distinguish
        # which stack CCFs were used alongside which reference.)
        # We look up the sibling stack step(s) via WorkflowLinks from the same
        # filter parent, then enumerate all (stack_N, dvv_step) combinations.
        terminal_cat = terminal_step.category
        _dvv_cats = {"mwcs", "stretching", "wavelet", "spectro"}

        results = []
        for link in links:
            child_step = (
                self._db.query(WorkflowStep)
                .filter(WorkflowStep.step_id == link.to_step_id)
                .first()
            )
            if child_step is None:
                continue

            # Build candidate lineage(s) for this child step.
            if terminal_cat == "refstack" and child_step.category in _dvv_cats:
                # Find sibling stack steps: shared filter parent → stack children.
                # The filter step is the parent of refstack in the new topology.
                filter_parent_ids = (
                    self._db.query(WorkflowLink.from_step_id)
                    .filter(WorkflowLink.to_step_id == terminal_step.step_id)
                    .filter(WorkflowLink.is_active.is_(True))
                    .all()
                )
                sibling_stack_names = []
                for (fp_id,) in filter_parent_ids:
                    fp_step = self._db.query(WorkflowStep).filter(
                        WorkflowStep.step_id == fp_id).first()
                    if (fp_step and fp_step.category == "filter"
                            and fp_step.step_name in self.lineage_names):
                        # Stack steps linked from this filter
                        stk_links = (
                            self._db.query(WorkflowLink)
                            .filter(WorkflowLink.from_step_id == fp_id)
                            .filter(WorkflowLink.is_active.is_(True))
                            .all()
                        )
                        for sl in stk_links:
                            s = self._db.query(WorkflowStep).filter(
                                WorkflowStep.step_id == sl.to_step_id).first()
                            # paired with this reference: stack_N → refstack_M
                            if (s and s.category == "stack"
                                    and (s.step_id,) in filter_parent_ids
                                    and s.step_name not in sibling_stack_names):
                                sibling_stack_names.append(s.step_name)

                if not sibling_stack_names:
                    # Fallback: no stack sibling found, use direct lineage
                    candidate_lineages = [self.lineage_names + [child_step.step_name]]
                else:
                    # One branch per stack_N sibling
                    candidate_lineages = []
                    filter_prefix = self.lineage_names[:-1]  # strip refstack_M
                    for stk_name in sibling_stack_names:
                        candidate_lineages.append(
                            filter_prefix + [stk_name,
                                             terminal_step.step_name,
                                             child_step.step_name]
                        )
            else:
                candidate_lineages = [self.lineage_names + [child_step.step_name]]

            from .core.workflow import get_link_scopes, lineage_allowed
            _scopes = get_link_scopes(self._db)
            candidate_lineages = [c for c in candidate_lineages
                                  if lineage_allowed(c, _scopes)]
            for child_names in candidate_lineages:
                if not include_empty:
                    from .msnoise_table_def import Lineage as _Lineage
                    from sqlalchemy.orm import aliased as _aliased
                    _lin_alias = _aliased(_Lineage)
                    _lin_str = "/".join(child_names)
                    has_done = (
                        self._db.query(Job.ref)
                        .filter(Job.step_id == child_step.step_id)
                        .join(_lin_alias, Job.lineage_id == _lin_alias.lineage_id)
                        .filter(_lin_alias.lineage_str == _lin_str)
                        .filter(Job.flag == "D")
                        .first()
                    )
                    if has_done is None:
                        continue
                results.append(MSNoiseResult(self._db, child_names))
        return results

    def _branches_from_folders(self, include_empty: bool = False) -> list:
        """Discover child MSNoiseResult objects via folder scan (no DB).

        Uses :func:`~msnoise.core.workflow.get_workflow_chains` for DAG
        topology, then checks whether each expected child directory contains
        an ``_output`` subdirectory to confirm it was actually computed.
        """
        import os
        from .core.workflow import get_workflow_chains

        chains = get_workflow_chains()
        terminal_cat = self.category
        next_cats = chains.get(terminal_cat, {}).get("next_steps", [])
        if not next_cats:
            return []

        # Infer set number from the terminal step name, e.g. "refstack_1" → "1".
        # All steps in a single exported lineage share the same set number, so
        # this is reliable for bundles.  For mixed-set lineages the folder
        # existence check is the safety net.
        terminal_name = self.lineage_names[-1]
        set_num = terminal_name.rsplit("_", 1)[-1]

        results = []
        for child_cat in next_cats:
            child_step_name = f"{child_cat}_{set_num}"
            child_names = self.lineage_names + [child_step_name]
            child_dir = os.path.join(self.output_folder, *child_names)

            # Fallback: if the inferred name doesn't exist, glob for any
            # matching category directory (handles mixed set numbers).
            if not os.path.isdir(child_dir):
                import glob as _glob
                pattern = os.path.join(
                    self.output_folder, *self.lineage_names,
                    f"{child_cat}_*",
                )
                matches = sorted(
                    d for d in _glob.glob(pattern) if os.path.isdir(d)
                )
                if not matches:
                    if include_empty:
                        # Emit a placeholder with the inferred name
                        pass
                    else:
                        continue
                else:
                    child_dir = matches[0]
                    child_step_name = os.path.basename(child_dir)
                    child_names = self.lineage_names + [child_step_name]

            child_output = os.path.join(child_dir, "_output")
            if not include_empty and not os.path.isdir(child_output):
                continue

            child = MSNoiseResult.__new__(MSNoiseResult)
            child._db = None
            child._bundle_root = getattr(self, "_bundle_root", self.output_folder)
            child._tmpdir = getattr(self, "_tmpdir", None)
            child.lineage_names = child_names
            factory = getattr(self, "_params_factory", None)
            child._params_factory = factory
            # project folders: the child's own layer; bundles: shared params
            child.params = factory(child_names) if factory else self.params
            child.output_folder = self.output_folder
            child.category = child_cat
            child._present_categories = frozenset(
                _step_prefix(n) for n in child_names
            )
            results.append(child)
        return results

    def __repr__(self) -> str:
        valid = [m for m in sorted(_METHOD_CATEGORIES) if m in dir(self)]
        return (
            f"MSNoiseResult(category={self.category!r}, "
            f"lineage={'/'.join(self.lineage_names)!r}, "
            f"available_methods={valid})"
        )

    # internal helpers

    def _lineage_upstream_of(self, category: str) -> list:
        result = []
        for name in self.lineage_names:
            if _step_prefix(name) == category:
                break
            result.append(name)
        return result

    def _lineage_through(self, category: str) -> list:
        result = []
        for name in self.lineage_names:
            result.append(name)
            if _step_prefix(name) == category:
                break
        return result

    def _step_name_for(self, category: str) -> str:
        for name in self.lineage_names:
            if _step_prefix(name) == category:
                return name
        raise ValueError(f"No '{category}' step in lineage.")

    def _skip_unreadable(self, fpath, exc, lineage, pair=None, day=None):
        """Warn about an unreadable file and flag its jobs Failed.

        The jobs of step ``lineage[-1]`` that wrote *fpath*, so ``msnoise
        reset`` re-runs them.
        """
        n = 0
        if self._db is not None:
            from .msnoise_table_def import Job, Lineage
            q = (self._db.query(Job.ref)
                 .join(Lineage, Job.lineage_id == Lineage.lineage_id)
                 .filter(Job.jobtype == lineage[-1],
                         Lineage.lineage_str == "/".join(lineage)))
            if pair is not None:
                q = q.filter(Job.pair == pair)
            if day is not None:
                q = q.filter(Job.day == day)
            refs = [r for (r,) in q]
            if refs:
                n = (self._db.query(Job).filter(Job.ref.in_(refs))
                     .update({Job.flag: "F"}, synchronize_session=False))
                self._db.commit()
        logger.warning("Skipped unreadable %s (%s: %s); %d job(s) flagged "
                       "Failed", fpath, type(exc).__name__, exc, n)

    def _discover(self, path_pattern: str) -> list:
        return sorted(set(glob.glob(path_pattern)))

    def _load_pair_comp_movstack(self, root, lineage, loader_fn,
                                  pair, components, mov_stack):
        """Generic discovery+load for (root, lineage, sta1, sta2, comp, ms) loaders."""
        base = os.path.join(root, *lineage, "_output")
        results = {}
        mov_stacks = (
            ["%s_%s" % (mov_stack[0], mov_stack[1])] if mov_stack is not None
            else [os.path.basename(p)
                  for p in self._discover(os.path.join(base, "*"))
                  if os.path.isdir(p)]
        )
        for ms_str in mov_stacks:
            ms_tuple = tuple(ms_str.split("_", 1))
            comp_list = (
                [components] if components is not None
                else [os.path.basename(p)
                      for p in self._discover(os.path.join(base, ms_str, "*"))
                      if os.path.isdir(p)]
            )
            for comp in comp_list:
                nc_dir = os.path.join(base, ms_str, comp)
                files = (
                    self._discover(os.path.join(nc_dir, f"{pair.split(':')[0]}_{pair.split(':')[1]}.nc"))
                    if pair is not None
                    else self._discover(os.path.join(nc_dir, "*.nc"))
                )
                for fpath in files:
                    fname = os.path.splitext(os.path.basename(fpath))[0]
                    sta1, sta2 = fname.split("_", 1)
                    pair_key = f"{sta1}:{sta2}"
                    try:
                        data = loader_fn(root, lineage, sta1, sta2, comp, ms_tuple)
                        results[(pair_key, comp, ms_tuple)] = data
                    except Exception as e:  # noqa: BLE001 (logged)
                        self._skip_unreadable(fpath, e, lineage, pair_key)
        if pair is not None and components is not None:
            return {k[2]: v for k, v in results.items()}
        if pair is not None and mov_stack is not None:
            return {k[1]: v for k, v in results.items()}
        if components is not None and mov_stack is not None:
            return {k[0]: v for k, v in results.items()}
        return results

    # load methods (gated by @_lineage_method)

    @_lineage_method("stack")
    def get_ccf(self, pair=None, components=None, mov_stack=None):
        """Load CCFs from the stack step. Requires 'stack' in lineage.

        Times are the **end** of each moving-stack window (a 1-day stack of
        day D is labelled D + 1 at 00:00), as the dv/v outputs; the
        ``time_label`` attribute says so.

        :returns: :class:`xarray.DataArray` (single pair/comp/ms) or dict of
            DataArrays keyed by ``(pair, comp, mov_stack)``.
        """
        from .core.io import xr_get_ccf
        from .core.workflow import get_t_axis

        lineage = self._lineage_through("stack")
        taxis = get_t_axis(self.params)
        root = self.output_folder

        if pair is not None and components is not None and mov_stack is not None:
            sta1, sta2 = pair.split(":")
            return _label_stack(xr_get_ccf(root, lineage, sta1, sta2, components, mov_stack,
                                           taxis), mov_stack)

        base = os.path.join(root, *lineage, "_output")
        results = {}
        mov_stacks = (
            ["%s_%s" % (mov_stack[0], mov_stack[1])] if mov_stack is not None
            else [os.path.basename(p)
                  for p in self._discover(os.path.join(base, "*")) if os.path.isdir(p)]
        )
        comps = [components] if components is not None else None
        for ms_str in mov_stacks:
            ms_tuple = tuple(ms_str.split("_", 1))
            comp_list = (comps if comps is not None
                         else [os.path.basename(p)
                               for p in self._discover(os.path.join(base, ms_str, "*"))
                               if os.path.isdir(p)])
            for comp in comp_list:
                nc_dir = os.path.join(base, ms_str, comp)
                files = (
                    self._discover(os.path.join(nc_dir, f"{pair.split(':')[0]}_{pair.split(':')[1]}.nc"))
                    if pair is not None
                    else self._discover(os.path.join(nc_dir, "*.nc"))
                )
                for fpath in files:
                    fname = os.path.splitext(os.path.basename(fpath))[0]
                    sta1, sta2 = fname.split("_", 1)
                    pair_key = f"{sta1}:{sta2}"
                    try:
                        results[(pair_key, comp, ms_tuple)] = _label_stack(xr_get_ccf(
                            root, lineage, sta1, sta2, comp, ms_tuple, taxis), ms_tuple)
                    except Exception as e:  # noqa: BLE001 (logged)
                        self._skip_unreadable(fpath, e, lineage, pair_key)
        if pair is not None and components is not None and mov_stack is None:
            return {k[2]: v for k, v in results.items()}
        return results

    @_lineage_method("stack")
    def locate(self, components="ZZ", mov_stack=None, velocity=None, **kw):
        """Locate sources window by window from this branch's moving stacks.

        Experimental (2-D, surface sources). Reads :meth:`get_ccf` of one
        component and moving stack, the station coordinates and the filter
        band, then calls :func:`msnoise.core.srcloc.locate_ccfs` (all keyword
        arguments are passed on: ``mode``, ``kind``, ``band``, ``halfwidth``,
        ``dx``, ``extent``, ``vscan``, ``times``, ...).

        :param mov_stack: ``(window, step)``; default: the first configured.
        :param velocity: m/s, unless *vscan* or *tt* is given.
        :returns: :class:`xarray.Dataset` (see ``locate_ccfs``).
        """
        from .core.srcloc import locate_ccfs
        mov_stack = tuple(mov_stack or self.params.stack.mov_stack[0])
        raw = self.get_ccf(components=components, mov_stack=mov_stack)
        ccfs = {k[0]: v for k, v in raw.items() if k[1] == components}
        if not ccfs:
            raise ValueError(f"no {components} CCFs for mov_stack {mov_stack}")
        names = {".".join(s.split(".")[:2]) for k in ccfs for s in k.split(":")}
        stations = {}
        for n in sorted(names):
            net, sta = n.split(".")
            try:
                if self._db is not None:
                    from msnoise.api import get_station
                    st = get_station(self._db, net, sta)
                else:
                    st = self._station_map()[n]
            except Exception:  # noqa: BLE001
                continue
            stations[n] = (float(st.X), float(st.Y),
                           float(getattr(st, "altitude", 0.0) or 0.0),
                           getattr(st, "coordinates", "DEG") or "DEG")
        f = self.params.filter
        ds = locate_ccfs(ccfs, stations, float(self.params.cc.cc_sampling_rate),
                         velocity=velocity,
                         parent_band=(float(f.freqmin), float(f.freqmax)), **kw)
        ds.attrs.update(components=components, mov_stack="_".join(mov_stack),
                        lineage="/".join(self.lineage_names),
                        time_label="window_end")
        return ds

    @_lineage_method("cc")
    def get_ccf_raw(self, pair=None, components=None, date=None, kind="all"):
        """CCFs of the CC step before stacking.

        Needs ``cc`` in the lineage, e.g. ``from_ids(db, preprocess=1, cc=1,
        filter=1)``.

        :param pair: ``"NET.STA.LOC:NET.STA.LOC"``; ``None``: all.
        :param components: e.g. ``"ZZ"``; ``None``: all.
        :param date: ``"YYYY-MM-DD"``; ``None``: all.
        :param kind: ``"all"``: per-window CCFs ``(times, taxis)``;
            ``"daily"``: daily stacks (with a ``times`` coordinate).
        :returns: a DataArray when *pair*, *components* and *date* are given,
            else a dict keyed by the unspecified ones.
        :raises ValueError: no ``cc`` or filter step in the lineage.
        """
        import os
        import glob as _glob

        import pandas as _pd
        from .core.io import xr_get_ccf_all, xr_get_ccf_daily

        # derive cc_lineage and filter_step
        cc_idx = next(
            (i for i, n in enumerate(self.lineage_names) if n.startswith("cc_")),
            None,
        )
        if cc_idx is None:
            raise ValueError("No 'cc_*' step found in lineage_names.")
        cc_lineage = self.lineage_names[: cc_idx + 1]   # e.g. ['preprocess_1', 'cc_1']
        if cc_idx + 1 >= len(self.lineage_names):
            raise ValueError(
                "No filter step found after cc_* in lineage_names. "
                "CC outputs are stored under the filter step name; "
                "initialise with at least filter=1."
            )
        filter_step = self.lineage_names[cc_idx + 1]    # e.g. 'filter_1'

        root = self.output_folder
        loader = xr_get_ccf_all if kind == "all" else xr_get_ccf_daily

        # fast path: fully specified
        if pair is not None and components is not None and date is not None:
            sta1, sta2 = pair.split(":")
            return loader(root, cc_lineage, filter_step, sta1, sta2, components, date)

        # discovery
        from .core.io import tile_blocks, tile_inventory
        _base = os.path.join(root, *cc_lineage, filter_step, "_output")
        _B = tile_blocks(_base)
        results = {}
        if _B is not None:     # cc.output_layout = tile
            for comp, pk, day in tile_inventory(_base, kind, _B, components, pair, date):
                s1, s2 = pk.split(":")
                da = loader(root, cc_lineage, filter_step, s1, s2, comp, day)
                if kind == "daily":
                    da = da.expand_dims({"times": [_pd.Timestamp(day)]})
                results[(pk, comp, day)] = da
        kind_dir = os.path.join(root, *cc_lineage, filter_step, "_output", kind)
        comp_list = [] if _B is not None else (
            [components] if components is not None
            else [os.path.basename(p)
                  for p in sorted(_glob.glob(os.path.join(kind_dir, "*")))
                  if os.path.isdir(p)]
        )

        for comp in comp_list:
            if pair is not None:
                sta1_raw, sta2_raw = pair.split(":")
                pair_dirs = [os.path.join(kind_dir, comp, f"{sta1_raw}_{sta2_raw}")]
            else:
                pair_dirs = sorted(
                    p for p in _glob.glob(os.path.join(kind_dir, comp, "*"))
                    if os.path.isdir(p)
                )

            for pair_dir in pair_dirs:
                if not os.path.isdir(pair_dir):
                    continue
                dir_name = os.path.basename(pair_dir)
                sta1, sta2 = dir_name.split("_", 1)
                pair_key = f"{sta1}:{sta2}"

                date_files = (
                    [os.path.join(pair_dir, f"{date}.nc")]
                    if date is not None
                    else sorted(_glob.glob(os.path.join(pair_dir, "*.nc")))
                )

                for fpath in date_files:
                    if not os.path.isfile(fpath):
                        continue
                    date_str = os.path.splitext(os.path.basename(fpath))[0]
                    try:
                        da = loader(root, cc_lineage, filter_step,
                                    sta1, sta2, comp, date_str)
                        if kind == "daily":
                            # Expand so callers can xr.concat along times
                            da = da.expand_dims(
                                {"times": [_pd.Timestamp(date_str)]}
                            )
                        results[(pair_key, comp, date_str)] = da
                    except Exception as e:  # noqa: BLE001 (logged)
                        self._skip_unreadable(fpath, e, cc_lineage, pair_key,
                                              date_str)

        # collapse fixed dimensions
        if pair is not None and components is not None:
            # Only date varies → {date_str: DataArray}
            return {k[2]: v for k, v in results.items()}
        if pair is not None and date is not None:
            # Only comp varies → {comp: DataArray}
            return {k[1]: v for k, v in results.items()}
        if components is not None and date is not None:
            # Only pair varies → {pair_key: DataArray}
            return {k[0]: v for k, v in results.items()}
        return results

    @_lineage_method("refstack")
    def get_ref(self, pair=None, components=None):
        """Load reference stacks. Requires 'refstack' in lineage.

        :returns: :class:`xarray.DataArray` (single pair/comp) or dict of
            DataArrays keyed by ``(pair, comp)``.
        """
        from .core.io import xr_get_ref
        from .core.workflow import get_t_axis

        from .core.workflow import _strip_stack_from_lineage
        # the REF is written under …/filter_N/refstack_M (no stack_N),
        # even when the lineage reads …/stack_N/refstack_M
        lineage = _strip_stack_from_lineage(self._lineage_through("refstack"))
        taxis = get_t_axis(self.params)
        root = self.output_folder

        if pair is not None and components is not None:
            sta1, sta2 = pair.split(":")
            return xr_get_ref(root, lineage, sta1, sta2, components, taxis)

        base = os.path.join(root, *lineage, "_output", "REF")
        results = {}
        comp_list = (
            [components] if components is not None
            else [os.path.basename(p)
                  for p in self._discover(os.path.join(base, "*")) if os.path.isdir(p)]
        )
        for comp in comp_list:
            nc_dir = os.path.join(base, comp)
            files = (
                self._discover(os.path.join(nc_dir, f"{pair.replace(':','_')}.nc"))
                if pair is not None
                else self._discover(os.path.join(nc_dir, "*.nc"))
            )
            for fpath in files:
                fname = os.path.splitext(os.path.basename(fpath))[0]
                sta1, sta2 = fname.split("_", 1)
                try:
                    results[(f"{sta1}:{sta2}", comp)] = xr_get_ref(
                        root, lineage, sta1, sta2, comp, taxis)
                except Exception as e:  # noqa: BLE001 (logged)
                    self._skip_unreadable(fpath, e, lineage, f"{sta1}:{sta2}")
        if pair is not None:
            return {k[1]: v for k, v in results.items()}
        return results

    @_lineage_method("mwcs")
    def get_mwcs(self, pair=None, components=None, mov_stack=None):
        """Load MWCS results. Requires 'mwcs' in lineage.

        :returns: :class:`xarray.Dataset` or dict of Datasets.
        """
        from .core.io import xr_get_mwcs
        lineage = self._lineage_through("mwcs")
        root = self.output_folder
        if pair is not None and components is not None and mov_stack is not None:
            sta1, sta2 = pair.split(":")
            return xr_get_mwcs(root, lineage, sta1, sta2, components, mov_stack)
        return self._load_pair_comp_movstack(root, lineage, xr_get_mwcs,
                                              pair, components, mov_stack)

    @_lineage_method("mwcs_dtt")
    def get_mwcs_dtt(self, pair=None, components=None, mov_stack=None):
        """Load MWCS-DTT results. Requires 'mwcs_dtt' in lineage.

        :returns: :class:`xarray.Dataset` or dict of Datasets.
        """
        from .core.io import xr_get_dtt
        lineage = self._lineage_through("mwcs_dtt")
        root = self.output_folder
        if pair is not None and components is not None and mov_stack is not None:
            sta1, sta2 = pair.split(":")
            return xr_get_dtt(root, lineage, sta1, sta2, components, mov_stack)
        return self._load_pair_comp_movstack(root, lineage, xr_get_dtt,
                                              pair, components, mov_stack)

    @_lineage_method("spectro")
    def get_spectro(self, pair=None, components=None, mov_stack=None):
        """Load spectroscopy (df/f) results. Requires 'spectro' in lineage.

        Same layout as :meth:`get_stretching`: ``STR (times, keys)``, keys
        ``Delta`` (1 + df/f), ``Coeff``, ``Error``.

        :returns: :class:`xarray.Dataset` or dict of Datasets.
        """
        from .core.io import _xr_get_stretching
        lineage = self._lineage_through("spectro")
        root = self.output_folder
        if pair is not None and components is not None and mov_stack is not None:
            sta1, sta2 = pair.split(":")
            return _xr_get_stretching(root, lineage, sta1, sta2, components, mov_stack)
        return self._load_pair_comp_movstack(root, lineage, _xr_get_stretching,
                                              pair, components, mov_stack)

    @_lineage_method("stretching")
    def get_stretching(self, pair=None, components=None, mov_stack=None):
        """Load stretching results. Requires 'stretching' in lineage.

        :returns: :class:`xarray.Dataset` or dict of Datasets.
        """
        from .core.io import _xr_get_stretching
        lineage = self._lineage_through("stretching")
        root = self.output_folder
        if pair is not None and components is not None and mov_stack is not None:
            sta1, sta2 = pair.split(":")
            return _xr_get_stretching(root, lineage, sta1, sta2, components, mov_stack)
        return self._load_pair_comp_movstack(root, lineage, _xr_get_stretching,
                                              pair, components, mov_stack)

    @_lineage_method(["mwcs_dtt_dvv", "stretching_dvv", "wavelet_dtt_dvv", "spectro_dvv"])
    def get_dvv(self, pair_type=None, components=None, mov_stack=None):
        """Load DVV aggregate results. Requires a DVV step in lineage.

        :param pair_type: ``"CC"``, ``"SC"``, ``"AC"`` (``dvv_split_pair_type
            = Y``, the default) or ``"ALL"`` (not split); ``None``: every
            pair type present.
        :returns: :class:`xarray.Dataset` when *pair_type*, *components* and
            *mov_stack* are all given; else a dict of Datasets keyed by
            ``(pair_type, comp, mov_stack)`` minus the arguments given.
        """
        return self._load_dvv("dvv", pair_type, components, mov_stack)

    @_lineage_method(["mwcs_dtt_dvv", "stretching_dvv", "wavelet_dtt_dvv", "spectro_dvv"])
    def get_dvv_pairs(self, pair_type=None, components=None, mov_stack=None,
                      pairs=None, stations=None):
        """dv/v of every pair in the aggregate.

        Dataset ``(pair, times)`` with ``dvv`` and ``err``: per-pair checks and
        selection. Same arguments as :meth:`get_dvv`; ``None`` where the pairs
        file does not exist. Wavelet bands of two octaves or more also hold
        per-octave variables with a ``fband`` dimension (``dvv_oct``,
        ``oct_gain`` …, see :mod:`~msnoise.s07_compute_dvv`): select
        ``ds[["dvv", "err"]]`` before :meth:`to_dataframe`.

        :param pairs: keep these pairs only: ``"JRC2:TOW2"``,
            ``"CI.JRC2.--:CI.TOW2.--"``, ``("JRC2", "TOW2")`` or a list of
            them; a station is ``STA``, ``NET.STA`` or ``NET.STA.LOC``; the
            order of the two stations does not matter.
        :param stations: keep the pairs with one of these stations (same
            forms), e.g. ``stations="TOW2"`` or ``["TOW2", "CLC"]``.

        Example::

            ds = r.get_dvv_pairs("CC", "ZZ", ("1D", "1D"))
            good = ds["dvv"].where(ds["err"] < 0.01).mean("pair")
            near = r.get_dvv_pairs("CC", "ZZ", ("1D", "1D"), stations="TOW2")

        One pair, as a ``times`` Dataset: :meth:`get_dvv_pair`.
        """
        out = self._get_dvv_pairs(pair_type, components, mov_stack)
        if pairs is None and stations is None:
            return out
        if isinstance(out, dict):
            return {k: select_pairs(v, pairs, stations) for k, v in out.items()}
        return None if out is None else select_pairs(out, pairs, stations)

    @_lineage_method(["mwcs_dtt_dvv", "stretching_dvv", "wavelet_dtt_dvv", "spectro_dvv"])
    def get_dvv_pair(self, pair, components, mov_stack, pair_type=None):
        """dv/v of one pair: Dataset ``(times)`` with ``dvv`` and ``err``.

        :param pair: ``"JRC2:TOW2"``, ``"CI.JRC2.--:CI.TOW2.--"`` or
            ``("JRC2", "TOW2")`` (see :meth:`get_dvv_pairs`).
        :param pair_type: ``"CC"``, ``"SC"`` or ``"AC"``; default: ``CC`` for
            two stations, else ``AC`` when the two components are the same
            letter (``"ZZ"``) and ``SC`` otherwise.
        :raises KeyError: if the pair is not in the file (the message lists
            the pairs that are).

        Example::

            s = r.get_dvv_pair("JRC2:TOW2", "ZZ", ("1D", "1D"))
            s["dvv"].plot()
        """
        a, b = _pair_parts(pair)
        if pair_type is None:
            sta = lambda x: x.split(".")[1] if "." in x else x  # noqa: E731
            pair_type = ("CC" if sta(a) != sta(b) else
                         "AC" if components[0] == components[1] else "SC")
        ds = self._get_dvv_pairs(pair_type, components, mov_stack)
        if ds is None:
            raise KeyError(f"No {pair_type} {components} dv/v pairs file for mov_stack {mov_stack}")
        sel = select_pairs(ds, pair)
        if sel.sizes["pair"] != 1:
            raise KeyError(f"{pair!r} matches {sel.sizes['pair']} pairs; "
                           f"available: {[str(p) for p in ds['pair'].values]}")
        return sel.isel(pair=0)

    def _get_dvv_pairs(self, pair_type=None, components=None, mov_stack=None):
        return self._load_dvv("dvv_pairs", pair_type, components, mov_stack, missing_ok=True)

    def _load_dvv(self, kind, pair_type, components, mov_stack, missing_ok=False):
        """``dvv_<pt>_<comp>.nc`` (*kind* ``"dvv"``) or ``dvv_pairs_…`` files.

        One Dataset when the three keys are given (``None`` if missing and
        *missing_ok*); else a dict keyed by the keys not given.
        """
        from .core.io import xr_get_dvv_agg, xr_get_dvv_pairs
        load = xr_get_dvv_agg if kind == "dvv" else xr_get_dvv_pairs
        lineage = self._lineage_upstream_of(self.category)
        step_name = self._step_name_for(self.category)
        root = self.output_folder
        if pair_type is not None and components is not None and mov_stack is not None:
            try:
                return load(root, lineage, step_name, mov_stack, pair_type, components)
            except FileNotFoundError:
                if missing_ok:
                    return None
                raise
        base = os.path.join(root, *lineage, step_name, "_output")
        ms_dirs = ([os.path.join(base, "%s_%s" % tuple(mov_stack))] if mov_stack is not None
                   else [p for p in self._discover(os.path.join(base, "*")) if os.path.isdir(p)])
        results = {}
        for ms_dir in ms_dirs:
            ms_tuple = tuple(os.path.basename(ms_dir).split("_", 1))
            pattern = f"{kind}_{pair_type or '*'}_{components or '*'}.nc"
            for nc_file in self._discover(os.path.join(ms_dir, pattern)):
                rest = os.path.splitext(os.path.basename(nc_file))[0][len(kind) + 1:]
                parts = rest.split("_", 1)
                if len(parts) < 2 or (kind == "dvv" and parts[0] == "pairs"):
                    continue
                pt, comp = parts
                try:
                    results[(pt, comp, ms_tuple)] = load(root, lineage, step_name,
                                                         ms_tuple, pt, comp)
                except Exception as e:  # noqa: BLE001 (logged)
                    self._skip_unreadable(nc_file, e, lineage + [step_name])
        if components is not None and mov_stack is not None:
            return {k[0]: v for k, v in results.items()}
        if components is not None:
            return {(k[0], k[2]): v for k, v in results.items()}
        if mov_stack is not None:
            return {(k[0], k[1]): v for k, v in results.items()}
        return results

    @_lineage_method("wavelet")
    def get_wct(self, pair=None, components=None, mov_stack=None):
        """Load WCT results. Requires 'wavelet' in lineage.

        :returns: :class:`xarray.Dataset` or dict of Datasets.
        """
        from .core.io import xr_load_wct
        lineage = self._lineage_through("wavelet")
        root = self.output_folder
        if pair is not None and components is not None and mov_stack is not None:
            sta1, sta2 = pair.split(":")
            return xr_load_wct(root, lineage, sta1, sta2, components, mov_stack)
        return self._load_pair_comp_movstack(root, lineage, xr_load_wct,
                                              pair, components, mov_stack)

    @_lineage_method("wavelet_dtt")
    def get_wct_dtt(self, pair=None, components=None, mov_stack=None):
        """Load WCT dt/t results. Requires 'wavelet_dtt' in lineage.

        :returns: :class:`xarray.Dataset` or dict of Datasets.
        """
        from .core.io import xr_get_wct_dtt
        lineage = self._lineage_through("wavelet_dtt")
        root = self.output_folder
        if pair is not None and components is not None and mov_stack is not None:
            sta1, sta2 = pair.split(":")
            return xr_get_wct_dtt(root, lineage, sta1, sta2, components, mov_stack)
        return self._load_pair_comp_movstack(root, lineage, xr_get_wct_dtt,
                                              pair, components, mov_stack)

    @_lineage_method("psd")
    def get_psd(self, seed_id=None, day=None):
        """Load PSD results. Requires 'psd' in lineage.

        :returns: :class:`xarray.Dataset` or dict of Datasets keyed by
            ``(seed_id, day)``.
        """
        from .core.io import xr_load_psd
        seed_id = _channel_id(seed_id)
        step_name = self._step_name_for("psd")
        lineage   = self._lineage_upstream_of("psd")
        root      = self.output_folder
        if seed_id is not None and day is not None:
            return xr_load_psd(root, lineage, step_name, seed_id, day)
        base = os.path.join(root, *lineage, step_name, "_output", "daily")
        results = {}
        seed_ids = (
            [seed_id] if seed_id is not None
            else [os.path.basename(p)
                  for p in self._discover(os.path.join(base, "*")) if os.path.isdir(p)]
        )
        for sid in seed_ids:
            day_files = (
                self._discover(os.path.join(base, sid, f"{day}.nc"))
                if day is not None
                else self._discover(os.path.join(base, sid, "*.nc"))
            )
            for fpath in day_files:
                day_key = os.path.splitext(os.path.basename(fpath))[0]
                r = xr_load_psd(root, lineage, step_name, sid, day_key)
                if r is not None:
                    results[(sid, day_key)] = r
        if seed_id is not None:
            return {k[1]: v for k, v in results.items()}
        return results

    def _load_amplitude(self, kind, seed_id, start, end, band):
        import xarray as xr
        seed_id = _channel_id(seed_id)
        step_name = self._step_name_for("amplitude")
        lineage = self._lineage_upstream_of("amplitude")
        base = os.path.join(self.output_folder, *lineage, step_name, "_output", kind)
        sids = ([seed_id] if seed_id is not None else
                sorted(os.path.basename(p) for p in glob.glob(os.path.join(base, "*"))
                       if os.path.isdir(p)))
        s0 = str(start)[:10] if start is not None else None
        e0 = str(end)[:10] if end is not None else None
        out = {}
        for sid in sids:
            files = sorted(f for f in glob.glob(os.path.join(base, sid, "*.nc"))
                           if (s0 is None or os.path.basename(f)[:10] >= s0)
                           and (e0 is None or os.path.basename(f)[:10] <= e0))
            if not files:
                continue
            dss = [xr.load_dataset(f) for f in files]
            ds = xr.concat(dss, dim="times", combine_attrs="drop_conflicts") if len(dss) > 1 else dss[0]
            if band is not None:
                ds = ds.sel(band=band if isinstance(band, str) else f"{band[0]:g}-{band[1]:g}")
            out[sid] = ds
        if seed_id is not None:
            return out.get(seed_id)
        return out

    @_lineage_method("amplitude")
    def get_envelope(self, seed_id=None, start=None, end=None, band=None):
        """Band envelopes (``ENV(band, times)``). Requires 'amplitude' in lineage.

        :param seed_id: ``NET.STA.LOC.CHA``; None: all, as a dict by seed id.
        :param start, end: first and last day (``YYYY-MM-DD``, inclusive).
        :param band: label (``"1-5"``) or ``(fmin, fmax)``: select one band.
        :returns: :class:`xarray.Dataset` (days concatenated), or dict of them;
            None if no file.
        """
        return self._load_amplitude("envelope", seed_id, start, end, band)

    @_lineage_method("amplitude")
    def get_amplitude_stats(self, seed_id=None, start=None, end=None, band=None):
        """Amplitude distributions and noise classes per window. Requires 'amplitude' in lineage.

        Variables I68, I95, I99, I100, sigma2, sigma3, pf, P84STD, SI68, SI95
        and ``noise_class`` (int8, see :data:`msnoise.core.amplitude.CLASS_NAMES`).
        Arguments as :meth:`get_envelope`.
        """
        return self._load_amplitude("distribution", seed_id, start, end, band)

    def _env_band(self, seed_id, band, start, end, window, agg):
        """ENV of one band, aggregated in *window* blocks (labels: block start)."""
        ds = self.get_envelope(seed_id, start, end, band)
        if ds is None:
            return None
        da = ds["ENV"]
        if window is not None:
            if agg not in ("mean", "median", "max"):
                raise ValueError(f"agg must be mean, median or max, not {agg!r}")
            r = da.resample(times=window, label="left", closed="left")
            da = getattr(r, agg)(skipna=True, keep_attrs=True)
        return da

    @_lineage_method("amplitude")
    def get_rsam(self, seed_id, band, start=None, end=None, window="10min", agg="mean"):
        """RSAM: envelope of one band averaged in windows (after Endo & Murray 1991).

        The mean envelope is π/2 (1.57) times the mean absolute amplitude of
        observatory RSAM, for a sine as for Gaussian noise.

        :param band: label (``"1-5"``) or ``(fmin, fmax)`` of ``amp_envelope_bands``.
        :param window: pandas offset (``"1min"``, ``"10min"``, ``"1h"``); None:
            the stored envelope (``1/amp_envelope_rate`` s).
        :param agg: ``mean`` (RSAM), ``median`` (robust to spikes) or ``max``.
        :returns: :class:`xarray.DataArray` (``times``: window start), or None.
        """
        da = self._env_band(seed_id, band, start, end, window, agg)
        if da is not None:
            da.name = "RSAM"
        return da

    @_lineage_method("amplitude")
    def get_ssam(self, seed_id, start=None, end=None, window="10min", agg="mean"):
        """SSAM: envelopes of all bands averaged in windows (several-band RSAM).

        Arguments as :meth:`get_rsam`. :returns: :class:`xarray.DataArray`
        ``(band, times)``, or None.
        """
        da = self._env_band(seed_id, None, start, end, window, agg)
        if da is not None:
            da.name = "SSAM"
        return da

    @_lineage_method(["amplitude", "psd_rms"])
    def get_dsar(self, seed_id, band_lo="4.5-8", band_hi="8-16", start=None, end=None,
                 window="10min", agg="mean"):
        """DSAR: low-band over high-band amplitude per window (Caudron et al. 2019).

        Envelopes aggregated per *window* (*agg*), then their ratio; the paper
        then takes daily medians: ``.resample(times="1D").median()``. Caudron
        et al. use displacement: set ``amp_envelope_integrate = Y`` (and
        ``amp_remove_response = Y`` for metres); otherwise the ratio is on
        velocity (or counts).

        From ``psd_rms``: ratio of the band RMS of each PSD window (set
        ``psd_rms_type = DISP``; the response is divided out of the PSD).
        For Gaussian noise the RMS and the mean absolute amplitude differ by
        the same factor in both bands, so the ratio is the same; transients
        weigh more in the RMS. *window* = None keeps the PSD windows.

        :returns: :class:`xarray.DataArray`, or None.
        """
        if "psd_rms" in self._present_categories:
            if "amplitude" in self._present_categories:
                logger.info("get_dsar: from psd_rms (the lineage also has amplitude "
                            "envelopes)")
            lo = self._rms_band(seed_id, band_lo, start, end, window, agg)
            hi = self._rms_band(seed_id, band_hi, start, end, window, agg)
            unit = lo.attrs.get("rms_unit") if lo is not None else None
            disp = unit == "m"
        else:
            lo = self._env_band(seed_id, band_lo, start, end, window, agg)
            hi = self._env_band(seed_id, band_hi, start, end, window, agg)
            prm = getattr(self.params, "amplitude", None)
            disp = bool(getattr(prm, "amp_envelope_integrate", False))
            unit = "displacement" if disp else "velocity or counts"
        if lo is None or hi is None:
            return None
        if not disp:
            import warnings
            warnings.warn(f"get_dsar: amplitudes are not displacement ({unit}); "
                          "DSAR needs psd_rms_type = DISP or "
                          "amp_envelope_integrate = Y", stacklevel=2)
        drop = ("band", "fmin", "fmax")
        r = lo.drop_vars(drop, errors="ignore") / hi.drop_vars(drop, errors="ignore")
        r.name = "DSAR"
        r.attrs = {"seed_id": seed_id, "band_lo": str(band_lo), "band_hi": str(band_hi),
                   "window": str(window), "agg": agg, "unit": str(unit),
                   "displacement": int(disp)}
        return r

    @_lineage_method("amplitude")
    def get_sara_ratio(self, seed_a, seed_b, band, start=None, end=None,
                       normalise="median", site_terms=None, window=None, agg="mean"):
        """SARA: amplitude ratio A/B of one envelope band at two channels (Taisne et al. 2011).

        :param normalise: ``"median"``: each envelope divided by its median over
            the period, which removes constant site and instrument differences
            (**not** the coda-calibrated site amplification of Taisne et al.);
            None: raw ratio.
        :param site_terms: ``{seed_id: factor}`` (e.g. from coda calibration),
            used instead of *normalise*.
        :param window, agg: envelopes aggregated first, as :meth:`get_rsam`.
        :returns: :class:`xarray.DataArray` on the common times, or None.
        """
        import xarray as xr
        a = self._env_band(seed_a, band, start, end, window, agg)
        b = self._env_band(seed_b, band, start, end, window, agg)
        if a is None or b is None:
            return None
        ea, eb = xr.align(a, b, join="inner")
        if site_terms:
            ea = ea / float(site_terms.get(seed_a, 1.0))
            eb = eb / float(site_terms.get(seed_b, 1.0))
        elif normalise == "median":
            ea = ea / float(ea.median(skipna=True))
            eb = eb / float(eb.median(skipna=True))
        elif normalise is not None:
            raise ValueError(f"normalise must be 'median' or None, not {normalise!r}")
        r = ea / eb
        r.name = "SARA"
        r.attrs = {"seed_a": seed_a, "seed_b": seed_b, "band": str(band),
                   "normalise": "site_terms" if site_terms else str(normalise)}
        return r

    @_lineage_method("amplitude")
    def get_noise_class_counts(self, seed_id, band=None, start=None, end=None, window="1D"):
        """Fraction of the windows in each noise class, per *window* (default: per day).

        :returns: :class:`pandas.DataFrame` (rows: window start; columns: class
            names of :data:`msnoise.core.amplitude.CLASS_NAMES` present; values
            in 0–1 of the windows with data), or None.
        """
        import pandas as pd
        from .core.amplitude import CLASS_NAMES
        ds = self.get_amplitude_stats(seed_id, start, end, band)
        if ds is None:
            return None
        c = ds["noise_class"]
        if "band" in c.dims:
            if c.sizes["band"] != 1:
                raise ValueError("several stats bands: give band=")
            c = c.isel(band=0)
        s = pd.Series(c.values, index=pd.DatetimeIndex(c.times.values))
        s = s[s >= 0]
        if s.empty:
            return pd.DataFrame()
        tab = s.groupby([pd.Grouper(freq=window), s]).size().unstack(fill_value=0)
        tab = tab.div(tab.sum(axis=1), axis=0)
        tab.columns = [CLASS_NAMES[int(k)] for k in tab.columns]
        return tab

    def _rms_band(self, seed_id, band, start, end, window, agg):
        """PSD RMS of one band (label "4.5-8" or (fmin, fmax)), cut and aggregated."""
        import numpy as np
        ds = self.get_psd_rms(seed_id=seed_id)
        if ds is None:
            return None
        f = (tuple(float(x) for x in band.split("-")) if isinstance(band, str)
             else tuple(float(x) for x in band))
        labels = [str(b) for b in ds["bands"].values]
        match = [b for b in labels
                 if np.allclose([float(x) for x in b.split("-")], f)]
        if not match:
            raise ValueError(f"band {band!r} not in psd_rms bands {labels}")
        da = ds["RMS"].sel(bands=match[0]).sel(times=slice(start, end))
        if window is not None:
            if agg not in ("mean", "median", "max"):
                raise ValueError(f"agg must be mean, median or max, not {agg!r}")
            r = da.resample(times=window, label="left", closed="left")
            da = getattr(r, agg)(skipna=True)
        da = da.drop_vars("bands")
        da.attrs["rms_unit"] = ds.attrs.get("rms_unit")
        return da

    def _psd_source(self, station, channel=None):
        """Where the PSDs of *station* are.

        ``(lineage, step_name, (Z, H1, H2) seed ids, days present on the
        three)``.
        """
        if "psd" not in self._present_categories:
            raise ValueError("method='psd' needs a psd step in the lineage")
        net, sta, loc = (station.split(".") + ["", ""])[:3]
        step_name = self._step_name_for("psd")
        lineage = self._lineage_upstream_of("psd")
        base = os.path.join(self.output_folder, *lineage, step_name, "_output", "daily")
        prefix = f"{net}.{sta}.{'' if loc == '--' else loc}."
        seeds = _zhh([os.path.basename(p) for p in
                      self._discover(os.path.join(base, prefix + "*"))], channel)
        days = sorted(set.intersection(*[
            {os.path.splitext(os.path.basename(p))[0]
             for p in self._discover(os.path.join(base, s, "*.nc"))} for s in seeds]))
        return lineage, step_name, seeds, days

    @_lineage_method(["cc", "psd"])
    def get_window_power(self, station, method=None, fmin=None, fmax=None, channel=None,
                         n_jobs=1):
        """Power of every window of *station*, per component, for quality control.

        - ``method="ac"``: the zero lag of the windowed ZZ, EE, NN
          autocorrelations (``keep_all = Y``; their power after the filter);
        - ``method="psd"``: the mean linear power of the PSD windows between
          *fmin* and *fmax* (Hz; default all), per channel.

        One value per window and component: small even over years. Flag the
        unusual windows with :func:`msnoise.core.qc.flag_windows` and list the
        days to check with :func:`msnoise.core.qc.daily_summary`.

        :returns: DataFrame (window times × components or seed ids).
        """
        import pandas as pd
        from .core import qc
        if method is None:
            method = "psd" if "psd" in self._present_categories else "ac"
        if method == "ac":
            from .core.hvsr import ac_amplitude_issues
            bad = [m for lvl, _c, m in ac_amplitude_issues(self.params) if lvl == "error"]
            if bad:
                raise ValueError("The power of the windows is not in these "
                                 "autocorrelations: " + "; ".join(bad)
                                 + ". Use method='psd'.")
            cc_lineage, filter_step, comps, days = self._ac_window_source(station)
            win = float(self.params.cc.corr_duration)
            jobs = [(self.output_folder, cc_lineage, filter_step, station, comps, d, win)
                    for d in days]
            worker = qc.ac_power_day
        elif method == "psd":
            lineage, step_name, seeds, days = self._psd_source(station, channel)
            band = (fmin or 0.0, fmax or np.inf)
            jobs = [(self.output_folder, lineage, step_name, seeds, d, band) for d in days]
            worker = qc.psd_power_day
        else:
            raise ValueError(f"method must be 'ac' or 'psd', not {method!r}")
        parts = [p for p in _hv_map(worker, jobs, n_jobs, None) if p is not None]
        if not parts:
            return pd.DataFrame()
        return pd.concat(parts).sort_index()

    @_lineage_method(["cc", "psd"])
    def get_hvsr(self, station, method=None, estimator="mean", freq="1D",
                 time_of_weekday=None, time_zone="UTC", reject=None, fmin=None,
                 fmax=None, smooth=None, mov_stack=("1D", "1D"), channel=None,
                 nfft=None, n_jobs=1, force=False):
        """H/V spectral ratio (diffuse field) of *station* against time.

        √((P_E + P_N) / P_Z) (:mod:`msnoise.core.hvsr`), from:

        - ``method="ac"``, lineage with a ``stack``: the moving stacks
          (*mov_stack*) of the ZZ, EE, NN autocorrelations, one H/V per stack;
        - ``method="ac"``, lineage ending at a filter after ``cc``
          (``keep_all = Y``): the windowed autocorrelations, selected and
          grouped (below);
        - ``method="psd"``: the PSD windows of the ``psd`` step (linear power).

        The AC route needs the relative amplitudes of the components:
        ``cc_type_single_station_AC = CC`` (not PCC), no one-bit or RAMN
        (``time_norm_*`` = 0, or a clip ≥ 2 × RMS), ``cc_normalisation = NO``
        and a linear stack (autocorrelations are never whitened). Otherwise
        each component is brought to unit power and H/V tends to √2–2
        whatever the site: this method raises (``force=True`` to override)
        and ``msnoise config check`` warns (rule ``hvsr.amplitudes``).

        Resolution (AC route): the lags (±``cc.maxlag``) are tapered by a
        Parzen window, which smooths the spectrum over ≈ 2/maxlag Hz. A
        peak of quality *Q* at *f0* loses < 5 % of its amplitude when
        maxlag ≥ 3 Q / f0; e.g. f0 = 0.5 Hz, Q = 5 needs maxlag ≥ 30 s.

        Convention: √((P_E + P_N) / P_Z) is √2 × the "squared average" H/V
        of Geopsy (see :mod:`msnoise.core.hvsr`).

        :param station: ``NET.STA.LOC`` (location ``--`` or empty).
        :param estimator: over the windows of a group: ``mean`` (ratio of
            mean powers = linear stack), ``geometric`` or ``median`` (of the
            window ratios).
        :param freq: group length (≤ 1 day, pandas offset; groups in UTC),
            ``None``: every window.
        :param time_of_weekday: ``[(weekday, start_h, end_h), ...]`` as ObsPy's
            PPSD (ISO weekday 1–7, −1 any; inclusive hours) in *time_zone*
            (IANA), e.g. nights ``[(-1, 0, 4), (-1, 22, 24)]``.
        :param reject: drop transients: windows whose power is more than
            *reject* robust standard deviations above the running median of
            its neighbours (±2 h) and > 2 × it, on any component
            (:func:`msnoise.core.hvsr.reject_transients`), e.g. 3.
        :param fmin, fmax: frequency range (default: the filter band for
            ``ac``, all PSD frequencies for ``psd``).
        :param smooth: ``ac`` only: width (octaves) of a PPSD-like smoothing
            of the powers before the ratio (e.g. ``params.psd.
            psd_ppsd_period_smoothing_width_octaves`` to compare with ``psd``).
        :param channel: band + instrument code (``HH``) for ``psd`` if the
            station has several.
        :param n_jobs: days read in parallel (windowed routes).
        :param force: AC route: compute even when the CC settings do not keep
            the relative amplitudes (``attrs["amplitude_guard"]`` says so).
        :returns: :class:`xarray.DataArray` ``(times, frequency)`` named
            ``HV``; coordinate ``n_windows``; attrs describe the selection
            (AC route: ``cc_params``, ``amplitude_guard``, ``maxlag_s``,
            ``resolution_hz``).
            ``times``: group start for windows; the stack label for stacks.
        """
        import pandas as pd
        from .core import hvsr as H
        if method is None:
            method = "psd" if "psd" in self._present_categories else "ac"
        if method not in ("ac", "psd"):
            raise ValueError(f"method must be 'ac' or 'psd', not {method!r}")
        if estimator not in H.ESTIMATORS:
            raise ValueError(f"estimator must be one of {H.ESTIMATORS}, not {estimator!r}")
        if freq is not None and pd.Timedelta(freq) > pd.Timedelta("1D"):
            raise ValueError("freq must be ≤ 1 day (group the daily values afterwards)")
        attrs = dict(station=station, method=method, estimator=estimator,
                     freq=str(freq), time_zone=str(time_zone),
                     time_of_weekday=str(time_of_weekday), reject=str(reject))
        sel = (freq, estimator, time_of_weekday, time_zone, reject)
        if method == "psd":
            return self._hvsr_psd(station, sel, fmin, fmax, channel, n_jobs, attrs)
        if "cc" not in self._present_categories:
            raise ValueError("method='ac' needs a cc step in the lineage")
        route = "stack" if "stack" in self._present_categories else "windows"
        self._hvsr_ac_guard(route, force, attrs)
        fs = float(self.params.cc.cc_sampling_rate)
        f_lo = fmin if fmin is not None else float(self.params.filter.freqmin)
        f_hi = fmax if fmax is not None else float(self.params.filter.freqmax)
        maxlag = float(self.params.cc.maxlag)
        attrs.update(maxlag_s=maxlag, resolution_hz=1.0 / maxlag)
        if maxlag < 3.0 / f_lo:
            warnings.warn(f"get_hvsr: maxlag {maxlag:g} s smooths the spectrum over "
                          f"~{1 / maxlag:.2g} Hz: peaks below ~{3.2 / maxlag:.2g}·Q Hz "
                          f"are flattened (raise cc.maxlag)", UserWarning, stacklevel=2)
        cen = None
        if smooth:
            n = int(np.ceil(np.log2(f_hi / f_lo) * 10 / smooth)) + 1
            cen = np.geomspace(f_lo, f_hi, n)
        if "stack" in self._present_categories:
            if time_of_weekday is not None or reject is not None:
                raise ValueError("hour selection and rejection need the windows: use a "
                                 "lineage ending at the filter (keep_all = Y), not a stack")
            return self._hvsr_ac_stack(station, mov_stack, fs, nfft, cen, smooth,
                                       (f_lo, f_hi), attrs)
        return self._hvsr_ac_windows(station, sel, fs, nfft, cen, smooth, (f_lo, f_hi),
                                     n_jobs, attrs)

    def _hvsr_ac_guard(self, route, force, attrs):
        """Check that the CC settings keep the relative Z/E/N amplitudes."""
        from .core import hvsr as H
        issues = H.ac_amplitude_issues(self.params, route)
        cc = self.params.cc
        attrs["cc_params"] = ", ".join(
            f"{k}={getattr(cc, k, '')}" for k in (
                "cc_type_single_station_AC", "time_norm_before_whiten",
                "time_norm_after_whiten", "cc_normalisation", "keep_all"))
        errors = [i for i in issues if i[0] == "error"]
        for _lvl, _code, msg in issues:
            if _lvl == "warning":
                warnings.warn(f"get_hvsr: {msg}", UserWarning, stacklevel=3)
        if errors and not force:
            raise ValueError("H/V needs amplitude-preserving autocorrelations: "
                             + "; ".join(m for _l, _c, m in errors)
                             + " (force=True to compute anyway)")
        attrs["amplitude_guard"] = ("forced: " + ",".join(c for _l, c, _m in errors)
                                    if errors else "ok")

    def _hvsr_psd(self, station, sel, fmin, fmax, channel, n_jobs, attrs):
        from .core import hvsr as H
        lineage, step_name, seeds, days = self._psd_source(station, channel)
        band = (fmin or 0.0, fmax or np.inf)
        jobs = [(self.output_folder, lineage, step_name, seeds, d, *sel, band) for d in days]
        attrs["seed_ids"] = ",".join(seeds)
        return _hv_assemble(_hv_map(H.psd_day, jobs, n_jobs, band), band, attrs)

    def _hvsr_ac_stack(self, station, mov_stack, fs, nfft, cen, smooth, band, attrs):
        import pandas as pd
        from .core import hvsr as H
        pair = f"{station}:{station}"
        comps = _ac_comps(self.get_ccf(pair=pair, mov_stack=mov_stack))
        acs = [self.get_ccf(pair=pair, components=c, mov_stack=mov_stack) for c in comps]
        times = sorted(set.intersection(*[set(a.times.values) for a in acs]))
        arrays = [a.sel(times=times).values for a in acs]
        attrs.update(mov_stack=str(mov_stack), estimator="single stack",
                     time_label="stack label (window end)")
        out = []
        for i in range(0, len(times), _HV_BLOCK):      # bounded memory: (block, nfft)
            p = []
            for a in arrays:
                f, pa = H.ac_power(a[i:i + _HV_BLOCK], fs, nfft)
                p.append(pa if cen is None else H.octave_smooth(f, pa, cen, smooth))
            freqs = f if cen is None else cen
            k = (freqs >= band[0]) & (freqs <= band[1])
            hv = H.hv_ratio(*p, estimator=None)[:, k].astype(np.float32)
            t_blk = pd.DatetimeIndex(times[i:i + _HV_BLOCK])
            out.append((t_blk, hv, np.full(len(t_blk), -1), freqs[k]))
        return _hv_assemble(out, (-np.inf, np.inf), attrs)

    def _hvsr_ac_windows(self, station, sel, fs, nfft, cen, smooth, band, n_jobs, attrs):
        from .core import hvsr as H
        cc_lineage, filter_step, comps, days = self._ac_window_source(station)
        sm = (cen, smooth) if cen is not None else None
        win = float(self.params.cc.corr_duration)
        jobs = [(self.output_folder, cc_lineage, filter_step, station, comps, d, fs, nfft,
                 *sel, sm, win) for d in days]
        return _hv_assemble(_hv_map(H.ac_day, jobs, n_jobs, band), band, attrs)

    def _ac_window_source(self, station):
        """Where the windowed autocorrelations of *station* are.

        ``(cc_lineage, filter_step, (Z, H1, H2) components, days)``.
        """
        from .core.io import tile_blocks, tile_inventory
        names = self.lineage_names
        cc_idx = next(i for i, n in enumerate(names) if n.startswith("cc_"))
        if cc_idx + 1 >= len(names):
            raise ValueError("method='ac' needs a filter after cc (from_ids(..., filter=N))")
        cc_lineage, filter_step = names[:cc_idx + 1], names[cc_idx + 1]
        base = os.path.join(self.output_folder, *cc_lineage, filter_step, "_output")
        B = tile_blocks(base)
        days_by_comp = {}
        if B is not None:
            for comp, _pk, day in tile_inventory(base, "all", B, pair=f"{station}:{station}"):
                days_by_comp.setdefault(comp, set()).add(day)
        else:
            for cdir in self._discover(os.path.join(base, "all", "*")):
                files = self._discover(os.path.join(cdir, f"{station}_{station}", "*.nc"))
                days_by_comp[os.path.basename(cdir)] = {
                    os.path.splitext(os.path.basename(p))[0] for p in files}
        comps = _ac_comps([c for c, v in days_by_comp.items() if v])
        days = sorted(set.intersection(*[days_by_comp[c] for c in comps]))
        return cc_lineage, filter_step, comps, days

    @_lineage_method("psd_rms")
    def get_psd_rms(self, seed_id=None):
        """Load PSD RMS results. Requires 'psd_rms' in lineage.

        :returns: :class:`xarray.Dataset` or dict of Datasets keyed by
            seed_id.
        """
        from .core.io import xr_load_rms
        seed_id = _channel_id(seed_id)
        step_name = self._step_name_for("psd_rms")
        lineage   = self._lineage_upstream_of("psd_rms")
        root      = self.output_folder
        if seed_id is not None:
            return xr_load_rms(root, lineage, step_name, seed_id)
        base = os.path.join(root, *lineage, step_name, "_output")
        results = {}
        for sid_dir in self._discover(os.path.join(base, "*")):
            if not os.path.isdir(sid_dir):
                continue
            sid = os.path.basename(sid_dir)
            r = xr_load_rms(root, lineage, step_name, sid)
            if r is not None:
                results[sid] = r
        return results

    # helpers

    @classmethod
    def _from_folder(cls, lineage_names, output_folder, params_factory):
        """Result read from an output folder, no database.

        :param params_factory: ``f(lineage_names) -> MSNoiseParams``, also
            used for the :meth:`branches` children.
        """
        inst = cls.__new__(cls)
        inst._db = None
        inst._bundle_root = output_folder
        inst._tmpdir = None
        inst._params_factory = params_factory
        inst.lineage_names = list(lineage_names)
        inst.params = params_factory(inst.lineage_names)
        inst.output_folder = output_folder
        inst.category = _step_prefix(inst.lineage_names[-1])
        inst._present_categories = frozenset(
            _step_prefix(n) for n in inst.lineage_names)
        return inst

    @staticmethod
    def to_dataframe(ds):
        """A :class:`~pandas.DataFrame` from any ``get_*`` result.

        Index ``times`` (or the only dimension), one column per lag / variable,
        or a ``(variable, coordinate)`` MultiIndex for Datasets with more
        dimensions. Non-dimension coordinates are dropped.
        """
        import xarray as xr
        ds = ds.reset_coords(drop=True)
        if isinstance(ds, xr.DataArray):
            name = ds.name or "value"
            if ds.ndim == 2 and "times" in ds.dims:
                df = ds.transpose("times", ...).to_pandas()
                df.columns.name = [d for d in ds.dims if d != "times"][0]
                return df
            return ds.to_dataframe(name=name)
        df = ds.to_dataframe()
        others = [d for d in ds.dims if d != "times"]
        if "times" in ds.dims and others:
            df = df.unstack(others)
        return df

    # export

    @_lineage_method(["mwcs_dtt_dvv", "stretching_dvv", "wavelet_dtt_dvv", "spectro_dvv"])
    def export_dvv(
        self,
        path: str,
        pair_type: str = "CC",
        components: str = None,
        mov_stack: tuple = None,
    ) -> list:
        """Write the dv/v of this lineage with its provenance.

        One NetCDF per ``(components, mov_stack)``, with the statistics and the
        attributes ``lineage``, ``msnoise_params`` (YAML of :attr:`params`:
        ``yaml.safe_load(ds.attrs["msnoise_params"])``), ``msnoise_version``,
        ``generated``, ``pair_type``, ``components``, ``mov_stack``.

        :param path: folder (files ``dvv_<pair_type>_<comp>__<lineage>__m<ms>.nc``)
            or one ``.nc`` path (then exactly one combination).
        :param components, mov_stack: ``None``: all found.
        :returns: paths written.
        """
        import datetime
        from . import __version__ as _version

        from .core.config import lineage_to_plot_tag

        # Collect datasets via get_dvv (dict keyed by (pt, comp, ms))
        raw = self.get_dvv(pair_type=pair_type, components=components,
                           mov_stack=mov_stack)

        # Normalise to {(pt, comp, ms_tuple): ds}
        datasets = {}
        if isinstance(raw, dict):
            for key, ds in raw.items():
                if len(key) == 3:
                    datasets[key] = ds
                elif len(key) == 2:
                    # get_dvv collapsed one dimension
                    if mov_stack is not None:
                        pt, comp_k = key
                        datasets[(pt, comp_k, mov_stack)] = ds
                    else:
                        pt, ms_k = key
                        datasets[(pt, pair_type, ms_k)] = ds
        elif hasattr(raw, "times"):
            # Single xr.Dataset returned when both components and mov_stack given
            datasets[(pair_type,
                      components or "unknown",
                      mov_stack or ("?", "?"))] = raw

        if not datasets:
            raise FileNotFoundError(
                f"No dv/v data found for pair_type={pair_type!r}, "
                f"components={components!r}, mov_stack={mov_stack!r}."
            )

        lin_str     = "/".join(self.lineage_names)
        lin_tag     = lineage_to_plot_tag(self.lineage_names)
        params_yaml = self.params.to_yaml_string()
        generated   = datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds") + "Z"

        # Collect station IDs from all pairs active in this project.
        # We use all station pairs rather than trying to parse pair names
        # from DVV output coordinates — this is more robust and captures
        # the full set of stations that contributed to the result.
        data_sources_yaml, stations_yaml = _build_datasource_provenance(
            self._db, _used_station_ids(self._db)
        )

        is_dir = os.path.isdir(path) or not path.endswith(".nc")
        written = []

        for (pt, comp, ms), ds in sorted(datasets.items()):
            ms_str = (f"{ms[0]}_{ms[1]}" if isinstance(ms, (tuple, list))
                      else str(ms))

            if is_dir:
                os.makedirs(path, exist_ok=True)
                fname    = f"dvv_{pt}_{comp}__{lin_tag}__m{ms_str}.nc"
                out_path = os.path.join(path, fname)
            else:
                if len(datasets) > 1:
                    raise ValueError(
                        "A full file path can only be used when exactly one "
                        "(components, mov_stack) combination is selected."
                    )
                out_path = path

            ds = ds.copy()
            ds.attrs.update({
                "lineage":          lin_str,
                "msnoise_params":   params_yaml,
                "msnoise_version":  _version,
                "generated":        generated,
                "pair_type":        pt,
                "components":       comp,
                "mov_stack":        ms_str,
                "data_sources":     data_sources_yaml,
                "stations":         stations_yaml,
            })
            from .core.io import _f32_encoding
            ds.to_netcdf(out_path, encoding=_f32_encoding(ds, portable=True))
            written.append(out_path)

        return written



# module-level helper


def _used_station_ids(db):
    """Sorted ``NET.STA`` of the station pairs (empty without a DB)."""
    if db is None:
        return []
    from .core.stations import get_station_pairs
    return sorted({f"{s.net}.{s.sta}" for pair in get_station_pairs(db)
                   for s in pair})


def _build_datasource_provenance(db, station_ids: list) -> tuple:
    """Build data_sources and stations provenance dicts for export.

    :param db: SQLAlchemy session.
    :param station_ids: List of ``"NET.STA"`` strings involved in the result.
    :returns: Tuple ``(data_sources_yaml, stations_yaml)``: YAML strings.
    """
    import yaml
    from .core.stations import resolve_data_source, get_station
    # Collect unique stations
    stations_data = []
    sources_seen  = {}

    for sid in sorted(set(station_ids)):
        parts = sid.split(".")
        net, sta = parts[0], parts[1]
        station = get_station(db, net, sta)
        if station is None:
            continue
        ds = resolve_data_source(db, station)

        if ds.ref not in sources_seen:
            sources_seen[ds.ref] = {
                "id":             ds.ref,
                "name":           ds.name,
                "uri":            ds.uri,
                "data_structure": ds.data_structure,
                "auth_env":       ds.auth_env,
                # credentials are never exported
            }

        stations_data.append({
            "net":            station.net,
            "sta":            station.sta,
            "X":              station.X,
            "Y":              station.Y,
            "altitude":       station.altitude,
            "coordinates":    station.coordinates,
            "data_source_id": ds.ref,
        })

    data_sources_yaml = yaml.dump(
        list(sources_seen.values()),
        default_flow_style=False, sort_keys=False, allow_unicode=True
    )
    stations_yaml = yaml.dump(
        stations_data,
        default_flow_style=False, sort_keys=False, allow_unicode=True
    )
    return data_sources_yaml, stations_yaml


def _station_matches(spec, sid):
    """*spec* (STA, NET.STA or NET.STA.LOC) names station *sid* (NET.STA.LOC)."""
    spec = str(spec).strip()
    parts = sid.split(".")
    return spec in (parts[1] if len(parts) > 1 else sid,
                    ".".join(parts[:2]), sid)


def _pair_parts(pair):
    if isinstance(pair, (tuple, list)) and len(pair) == 2:
        return str(pair[0]), str(pair[1])
    s = str(pair)
    for sep in (":", "-", " "):
        if sep in s:
            a, b = s.split(sep, 1)
            return a.strip(), b.strip()
    raise ValueError(f"Not a pair: {pair!r} (use 'STA1:STA2' or ('STA1', 'STA2'))")


def select_pairs(ds, pairs=None, stations=None):
    """Pairs of a per-pair Dataset chosen by pair and/or station names.

    ``pair`` dimension, labels ``NET.STA.LOC:NET.STA.LOC``; see
    :meth:`MSNoiseResult.get_dvv_pairs`.
    """
    labels = [str(p) for p in ds["pair"].values]
    ids = [tuple(lbl.split(":", 1)) if ":" in lbl else (lbl, lbl) for lbl in labels]
    keep = [True] * len(labels)
    if pairs is not None:
        specs = [pairs] if isinstance(pairs, str) or (
            isinstance(pairs, tuple) and len(pairs) == 2 and all(isinstance(x, str) for x in pairs)) else list(pairs)
        wanted = [_pair_parts(p) for p in specs]
        keep = [k and any((_station_matches(a, s1) and _station_matches(b, s2)) or
                          (_station_matches(a, s2) and _station_matches(b, s1))
                          for a, b in wanted)
                for k, (s1, s2) in zip(keep, ids)]
    if stations is not None:
        sts = [stations] if isinstance(stations, str) else list(stations)
        keep = [k and any(_station_matches(st, s1) or _station_matches(st, s2) for st in sts)
                for k, (s1, s2) in zip(keep, ids)]
    return ds.isel(pair=[i for i, k in enumerate(keep) if k])


def _fit_clock_series(series, sig, mov_stack, jump_threshold, jumps):
    """Fit one station's clock series, splitting at known *jumps*.

    Epochs whose stack window (labelled by its end) straddles a jump are
    dropped before the fit.
    """
    import pandas as pd
    from .core import clock as ck
    jl = None
    if jumps:
        jl = next((v for k, v in jumps.items() if _in(series.name, [k])), None)
    if jl:
        win = pd.Timedelta(mov_stack[0]) if isinstance(mov_stack, (tuple, list)) else None
        keep = np.ones(len(series), bool)
        for tj in pd.to_datetime(list(jl)):
            if win is not None:
                keep &= ~((series.index - win < tj) & (series.index >= tj))
        series, sig = series[keep], sig[keep]
    return ck.fit_drift(series, sig, jump_threshold, jumps=jl)


def _shift_line(x, d, fs):
    """*x* delayed by *d* seconds (fractional, frequency domain)."""
    x = np.asarray(x, float)
    if not np.all(np.isfinite(x)) or d == 0:
        return x
    n = len(x)
    X = np.fft.rfft(x, 2 * n)
    f = np.fft.rfftfreq(2 * n, 1.0 / fs)
    return np.fft.irfft(X * np.exp(-2j * np.pi * f * d), 2 * n)[:n]


def _in(sta, stations):
    """True when ``NET.STA.LOC`` *sta* is listed in *stations*.

    *stations* may hold ``NET.STA.LOC``, ``NET.STA`` or ``STA``."""
    parts = sta.split(".")
    keys = {sta, ".".join(parts[:2]), parts[1] if len(parts) > 1 else sta}
    return any(s in keys for s in stations)


def _label_stack(da, mov_stack):
    """Attributes of a moving-stack CCF: its window and how times are labelled."""
    if da is not None and hasattr(da, "attrs"):
        da.attrs["mov_stack"] = "_".join(mov_stack) if isinstance(mov_stack, (tuple, list)) \
            else str(mov_stack)
        da.attrs["time_label"] = "window_end"
    return da


def _channel_id(seed_id):
    """Seed id as the per-channel outputs (PSD, psd_rms, amplitude) store it: an empty location.

    ``OV.CRPO.--.HHZ`` (the CC convention for an empty location) →
    ``OV.CRPO..HHZ``; other ids unchanged.
    """
    if seed_id is None:
        return None
    parts = str(seed_id).split(".")
    if len(parts) == 4 and parts[2] == "--":
        parts[2] = ""
    return ".".join(parts)


def _hv_crop(o, band):
    """A worker output cut to *band* and stored in float32, as it arrives.

    Days are held only in the size the result will have.
    """
    if o is None:
        return None
    labels, hv, n, f = o
    k = (f >= band[0]) & (f <= band[1])
    return labels, np.asarray(hv)[:, k].astype(np.float32), n, f[k]


def _hv_map(worker, jobs, n_jobs, band=(-np.inf, np.inf)):
    """*worker* over *jobs*, in *n_jobs* processes if > 1.

    Outputs cropped to *band* (``None``: returned as they are).
    """
    def keep(o):
        return o if band is None else _hv_crop(o, band)
    if n_jobs and n_jobs > 1:
        from concurrent.futures import ProcessPoolExecutor
        with ProcessPoolExecutor(n_jobs) as ex:
            return [keep(o) for o in ex.map(worker, jobs, chunksize=4)]
    return [keep(worker(j)) for j in jobs]


_HV_BLOCK = 256          # stacks per FFT block in get_hvsr (memory ~ block × nfft)


def _hv_assemble(out, band, attrs):
    """DataArray ``HV (times, frequency)`` from the workers' outputs, in *band*."""
    import xarray as xr
    out = [o for o in out if o is not None]
    if not out:
        return None
    f = out[0][3]
    for o in out[1:]:
        if len(o[3]) != len(f) or not np.allclose(o[3], f, rtol=1e-9, atol=0):
            raise ValueError("get_hvsr: the days have different frequency grids (sampling "
                             "rate or window length changed): split the period")
    k = (f >= band[0]) & (f <= band[1])
    n = sum(len(o[0]) for o in out)
    hv = np.empty((n, int(k.sum())), dtype=np.float32)    # float32: half the memory
    i = 0
    for o in out:                                          # filled in place, no concat copy
        hv[i:i + len(o[0])] = o[1][:, k]
        i += len(o[0])
    return xr.DataArray(
        hv, dims=("times", "frequency"), name="HV",
        coords={"times": np.concatenate([np.asarray(o[0]) for o in out]),
                "frequency": f[k], "n_windows": ("times", np.concatenate([o[2] for o in out]))},
        attrs=attrs)


def _ac_comps(keys):
    """(Z, H1, H2) autocorrelation names among *keys* (comp, or (pair, comp, ...))."""
    have = {k[1] if isinstance(k, tuple) else k for k in keys}
    for trio in (("ZZ", "EE", "NN"), ("ZZ", "11", "22"), ("ZZ", "RR", "TT")):
        if set(trio) <= have:
            return trio
    raise ValueError(f"H/V needs the ZZ, EE, NN (or 11, 22) autocorrelations; found {sorted(have)}")


def _zhh(seed_ids, channel=None):
    """(Z, H1, H2) seed ids of one station among *seed_ids* (``NET.STA.LOC.CHA``)."""
    if channel:
        seed_ids = [s for s in seed_ids if s.split(".")[-1].startswith(channel)]
    bands = sorted({s.split(".")[-1][:-1] for s in seed_ids})
    if len(bands) != 1:
        raise ValueError(f"PSD seed ids {sorted(seed_ids)}: give channel= (one of {bands})")
    by = {s.split(".")[-1][-1]: s for s in seed_ids}
    for trio in (("Z", "E", "N"), ("Z", "1", "2")):
        if set(trio) <= set(by):
            return tuple(by[c] for c in trio)
    raise ValueError(f"H/V needs Z and two horizontal PSDs; found {sorted(seed_ids)}")
