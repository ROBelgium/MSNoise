"""Project checks behind ``msnoise config check`` (page: :ref:`project_checks`)."""
import contextlib
import datetime
import math
import os
from dataclasses import dataclass, field

LEVELS = ("error", "warning", "info")


@dataclass(frozen=True)
class Issue:
    """One finding of :func:`check_project`.

    ``level`` is ``error`` (the run would fail or give wrong results),
    ``warning`` (probably not what you want) or ``info``. ``code`` is stable
    (for tests and ``--json``); ``steps`` and ``params`` say where to look.
    """
    level: str        # error / warning / info
    code: str         # stable identifier, e.g. "filter.band"
    message: str      # what is wrong
    fix: str = ""     # how to fix it
    steps: tuple = field(default_factory=tuple)   # step names involved
    params: tuple = field(default_factory=tuple)  # "category.name" involved

    def as_dict(self):
        return {"level": self.level, "code": self.code, "message": self.message,
                "fix": self.fix, "steps": list(self.steps),
                "params": list(self.params)}


# helpers

def _f(layer, name, default=None):
    try:
        v = getattr(layer, name)
    except AttributeError:
        return default
    if v is None or v == "":
        return default
    try:
        return float(v)
    except (TypeError, ValueError):
        return default


def _s(layer, name, default=""):
    try:
        v = getattr(layer, name)
    except AttributeError:
        return default
    return default if v is None else v


def _yes(v):
    if isinstance(v, bool):
        return v
    return str(v).strip().upper() in ("Y", "YES", "TRUE", "1")


def _comps(v):
    if isinstance(v, (list, tuple)):
        return [str(c).strip().upper() for c in v if str(c).strip()]
    return [c.strip().upper() for c in str(v or "").split(",") if c.strip()]


def _layer(p, cat):
    return p._layers.get(cat) if hasattr(p, "_layers") else None


def _date(v):
    try:
        return datetime.date.fromisoformat(str(v).strip())
    except ValueError:
        return None


def _skipped(what, exc, steps=()):
    """A check that could not run is reported, not hidden."""
    return Issue("warning", "check.skipped",
                 f"{what} not checked ({type(exc).__name__}: {exc}).",
                 "This is a bug: please report it (msnoise utils bugreport).",
                 tuple(steps), ())


def _step_of(names, cat):
    for n in names:
        if n.rsplit("_", 1)[0] == cat:
            return n
    return cat


def _band_issue(code, inner, outer, inner_lbl, outer_lbl, steps, params,
                hard=True):
    """inner=(fmin,fmax) must lie in outer=(fmin,fmax)."""
    (a, b), (c, d) = inner, outer
    if a is not None and b is not None and a >= b:
        return [Issue("error", code, f"{inner_lbl}: freqmin {a:g} Hz ≥ freqmax {b:g} Hz.",
                      "Use freqmin < freqmax.", steps, params)]
    if None in (a, b, c, d) or c >= d:
        return []
    shared = (" If this set is shared by several filters, give each filter "
              "its own set (msnoise config create-set …)."
              if code in ("mwcs.band", "wavelet.band") else "")
    if b <= c or a >= d:
        return [Issue("error" if hard else "warning", code,
                      f"{inner_lbl} {a:g}–{b:g} Hz does not overlap "
                      f"{outer_lbl} {c:g}–{d:g} Hz.",
                      f"Set it inside {c:g}–{d:g} Hz.{shared}", steps, params)]
    if a < c * 0.999 or b > d * 1.001:
        return [Issue("warning", code,
                      f"{inner_lbl} {a:g}–{b:g} Hz extends outside "
                      f"{outer_lbl} {c:g}–{d:g} Hz: there is (almost) no "
                      f"energy there.",
                      f"Use {max(a, c):g}–{min(b, d):g} Hz.{shared}", steps, params)]
    return []


# lineage rules: each takes (params, names, ctx)

def _rule_sampling(p, names, ctx):
    out = []
    pp, cc = _layer(p, "preprocess"), _layer(p, "cc")
    if pp is None:
        return out
    sr_pp = _f(pp, "cc_sampling_rate")
    lp, hp = _f(pp, "preprocess_lowpass"), _f(pp, "preprocess_highpass")
    st = (_step_of(names, "preprocess"),)
    if sr_pp is not None and sr_pp <= 0:
        return out  # reported by _rule_positive
    if sr_pp and lp and lp >= sr_pp / 2:
        out.append(Issue("error", "preprocess.lowpass",
                         f"preprocess_lowpass {lp:g} Hz is at or above the "
                         f"Nyquist frequency ({sr_pp / 2:g} Hz) of the target "
                         f"sampling rate {sr_pp:g} Hz: aliasing.",
                         f"Set preprocess_lowpass below {0.8 * sr_pp / 2:g} Hz.",
                         st, ("preprocess.preprocess_lowpass",)))
    if lp and hp and hp >= lp:
        out.append(Issue("error", "preprocess.band",
                         f"preprocess_highpass {hp:g} Hz ≥ preprocess_lowpass "
                         f"{lp:g} Hz.", "Use highpass < lowpass.", st,
                         ("preprocess.preprocess_highpass",
                          "preprocess.preprocess_lowpass")))
    if cc is not None:
        sr_cc = _f(cc, "cc_sampling_rate")
        if sr_pp and sr_cc and abs(sr_pp - sr_cc) > 1e-9:
            out.append(Issue("error", "cc.sampling_rate",
                             f"cc.cc_sampling_rate ({sr_cc:g} Hz) differs from "
                             f"preprocess.cc_sampling_rate ({sr_pp:g} Hz): the "
                             f"lag axis would be wrong.",
                             "Set both to the same value.",
                             (_step_of(names, "preprocess"), _step_of(names, "cc")),
                             ("preprocess.cc_sampling_rate", "cc.cc_sampling_rate")))
    return out


def _rule_cc_windows(p, names, ctx):
    cc = _layer(p, "cc")
    if cc is None:
        return []
    out = []
    maxlag, dur = _f(cc, "maxlag"), _f(cc, "corr_duration")
    ov = _f(cc, "overlap", 0.0)
    st = (_step_of(names, "cc"),)
    if maxlag and dur and dur <= 2 * maxlag:
        # s03 skips every window of 2·maxlag·fs + 1 samples or fewer: no
        # output at all, and the jobs still end Done
        out.append(Issue("error", "cc.maxlag",
                         f"corr_duration ({dur:g} s) is not longer than twice "
                         f"maxlag ({maxlag:g} s): every window is skipped and "
                         f"the cross-correlation step writes nothing.",
                         f"Use corr_duration > {2 * maxlag:g} s or maxlag < {dur / 2:g} s.",
                         st, ("cc.corr_duration", "cc.maxlag")))
    if ov is not None and not (0 <= ov < 1):
        out.append(Issue("error", "cc.overlap",
                         f"overlap {ov:g} must be in [0, 1).", "Use e.g. 0 or 0.5.",
                         st, ("cc.overlap",)))
    return out


def _rule_tile_layout(p, names, ctx):
    """Tile layout with in-memory preprocessing.

    Every station is read (or downloaded) and preprocessed once per tile it is
    in, tile_blocks times per day.
    """
    cc, pre = _layer(p, "cc"), _layer(p, "preprocess")
    if cc is None or pre is None or _s(cc, "output_layout", "pair").lower() != "tile":
        return []
    if _yes(_s(pre, "preprocess_store", "Y")):
        return []
    B = int(_f(cc, "tile_blocks", 16) or 16)
    return [Issue("warning", "cc.output_layout_preprocess",
                  f"output_layout = tile with preprocess_store = N: each station "
                  f"is read (from FDSN: downloaded) and preprocessed {B} times per "
                  f"day, once per tile it is in.",
                  "Set preprocess.preprocess_store = Y (preprocess once, the CC "
                  "tiles read the stored days), or use the pair layout.",
                  (_step_of(names, "preprocess"), _step_of(names, "cc")),
                  ("cc.output_layout", "preprocess.preprocess_store"))]


def _rule_single_station(p, names, ctx):
    """Single-station components listed but not enabled on the filter.

    The CC step skips them, while the stack/reference steps still look for them
    ("No data found").
    """
    cc, flt = _layer(p, "cc"), _layer(p, "filter")
    if cc is None or flt is None:
        return []
    out = []
    single = _comps(_s(cc, "components_to_compute_single_station"))
    for kind, sel, flag in (("autocorrelations", [c for c in single if c[0] == c[-1]], "AC"),
                            ("cross-components", [c for c in single if c[0] != c[-1]], "SC")):
        if sel and not _yes(_s(flt, flag, "N")):
            out.append(Issue("warning", f"filter.{flag}_off",
                             f"Single-station {kind} {', '.join(sel)} are in "
                             f"components_to_compute_single_station but filter.{flag} "
                             f"= N: they are not computed, and the stack and "
                             f"reference steps report them missing.",
                             f"Set filter.{flag} = Y, or remove {', '.join(sel)} "
                             f"from components_to_compute_single_station.",
                             (_step_of(names, "filter"), _step_of(names, "cc")),
                             (f"filter.{flag}", "cc.components_to_compute_single_station")))
    return out


def _rule_ac_minlag(p, names, ctx):
    """Single-station pairs use *_ac_minlag, not *_minlag.

    A lag window set with ``*_minlag`` only does not apply to autocorrelations
    and cross-components of one station: they start at ``*_ac_minlag`` (by
    default from the band), a different part of the coda.
    """
    flt = _layer(p, "filter")
    if flt is None or not (_yes(_s(flt, "SC", "N")) or _yes(_s(flt, "AC", "N"))):
        return []
    out = []
    for cat, ml, aml in (("stretching", "stretching_minlag", "stretching_ac_minlag"),
                         ("wavelet_dtt", "wct_minlag", "wct_ac_minlag"),
                         ("mwcs_dtt", "dtt_minlag", "dtt_ac_minlag")):
        lay = _layer(p, cat)
        if lay is None:
            continue
        m, a = _f(lay, ml), _f(lay, aml)
        if not m or f"{cat}.{aml}" not in getattr(p, "_auto_seconds", {}):    # set by hand
            continue
        start = f"{a:g} s, from the band" if a is not None else "from the band"
        out.append(Issue("warning", f"{cat}.ac_minlag",
                         f"{ml} = {m:g} s is set, but single-station pairs (filter "
                         f"SC/AC = Y) start their lag window at {aml} ({start}), "
                         f"not at {ml}.",
                         f"Set {cat}.{aml} as well (e.g. {m:g}) if the same window is meant.",
                         (_step_of(names, cat),), (f"{cat}.{ml}", f"{cat}.{aml}")))
    return out


def _rule_hvsr_amplitudes(p, names, ctx):
    """Z, E, N autocorrelations computed with settings that H/V cannot use.

    Info, not warning: PCC/RAMN autocorrelations are right for dv/v;
    :meth:`~msnoise.results.MSNoiseResult.get_hvsr` raises on them.
    """
    cc, flt = _layer(p, "cc"), _layer(p, "filter")
    if cc is None or flt is None or not _yes(_s(flt, "AC", "N")):
        return []
    single = set(_comps(_s(cc, "components_to_compute_single_station")))
    if not ({"ZZ", "EE", "NN"} <= single or {"ZZ", "11", "22"} <= single):
        return []
    from types import SimpleNamespace
    from .hvsr import ac_amplitude_issues
    try:
        issues = ac_amplitude_issues(SimpleNamespace(cc=cc), "windows")
    except (TypeError, ValueError):   # partial params (live check)
        return []
    bad = [(c, m) for lvl, c, m in issues if lvl == "error"]
    if not bad:
        return []
    return [Issue("info", "hvsr.amplitudes",
                  "These Z, E, N autocorrelations cannot give H/V amplitudes: "
                  + "; ".join(m for _c, m in bad) + ".",
                  "For H/V from autocorrelations: cc_type_single_station_AC = CC, "
                  "time_norm_before_whiten and time_norm_after_whiten = 0 (or a "
                  "clip ≥ 2), cc_normalisation = NO. PCC/RAMN are fine for dv/v.",
                  (_step_of(names, "cc"),),
                  tuple(f"cc.{c}" for c, _m in bad))]


def _rule_filter(p, names, ctx):
    flt, pp = _layer(p, "filter"), _layer(p, "preprocess")
    if flt is None:
        return []
    out = []
    fmin, fmax = _f(flt, "freqmin"), _f(flt, "freqmax")
    st = (_step_of(names, "filter"),)
    prm = ("filter.freqmin", "filter.freqmax")
    if fmin is None or fmax is None:
        return out
    if fmin <= 0 or fmin >= fmax:
        out.append(Issue("error", "filter.band",
                         f"Filter band {fmin:g}–{fmax:g} Hz: freqmin must be "
                         f"> 0 and < freqmax.", "Fix freqmin/freqmax.", st, prm))
        return out
    sr = _f(_layer(p, "cc"), "cc_sampling_rate") if _layer(p, "cc") else None
    if sr and fmax >= sr / 2:
        out.append(Issue("error", "filter.nyquist",
                         f"Filter freqmax {fmax:g} Hz ≥ Nyquist ({sr / 2:g} Hz) "
                         f"of cc_sampling_rate {sr:g} Hz.",
                         f"Lower freqmax or raise cc_sampling_rate to > {2.5 * fmax:g} Hz.",
                         st, prm + ("cc.cc_sampling_rate",)))
    if pp is not None:
        out += _band_issue("filter.preprocess", (fmin, fmax),
                           (_f(pp, "preprocess_highpass"),
                            _f(pp, "preprocess_lowpass")),
                           "filter band", "preprocessing band",
                           st + (_step_of(names, "preprocess"),), prm)
    cc = _layer(p, "cc")
    if cc is not None:
        maxlag = _f(cc, "maxlag")
        if maxlag and maxlag < 2.0 / fmin:
            out.append(Issue("warning", "filter.maxlag",
                             f"maxlag {maxlag:g} s holds less than 2 periods of "
                             f"the lowest filter frequency ({1 / fmin:g} s).",
                             f"Use maxlag ≥ {math.ceil(4 / fmin):g} s.",
                             st + (_step_of(names, "cc"),), ("cc.maxlag",) + prm))
    # pair types vs components
    if cc is not None:
        inter = _comps(_s(cc, "components_to_compute"))
        single = _comps(_s(cc, "components_to_compute_single_station"))
        if _yes(_s(flt, "CC", "Y")) and not inter:
            out.append(Issue("error", "filter.CC",
                             "filter.CC=Y but cc.components_to_compute is empty.",
                             "Set components_to_compute (e.g. ZZ) or CC=N.",
                             st, ("filter.CC", "cc.components_to_compute")))
        if _yes(_s(flt, "AC", "N")) and not [c for c in single if c[0] == c[-1]]:
            out.append(Issue("error", "filter.AC",
                             "filter.AC=Y but components_to_compute_single_station "
                             "has no autocorrelation (ZZ, EE, NN…).",
                             "Add e.g. ZZ to components_to_compute_single_station.",
                             st, ("filter.AC", "cc.components_to_compute_single_station")))
        if _yes(_s(flt, "SC", "N")) and not [c for c in single if c[0] != c[-1]]:
            out.append(Issue("error", "filter.SC",
                             "filter.SC=Y but components_to_compute_single_station "
                             "has no cross-component (ZE, ZN, EN…).",
                             "Add e.g. ZE,ZN,EN or set SC=N.",
                             st, ("filter.SC", "cc.components_to_compute_single_station")))
        if not (_yes(_s(flt, "CC", "Y")) or _yes(_s(flt, "AC", "N"))
                or _yes(_s(flt, "SC", "N"))):
            out.append(Issue("warning", "filter.pairs",
                             "CC, SC and AC are all N: this filter computes nothing.",
                             "Set at least one of filter.CC / SC / AC to Y.",
                             st, ("filter.CC", "filter.SC", "filter.AC")))
    return out


def _rule_components(p, names, ctx):
    cc, pp = _layer(p, "cc"), _layer(p, "preprocess")
    if cc is None or pp is None:
        return []
    out = []
    used = set()
    for c in (_comps(_s(cc, "components_to_compute"))
              + _comps(_s(cc, "components_to_compute_single_station"))):
        used |= set(c)
    avail = set(_comps(_s(pp, "preprocess_components", "E,N,Z")))
    if _yes(_s(pp, "rotate_to_zne", "N")) and {"1", "2"} & avail:
        avail |= {"E", "N"}          # 1, 2 become N, E after the rotation
    missing = sorted(used - avail - {"R", "T"})
    if missing:
        out.append(Issue("error", "cc.components",
                         f"Components {', '.join(missing)} are correlated but not "
                         f"preprocessed (preprocess_components = "
                         f"{','.join(sorted(avail))}).",
                         f"Add {','.join(missing)} to preprocess.preprocess_components.",
                         (_step_of(names, "preprocess"), _step_of(names, "cc")),
                         ("preprocess.preprocess_components", "cc.components_to_compute")))
    rot = _comps(_s(cc, "rotation_components"))
    if rot:
        need = {a + b for a in "ZEN" for b in "ZEN"}
        have = set(_comps(_s(cc, "components_to_compute")))
        if not need <= have:
            out.append(Issue("error", "cc.rotation_components",
                             f"rotation_components is set but components_to_compute "
                             f"lacks {', '.join(sorted(need - have))} (rotation needs "
                             f"all 9 Z/E/N combinations).",
                             "Set components_to_compute to ZZ,ZE,ZN,EZ,EE,EN,NZ,NE,NN.",
                             (_step_of(names, "cc"),),
                             ("cc.rotation_components", "cc.components_to_compute")))
        try:
            from .rotation import rotation_config_issues
            for msg in rotation_config_issues(p):
                out.append(Issue("warning", "cc.rotation_amplitude",
                                 f"Rotation: {msg}.",
                                 "Rotated components are only valid when Z/E/N "
                                 "amplitudes are preserved.",
                                 (_step_of(names, "cc"),), ("cc.rotation_components",)))
        except (AttributeError, KeyError):  # partial params (live check)
            pass
        out.append(Issue("info", "cc.rotation_run",
                         f"Rotated components ({', '.join(rot)}) are made by "
                         f"'msnoise cc rotate', after the stacks and before "
                         f"MWCS/stretching/WCT.",
                         "msnoise utils run-workflow runs it at the right place. "
                         "Step by step: msnoise cc rotate after msnoise cc refstack.",
                         (_step_of(names, "cc"),), ("cc.rotation_components",)))
    return out


def _lag_window_rule(p, names, ctx, cat, prefix, label):
    lay, cc = _layer(p, cat), _layer(p, "cc")
    if lay is None or cc is None:
        return []
    out = []
    maxlag = _f(cc, "maxlag")
    minlag = _f(lay, f"{prefix}_minlag")
    width = _f(lay, f"{prefix}_width")
    mode = str(_s(lay, f"{prefix}_lag", "static")).lower()
    v = _f(lay, f"{prefix}_v")
    st = (_step_of(names, cat), _step_of(names, "cc"))
    if maxlag is None or minlag is None or width is None:
        return out
    # minlag is the start (static) or the earliest start (dynamic, at
    # distance 0): the same limits apply in both modes
    if True:
        if minlag >= maxlag:
            out.append(Issue("error", f"{cat}.lag",
                             f"{label}: {prefix}_minlag {minlag:g} s ≥ maxlag "
                             f"{maxlag:g} s: empty lag window.",
                             f"Use {prefix}_minlag < {maxlag:g} s.",
                             st, (f"{cat}.{prefix}_minlag", "cc.maxlag")))
        elif minlag + width > maxlag:
            out.append(Issue("warning", f"{cat}.lag",
                             f"{label}: lag window {minlag:g}–{minlag + width:g} s "
                             f"is cut at maxlag {maxlag:g} s.",
                             f"Use {prefix}_width ≤ {maxlag - minlag:g} s.",
                             st, (f"{cat}.{prefix}_width", "cc.maxlag")))
    ac = _f(lay, f"{prefix}_ac_minlag")
    if ac is not None and ac + width > maxlag:
        out.append(Issue("warning", f"{cat}.lag",
                         f"{label}: single-station lag window {ac:g}–{ac + width:g} s "
                         f"is cut at maxlag {maxlag:g} s.",
                         f"Use {prefix}_ac_minlag + {prefix}_width ≤ {maxlag:g} s.",
                         st, (f"{cat}.{prefix}_ac_minlag", f"{cat}.{prefix}_width",
                              "cc.maxlag")))
    if mode == "dynamic" and v and ctx.get("distances") and minlag < maxlag:
        dmax = max(ctx["distances"])
        n_out = sum(1 for d in ctx["distances"] if d / v + minlag >= maxlag)
        if n_out:
            out.append(Issue("warning", f"{cat}.lag",
                             f"{label}: dynamic lag (distance / {v:g} km/s + "
                             f"{minlag:g} s) "
                             f"starts after maxlag {maxlag:g} s for {n_out} of "
                             f"{len(ctx['distances'])} pairs (max distance "
                             f"{dmax:.0f} km): no measurement for them.",
                             f"Raise maxlag above {dmax / v + minlag + (width or 0):.0f} s or "
                             f"{prefix}_v.", st, (f"{cat}.{prefix}_v", "cc.maxlag")))
    return out


def _rule_mwcs(p, names, ctx):
    m, flt = _layer(p, "mwcs"), _layer(p, "filter")
    if m is None or flt is None:
        return []
    out = []
    st = (_step_of(names, "mwcs"), _step_of(names, "filter"))
    fmin, fmax = _f(m, "freqmin"), _f(m, "freqmax")
    out += _band_issue("mwcs.band", (fmin, fmax),
                       (_f(flt, "freqmin"), _f(flt, "freqmax")),
                       f"MWCS band ({_step_of(names, 'mwcs')})",
                       f"filter band ({_step_of(names, 'filter')})",
                       st, ("mwcs.freqmin", "mwcs.freqmax"))
    wlen, step = _f(m, "mwcs_wlen"), _f(m, "mwcs_step")
    if wlen and fmin and wlen * fmin < 1:
        out.append(Issue("warning", "mwcs.wlen",
                         f"mwcs_wlen {wlen:g} s is shorter than one period of "
                         f"freqmin {fmin:g} Hz ({1 / fmin:g} s): unstable phase at "
                         f"low frequencies.",
                         f"Use mwcs_wlen ≥ {3 / fmin:g} s.",
                         st[:1], ("mwcs.mwcs_wlen", "mwcs.freqmin")))
    elif wlen and fmin and wlen * fmin < 3:
        out.append(Issue("info", "mwcs.wlen",
                         f"mwcs_wlen {wlen:g} s holds {wlen * fmin:.1f} periods "
                         f"at freqmin {fmin:g} Hz: if the CCF energy sits near "
                         f"freqmin, dt is underestimated (about 15 % at 2 "
                         f"periods on synthetics).",
                         f"Use mwcs_wlen ≥ {3 / fmin:g} s (and dtt_width ≥ 3 "
                         f"windows), or a higher band.",
                         st[:1], ("mwcs.mwcs_wlen", "mwcs.freqmin")))
    # K = (fmax - fmin) * wlen independent frequencies per window. Monte
    # Carlo (0.5-2 and 2-8 Hz, SNR 1 and 3): K < 2.5, dv/v 0.15-0.77 of the
    # truth and dt/t errors 1.5-20x too small (cycle skips the window errors
    # do not see); K 3-4.5, dv/v 0.74-0.95; K >= 5, 0.95-1.0.
    K = (fmax - fmin) * wlen if (wlen and fmin and fmax) else None
    if K is not None and K < 5:
        bad = K < 2.5
        out.append(Issue("error" if bad else "warning", "mwcs.bandwidth",
                         f"Band {fmin:g}–{fmax:g} Hz × mwcs_wlen {wlen:g} s = "
                         f"{K:.2g} independent frequencies per window: "
                         + ("the window delays skip cycles, dv/v is a fraction "
                            "of the true one (0.15–0.8 on synthetics below 2.5) "
                            "and its errors are 1.5–20× too small."
                            if bad else
                            "dv/v is underestimated at low SNR (0.75–0.95 on "
                            "synthetics at 3–4.5, SNR 1–3; 0.95–1 from 5)."),
                         f"Use mwcs_wlen ≥ {5 / (fmax - fmin):.3g} s or a wider band.",
                         st[:1], ("mwcs.mwcs_wlen", "mwcs.freqmin", "mwcs.freqmax")))
    if wlen and step and step > wlen / 2:
        out.append(Issue("warning", "mwcs.step",
                         f"mwcs_step {step:g} s > mwcs_wlen/2 ({wlen / 2:g} s): "
                         f"windows barely overlap, parts of the coda weigh "
                         f"little in the fit.",
                         f"Use mwcs_step ≤ {wlen / 2:g} s (wlen/4–wlen/6 usual).",
                         st[:1], ("mwcs.mwcs_step",)))
    return out


def _rule_mwcs_dtt(p, names, ctx):
    out = _lag_window_rule(p, names, ctx, "mwcs_dtt", "dtt", "MWCS dt/t")
    d = _layer(p, "mwcs_dtt")
    m = _layer(p, "mwcs")
    if d is not None and m is not None:
        wlen = _f(m, "mwcs_wlen")
        width = _f(d, "dtt_width")
        step = _f(m, "mwcs_step")
        sides = 1 if str(_s(d, "dtt_sides", "both")).lower() in ("left", "right") else 2
        if wlen and width and step and width >= wlen:
            # windows entirely inside the lag window (mwcs_dtt_fit); the fit
            # needs 3 that pass the coherence and error cuts (m0: 2)
            n = sides * (int((width - wlen) / step + 1e-9) + 1)
            if n < 6:
                k = -(-6 // sides)
                out.append(Issue("warning", "mwcs_dtt.width",
                                 f"The dt/t lag window holds {n} MWCS windows "
                                 f"({wlen:g} s every {step:g} s in {width:g} s"
                                 f"{', both sides' if sides == 2 else ''}); m needs 3 "
                                 f"that pass dtt_mincoh, m0 2: many days will be NaN.",
                                 f"Use dtt_width ≥ {wlen + (k - 1) * step:g} s or a "
                                 f"smaller mwcs_step.",
                                 (_step_of(names, "mwcs_dtt"), _step_of(names, "mwcs")),
                                 ("mwcs_dtt.dtt_width", "mwcs.mwcs_wlen", "mwcs.mwcs_step")))
        if wlen and width and width < wlen:
            out.append(Issue("error", "mwcs_dtt.width",
                             f"dtt_width {width:g} s < mwcs_wlen {wlen:g} s: no "
                             f"MWCS window fits in the lag window.",
                             f"Use dtt_width ≥ {3 * wlen:g} s.",
                             (_step_of(names, "mwcs_dtt"),),
                             ("mwcs_dtt.dtt_width", "mwcs.mwcs_wlen")))
        fmin = _f(m, "freqmin")
        if fmin and width and width * fmin < 3:
            out.append(Issue("info", "mwcs_dtt.periods",
                             f"dtt_width {width:g} s holds {width * fmin:.1f} periods "
                             f"of the MWCS freqmin {fmin:g} Hz: few cycles, a "
                             f"large dt/t error.",
                             f"Use dtt_width ≥ {3 / fmin:g} s if the coda is above the "
                             f"noise there, or a higher band.",
                             (_step_of(names, "mwcs_dtt"),),
                             ("mwcs_dtt.dtt_width", "mwcs.freqmin")))
    return out


def _rule_spectro(p, names, ctx):
    """Spectroscopy: quefrency band within the lags, band within the filter."""
    s = _layer(p, "spectro")
    if s is None:
        return []
    out, step = [], (_step_of(names, "spectro"),)
    qmin, qmax = _f(s, "spectro_qmin"), _f(s, "spectro_qmax")
    cc = _layer(p, "cc")
    maxlag = _f(s, "spectro_maxlag") or (_f(cc, "maxlag") if cc is not None else None)
    if qmin is not None and qmax is not None and qmin >= qmax:
        out.append(Issue("error", "spectro.q", f"spectro_qmin {qmin:g} s ≥ spectro_qmax {qmax:g} s.",
                         "Use e.g. 1 and 5.", step, ("spectro.spectro_qmin", "spectro.spectro_qmax")))
    if qmax is not None and maxlag and qmax > maxlag:
        out.append(Issue("error", "spectro.qmax",
                         f"spectro_qmax {qmax:g} s is beyond the lags used ({maxlag:g} s): "
                         f"the spectrum holds no fluctuation that slow.",
                         "Lower spectro_qmax, or raise cc.maxlag / spectro_maxlag.",
                         step, ("spectro.spectro_qmax",)))
    flt = _layer(p, "filter")
    fb = (_f(flt, "freqmin"), _f(flt, "freqmax")) if flt is not None else (None, None)
    band = (None, None)
    if None not in fb:
        from .spectro import default_band
        band = default_band((_f(s, "spectro_freqmin", 0.0), _f(s, "spectro_freqmax", 0.0)), fb)
    if None not in fb and None not in band:
        out += _band_issue("spectro.band", band, fb, "spectro band", "filter band", step,
                           ("spectro.spectro_freqmin", "spectro.spectro_freqmax"), hard=False)
        if band[0] < 1.15 * fb[0] or band[1] > fb[1] / 1.15:
            out.append(Issue("warning", "spectro.band_edge",
                             f"spectro band {band[0]:g}–{band[1]:g} Hz reaches the filter "
                             f"roll-off ({fb[0]:g}–{fb[1]:g} Hz): the smooth part of the "
                             f"spectrum is near zero there and df/f is biased or NaN.",
                             f"Use about {1.2 * fb[0]:.3g}–{fb[1] / 1.2:.3g} Hz (or 0 for both).",
                             step, ("spectro.spectro_freqmin", "spectro.spectro_freqmax")))
        if None not in (qmin, qmax) and qmax > qmin and band[1] > band[0]:
            n = 2 * (qmax - qmin) * (band[1] - band[0])
            if n < 20:
                out.append(Issue("warning", "spectro.dof",
                                 f"About {n:.0f} independent spectral values in "
                                 f"{band[0]:g}–{band[1]:g} Hz for q {qmin:g}–{qmax:g} s: "
                                 f"df/f will be poorly constrained.",
                                 "Widen the band or the quefrency range.", step,
                                 ("spectro.spectro_qmax",)))
    if qmin is not None and qmin < 2:
        out.append(Issue("info", "spectro.qmin",
                         f"spectro_qmin {qmin:g} s: when the source spectrum changes, "
                         f"its slow variations leak into the fluctuations (±10–20 % "
                         f"scatter of df/f per pair on synthetics; ±2–6 % with q 2–15 s).",
                         "Use spectro_qmin ≥ 2 s when the noise sources vary.", step,
                         ("spectro.spectro_qmin",)))
    if cc is not None:
        altered = []
        if str(_s(cc, "whitening", "A")).strip().upper() != "N":
            altered.append(f"whitening={_s(cc, 'whitening', 'A')} (inter-station and "
                           f"cross-component CCFs)")
        if str(_s(cc, "cc_type_single_station_AC", "PCC")).strip().upper() == "PCC":
            altered.append("PCC autocorrelations")
        if altered:
            out.append(Issue("info", "spectro.amplitudes",
                             "Spectroscopy reads the amplitude spectrum of the stacks; "
                             + " and ".join(altered) + " reshape it (the stacked amplitude "
                             "then reflects phase coherence, not power). Not validated: "
                             "compare df/f with stretching or wavelet dv/v.",
                             "For autocorrelations: cc_type_single_station_AC=CC, no "
                             "temporal normalisation.", step,
                             ("cc.whitening", "cc.cc_type_single_station_AC")))
    mx = _f(s, "spectro_max")
    if mx is not None and not (0 < mx <= 0.2):
        out.append(Issue("warning", "spectro.max", f"spectro_max {mx:g} (fraction): typical "
                         f"values are 0.005–0.05.", "Use e.g. 0.02.", step,
                         ("spectro.spectro_max",)))
    return out


def _rule_stretching(p, names, ctx):
    out = _lag_window_rule(p, names, ctx, "stretching", "stretching", "Stretching")
    s = _layer(p, "stretching")
    if s is not None:
        mx = _f(s, "stretching_max")
        if mx is not None and not (0 < mx <= 0.2):
            out.append(Issue("warning", "stretching.max",
                             f"stretching_max {mx:g} (fraction): typical values "
                             f"are 0.005–0.05.", "Use e.g. 0.02.",
                             (_step_of(names, "stretching"),),
                             ("stretching.stretching_max",)))
        flt = _layer(p, "filter")
        fmin = _f(flt, "freqmin") if flt is not None else None
        width = _f(s, "stretching_width")
        if fmin and width and width * fmin < 3:
            out.append(Issue("info", "stretching.periods",
                             f"stretching_width {width:g} s holds {width * fmin:.1f} "
                             f"periods of the filter freqmin {fmin:g} Hz: few cycles, "
                             f"a large dv/v error.",
                             f"Use stretching_width ≥ {3 / fmin:g} s if the coda is "
                             f"above the noise there.",
                             (_step_of(names, "stretching"),),
                             ("stretching.stretching_width", "filter.freqmin")))
        # half width of the correlation peak against the stretch, at the
        # earliest window (static start): 0.187 / (fc t_rms), fc the band
        # centre, t_rms the rms lag of the window (within 20 % of measured)
        fmax = _f(flt, "freqmax") if flt is not None else None
        minlag = _f(s, "stretching_minlag")
        nst = _f(s, "stretching_nsteps")
        if fmin and fmax and width and minlag is not None and mx:
            t1, t2 = max(minlag, 0.0), max(minlag, 0.0) + width
            t_rms = math.sqrt((t2 ** 3 - t1 ** 3) / (3 * width))
            hw = 0.187 / ((fmin + fmax) / 2 * t_rms)
            if hw > mx:
                out.append(Issue("warning", "stretching.resolution",
                                 f"The correlation peak is about ±{100 * hw:.2g} % wide "
                                 f"(half width; band {fmin:g}–{fmax:g} Hz, lags "
                                 f"{t1:g}–{t2:g} s), wider than the search range "
                                 f"±{100 * mx:.2g} %: the maximum often lands on the "
                                 f"edges (NaN) and dv/v is poorly resolved.",
                                 f"Raise stretching_max to ≥ {2 * hw:.2g}, or use later / "
                                 f"longer lag windows or a higher band.",
                                 (_step_of(names, "stretching"),),
                                 ("stretching.stretching_max", "stretching.stretching_minlag",
                                  "stretching.stretching_width")))
            elif mx > 20 * hw:
                # simulated (band-passed noise, one window): at coherence
                # 0.3 the maximum lands off the true peak in 4-9 % of the
                # measurements at 5-10 half widths, 17-20 % at 30; none
                # at coherence >= 0.5
                out.append(Issue("info", "stretching.range",
                                 f"stretching_max ±{100 * mx:.2g} % spans {mx / hw:.0f} "
                                 f"half widths of the correlation peak (±{100 * hw:.2g} %; "
                                 f"band {fmin:g}–{fmax:g} Hz, lags {t1:g}–{t2:g} s): "
                                 f"where the coherence is low (≲ 0.3) the maximum "
                                 f"often lands on a noise peak (outliers of up to "
                                 f"±{100 * mx:.2g} %).",
                                 f"Use stretching_max ≈ {10 * hw:.2g} (10 half widths) "
                                 f"unless dv/v is expected beyond ±{100 * 10 * hw:.2g} %.",
                                 (_step_of(names, "stretching"),),
                                 ("stretching.stretching_max",)))
            if nst and nst > 1 and 2 * mx / (nst - 1) > hw / 10:
                out.append(Issue("info", "stretching.nsteps",
                                 f"Stretching step {100 * 2 * mx / (nst - 1):.2g} % is "
                                 f"more than a tenth of the peak half width "
                                 f"({100 * hw:.2g} %): dv/v is quantised.",
                                 f"Use stretching_nsteps ≥ {int(math.ceil(20 * mx / hw)) + 1}.",
                                 (_step_of(names, "stretching"),),
                                 ("stretching.stretching_nsteps",)))
    return out


def _rule_band_follows(p, names, ctx):
    """An explicit MWCS or WCT band that differs from the filter band."""
    from ..params import AUTO_BANDS
    auto = getattr(p, "_auto_bands", {})
    out = []
    for cat, lo, hi, parent, plo, phi in AUTO_BANDS:
        if parent != "filter":
            continue
        own, par = _layer(p, cat), _layer(p, parent)
        if own is None or par is None or f"{cat}.{lo}" in auto or f"{cat}.{hi}" in auto:
            continue
        a, b, c, d = _f(own, lo), _f(own, hi), _f(par, plo), _f(par, phi)
        if None in (a, b, c, d) or (abs(a - c) < 1e-9 and abs(b - d) < 1e-9):
            continue
        st = _step_of(names, cat)
        out.append(Issue("info", f"{cat}.band_fixed",
                         f"{st} uses its own band {a:g}–{b:g} Hz, not the band of "
                         f"{_step_of(names, 'filter')} ({c:g}–{d:g} Hz).",
                         f"Leave {lo} and {hi} empty to follow the filter band "
                         f"(button on the step page of the web interface).",
                         (st, _step_of(names, "filter")), (f"{cat}.{lo}", f"{cat}.{hi}")))
    return out


def _rule_wavelet(p, names, ctx):
    w, flt = _layer(p, "wavelet"), _layer(p, "filter")
    out = []
    raw = (_s(w, "wavelet_type", "") or "").strip() if w is not None else ""
    if raw:
        import ast
        kind = ""
        try:
            val = ast.literal_eval(raw)
            ok = isinstance(val, tuple)
            kind = str(val[0]).lower() if ok and val else ""
        except (ValueError, SyntaxError):
            ok = False
        if kind in ("dog", "mexicanhat", "mexican_hat"):
            out.append(Issue("error", "wavelet.wavelet_type",
                             f"wavelet_type {raw}: a real wavelet has no phase, so no delay: "
                             f"dv/v would be 0 everywhere.",
                             "Use a complex wavelet: ('Morlet', 6.) or ('Paul', 4).",
                             (_step_of(names, "wavelet"),), ("wavelet.wavelet_type",)))
        if not ok:      # every wavelet batch would fail on it
            out.append(Issue("error", "wavelet.wavelet_type",
                             f"wavelet_type {raw!r} is not a tuple like ('Morlet', 6.).",
                             "Set e.g. ('Morlet', 6.), or leave it empty (Morlet 6).",
                             (_step_of(names, "wavelet"),), ("wavelet.wavelet_type",)))
    if w is not None and flt is not None:
        out += _band_issue("wavelet.band",
                           (_f(w, "wct_freqmin"), _f(w, "wct_freqmax")),
                           (_f(flt, "freqmin"), _f(flt, "freqmax")),
                           f"WCT band ({_step_of(names, 'wavelet')})",
                           f"filter band ({_step_of(names, 'filter')})",
                           (_step_of(names, "wavelet"), _step_of(names, "filter")),
                           ("wavelet.wct_freqmin", "wavelet.wct_freqmax"))
    wd = _layer(p, "wavelet_dtt")
    if wd is not None and w is not None:
        out += _band_issue("wavelet_dtt.band",
                           (_f(wd, "wct_dtt_freqmin"), _f(wd, "wct_dtt_freqmax")),
                           (_f(w, "wct_freqmin"), _f(w, "wct_freqmax")),
                           "WCT dt/t band", "WCT band",
                           (_step_of(names, "wavelet_dtt"), _step_of(names, "wavelet")),
                           ("wavelet_dtt.wct_dtt_freqmin", "wavelet_dtt.wct_dtt_freqmax"))
        cc = _layer(p, "cc")
        fmin = _f(wd, "wct_dtt_freqmin")
        cyc, minlag = _f(wd, "wct_codacycles"), _f(wd, "wct_minlag")
        wwid = _f(wd, "wct_width") or 0.0
        maxlag = _f(cc, "maxlag") if cc is not None else None
        v = _f(wd, "wct_v")
        dynamic = str(_s(wd, "wct_lag", "static")).lower() == "dynamic" and v
        dmax = max(ctx["distances"]) / v if dynamic and ctx.get("distances") else 0.0
        if fmin and cyc and minlag is not None and maxlag and \
                dmax + minlag + 2 / fmin + max(cyc / fmin, wwid) > maxlag:
            start = f"{dmax + minlag:.3g} s{' for the farthest pair' if dmax else ''}"
            out.append(Issue("warning" if not dmax else "info", "wavelet_dtt.lag",
                             f"At {fmin:g} Hz the WCT lag window "
                             f"({start} + 1 period + {max(cyc / fmin, wwid):g} s, plus one "
                             f"period before the trace edge = "
                             f"{dmax + minlag + 2 / fmin + max(cyc / fmin, wwid):.3g} s) exceeds maxlag "
                             f"{maxlag:g} s: low frequencies get few samples, "
                             f"or samples distorted by the edge of the trace.",
                             "Raise wct_dtt_freqmin, raise maxlag, or lower "
                             "wct_codacycles / wct_width.",
                             (_step_of(names, "wavelet_dtt"),),
                             ("wavelet_dtt.wct_dtt_freqmin", "wavelet_dtt.wct_codacycles",
                              "wavelet_dtt.wct_width")))
        # phase wrap: the WCT delay is the phase / (2 pi f), unambiguous while
        # |dt| = |dv/v| t < 1 / (2 f): at the highest frequency and the end of
        # its lag window, larger dv/v wrap and are measured wrong. The phasor
        # fit tells the right branch from the next one when the window is at
        # least as long as its middle lag (their delays then differ by half a
        # period at its ends)
        fmax = _f(wd, "wct_dtt_freqmax")
        wfit = str(_s(wd, "wct_fit", "phasor")).lower()
        phasor = wfit in ("phasor", "auto")
        if fmax and cyc and minlag is not None:
            t_end = dmax + minlag + 1 / fmax + max(cyc / fmax, wwid)
            lim = 1.0 / (2 * fmax * t_end)
            mdt = _f(wd, "wct_maxdtt") or 0.02
            length = max(cyc / fmax, wwid)
            if lim < mdt and not (phasor and length >= t_end - length / 2):
                out.append(Issue("warning" if lim < 0.002 else "info", "wavelet_dtt.wrap",
                                 f"At {fmax:g} Hz and lag {t_end:.3g} s (end of its window"
                                 f"{', farthest pair' if dmax else ''}), the WCT phase wraps for "
                                 f"|dv/v| > {100 * lim:.2g} %: larger changes are measured "
                                 f"wrong (the delay exceeds half a period).",
                                 f"{'Raise wct_width' if phasor else 'Set wct_fit = phasor'}, lower "
                                 f"wct_dtt_freqmax or wct_minlag, or set wct_maxdtt "
                                 f"≤ {lim:.2g} to reject such points.",
                                 (_step_of(names, "wavelet_dtt"),),
                                 ("wavelet_dtt.wct_fit", "wavelet_dtt.wct_dtt_freqmax",
                                  "wavelet_dtt.wct_minlag", "wavelet_dtt.wct_maxdtt")))
    if w is not None:
        nt = _f(w, "wct_nt")
        if nt is not None and nt > 2:
            out.append(Issue("warning", "wavelet.nt",
                             f"wct_nt {nt:g}: time smoothing of σ = √(2·nt) = "
                             f"{(2 * nt) ** 0.5:.1f} wavelet scales mixes lags "
                             f"with different dt and pulls dv/v towards 0 "
                             f"(values from before the 0.25 default?).",
                             "Use wct_nt = 0.25.",
                             (_step_of(names, "wavelet"),), ("wavelet.wct_nt",)))
    wv = _layer(p, "wavelet_dtt_dvv")
    if wv is not None and wd is not None:
        out += _band_issue("wavelet_dtt_dvv.band",
                           (_f(wv, "dvv_freqmin"), _f(wv, "dvv_freqmax")),
                           (_f(wd, "wct_dtt_freqmin"), _f(wd, "wct_dtt_freqmax")),
                           "WCT dv/v band", "WCT dt/t band",
                           (_step_of(names, "wavelet_dtt_dvv"),),
                           ("wavelet_dtt_dvv.dvv_freqmin", "wavelet_dtt_dvv.dvv_freqmax"))
    return out


def _rule_reference(p, names, ctx):
    r, g = _layer(p, "refstack"), _layer(p, "global")
    if r is None:
        return []
    out = []
    rb, re_ = str(_s(r, "ref_begin")), str(_s(r, "ref_end"))
    st = (_step_of(names, "refstack"),)
    rolling = rb.strip().startswith("-")
    if rolling:
        import pandas as pd
        from .workflow import parse_rolling_ref
        try:
            span0 = str(re_).strip() == "0" and not rb.strip().lstrip("-").isdigit()
            kind, b, e = parse_rolling_ref(rb, "0D" if span0 else re_)
        except ValueError as exc:
            return [Issue("error", "refstack.rolling", str(exc),
                          "Use e.g. ref_begin=-5, ref_end=-1 (windows) or "
                          "ref_begin=-5D, ref_end=-1D (time spans).", st,
                          ("refstack.ref_begin", "refstack.ref_end"))]
        if kind == "rows" and e >= 0:
            out.append(Issue("warning", "refstack.rolling",
                             f"ref_end={e} would include the current window; it is "
                             f"read as -1.", "Use ref_end=-1.", st, ("refstack.ref_end",)))
        stk = _layer(p, "stack")
        if stk is not None:
            sd = _date(_s(g, "startdate")) if g is not None else None
            ed = _date(_s(g, "enddate")) if g is not None else None
            for ms in (_s(stk, "mov_stack", []) or []):
                try:
                    W, S = pd.to_timedelta(ms[0]), pd.to_timedelta(ms[1])
                    k = W / S
                    n_win = ((ed - sd).days + 1) * pd.Timedelta("1D") / S \
                        if sd and ed else None
                except (ValueError, TypeError, IndexError):
                    continue  # unreadable mov_stack: stack.mov_stack reports it
                # in windows of this moving stack
                if kind == "rows":
                    e_w, b_w, e_txt = e, b, f"{e}"
                    fix = f"Use ref_end ≤ {-int(math.ceil(k))}."
                else:
                    e_w = min(-1, math.floor(e / S))
                    b_w = math.ceil(b / S)
                    e_txt = str(re_)
                    fix = f"Use ref_end ≤ -{ms[0]}."
                if kind == "span" and b_w > e_w:
                    out.append(Issue("error", "refstack.rolling_empty",
                                     f"Moving stack {ms[0]}/{ms[1]}: the rolling "
                                     f"reference {rb} … {re_} holds no window "
                                     f"(step {ms[1]}).",
                                     f"Widen it to at least one step ({ms[1]}).", st,
                                     ("refstack.ref_begin", "refstack.ref_end")))
                    continue
                first = max(1, -e_w)
                if n_win is not None and n_win <= first:
                    out.append(Issue("warning", "refstack.rolling_short",
                                     f"Moving stack {ms[0]}/{ms[1]}: the project has "
                                     f"{int(n_win)} windows, the rolling reference "
                                     f"needs {first} before the first dv/v: no dv/v "
                                     f"will be computed.",
                                     "Use ref_end closer to -1 or a fixed reference "
                                     "(dates).", st, ("refstack.ref_end",)))
                elif n_win is not None:
                    out.append(Issue("info", "refstack.rolling_start",
                                     f"Rolling reference: the first {first} window(s) of "
                                     f"each series have no reference and get no dv/v.",
                                     "", st, ("refstack.ref_end",)))
                if k > 1 and e_w > -k:
                    out.append(Issue("warning", "refstack.rolling_overlap",
                                     f"Moving stack {ms[0]}/{ms[1]}: the "
                                     f"{int(k) - 1} previous windows share days with "
                                     f"the current one, so the rolling reference "
                                     f"(ref_end={e_txt}) contains the current data and "
                                     f"damps dv/v.",
                                     fix, st + (_step_of(names, "stack"),),
                                     ("refstack.ref_end", "stack.mov_stack")))
        return out
    b, e = _date(rb), _date(re_)
    if b is None or e is None:
        return [Issue("error", "refstack.dates",
                      f"ref_begin/ref_end must be dates (YYYY-MM-DD), negative "
                      f"integers or negative time spans, got {rb!r}/{re_!r}.", "Fix the dates.", st,
                      ("refstack.ref_begin", "refstack.ref_end"))]
    if b > e:
        out.append(Issue("error", "refstack.dates",
                         f"ref_begin {b} is after ref_end {e}.", "Swap them.", st,
                         ("refstack.ref_begin", "refstack.ref_end")))
    if g is not None:
        sd, ed = _date(_s(g, "startdate")), _date(_s(g, "enddate"))
        if sd and ed and (e < sd or b > ed):
            out.append(Issue("error", "refstack.period",
                             f"Reference period {b}–{e} is outside the processing "
                             f"period {sd}–{ed}: no reference can be built.",
                             "Move ref_begin/ref_end inside startdate/enddate.",
                             st, ("refstack.ref_begin", "refstack.ref_end",
                                  "global.startdate", "global.enddate")))
    dr = ctx.get("data_range")
    if dr and (e < dr[0] or b > dr[1]) and str(b) != "1970-01-01":
        out.append(Issue("warning", "refstack.data",
                         f"No data in the reference period {b}–{e} yet: the "
                         f"scanned data cover {dr[0]}–{dr[1]}, so the "
                         f"reference jobs will fail.",
                         "Move ref_begin/ref_end to a period with data.",
                         st, ("refstack.ref_begin", "refstack.ref_end")))
    return out


def _rule_dvv_reconstruct(p, names, ctx):
    """Rolling reference: the dv/v aggregation must reconstruct the series."""
    r = _layer(p, "refstack")
    if r is None or not str(_s(r, "ref_begin")).strip().startswith("-"):
        return []
    out = []
    for cat in ("mwcs_dtt_dvv", "stretching_dvv", "wavelet_dtt_dvv", "spectro_dvv"):
        lay = _layer(p, cat)
        if lay is None:
            continue
        v = str(_s(lay, "dvv_reconstruct", "Y")).strip()
        if v.lower() != "deconvolve" and not _yes(v):
            out.append(Issue("warning", f"{cat}.reconstruct",
                             "Rolling reference with dvv_reconstruct=N: the dv/v "
                             "files hold changes relative to the previous windows "
                             "(a constant is invisible, a step shows as a pulse), "
                             "not a dv/v time series.",
                             f"Set {cat}.dvv_reconstruct=Y.",
                             (_step_of(names, cat), _step_of(names, "refstack")),
                             (f"{cat}.dvv_reconstruct", "refstack.ref_begin")))
        sm = _f(lay, "dvv_reconstruct_smooth")
        if sm is not None and not sm > 0:
            out.append(Issue("error", f"{cat}.reconstruct_smooth",
                             f"dvv_reconstruct_smooth = {sm:g}: the reconstruction needs a "
                             f"positive regularisation (the system is singular without it).",
                             "Use 0.001–0.1 (default 0.01).",
                             (_step_of(names, cat),), (f"{cat}.dvv_reconstruct_smooth",)))
        anc = str(_s(lay, "dvv_reconstruct_anchor", "")).strip()
        if anc:
            try:
                from .dvv_reconstruct import parse_anchor
                a = parse_anchor(anc)
                bad = a is not None and a[0] > a[1]
            except (ValueError, TypeError):
                bad = True
            if bad:
                out.append(Issue("error", f"{cat}.reconstruct_anchor",
                                 f"dvv_reconstruct_anchor={anc!r} is not a period "
                                 f"'YYYY-MM-DD,YYYY-MM-DD' (start before end).",
                                 "Fix it, or leave it empty.",
                                 (_step_of(names, cat),),
                                 (f"{cat}.dvv_reconstruct_anchor",)))
    return out


# parameters that must be > 0 (category, name, label)
_POSITIVE = [
    ("preprocess", "cc_sampling_rate"), ("cc", "cc_sampling_rate"), ("cc", "maxlag"),
    ("cc", "corr_duration"), ("mwcs", "mwcs_wlen"), ("mwcs", "mwcs_step"),
    ("mwcs_dtt", "dtt_width"), ("mwcs_dtt", "dtt_v"), ("stretching", "stretching_width"),
    ("stretching", "stretching_v"), ("stretching", "stretching_nsteps"),
    ("stretching", "stretching_max"), ("wavelet", "wct_vpo"),
    ("wavelet_dtt", "wct_codacycles"), ("wavelet_dtt", "wct_v"),
    ("psd", "psd_ppsd_length"),
    ("amplitude", "amp_envelope_rate"), ("amplitude", "amp_stats_window"),
    ("amplitude", "amp_filter_order"),
]


def _rule_positive(p, names, ctx):
    out = []
    for cat, name in _POSITIVE:
        lay = _layer(p, cat)
        if lay is None:
            continue
        v = _f(lay, name)
        if v is not None and v <= 0:
            out.append(Issue("error", f"{cat}.positive", f"{name} = {v:g} must be > 0.",
                             f"Set {cat}.{name} to a positive value.",
                             (_step_of(names, cat),), (f"{cat}.{name}",)))
    for cat, name in (("mwcs_dtt", "dtt_minlag"), ("stretching", "stretching_minlag"),
                      ("wavelet_dtt", "wct_minlag"), ("mwcs_dtt", "dtt_ac_minlag"),
                      ("stretching", "stretching_ac_minlag"),
                      ("wavelet_dtt", "wct_ac_minlag")):
        lay = _layer(p, cat)
        v = _f(lay, name) if lay is not None else None
        if v is not None and v < 0:
            out.append(Issue("error", f"{cat}.positive", f"{name} = {v:g} must be ≥ 0.",
                             f"Set {cat}.{name} ≥ 0.", (_step_of(names, cat),),
                             (f"{cat}.{name}",)))
    return out


def _rule_stack(p, names, ctx):
    import pandas as pd
    stk = _layer(p, "stack")
    if stk is None:
        return []
    out = []
    cc = _layer(p, "cc")
    dur = _f(cc, "corr_duration") if cc is not None else None
    for ms in (_s(stk, "mov_stack", []) or []):
        try:
            W, S = pd.to_timedelta(ms[0]), pd.to_timedelta(ms[1])
        except (ValueError, TypeError, IndexError):
            out.append(Issue("error", "stack.mov_stack",
                             f"mov_stack entry {ms!r} is not a (window, step) pair "
                             f"of durations.", "Use e.g. (('1D','1D'),('10D','1D')).",
                             (_step_of(names, "stack"),), ("stack.mov_stack",)))
            continue
        if W < S:
            out.append(Issue("warning", "stack.mov_stack",
                             f"Moving stack {ms[0]} every {ms[1]}: the window is shorter "
                             f"than the step, days between windows are skipped.",
                             f"Use a window ≥ the step, e.g. ('{ms[1]}','{ms[1]}').",
                             (_step_of(names, "stack"),), ("stack.mov_stack",)))
        _keep_all = cc is None or str(_s(cc, "keep_all", True)) not in ("False", "N")
        if not _keep_all and min(W, S) < pd.Timedelta("1D"):
            out.append(Issue("error", "stack.mov_stack",
                             f"Moving stack {ms[0]} every {ms[1]} is shorter than a day, "
                             f"but cc.keep_all=N only keeps one daily CCF.",
                             "Set cc.keep_all=Y, or use windows and steps ≥ 1D.",
                             (_step_of(names, "stack"),), ("stack.mov_stack", "cc.keep_all")))
        if dur and S.total_seconds() < dur and _keep_all:
            out.append(Issue("warning", "stack.mov_stack",
                             f"Moving-stack step {ms[1]} is shorter than corr_duration "
                             f"({dur:g} s): most windows are empty.",
                             "Use a step ≥ corr_duration.", (_step_of(names, "stack"),),
                             ("stack.mov_stack", "cc.corr_duration")))
    return out


def _rule_band_scale(p, names, ctx):
    """Parameters in seconds or Hz that depend on the filter band.

    They only make sense relative to the band (they were tuned for 0.1–1 Hz).
    """
    import ast
    import pandas as pd
    flt = _layer(p, "filter")
    if flt is None:
        return []
    fmin, fmax = _f(flt, "freqmin"), _f(flt, "freqmax")
    if not fmin or not fmax or fmin >= fmax:
        return []
    out = []
    fst = _step_of(names, "filter")
    cc = _layer(p, "cc")
    if cc is not None:
        cst = _step_of(names, "cc")
        ramn = _f(cc, "ramn_window")
        if -2 in (_f(cc, "time_norm_before_whiten"), _f(cc, "time_norm_after_whiten")) \
                and ramn and ramn < 0.25 / fmin:
            out.append(Issue("info", "cc.ramn_window",
                             f"ramn_window {ramn:g} s (half-length) is short for the "
                             f"longest period of the filter band ({1 / fmin:g} s): "
                             f"the running mean follows the signal itself there.",
                             f"Use ramn_window ≈ {0.25 / fmin:g}–{0.5 / fmin:g} s "
                             f"(Bensen et al. 2007: window ≈ half the longest period).",
                             (cst, fst), ("cc.ramn_window", "filter.freqmin")))
    for cat in ("cc", "stack", "refstack"):
        lay = _layer(p, cat)
        if lay is None:
            continue
        st = _step_of(names, cat)
        if str(_s(lay, "stack_method", "linear")).lower() == "pws":
            gate = _f(lay, "pws_timegate")
            if gate and gate < 1 / fmin:
                out.append(Issue("info", f"{cat}.pws_timegate",
                                 f"pws_timegate {gate:g} s is shorter than the longest "
                                 f"period of the filter band ({1 / fmin:g} s): the "
                                 f"phase coherence is averaged over less than a cycle.",
                                 f"Use pws_timegate ≥ {1 / fmin:g} s.",
                                 (st, fst), (f"{cat}.pws_timegate", "filter.freqmin")))
        if cat != "cc" and _yes(_s(lay, "wienerfilt", "N")):
            try:
                nlen = pd.to_timedelta(_s(lay, "wiener_nlen", "")).total_seconds()
            except (ValueError, TypeError):
                nlen = None
            if nlen and nlen > 1 / fmax:
                out.append(Issue("warning", f"{cat}.wiener_nlen",
                                 f"wiener_nlen {nlen:g} s spans more than a period of "
                                 f"the filter's freqmax ({1 / fmax:g} s): the local "
                                 f"mean of the Wiener filter smooths the CCF waveform.",
                                 f"Use wiener_nlen ≤ {1 / fmax:g} s.",
                                 (st, fst), (f"{cat}.wiener_nlen", "filter.freqmax")))
    pp = _layer(p, "preprocess")
    if pp is not None and _yes(_s(pp, "remove_response", "N")):
        try:
            pf = _s(pp, "response_prefilt", "")
            pf = [float(x) for x in (ast.literal_eval(pf) if isinstance(pf, str) else pf)]
        except (ValueError, TypeError, SyntaxError):
            pf = None
        if pf and len(pf) == 4 and (pf[1] > fmin or pf[2] < fmax):
            out.append(Issue("warning", "preprocess.response_prefilt",
                             f"response_prefilt ({', '.join(f'{x:g}' for x in pf)}) Hz "
                             f"does not keep the filter band {fmin:g}–{fmax:g} Hz flat "
                             f"(flat between {pf[1]:g} and {pf[2]:g} Hz).",
                             f"Use f2 ≤ {fmin:g} Hz and f3 ≥ {fmax:g} Hz.",
                             (_step_of(names, "preprocess"), fst),
                             ("preprocess.response_prefilt", "filter.freqmin",
                              "filter.freqmax")))
    return out


def _rule_normalisation(p, names, ctx):
    """Time normalisation on a band wider than the filter band.

    One-bit, RAMN, low clip or PCC (background: :ref:`project_checks`).
    """
    flt, cc, pp = _layer(p, "filter"), _layer(p, "cc"), _layer(p, "preprocess")
    if flt is None or cc is None:
        return []
    fmin, fmax = _f(flt, "freqmin"), _f(flt, "freqmax")
    if not fmin or not fmax or fmin >= fmax:
        return []
    out = []
    fst, cst = _step_of(names, "filter"), _step_of(names, "cc")
    win = _f(cc, "time_norm_before_whiten")
    after = _f(cc, "time_norm_after_whiten")
    hp = _f(pp, "preprocess_highpass") if pp is not None else None
    single = _comps(_s(cc, "components_to_compute_single_station"))
    do_cc = _yes(_s(flt, "CC", "Y")) and bool(_comps(_s(cc, "components_to_compute")))
    do_ac = _yes(_s(flt, "AC", "N")) and any(c[0] == c[-1] for c in single)
    do_sc = _yes(_s(flt, "SC", "N")) and any(c[0] != c[-1] for c in single)
    whitened = str(_s(cc, "whitening", "A")).upper() in ("A", "C")
    # the pre-processed trace holds frequencies well below the filter band
    wide = hp is not None and hp < 0.5 * fmin
    # … and the secondary microseism (0.1–0.3 Hz) lies below the filter band
    micro_below = hp is not None and hp < 0.2 and fmin >= 0.4
    prm = ("cc.time_norm_before_whiten", "cc.time_norm_after_whiten",
           "preprocess.preprocess_highpass", "filter.freqmin")
    name = {-1: "One-bit", -2: "RAMN"}.get(win)
    eqfilt_ok = False
    if win == -2:
        try:
            e = [float(x) for x in str(_s(cc, "ramn_eqfilt", "")).split(",")]
            eqfilt_ok = len(e) == 2 and e[0] < fmax and e[1] > fmin
        except ValueError:
            pass
    if name and wide and not eqfilt_ok:
        lvl = "warning" if micro_below else "info"
        if do_cc:
            close = sum(1 for d in ctx.get("distances", []) if d < 10)
            extra = (f" {close} station pair(s) are closer than 10 km: the "
                     f"microseism is coherent there and rings into the band."
                     if micro_below and close else "")
            out.append(Issue(lvl, "cc.normalisation_band",
                             f"{name} normalises the pre-processed trace ({hp:g} Hz "
                             f"and up) before the {fmin:g}–{fmax:g} Hz band-pass: the "
                             f"strongest band (usually the microseism) sets it; this "
                             f"band loses signal-to-noise ratio and gets its "
                             f"harmonics.{extra}",
                             f"Move it after the whitening: "
                             f"time_norm_before_whiten = 3 (clip) and "
                             f"time_norm_after_whiten = {win:g}.",
                             (cst, fst), prm))
        if do_ac or do_sc:
            kinds = " and ".join(k for k, on in (("autocorrelations", do_ac),
                                                 ("same-station cross-components", do_sc))
                                 if on)
            out.append(Issue(lvl, "cc.normalisation_single",
                             f"{name} on the pre-processed trace, for {kinds}: "
                             f"{name.lower()} copies the microseism into the "
                             f"{fmin:g}–{fmax:g} Hz band as harmonics that dominate "
                             f"the first seconds of the CCF.",
                             f"Move it after the band-pass: "
                             f"time_norm_before_whiten = 3 (clip) and "
                             f"time_norm_after_whiten = {win:g}.",
                             (cst, fst), prm + ("cc.components_to_compute_single_station",)))
    if win in (-1, -2) and after == win:
        out.append(Issue("warning", "cc.time_norm_twice",
                         f"{name} both before and after the whitening: the second "
                         f"pass changes little and the first already set the "
                         f"window by its strongest band.",
                         f"Clip before (time_norm_before_whiten = 3) and keep "
                         f"time_norm_after_whiten = {win:g}.",
                         (cst, fst), prm))
    if win is not None and 0 < win < 2 and wide:
        out.append(Issue("info", "cc.time_norm_low",
                         f"Clipping at {win:g} × RMS on the pre-processed trace: "
                         f"a hard clip creates harmonics of the strongest band "
                         f"(3 % of the power at 1 × RMS, 8 % at 0.5 ×, nothing "
                         f"measurable at 3 ×; Van Vleck & Middleton 1966), some of "
                         f"them in the {fmin:g}–{fmax:g} Hz band.",
                         "Clip at 3 × RMS before the whitening (low clips, "
                         "if wanted, after it: time_norm_after_whiten).",
                         (cst, fst), prm))
    # PCC keeps the phase of the band-passed trace only; without whitening, in
    # a band holding the microseism and frequencies well above it, the
    # microseism sets the phase almost everywhere
    pcc_unwhitened = [k for k, on in (
        ("inter-station pairs", do_cc and str(_s(cc, "cc_type", "CC")).upper() == "PCC"
         and not whitened),
        ("autocorrelations", do_ac
         and str(_s(cc, "cc_type_single_station_AC", "PCC")).upper() == "PCC"),
        ("same-station cross-components", do_sc
         and str(_s(cc, "cc_type_single_station_SC", "CC")).upper() == "PCC"
         and not whitened)) if on]
    if pcc_unwhitened and fmin < 0.3 and fmax > 1.0:
        out.append(Issue("info", "cc.pcc_band",
                         f"PCC without whitening ({', '.join(pcc_unwhitened)}) on "
                         f"{fmin:g}–{fmax:g} Hz: the phase follows the microseism "
                         f"almost everywhere; the upper part of the band loses "
                         f"signal-to-noise ratio.",
                         "Use two filters, one around the microseism and one above "
                         "it (or whitening for inter-station PCC).",
                         (cst, fst), ("cc.cc_type", "cc.cc_type_single_station_AC",
                                      "cc.whitening", "filter.freqmin", "filter.freqmax")))
    # brutal whitening divides by the spectrum of the whole window: a filter as
    # long as the window, which spreads an earthquake over all of it before the
    # phase is taken
    pcc_whitened = whitened and [k for k, on, name in (
        ("inter-station pairs", do_cc, "cc_type"),
        ("same-station cross-components", do_sc, "cc_type_single_station_SC"))
        if on and str(_s(cc, name, "CC")).upper() == "PCC"]
    if pcc_whitened and str(_s(cc, "whitening_type", "B")).strip().upper() != "PSD":
        out.append(Issue("warning", "cc.pcc_whitening",
                         f"PCC ({', '.join(pcc_whitened)}) after whitening_type = "
                         f"{_s(cc, 'whitening_type', 'B')}: an earthquake is spread over the "
                         f"whole window before the phase is taken, and PCC loses most of its "
                         f"robustness to it.",
                         "Set cc.whitening_type = PSD (smoothed spectrum), or cc.whitening = N "
                         "in a narrow band.",
                         (cst,), ("cc.cc_type", "cc.cc_type_single_station_SC", "cc.whitening",
                                  "cc.whitening_type")))
    return out


def _rule_psd(p, names, ctx):
    import ast
    out = []
    sr = ctx.get("raw_sr")
    lay = _layer(p, "psd")
    if lay is not None:
        try:
            a, b = ast.literal_eval(str(_s(lay, "psd_ppsd_period_limits", "(0.01,30)")))
            if a >= b:
                out.append(Issue("error", "psd.periods", f"psd_ppsd_period_limits ({a:g}, {b:g}): "
                                 f"the first period must be the shortest.", "Swap them.",
                                 (_step_of(names, "psd"),), ("psd.psd_ppsd_period_limits",)))
            elif sr and a < 2.0 / sr:
                out.append(Issue("info", "psd.periods",
                                 f"Periods below {2 / sr:g} s (Nyquist of the {sr:g} Hz raw "
                                 f"data) cannot be measured; the range starts at {a:g} s.",
                                 f"Use a first period ≥ {2 / sr:g} s.",
                                 (_step_of(names, "psd"),), ("psd.psd_ppsd_period_limits",)))
            from .signal import ppsd_max_period
            length = float(_s(lay, "psd_ppsd_length", 3600.0))
            smooth = float(_s(lay, "psd_ppsd_period_smoothing_width_octaves", 0.125))
            # raw rate known: exact; else the PPSD segment is > length/8
            pmax = (ppsd_max_period(length, sr, smooth) if sr
                    else (2 ** (smooth / 2) - 2 ** (-smooth / 2)) * length / 8)
            if a < b and b > pmax:
                out.append(Issue("info", "psd.periods_long",
                                 f"psd_ppsd_period_limits ends at {b:g} s, but "
                                 f"{length:g}-s segments with {smooth:g}-octave smoothing "
                                 f"resolve periods up to ~{pmax:.0f} s"
                                 + (f" at {sr:g} Hz" if sr else "")
                                 + "; the PSD step stops there.",
                                 f"Lengthen psd_ppsd_length (×{b / pmax:.1f}), widen the "
                                 f"smoothing, or end the range at {pmax:.0f} s.",
                                 (_step_of(names, "psd"),),
                                 ("psd.psd_ppsd_period_limits", "psd.psd_ppsd_length",
                                  "psd.psd_ppsd_period_smoothing_width_octaves")))
        except (ValueError, SyntaxError, TypeError):
            pass
    lay = _layer(p, "psd_rms")
    if lay is not None:
        try:
            rngs = ast.literal_eval(str(_s(lay, "psd_rms_frequency_ranges", "[]")))
        except (ValueError, SyntaxError):
            rngs = []
        from .signal import PSD_NYQUIST_SHARE
        top = PSD_NYQUIST_SHARE * sr / 2 if sr else None
        above, empty = [], []
        for r in rngs:
            try:
                a, b = float(r[0]), float(r[1])
            except (TypeError, ValueError, IndexError):
                continue
            if a >= b:
                out.append(Issue("error", "psd_rms.band", f"RMS band ({a:g}, {b:g}) Hz is inverted.",
                                 "Use (fmin, fmax).", (_step_of(names, "psd_rms"),),
                                 ("psd_rms.psd_rms_frequency_ranges",)))
            elif top and a >= top:
                empty.append(f"{a:g}–{b:g}")
            elif top and b > top:
                above.append(f"{a:g}–{b:g}")
        # one issue per kind: the defaults (up to 40 Hz) are made for 100 Hz
        # data. psd_df_rms integrates up to PSD_NYQUIST_SHARE of Nyquist.
        if empty:
            out.append(Issue("warning", "psd_rms.band",
                             f"RMS band{'s' if len(empty) > 1 else ''} {', '.join(empty)} Hz "
                             f"{'are' if len(empty) > 1 else 'is'} above {top:g} Hz "
                             f"(0.8 × Nyquist of the {sr:g} Hz raw data): no RMS.",
                             f"Remove {'them' if len(empty) > 1 else 'it'} or use bands "
                             f"below {top:g} Hz.", (_step_of(names, "psd_rms"),),
                             ("psd_rms.psd_rms_frequency_ranges",)))
        if above:
            out.append(Issue("warning", "psd_rms.band",
                             f"RMS band{'s' if len(above) > 1 else ''} {', '.join(above)} Hz "
                             f"{'are' if len(above) > 1 else 'is'} integrated up to {top:g} Hz "
                             f"only (0.8 × Nyquist of the {sr:g} Hz raw data: above, the "
                             f"anti-alias filter leaves digitizer noise); the band labels "
                             f"are kept.",
                             f"For exact bands, keep fmax ≤ {top:g} Hz.",
                             (_step_of(names, "psd_rms"),),
                             ("psd_rms.psd_rms_frequency_ranges",)))
    return out


def _rule_amplitude(p, names, ctx):
    from .amplitude import parse_bands
    out = []
    lay = _layer(p, "amplitude")
    if lay is None:
        return out
    sr = ctx.get("raw_sr")
    step = (_step_of(names, "amplitude"),)
    for key in ("amp_envelope_bands", "amp_stats_bands"):
        try:
            bands = parse_bands(_s(lay, key, "[]"), key)
        except (ValueError, SyntaxError, TypeError, IndexError) as e:
            out.append(Issue("error", "amplitude.bands", str(e),
                             f"Give {key} as [(fmin, fmax), ...] with 0 < fmin < fmax.",
                             step, (f"amplitude.{key}",)))
            continue
        if sr:
            high = [b for b in bands if b[1] > 0.999 * sr / 2]
            if high:
                out.append(Issue("warning", "amplitude.nyquist",
                                 f"{key}: band(s) {high} reach above the Nyquist frequency "
                                 f"of the {sr:g} Hz raw data ({sr / 2:g} Hz): fmax is lowered "
                                 f"to it, bands starting above it are skipped.",
                                 f"Keep fmax < {sr / 2:g} Hz.", step, (f"amplitude.{key}",)))
    yes = lambda v: str(v).strip().upper() in ("Y", "TRUE", "1")  # noqa: E731
    if yes(_s(lay, "amp_remove_response", "N")) and sr:
        import ast
        try:
            f = [float(v) for v in ast.literal_eval(str(_s(lay, "amp_response_prefilt",
                                                           "(0.005, 0.006, 45, 50)")))]
            if len(f) == 4 and f[3] >= sr / 2:
                out.append(Issue("info", "amplitude.prefilt",
                                 f"amp_response_prefilt upper corners ({f[2]:g}, {f[3]:g} Hz) "
                                 f"reach the Nyquist frequency of the {sr:g} Hz raw data: "
                                 f"they are lowered to {0.9 * sr / 2:g} and "
                                 f"{0.98 * sr / 2:g} Hz.",
                                 f"Set them below {sr / 2:g} Hz.", step,
                                 ("amplitude.amp_response_prefilt",)))
        except (ValueError, SyntaxError, TypeError):
            pass
    if yes(_s(lay, "amp_envelope_integrate", "N")) and not yes(_s(lay, "amp_remove_response", "N")):
        out.append(Issue("info", "amplitude.integrate",
                         "amp_envelope_integrate = Y without amp_remove_response: the "
                         "envelopes are integrated counts (counts s), not displacement.",
                         "Set amp_remove_response = Y for metres (DSAR of Caudron et al.).",
                         step, ("amplitude.amp_envelope_integrate",
                                "amplitude.amp_remove_response")))
    w = _f(lay, "amp_stats_window")
    if w is not None and w > 0 and yes(_s(lay, "amp_compute_stats", "Y")):
        try:
            sb = parse_bands(_s(lay, "amp_stats_bands", "[]"), "amp_stats_bands")
        except (ValueError, SyntaxError, TypeError, IndexError):
            sb = []
        nyq = sr / 2 if sr else math.inf
        narrow = [b for b in sb if 2 * (min(b[1], 0.999 * nyq) - b[0]) * w < 5000]
        if narrow:
            out.append(Issue("warning", "amplitude.stats_neff",
                             f"amp_stats_bands {narrow} with {w:g}-s windows: fewer than "
                             f"5000 independent samples (2 × bandwidth × window), so even "
                             f"Gaussian noise is often classified NC6 (asymmetric) or "
                             f"NC2–NC5 instead of NC1 (27 % NC6 at 0.1–1 Hz, 600 s).",
                             "Lengthen amp_stats_window or widen the band; read NC1 and "
                             "NC2 together.", step,
                             ("amplitude.amp_stats_bands", "amplitude.amp_stats_window")))
    if w is not None and w > 0 and 86400 % w:
        out.append(Issue("info", "amplitude.window",
                         f"amp_stats_window = {w:g} s does not divide a day: the last "
                         f"{86400 % w:g} s of each day are not used.",
                         "Use a divisor of 86400 s (600, 1800, 3600, 14400).",
                         step, ("amplitude.amp_stats_window",)))
    return out


def _rule_obs_clean_band(p, names, ctx):
    """obs_clean removes signal that Z-horizontal correlations measure.

    ``preprocess.obs_clean`` removes from Z everything coherent with the
    horizontals below ~1.2 × ``obs_clean_fmax_tilt`` (and with pressure below
    the compliance cut-off), on each station.  The cleaned Z then has no
    cross-spectrum left with its own horizontals in that band: single-station
    Z-horizontal correlations (ZN, ZE, ZR, Z1...) lose their signal, tilt or
    Rayleigh waves alike.  Between stations the loss is only the Rayleigh
    part of the local Z-horizontal coherence (small where the horizontals
    are tilt-dominated; cleaning then often improves ZZ): reported as info.
    """
    pre, cc, flt = _layer(p, "preprocess"), _layer(p, "cc"), _layer(p, "filter")
    if pre is None or cc is None or flt is None or not _yes(_s(pre, "obs_clean", "N")):
        return []
    fmin, fmax = _f(flt, "freqmin"), _f(flt, "freqmax")
    if fmin is None or fmax is None:
        return []
    single = _comps(_s(cc, "components_to_compute_single_station"))
    cross = _comps(_s(cc, "components_to_compute"))
    steps = (_step_of(names, "preprocess"), _step_of(names, "filter"))
    only = " (stations with these channels only: land stations are not cleaned)"
    out = []
    ft = _f(pre, "obs_clean_fmax_tilt", 0.1)
    ft_eff = 1.2 * ft if ft else None      # the tilt-leak step tapers to 1.2 x fmax
    if ft_eff and fmin < ft_eff:
        for comps, level, what in ((single, "warning", "single-station"),
                                   (cross, "info", "between-station")):
            zh = sorted({c for c in comps if "Z" in c and set(c) & set("NE12RT")})
            if not zh:
                continue
            effect = ("their common signal (tilt or Rayleigh waves) is removed" if level == "warning"
                      else "the Rayleigh part of each station's Z-horizontal coherence "
                           "is removed too, which may reduce their signal")
            out.append(Issue(level, "preprocess.obs_clean_band",
                             f"obs_clean removes from Z what is coherent with the horizontals "
                             f"below {ft_eff:g} Hz (1.2 × obs_clean_fmax_tilt), which overlaps "
                             f"the filter band {fmin:g}–{fmax:g} Hz of the {what} Z-horizontal "
                             f"correlations {', '.join(zh)}: {effect}{only}.",
                             f"Set preprocess.obs_clean_fmax_tilt below {fmin / 1.2:g} Hz, or "
                             f"compute these components on a branch without obs_clean.",
                             steps, ("preprocess.obs_clean_fmax_tilt", "filter.freqmin")))
    zp = sorted({c for c in single + cross if "Z" in c and set(c) & set("HGF")})
    fc = _f(pre, "obs_clean_fmax_compliance", 0.0) or 0.0
    if zp:
        if fc > 0:
            fc_eff, how = fc, "obs_clean_fmax_compliance"
        else:
            deep = [-a for a in ctx.get("altitudes") or [] if a is not None and a < -10]
            # as preprocessing: 1.5 x sqrt(g / (2 pi H)); no depth known: 0.03 Hz
            fc_eff = max(1.5 * math.sqrt(9.81 / (2 * math.pi * h)) for h in deep) if deep else 0.03
            how = ("1.5 × the infragravity cut-off of the shallowest ocean-bottom "
                   "station" if deep else "the default without station depths")
        if fmin < fc_eff:
            out.append(Issue("warning", "preprocess.obs_clean_band",
                             f"obs_clean removes from Z what is coherent with pressure below "
                             f"{fc_eff:.3g} Hz ({how}), which overlaps the filter band "
                             f"{fmin:g}–{fmax:g} Hz of {', '.join(zp)}{only}.",
                             f"Set preprocess.obs_clean_fmax_compliance below {fmin:g} Hz, or "
                             f"compute these components on a branch without obs_clean.",
                             steps, ("preprocess.obs_clean_fmax_compliance", "filter.freqmin")))
    return out


# rule -> category whose step "owns" it (it runs once per lineage ending there)
LINEAGE_RULES = [
    ("cc", _rule_positive), ("mwcs_dtt", _rule_positive), ("stretching", _rule_positive),
    ("wavelet_dtt", _rule_positive), ("psd", _rule_positive),
    ("stack", _rule_stack), ("psd", _rule_psd), ("psd_rms", _rule_psd),
    ("amplitude", _rule_amplitude),
    ("cc", _rule_sampling),
    ("cc", _rule_cc_windows),
    ("cc", _rule_tile_layout),
    ("cc", _rule_components),
    ("filter", _rule_filter), ("filter", _rule_single_station),
    ("filter", _rule_hvsr_amplitudes), ("filter", _rule_obs_clean_band),
    ("filter", _rule_band_scale), ("stack", _rule_band_scale), ("refstack", _rule_band_scale),
    ("filter", _rule_normalisation),
    ("mwcs", _rule_mwcs),
    ("mwcs", _rule_band_follows), ("wavelet", _rule_band_follows),
    ("mwcs_dtt", _rule_mwcs_dtt),
    ("stretching", _rule_stretching),
    ("stretching", _rule_ac_minlag), ("wavelet_dtt", _rule_ac_minlag), ("mwcs_dtt", _rule_ac_minlag),
    ("spectro", _rule_spectro),
    ("wavelet_dtt_dvv", _rule_wavelet),
    ("wavelet_dtt", _rule_wavelet),
    ("wavelet", _rule_wavelet),
    ("mwcs", _rule_reference),
    ("stretching", _rule_reference),
    ("spectro", _rule_reference),
    ("wavelet", _rule_reference),
    ("mwcs_dtt_dvv", _rule_dvv_reconstruct), ("stretching_dvv", _rule_dvv_reconstruct),
    ("wavelet_dtt_dvv", _rule_dvv_reconstruct), ("spectro_dvv", _rule_dvv_reconstruct),
]


# project-level rules

def _disk_issues(session, g, st=None):
    """Disk space and database location checks.

    Estimated volume against the free space of the output folder's device;
    SQLite database on a network file system.
    """
    from . import volume as vol
    try:
        st = st or vol.project_status(session, _s(g, "output_folder", "OUTPUT"))
    except Exception as exc:  # noqa: BLE001 (logged) - estimate only: never block the checks
        return [_skipped("disk space estimate", exc)]
    out = []
    left, free = st["remaining"], st["output"]["free"]
    where = f"{st['output']['mount']} ({st['output']['fstype'] or '?'})"
    if left > 0.8 * free:
        out.append(Issue("warning", "global.disk",
                         f"The outputs still to write are estimated at up to "
                         f"{vol.human(left)} (uncompressed), {vol.human(free)} free "
                         f"on {where}.",
                         "Free some space, set output_folder on a larger disk, or "
                         "reduce the volume (keep_all = N, fewer moving stacks or "
                         "pairs: cc.max_distance). msnoise admin shows the "
                         "estimate per step.",
                         ("global_1",), ("global.output_folder",)))
    nfiles = st["estimate"].get("files", 0)
    if nfiles > 1_000_000:
        out.append(Issue("warning", "global.files",
                         f"The CC step will write about {nfiles / 1e6:.1f} million "
                         f"files: above inode quotas on many HPC file systems, and "
                         f"slow to list or back up.",
                         "cc.output_layout = tile (one file per block of stations), "
                         "keep_all = N, or fewer pairs.",
                         ("global_1",), ("cc.output_layout", "cc.keep_all",
                                         "cc.keep_days")))
    mem = st["estimate"].get("memory", 0)
    ram = _physical_memory()
    if mem > (0.5 * ram if ram else 16e9):
        out.append(Issue("warning", "global.memory",
                         f"The dv/v aggregation holds every pair series of a "
                         f"group in memory: about {vol.human(mem)}"
                         + (f", {vol.human(ram)} of RAM here." if ram else "."),
                         "Split the components (dvv_split_components = Y), use "
                         "coarser moving-stack steps for long periods, or fewer "
                         "pairs (cc.max_distance).",
                         ("global_1",), ("stack.mov_stack",)))
    if st["db"] is not None and st["db"]["network"]:
        out.append(Issue("warning", "global.db_network",
                         f"The SQLite database is on a network file system "
                         f"({st['db']['fstype']}): file locking is unreliable "
                         f"there, parallel workers can corrupt it or wait.",
                         "Keep db.sqlite on a local disk (the outputs can stay on "
                         "the network disk), or use MySQL/PostgreSQL.", (), ()))
    return out


def _physical_memory():
    """Physical memory in bytes, 0 if unknown."""
    try:
        return os.sysconf("SC_PAGE_SIZE") * os.sysconf("SC_PHYS_PAGES")
    except (ValueError, OSError, AttributeError):
        return 0


def _decimate_issues(session):
    """Decimate needs an integer factor: other rates are skipped every day."""
    from ..msnoise_table_def import Config, DataAvailability, Station
    used = {(s.net, s.sta) for s in session.query(Station).filter(Station.used == True)}  # noqa: E712
    rates = sorted({r for n, st, r in session.query(
        DataAvailability.net, DataAvailability.sta, DataAvailability.samplerate).distinct()
        if r and (n, st) in used})
    if not rates:
        return []
    cfg = {}
    for c in session.query(Config).filter(Config.category == "preprocess"):
        cfg.setdefault(c.set_number, {})[c.name] = c.value
    out = []
    for n, v in sorted(cfg.items()):
        if (v.get("resampling_method") or "Decimate") != "Decimate":
            continue
        try:
            target = float(v.get("cc_sampling_rate") or 20)
        except ValueError:
            continue
        bad = [r for r in rates
               if abs(r / target - round(r / target)) > 1e-4 * r / target]
        if bad:
            out.append(Issue("error", "preprocess.decimate",
                             f"preprocess_{n}: Decimate to {target:g} Hz needs an "
                             f"integer factor; data at {', '.join(f'{r:g}' for r in bad)} "
                             f"Hz would be skipped every day.",
                             "resampling_method = Lanczos, or a "
                             "cc_sampling_rate that divides every rate.",
                             (f"preprocess_{n}",), ("preprocess.resampling_method",
                                                    "preprocess.cc_sampling_rate")))
    return out


def _remote_fetch_issues(session, g, srcs):
    """Remote data read by several steps: each one downloads it again."""
    from ..msnoise_table_def import WorkflowStep
    from .fdsn import is_remote_source
    remote = [s.name for s in srcs if is_remote_source((s.uri or "").strip())]
    if not remote or str(_s(g, "fdsn_keep_raw") or "N").upper() in ("Y", "TRUE", "1"):
        return []
    cats = {s.category for s in session.query(WorkflowStep).all() if s.is_active}
    readers = [c for c in ("preprocess", "psd", "amplitude") if c in cats]
    if len(readers) < 2:
        return []
    return [Issue("warning", "data.fetch",
                  f"Data source {', '.join(remote)} is remote and read by {len(readers)} "
                  f"steps ({', '.join(readers)}): each one downloads the same data.",
                  "Download once (msnoise utils download) and use the SDS archive, or "
                  "set global.fdsn_keep_raw Y (the steps then share the raw cache).",
                  ("global_1",), ("global.fdsn_keep_raw",))]


def _project_rules(session, gparams, ctx):
    from ..msnoise_table_def import (DataSource, Station, WorkflowStep,
                                     WorkflowLink, Config)
    out = []
    g = gparams.global_ if hasattr(gparams, "global_") else gparams
    sd, ed = _date(_s(g, "startdate")), _date(_s(g, "enddate"))
    if sd and ed and sd > ed:
        out.append(Issue("error", "global.dates", f"startdate {sd} is after enddate {ed}.",
                         "Swap them.", ("global_1",), ("global.startdate", "global.enddate")))
    elif sd and ed and (sd.year <= 1970 or ed.year >= 2100):
        out.append(Issue("info", "global.dates",
                         f"Processing period {sd}–{ed}: the whole archive is used.",
                         "Set global.startdate/enddate to limit the processing.",
                         ("global_1",), ("global.startdate", "global.enddate")))
    dr = ctx.get("data_range")
    if sd and ed and dr and (ed < dr[0] or sd > dr[1]):
        out.append(Issue("warning", "global.data",
                         f"No scanned data in the processing period {sd}–{ed}: "
                         f"the data cover {dr[0]}–{dr[1]}.",
                         "Change global.startdate/enddate, or scan the archive "
                         "(msnoise scan-archive --init).",
                         ("global_1",), ("global.startdate", "global.enddate")))
    srcs = session.query(DataSource).all()
    out.extend(_decimate_issues(session) + _remote_fetch_issues(session, g, srcs))
    if not srcs:
        out.append(Issue("error", "data.source", "No data source is defined.",
                         "msnoise datasource set local --uri /path/to/SDS --structure SDS",
                         (), ()))
    for s in srcs:
        uri = (s.uri or "").strip()
        if not uri:
            out.append(Issue("error", "data.source",
                             f"Data source '{s.name}' has no URI.",
                             f"msnoise datasource set {s.name} --uri PATH", (), ()))
        elif "://" not in uri and not os.path.isdir(uri):
            out.append(Issue("warning", "data.source",
                             f"Data source '{s.name}': folder {uri} does not exist "
                             f"(from this computer).", "Check the path.", (), ()))
    n_used = session.query(Station).filter(Station.used == True).count()  # noqa: E712
    if n_used == 0:
        out.append(Issue("error", "data.stations", "No station is used.",
                         "msnoise utils import-stationxml FILES", (), ()))
    elif n_used == 1 and ctx.get("any_cc"):
        out.append(Issue("warning", "data.stations",
                         "Only one station is used: no inter-station pair (CC).",
                         "Add stations or use AC/SC pairs.", (), ()))
    systems = {}
    for st in session.query(Station).filter(Station.used == True):  # noqa: E712
        systems.setdefault((st.coordinates or "DEG").upper(), []).append(f"{st.net}.{st.sta}")
    if len(systems) > 1:
        few = min(systems.values(), key=len)
        out.append(Issue("warning", "data.coordinates",
                         f"Used stations mix coordinate systems ({', '.join(sorted(systems))}; "
                         f"e.g. {', '.join(few[:3])}): pairs across them have no "
                         f"distance (left out by max/min_distance, no dynamic lag "
                         f"window).",
                         "msnoise station set NET.STA coordinates=DEG X=lon Y=lat "
                         "(or all UTM).", (), ()))
    # responses
    if ctx.get("remove_response"):
        rp = str(_s(g, "response_path", "inventory"))
        if not os.path.isdir(rp) or not os.listdir(rp):
            out.append(Issue("error", "preprocess.response",
                             f"remove_response=Y but the response folder '{rp}' is "
                             f"missing or empty.",
                             "msnoise utils import-stationxml FILES, or set "
                             "remove_response N.", (), ("global.response_path",
                                                         "preprocess.remove_response")))
        else:
            used = session.query(Station).filter(Station.used == True).all()  # noqa: E712
            out.extend(_response_issues(rp, [(s.net, s.sta) for s in used]))
    # workflow wiring
    steps = session.query(WorkflowStep).all()
    links = session.query(WorkflowLink).all()
    has_in = {l.to_step_id for l in links}
    has_out = {l.from_step_id for l in links}
    from .workflow import get_workflow_chains
    chains = get_workflow_chains()
    for s in steps:
        if not s.is_active:
            continue
        info = chains.get(s.category, {})
        if s.category != "global" and s.step_id not in has_in and \
                not info.get("is_entry_point", False):
            out.append(Issue("warning", "workflow.orphan",
                             f"Step {s.step_name} has no upstream link: it never "
                             f"gets jobs.", "Link it in the workflow (or delete it).",
                             (s.step_name,), ()))
        if s.step_id not in has_out and not info.get("is_terminal", False) and \
                info.get("next_steps") and s.category != "global":
            out.append(Issue("info", "workflow.dead_end",
                             f"Step {s.step_name} has no downstream link: its "
                             f"results are not used further.", "", (s.step_name,), ()))
    # dv/v steps measure against a reference: a direct stack → mwcs link
    # (no refstack upstream) gives jobs without one, which fail
    by_id = {s.step_id: s for s in steps}
    parents = {}
    for l in links:
        parents.setdefault(l.to_step_id, set()).add(l.from_step_id)
    for s in steps:
        if not s.is_active or s.category not in ("mwcs", "stretching", "wavelet", "spectro"):
            continue
        cats = {by_id[p].category for p in parents.get(s.step_id, ()) if p in by_id}
        if "stack" in cats and "refstack" not in cats:
            out.append(Issue("error", "workflow.no_reference",
                             f"Step {s.step_name} follows a stack without a "
                             f"reference step (refstack): it has no reference "
                             f"to measure against.",
                             f"msnoise config link refstack_1 {s.step_name} "
                             f"(or remove the stack → {s.step_name} link).",
                             (s.step_name,), ()))
    # link scopes
    from .workflow import get_link_scopes, get_lineages_to_step_id, lineage_allowed
    try:
        scopes = get_link_scopes(session)
    except Exception as e:  # noqa: BLE001 - reported
        out.append(_skipped("Link scopes", e))
        scopes = {}
    if scopes:
        byname = {s.step_name: s for s in steps}
        for (a, b), via in sorted(scopes.items()):
            if a not in byname:
                continue
            up = {a}
            for pth in get_lineages_to_step_id(session, byname[a].step_id,
                                               apply_scopes=False):
                up |= {x.step_name for x in pth}
            bad = sorted(via - up)
            if bad:
                out.append(Issue("warning", "workflow.scope",
                                 f"Link {a} → {b} is limited to lineages through "
                                 f"{', '.join(bad)}, which is not upstream of {a}.",
                                 f"msnoise config link {a} {b} --via STEP (a step before {a})",
                                 (a, b), ()))
        for s in steps:
            if not s.is_active or s.step_id not in has_in:
                continue
            try:
                if not get_lineages_to_step_id(session, s.step_id):
                    out.append(Issue("warning", "workflow.scope_unreachable",
                                     f"Step {s.step_name} is reached by no lineage: the "
                                     f"link scopes exclude every path to it.",
                                     "Check the 'only after' links on the Workflow page "
                                     "(msnoise config links).", (s.step_name,), ()))
            except Exception as e:  # noqa: BLE001 - reported
                out.append(_skipped(f"Lineages of {s.step_name}", e, (s.step_name,)))
        try:
            from ..msnoise_table_def import declare_tables
            sch = declare_tables()
            bad = [l.lineage_id for l in session.query(sch.Lineage).all()
                   if not lineage_allowed(l.lineage_str.split("/"), scopes)]
            n = session.query(sch.Job).filter(sch.Job.lineage_id.in_(bad)).count() if bad else 0
            if n:
                out.append(Issue("info", "workflow.scope_jobs",
                                 f"{n} job(s) exist on lineages that the link scopes now "
                                 f"exclude; they are ignored.",
                                 "msnoise config link --prune deletes them.", (), ()))
        except Exception as e:  # noqa: BLE001 - reported
            out.append(_skipped("Jobs on excluded lineages", e))

    stepset = {(s.category, s.set_number) for s in steps}
    sets = {(c.category, c.set_number) for c in
            session.query(Config.category, Config.set_number).distinct()}
    for cat, n in sorted(sets - stepset, key=lambda x: (x[0], x[1] or 0)):
        if cat in chains and cat != "global":
            out.append(Issue("info", "workflow.unused_set",
                             f"Config set {cat}_{n} has no workflow step: it is not used.",
                             "msnoise db upgrade (wires it) or delete the set.",
                             (f"{cat}_{n}",), ()))
    if ctx.get("disk"):     # not on live edits: it counts the jobs
        out += _disk_issues(session, g, ctx["disk"] if isinstance(ctx["disk"], dict) else None)
    return out


def _distances(session):
    from ..msnoise_table_def import Station
    from .stations import get_interstation_distance
    sts = [s for s in session.query(Station).filter(Station.used == True).all()  # noqa: E712
           if s.X is not None and s.Y is not None]
    out = []
    for i, a in enumerate(sts):
        for b in sts[i + 1:]:
            # unusable coordinates: skipped
            with contextlib.suppress(TypeError, ValueError):
                out.append(float(get_interstation_distance(a, b, a.coordinates)))
    return out


def check_project(session, max_paths=200, overrides=None, only_steps=None, disk=False):
    """Run every check on the current project.

    :param overrides: unsaved values, ``{(category, set_number): {name:
        (raw, param_type)}}``: checked without writing to the database.
    :param only_steps: restrict lineage rules to lineages through these step
        names (faster live checks).
    :param disk: also estimate the volume still to write against the free
        disk space (counts the jobs: not for live checks); a dict from
        :func:`msnoise.core.volume.project_status` reuses that estimate.
    :returns: list of :class:`Issue`, errors first.
    """
    from .config import get_params, get_merged_params_for_lineage, cast_config_value
    from .workflow import get_lineages_to_step_id
    from ..msnoise_table_def import WorkflowStep

    gparams = get_params(session)
    for name, (raw, ptype) in (overrides or {}).get(("global", 1), {}).items():
        with contextlib.suppress(ValueError, SyntaxError, TypeError):
            gparams.global_[name] = cast_config_value(raw, ptype)
    from sqlalchemy import func
    from ..msnoise_table_def import DataAvailability
    ctx = {"distances": _distances(session), "disk": disk}
    from ..msnoise_table_def import Station
    ctx["altitudes"] = [s.altitude for s in session.query(Station).filter(Station.used == True).all()]  # noqa: E712
    ctx["raw_sr"] = session.query(func.max(DataAvailability.samplerate)).scalar()
    lo, hi = session.query(func.min(DataAvailability.starttime),
                           func.max(DataAvailability.endtime)).first()
    if lo and hi:
        ctx["data_range"] = (lo.date(), hi.date())
    issues = []
    seen = set()
    by_cat = {}
    for cat, rule in LINEAGE_RULES:
        by_cat.setdefault(cat, []).append(rule)

    steps = [s for s in session.query(WorkflowStep).all() if s.is_active]
    for s in steps:
        if s.category == "preprocess" and _yes(
                getattr(_load_layer(session, s), "remove_response", "N")):
            ctx["remove_response"] = True
        if s.category == "filter" and _yes(getattr(_load_layer(session, s), "CC", "Y")):
            ctx["any_cc"] = True
    ran = set()
    for s in steps:
        rules = by_cat.get(s.category)
        if not rules:
            continue
        try:
            paths = get_lineages_to_step_id(session, s.step_id, include_self=True,
                                            max_paths=max_paths)
        except Exception as e:  # noqa: BLE001 - reported
            issues.append(_skipped(f"Lineages of {s.step_name}", e, (s.step_name,)))
            continue
        if not paths and not only_steps:
            k = ("workflow.no_lineage", s.step_name)
            if k not in seen:
                seen.add(k)
                issues.append(Issue(
                    "warning", "workflow.no_lineage",
                    f"{s.step_name}: no valid lineage reaches this step, its "
                    f"parameters are not checked (missing link, e.g. stack → refstack?).",
                    "Link the steps as msnoise db init does (msnoise config link).",
                    (s.step_name,), ()))
            continue
        # prefer lineages through a stack step (refstack has two parents)
        paths = sorted(paths, key=lambda pth: -sum(1 for x in pth if x.category == "stack"))
        for path in paths:
            if only_steps and not set(only_steps) & {x.step_name for x in path}:
                continue
            try:
                _, names, p = get_merged_params_for_lineage(session, gparams, None, path,
                                                            overrides=overrides)
            except Exception as e:  # noqa: BLE001 - reported
                issues.append(_skipped("/".join(x.step_name for x in path), e,
                                       (s.step_name,)))
                continue
            for rule in rules:
                key = (rule.__name__, tuple(names))
                if key in ran:
                    continue
                ran.add(key)
                for iss in rule(p, names, ctx):
                    k = (iss.code, iss.message, iss.steps)
                    if k not in seen:
                        seen.add(k)
                        issues.append(iss)
    for iss in _unused_value_issues(session, steps, overrides):
        issues.append(iss)
    for iss in _project_rules(session, gparams, ctx):
        k = (iss.code, iss.message, iss.steps)
        if k not in seen:
            seen.add(k)
            issues.append(iss)
    order = {l: i for i, l in enumerate(LEVELS)}
    issues.sort(key=lambda i: order.get(i.level, 9))
    return issues


def _unused_value_issues(session, steps, overrides=None):
    """Info: parameters changed from their default that have no effect.

    A changed value is ignored with the other values of its set (``depends``
    column of the config CSVs).
    """
    from ..core.param_docs import unused_params
    from ..msnoise_table_def import Config
    out = []
    for s in steps:
        rows = session.query(Config).filter(Config.category == s.category,
                                            Config.set_number == s.set_number).all()
        values = {r.name: r.value for r in rows}
        for name, (raw, _t) in (overrides or {}).get(
                (s.category, s.set_number), {}).items():
            values[name] = raw
        defaults = {r.name: r.default_value for r in rows}
        for name, why in unused_params(s.category, values).items():
            v = values.get(name)
            if (v or "") == (defaults.get(name) or ""):
                continue
            out.append(Issue(
                "info", "param.unused",
                f"{s.category}.{name} = {v} has no effect: {why}.",
                fix=f"Reset it (msnoise config reset {s.category}."
                    f"{s.set_number}.{name}) or change what it depends on.",
                steps=(s.step_name,), params=(f"{s.category}.{name}",)))
    return out


def _load_layer(session, step):
    from .config import _load_step_config
    return _load_step_config(session, step)




def _response_issues(response_path, stations, max_listed=5):
    """Evaluate one response per channel of the used stations.

    A StationXML without poles and zeros (only a gain stage) is read fine,
    but ``remove_response`` fails on it at preprocessing, for every job. Each
    channel's first epoch is evaluated at 1 Hz (ObsPy evalresp).
    """
    import glob as _glob
    from obspy import read_inventory
    from obspy.core.inventory import Inventory
    inv = Inventory()
    for fn in sorted(_glob.glob(os.path.join(response_path, "*"))):
        try:
            inv += read_inventory(fn)
        except Exception:  # noqa: BLE001, S112 (not an inventory file)
            continue
    bad, missing = [], []
    for net, sta in stations:
        sel = inv.select(network=net, station=sta)
        chans = [(n.code, s.code, c) for n in sel for s in n for c in s]
        if not chans:
            missing.append(f"{net}.{sta}")
            continue
        seen = set()
        for n, st, c in chans:
            key = (n, st, c.location_code, c.code)
            if key in seen:
                continue
            seen.add(key)
            try:
                if c.response is None:
                    raise ValueError("no response")
                c.response.get_evalresp_response_for_frequencies([1.0], output="VEL")
            except Exception as exc:  # noqa: BLE001 (reported)
                bad.append(f"{'.'.join(key)} ({str(exc).splitlines()[0][:60]})")
    out = []
    if bad:
        more = f" and {len(bad) - max_listed} more" if len(bad) > max_listed else ""
        out.append(Issue("error", "preprocess.response",
                         f"remove_response=Y but {len(bad)} channel response(s) "
                         f"cannot be evaluated: {'; '.join(bad[:max_listed])}{more}. "
                         f"Every preprocess job of these channels will fail.",
                         "Import a StationXML with full responses (poles and zeros), "
                         "or set remove_response N.", (),
                         ("global.response_path", "preprocess.remove_response")))
    if missing:
        more = f" and {len(missing) - max_listed} more" if len(missing) > max_listed else ""
        out.append(Issue("warning", "preprocess.response",
                         f"No response for used station(s) {', '.join(missing[:max_listed])}{more}.",
                         "msnoise utils import-stationxml FILES", (),
                         ("global.response_path",)))
    return out
