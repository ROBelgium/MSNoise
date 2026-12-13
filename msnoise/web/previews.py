"""Interactive previews of what the parameters of a step do.

Each ``preview_<category>(p, ctx)`` returns a list of Plotly figures
(plain dicts: ``{"data": [...], "layout": {...}, "note": str}``) built from
the step's parameters ``p`` (an :class:`~msnoise.params.MSNoiseParams` of one
lineage, possibly with unsaved values) and a context ``ctx`` (project data:
real reference correlations, inter-station distances, data availability,
other bands). Previews use the project's own data when it exists and a
synthetic signal otherwise; the note says which.
"""
import glob
import os

import numpy as np

C = {"main": "#2563eb", "alt": "#dc2626", "ok": "#16a34a", "muted": "#94a3b8",
     "band": "rgba(37,99,235,0.12)", "band2": "rgba(22,163,74,0.14)",
     "band3": "rgba(234,88,12,0.14)", "warn": "#ea580c"}


def _f(layer, name, default=None):
    try:
        v = getattr(layer, name)
        return default if v in (None, "") else float(v)
    except (AttributeError, TypeError, ValueError):
        return default


def _s(layer, name, default=""):
    try:
        v = getattr(layer, name)
        return default if v is None else v
    except AttributeError:
        return default


def _layer(p, cat):
    return p._layers.get(cat) if hasattr(p, "_layers") else None


def _fig(data, title, xaxis=None, yaxis=None, note="", shapes=None, height=320,
         annotations=None, **layout):
    # title on top, legend on its own row just above the plot area
    lay = {"title": {"text": title, "font": {"size": 14}, "x": 0.01,
                     "y": 1, "yref": "container", "yanchor": "top",
                     "pad": {"t": 8}},
           "margin": {"l": 56, "r": 16, "t": 60, "b": 44}, "height": height,
           "xaxis": xaxis or {}, "yaxis": yaxis or {}, "shapes": shapes or [],
           "annotations": annotations or [],
           "legend": {"orientation": "h", "y": 1.0, "x": 1, "xanchor": "right",
                      "yanchor": "bottom", "font": {"size": 11}},
           "hovermode": "x unified"}
    lay.update(layout)
    return {"data": data, "layout": lay, "note": note}


def _vband(x0, x1, color, label=None, yref="paper"):
    return {"type": "rect", "xref": "x", "yref": yref, "x0": x0, "x1": x1, "y0": 0,
         "y1": 1, "fillcolor": color, "line": {"width": 0}, "layer": "below"}


def _vline(x, color, dash="dash"):
    return {"type": "line", "xref": "x", "yref": "paper", "x0": x, "x1": x,
            "y0": 0, "y1": 1, "line": {"color": color, "width": 1.5, "dash": dash}}


def _nyq(x, color, log=True):
    a = _label(x, f"Nyquist {x:g} Hz", color, y=0.04, log=log)
    a.update({"xanchor": "right", "yanchor": "bottom", "textangle": 0,
              "xshift": -4})
    return a


def _label(x, text, color, y=1.02, log=False):
    # annotations on a log axis are placed in log10 units (shapes are not)
    return {"x": float(np.log10(x)) if log else x, "y": y, "xref": "x", "yref": "paper", "text": text,
            "showarrow": False, "font": {"size": 11, "color": color},
            "yanchor": "bottom"}


def _logx(x):
    return {"type": "log", "title": {"text": "Frequency (Hz)"}, "dtick": "D2",
            "range": [np.log10(x[0]), np.log10(x[-1])]}


# filter responses

def _response(order, wn_hz, btype, fs, freqs, zerophase):
    from scipy.signal import iirfilter, sosfreqz
    nyq = fs / 2.0
    wn = np.atleast_1d(wn_hz) / nyq
    if np.any(wn <= 0) or np.any(wn >= 1):
        return None
    sos = iirfilter(order, wn if len(wn) > 1 else wn[0], btype=btype,
                    ftype="butter", output="sos")
    _, h = sosfreqz(sos, worN=freqs, fs=fs)
    a = np.abs(h)
    return a ** 2 if zerophase else a


def preview_preprocess(p, ctx):
    """Response of the preprocessing high-pass / low-pass (anti-alias) filters against the raw and target sampling rates."""
    pp = _layer(p, "preprocess")
    sr = _f(pp, "cc_sampling_rate", 20.0)
    hp, lp = _f(pp, "preprocess_highpass", 0.01), _f(pp, "preprocess_lowpass", 8.0)
    known = ctx.get("raw_sampling_rate")
    raw_sr = known or max(sr * 2, 100.0)
    f = np.logspace(np.log10(max(hp / 20, 1e-4)), np.log10(raw_sr / 2 * 0.99), 600)
    data, shapes, ann = [], [], []
    rh = _response(4, hp, "highpass", raw_sr, f, True)
    # the low-pass is only applied when the data are resampled
    resampled = (known is None) or abs(known - sr) > 1e-9
    rl = _response(8, lp, "lowpass", raw_sr, f, True) if resampled else None
    tot = np.ones_like(f)
    if rh is not None:
        data.append({"x": f.tolist(), "y": rh.tolist(), "name": f"high-pass {hp:g} Hz",
                     "line": {"color": C["muted"], "dash": "dot"}})
        tot = tot * rh
    if rl is not None:
        data.append({"x": f.tolist(), "y": rl.tolist(), "name": f"low-pass {lp:g} Hz",
                     "line": {"color": C["muted"], "dash": "dash"}})
        tot = tot * rl
    data.append({"x": f.tolist(), "y": tot.tolist(), "name": "preprocessing",
                 "line": {"color": C["main"], "width": 3}})
    shapes.append(_vline(sr / 2, C["alt"]))
    ann.append(_nyq(sr / 2, C["alt"]))
    for name, a, b in ctx.get("filters", []):
        shapes.append(_vband(a, b, C["band2"]))
        ann.append(_label(np.sqrt(a * b), name, C["ok"], y=0.92, log=True))
    note = (("Raw data at %g Hz (from the archive scan). " % known if known else
             "Raw sampling rate unknown (scan the archive): %g Hz assumed. " % raw_sr)
            + "Zero-phase Butterworth high-pass (order 4)"
            + (", and low-pass (order 8) before resampling to %g Hz" % sr if rl is not None
               else "; no low-pass: the data are already at %g Hz" % sr)
            + ". Green: the frequency bands computed downstream; they must sit inside "
              "the blue curve and below the red Nyquist line.")
    return [_fig(data, "What survives the preprocessing", _logx(f),
                 {"title": {"text": "Gain"}, "range": [0, 1.08]}, note, shapes,
                 annotations=ann)]


def preview_filter(p, ctx):
    """The CC band-pass (order-4 Butterworth, as in the CC step) on the CC sampling rate, with the whitening band."""
    flt, cc, pp = _layer(p, "filter"), _layer(p, "cc"), _layer(p, "preprocess")
    fs = _f(cc, "cc_sampling_rate", 20.0)
    a, b = _f(flt, "freqmin", 0.1), _f(flt, "freqmax", 1.0)
    f = np.logspace(np.log10(max(a / 10, 1e-4)), np.log10(fs / 2 * 0.999), 600)
    data, shapes, ann = [], [], []
    whit = str(_s(cc, "whitening", "N")).upper()
    # iirfilter(4, [a, b], btype='band') as in s03: order 4 per edge
    r = _response(4, [a, b], "bandpass", fs, f, False) if 0 < a < b < fs / 2 else None
    if r is not None:
        data.append({"x": f.tolist(), "y": r.tolist(), "name": f"band-pass {a:g}–{b:g} Hz",
                     "line": {"color": C["main"], "width": 3}})
    if pp is not None:
        h, l = _f(pp, "preprocess_highpass"), _f(pp, "preprocess_lowpass")
        if h and l:
            shapes.append(_vband(h, l, "rgba(148,163,184,0.12)"))
            ann.append(_label(np.sqrt(h * l) if l > h else h, "preprocessing band",
                              C["muted"], y=0.02, log=True))
    merged = {}
    for lbl, x0, x1, col in ctx.get("downstream_bands", []):
        merged.setdefault((round(x0, 6), round(x1, 6), col), []).append(lbl)
    for k, ((x0, x1, col), lbls) in enumerate(sorted(merged.items())):
        shapes.append({"type": "rect", "xref": "x", "yref": "paper", "x0": x0, "x1": x1,
                       "y0": 0, "y1": 1, "fillcolor": col, "line": {"width": 0},
                       "layer": "below"})
        ann.append({"x": np.log10(np.sqrt(x0 * x1)), "y": 0.97 - 0.1 * k, "xref": "x",
                    "yref": "paper", "text": "<br>".join(lbls), "showarrow": False,
                    "font": {"size": 10, "color": C["ok"] if col == C["band2"] else C["warn"]},
                    "yanchor": "top", "bgcolor": "rgba(255,255,255,0.6)"})
    shapes.append(_vline(fs / 2, C["alt"]))
    ann.append(_nyq(fs / 2, C["alt"]))
    if r is None:
        ann.append({"x": 0.5, "y": 0.5, "xref": "paper", "yref": "paper",
                    "text": f"No valid band-pass: {a:g}–{b:g} Hz must satisfy "
                            f"0 < freqmin < freqmax < {fs / 2:g} Hz",
                    "showarrow": False, "font": {"color": C["alt"], "size": 13}})
    ctype = str(_s(cc, "cc_type", "CC")).upper()
    wtxt = {"A": "all pairs except autocorrelations",
            "C": "cross-component pairs only"}.get(whit, "")
    note = ("Causal Butterworth band-pass (order 4 per edge) of the cross-correlation "
            "step, applied to the pairs that are not whitened. "
            + (f"Whitening={whit}: for {wtxt}, the spectrum is flattened between "
               f"freqmin and freqmax instead (autocorrelations always use the "
               f"band-pass). " if wtxt and ctype == "CC" else "")
            + ("cc_type PCC: the band-pass is applied before the phase "
               "cross-correlation. " if ctype == "PCC" else "")
            + "Coloured: the dv/v bands that use this filter (orange if outside it).")
    return [_fig(data, "Frequency band", _logx(f),
                 {"title": {"text": "Gain"}, "range": [0, 1.08]}, note, shapes,
                 annotations=ann)]


# cross-correlation normalisation

def _synthetic_day(fs, seconds=3600, seed=1):
    rng = np.random.default_rng(seed)
    n = int(seconds * fs)
    x = np.cumsum(rng.standard_normal(n)) * 0.02 + rng.standard_normal(n)
    x -= np.convolve(x, np.ones(int(fs * 20)) / int(fs * 20), mode="same")
    t = np.arange(n) / fs
    t0 = seconds * 0.45
    env = np.where(t > t0, np.exp(-(t - t0) / 40.0), 0)
    x = x + 25 * env * np.sin(2 * np.pi * 1.3 * t) * rng.standard_normal(n).clip(-3, 3)
    return t, x


def preview_cc(p, ctx):
    """Effect of the time-domain normalisation before the whitening (clip, one-bit, RAMN) on a synthetic day of noise."""
    cc = _layer(p, "cc")
    fs = _f(cc, "cc_sampling_rate", 20.0)
    w = _f(cc, "time_norm_before_whiten", 3.0)
    after = _f(cc, "time_norm_after_whiten", 0.0)
    t, x = _synthetic_day(fs)
    x = x / np.std(x)
    if w is None or w == 0:
        y, lbl = x.copy(), "no time-domain normalisation"
    elif w == -1:
        y, lbl = np.sign(x), "1-bit"
    elif w == -2:
        hs = _f(cc, "ramn_window", 0.0) or 0.25 / (_f(_layer(p, "preprocess"),
                                                     "preprocess_highpass", 0.01) or 0.01)
        half = max(1, int(hs * fs))
        r = np.convolve(np.abs(x), np.ones(2 * half + 1) / (2 * half + 1), mode="same")
        y, lbl = x / np.where(r > 0, r, 1), f"RAMN ({hs:g} s)"
    else:
        rms = np.sqrt(np.mean(x ** 2))
        y, lbl = np.clip(x, -w * rms, w * rms), f"clipped at {w:g}×RMS"
    step = max(1, len(t) // 4000)
    d1 = [{"x": t[::step].tolist(), "y": x[::step].tolist(), "name": "raw",
           "line": {"color": C["muted"], "width": 1}},
          {"x": t[::step].tolist(), "y": y[::step].tolist(), "name": lbl,
           "line": {"color": C["main"], "width": 1}}]
    f1 = _fig(d1, "Time-domain normalisation (synthetic hour with an earthquake)",
              {"title": {"text": "Time (s)"}}, {"title": {"text": "Amplitude"}},
              "time_norm_before_whiten (broadband trace): > 0 clips at N×RMS, "
              "−1 = 1-bit, −2 = RAMN, 0 = off. The earthquake should not "
              "dominate the correlation. "
              + (f"Then time_norm_after_whiten = {after:g} per filter, after "
                 f"the whitening." if after else
                 "For 1-bit or RAMN in a band above the microseism, use "
                 "time_norm_after_whiten instead."),
              height=280)
    # whitening
    whit = str(_s(cc, "whitening", "N")).upper()
    wtype = str(_s(cc, "whitening_type", "B")).upper()
    X = np.fft.rfft(y * np.hanning(len(y)))
    fr = np.fft.rfftfreq(len(y), 1 / fs)
    amp = np.abs(X)
    bands = ctx.get("filters") or [("filter", 0.1, 1.0)]
    a, b = bands[0][1], bands[0][2]
    if whit == "N":
        W, wl = amp, "no whitening"
    else:
        inb = (fr >= a) & (fr <= b)
        if wtype == "PSD":
            sm = np.convolve(amp, np.ones(51) / 51, mode="same")
            W = np.where(inb, amp / np.where(sm > 0, sm, 1), 0)
            wl = "PSD whitening"
        else:
            W = np.where(inb, 1.0, 0.0)
            if wtype == "HANN":
                idx = np.where(inb)[0]
                if len(idx):
                    W[idx] = np.hanning(len(idx))
            wl = "brutal whitening" if wtype == "B" else "Hann whitening"
        W = W * np.max(amp[inb]) if np.any(inb) and np.max(W) > 0 else W
    keep = (fr > 0) & (fr <= fs / 2)
    stp = max(1, keep.sum() // 3000)
    d2 = [{"x": fr[keep][::stp].tolist(), "y": amp[keep][::stp].tolist(), "name": "spectrum",
           "line": {"color": C["muted"], "width": 1}},
          {"x": fr[keep][::stp].tolist(), "y": W[keep][::stp].tolist(), "name": wl,
           "line": {"color": C["main"], "width": 1.5}}]
    f2 = _fig(d2, f"Spectral whitening (band of {bands[0][0]}: {a:g}–{b:g} Hz)",
              {"type": "log", "title": {"text": "Frequency (Hz)"}},
              {"type": "log", "title": {"text": "Amplitude"}},
              "Whitening=A whitens every pair except autocorrelations; N keeps "
              "the spectrum (needed for rotation and H/V).", height=280)
    # windows over the day
    dur, ov, maxlag = _f(cc, "corr_duration", 1800), _f(cc, "overlap", 0.0), _f(cc, "maxlag", 120)
    starts = np.arange(0, 86400 - dur + 1, dur * (1 - (ov or 0)))
    d3 = [{"x": [s / 3600, (s + dur) / 3600, None][0:3], "y": [i % 2, i % 2, None],
           "mode": "lines", "line": {"color": C["main"], "width": 8}, "showlegend": False,
           "hovertemplate": f"window {i + 1}<extra></extra>"}
          for i, s in enumerate(starts[:200])]
    f3 = _fig(d3, f"{len(starts)} windows of {dur:g} s per day "
                  f"(overlap {ov:g}), correlated up to ±{maxlag:g} s",
              {"title": {"text": "Hour of day"}, "range": [0, 24]},
              {"visible": False, "range": [-1, 2]}, "", height=160,
              hovermode="closest")
    return [f1, f2, f3]


# stacking & reference timelines

def _project_start(p):
    """global.startdate, or the data start, or a fixed day for the drawings."""
    import pandas as pd
    g = _layer(p, "global")
    sd = str(_s(g, "startdate")) if g is not None else ""
    try:
        t = pd.Timestamp(sd)
        if t.year > 1970:
            return t
    except Exception:  # noqa: S110 (best effort)
        pass
    return pd.Timestamp("2024-01-01")


def preview_stack(p, ctx):
    """Timeline of the moving-stack windows (window length and step) around the project start."""
    import pandas as pd
    stk = _layer(p, "stack")
    ms = _s(stk, "mov_stack", []) or []
    t0 = _project_start(p) - pd.Timedelta(days=10)
    data, y = [], 0
    for m in ms:
        try:
            W, S = pd.to_timedelta(m[0]), pd.to_timedelta(m[1])
        except Exception:  # noqa: S112 (best effort)
            continue
        for k in range(4):
            end = t0 + pd.Timedelta(days=10) + k * S
            start = end - W
            data.append({"x": [str(start), str(end)], "y": [y, y], "mode": "lines+markers",
                         "line": {"color": C["main"] if k == 0 else C["muted"], "width": 10},
                         "marker": {"symbol": ["line-ns", "triangle-left"], "size": 12},
                         "name": f"{m[0]} every {m[1]}", "showlegend": k == 0,
                         "hovertemplate": f"{m[0]} window, labelled at its end %{{x}}<extra></extra>"})
            y += 1
        y += 1
    note = ("Each bar is one moving-stack window; the result is labelled at the "
            "END of the window (▲). Successive windows overlap when the window "
            "is longer than the step.")
    return [_fig(data, "Moving-stack windows", {"title": {"text": ""}},
                 {"visible": False}, note, height=60 + 28 * max(y, 4),
                 hovermode="closest")]


def preview_refstack(p, ctx):
    """Reference period (fixed dates) or rolling window over the data availability."""
    import pandas as pd
    r, g = _layer(p, "refstack"), _layer(p, "global")
    rb, re_ = str(_s(r, "ref_begin")), str(_s(r, "ref_end"))
    av = ctx.get("availability")  # (dates[], n_stations[])
    data, shapes, ann = [], [], []
    if av:
        data.append({"x": av[0], "y": av[1], "type": "bar", "name": "stations with data",
                     "marker": {"color": C["muted"]}})
    if rb.startswith("-"):
        stk = _layer(p, "stack")
        ms = (_s(stk, "mov_stack", []) or [("1D", "1D")])[0] if stk is not None else ("1D", "1D")
        S = pd.to_timedelta(ms[1])
        try:
            from ..core.workflow import rolling_ref_rows
            b, e = rolling_ref_rows(rb, re_, ms[1])
        except ValueError:
            b, e = -5, -1
        cur = _project_start(p) + 20 * S
        xs = [cur + k * S for k in range(b, 1)]
        data = [{"x": [str(x) for x in xs], "y": [1] * len(xs), "type": "bar",
                 "marker": {"color": [C["ok"] if b <= k <= min(e, -1) else
                                      (C["alt"] if k == 0 else C["muted"])
                                      for k in range(b, 1)]},
                 "name": "windows", "hovertemplate": "%{x}<extra></extra>"}]
        note = (f"Rolling reference ({rb} … {re_}): each window (red) is compared "
                f"with the mean of windows {b}…{min(e, -1)} before it (green).")
        return [_fig(data, "Rolling reference", {"title": {"text": f"Windows ({ms[1]} steps)"}},
                     {"visible": False}, note, height=200)]
    sd, ed = str(_s(g, "startdate")), str(_s(g, "enddate"))
    shapes.append({"type": "rect", "xref": "x", "yref": "paper", "x0": rb, "x1": re_,
                   "y0": 0, "y1": 1, "fillcolor": C["band2"], "line": {"width": 0}})
    ann.append({"x": rb, "y": 1, "xref": "x", "yref": "paper", "text": "reference period",
                "showarrow": False, "xanchor": "left", "yanchor": "bottom",
                "font": {"color": C["ok"]}})
    rng = None
    if av:
        rng = [av[0][0], av[0][-1]]
    else:
        data.append({"x": [sd, ed], "y": [0, 0], "mode": "lines", "name": "processing period",
                     "line": {"color": C["main"], "width": 8}})
    note = ("Grey: number of stations with data per day. Green: the reference "
            "period; it should cover a quiet, well-recorded interval.")
    return [_fig(data, "Reference period and data", {"title": {"text": ""},
                                                     "range": rng, "type": "date"},
                 {"title": {"text": "Stations"}}, note, shapes, height=280,
                 annotations=ann)]


def preview_global(p, ctx):
    """Processing period over the data availability."""
    return preview_refstack_like_global(p, ctx)


def preview_refstack_like_global(p, ctx):
    """Shared drawing of a period over the data availability (global and fixed references)."""
    g = _layer(p, "global")
    av = ctx.get("availability")
    data = []
    if av:
        data.append({"x": av[0], "y": av[1], "type": "bar", "name": "stations with data",
                     "marker": {"color": C["muted"]}})
    sd, ed = str(_s(g, "startdate")), str(_s(g, "enddate"))
    shapes = [{"type": "rect", "xref": "x", "yref": "paper", "x0": sd, "x1": ed,
               "y0": 0, "y1": 1, "fillcolor": C["band"], "line": {"width": 0}}]
    rng = [av[0][0], av[0][-1]] if av else [sd, ed]
    if not av:
        data.append({"x": [sd, ed], "y": [0, 0], "mode": "markers", "showlegend": False,
                     "marker": {"color": C["main"]}, "hoverinfo": "x"})
    return [_fig(data, "Processing period and data", {"title": {"text": ""}, "range": rng,
                                                       "type": "date"},
                 {"title": {"text": "Stations"}},
                 "Blue: startdate–enddate. Grey: stations with data per day "
                 "(from msnoise scan-archive).", shapes, height=260)]


# lag windows on a correlation

def _ccf(ctx, p):
    ref = ctx.get("ref")
    if ref is not None:
        return ref["taxis"], ref["data"], f"reference {ref['label']}"
    cc, flt = _layer(p, "cc"), _layer(p, "filter")
    fs, maxlag = _f(cc, "cc_sampling_rate", 20.0), _f(cc, "maxlag", 120.0)
    a, b = _f(flt, "freqmin", 0.1), _f(flt, "freqmax", 1.0)
    t = np.arange(-maxlag, maxlag + 1 / fs, 1 / fs)
    rng = np.random.default_rng(3)
    x = rng.standard_normal(len(t))
    X = np.fft.rfft(x)
    fr = np.fft.rfftfreq(len(t), 1 / fs)
    X[(fr < a) | (fr > b)] = 0
    x = np.fft.irfft(X, len(t))
    env = np.exp(-np.abs(t) / (maxlag / 4)) + 3 * np.exp(-((np.abs(t) - 8) / 2) ** 2)
    y = x * env
    return t, y / np.max(np.abs(y)), "synthetic correlation (no reference computed yet)"


def _windows(minlag, width, sides):
    sides = str(sides).lower()
    w = []
    if sides in ("both", "right"):
        w.append((minlag, minlag + width))
    if sides in ("both", "left"):
        w.append((-minlag - width, -minlag))
    return w


def _lag_preview(p, ctx, cat, prefix, title, extra=None):
    lay, cc = _layer(p, cat), _layer(p, "cc")
    t, y, lbl = _ccf(ctx, p)
    maxlag = _f(cc, "maxlag", float(np.max(t)))
    mode = str(_s(lay, f"{prefix}_lag", "static")).lower()
    minlag, width = _f(lay, f"{prefix}_minlag", 0.0), _f(lay, f"{prefix}_width", 30.0)
    ac = _f(lay, f"{prefix}_ac_minlag", 5.0)
    v = _f(lay, f"{prefix}_v", 1.0)
    note = ""
    if mode == "dynamic":
        d = ctx.get("distances") or []
        dist = float(np.median(d)) if d else 0.0
        start = (dist / v + minlag if v else minlag) if d else ac
        note = (f"Dynamic lag: the window starts {minlag:g} s after the direct "
                f"wave, {dist:.1f} km / {v:g} km/s + {minlag:g} s = {start:.1f} s "
                f"for the median pair ({len(d)} pairs; single-station pairs: "
                f"{ac:g} s). ")
        minlag = start
    shapes, ann = [], []
    for x0, x1 in _windows(minlag, width, _s(lay, f"{prefix}_sides", "both")):
        shapes.append(_vband(x0, x1, C["band2"]))
        a_ = _label((x0 + x1) / 2, "coda window", C["ok"], y=0.98)
        a_["yanchor"] = "top"
        ann.append(a_)
    for s_ in (-maxlag, maxlag):
        shapes.append(_vline(s_, C["alt"]))
    data = [{"x": np.asarray(t).tolist(), "y": np.asarray(y).tolist(), "name": lbl,
             "line": {"color": C["main"], "width": 1}}]
    if extra:
        data += extra(t, y, minlag, width, shapes)
    note += (f"Curve: {lbl}. Green: the lag window used for dt/t; it should "
             f"start after the direct (ballistic) arrivals and end before the "
             f"correlation fades into noise. Red: ±maxlag.")
    return [_fig(data, title, {"title": {"text": "Lag time (s)"}},
                 {"title": {"text": "Amplitude"}}, note, shapes, annotations=ann)]


def preview_mwcs_dtt(p, ctx):
    """The dt/t lag window (static or distance-dependent) on a CCF of the project, or a synthetic one."""
    return _lag_preview(p, ctx, "mwcs_dtt", "dtt", "MWCS dt/t lag window")


def preview_stretching(p, ctx):
    """The stretching lag window and the CCF stretched by ``stretching_max``."""
    lay = _layer(p, "stretching")
    mx = _f(lay, "stretching_max", 0.02)

    def extra(t, y, minlag, width, shapes):
        t = np.asarray(t)
        ys = np.interp(t / (1 + mx), t, y)   # arrivals delayed by (1+mx): stretched
        return [{"x": t.tolist(), "y": ys.tolist(), "name": f"stretched by {mx * 100:g} % (dv/v = −{mx * 100:g} %)",
                 "line": {"color": C["warn"], "width": 1, "dash": "dot"}}]
    figs = _lag_preview(p, ctx, "stretching", "stretching", "Stretching lag window", extra)
    figs[0]["note"] += (f" Orange: the reference stretched by the largest tested "
                        f"value ({mx * 100:g} %, i.e. a velocity drop of {mx * 100:g} %): "
                        f"dv/v beyond ±{mx * 100:g} % cannot be measured.")
    return figs


def preview_mwcs(p, ctx):
    """MWCS windows over a CCF, and the MWCS band against the filter band."""
    m, flt = _layer(p, "mwcs"), _layer(p, "filter")
    t, y, lbl = _ccf(ctx, p)
    t, y = np.asarray(t), np.asarray(y)
    fs = 1.0 / (t[1] - t[0])
    wlen, step = _f(m, "mwcs_wlen", 12.0), _f(m, "mwcs_step", 2.0)
    a, b = _f(m, "freqmin", 0.1), _f(m, "freqmax", 1.0)
    fa, fb = _f(flt, "freqmin", 0.1), _f(flt, "freqmax", 1.0)
    n = int(wlen * fs)
    i0 = len(y) // 2 + int(10 * fs)        # first window after 10 s of lag (coda)
    seg = y[i0: i0 + n] if i0 + n <= len(y) else y[-n:]
    fr = np.fft.rfftfreq(len(seg), 1 / fs)[1:]
    sp = np.abs(np.fft.rfft(seg * np.hanning(len(seg))))[1:]
    shapes = [_vband(a, b, C["band"]), _vband(fa, fb, C["band2"])]
    ann = [_label(np.sqrt(a * b), "MWCS band", C["main"], log=True),
           _label(np.sqrt(fa * fb), "filter", C["ok"], y=0.9, log=True)]
    f1 = _fig([{"x": fr.tolist(), "y": (sp / max(sp.max(), 1e-30)).tolist(),
                "name": f"spectrum of one {wlen:g} s window", "mode": "lines+markers",
                "line": {"color": C["main"]}, "marker": {"size": 5}}],
              "MWCS frequency band", {"type": "log", "title": {"text": "Frequency (Hz)"}},
              {"title": {"text": "Amplitude"}},
              f"A {wlen:g} s window resolves {1 / wlen:.3g} Hz: the band "
              f"{a:g}–{b:g} Hz holds about {max(0, int((b - a) * wlen))} frequency samples. "
              f"Blue must sit inside green.", shapes, annotations=ann, height=260)
    wins = np.arange(-float(t.max()), float(t.max()) - wlen + 1e-9, step)
    d2 = [{"x": t.tolist(), "y": y.tolist(), "name": lbl, "line": {"color": C["muted"], "width": 1}}]
    d2 += [{"x": [w, w + wlen], "y": [1.15 + 0.1 * (i % 3)] * 2, "mode": "lines",
            "line": {"color": C["main"], "width": 4}, "showlegend": False,
            "hoverinfo": "skip"} for i, w in enumerate(wins[:400])]
    f2 = _fig(d2, f"{len(wins)} MWCS windows of {wlen:g} s every {step:g} s",
              {"title": {"text": "Lag time (s)"}}, {"title": {"text": "Amplitude"}},
              "Each bar is one window where the delay is measured.", height=260)
    return [f1, f2]


def preview_wavelet(p, ctx):
    """WCT frequency band and resolution (voices per octave) against the filter band."""
    w = _layer(p, "wavelet")
    flt = _layer(p, "filter")
    a, b = _f(w, "wct_freqmin", 0.1), _f(w, "wct_freqmax", 1.0)
    fa, fb = _f(flt, "freqmin", 0.1), _f(flt, "freqmax", 1.0)
    f = np.logspace(np.log10(min(a, fa) / 2), np.log10(max(b, fb) * 2), 300)
    shapes = [_vband(a, b, C["band"]), _vband(fa, fb, C["band2"])]
    vpo = _f(w, "wct_vpo", 8)
    nfreq = int(round(np.log2(b / a) * vpo)) + 1 if a and b and b > a else 0
    _ns = _f(w, "wct_ns_octaves", 0.6)
    _how = f"{vpo:g} per octave, smoothed over {_ns:g} octave"
    return [_fig([{"x": f.tolist(), "y": [0] * len(f), "showlegend": False,
                   "line": {"width": 0}, "hoverinfo": "skip"}],
                 "Wavelet band", _logx(f), {"visible": False},
                 f"Blue: WCT band ({a:g}–{b:g} Hz, {nfreq} frequencies, {_how}). "
                 f"Green: filter band. Blue must sit inside green.",
                 shapes, height=180,
                 annotations=[_label(np.sqrt(a * b), "WCT", C["main"], log=True),
                              _label(np.sqrt(fa * fb), "filter", C["ok"], y=0.6, log=True)])]


def preview_wavelet_dtt(p, ctx):
    """Wavelet dt/t lag window: ``wct_width`` s, at least ``wct_codacycles`` periods per frequency."""
    wd, cc = _layer(p, "wavelet_dtt"), _layer(p, "cc")
    a, b = _f(wd, "wct_dtt_freqmin", 0.1), _f(wd, "wct_dtt_freqmax", 1.0)
    cyc, minlag = _f(wd, "wct_codacycles", 5), _f(wd, "wct_minlag", 0.0)
    wwid = _f(wd, "wct_width", 30.0) or 0.0
    maxlag = _f(cc, "maxlag", 120.0)
    mode = str(_s(wd, "wct_lag", "static")).lower()
    note = ""
    if mode == "dynamic":
        d = ctx.get("distances") or []
        v = _f(wd, "wct_v", 1.0)
        dist = float(np.median(d)) if d else 0.0
        start = (dist / v + minlag if v else minlag) if d else _f(wd, "wct_ac_minlag", 5.0)
        note = (f"Dynamic lag: {dist:.1f} km / {v:g} km/s + {minlag:g} s = "
                f"{start:.1f} s for the median pair. ")
        minlag = start
    f = np.logspace(np.log10(a), np.log10(b), 60)
    begin = minlag + 1 / f          # one period later: wavelet in the coda
    end = begin + np.maximum(cyc / f, wwid)
    sides = str(_s(wd, "wct_sides", "both")).lower()
    data = []
    if sides in ("both", "right"):
        data.append({"x": np.r_[begin, end[::-1]].tolist(),
                     "y": np.r_[f, f[::-1]].tolist(), "fill": "toself",
                     "fillcolor": C["band2"], "line": {"color": C["ok"]},
                     "name": "lag window per frequency"})
    if sides in ("both", "left"):
        data.append({"x": np.r_[-begin, -end[::-1]].tolist(),
                     "y": np.r_[f, f[::-1]].tolist(), "fill": "toself",
                     "fillcolor": C["band2"], "line": {"color": C["ok"]},
                     "showlegend": sides == "left", "name": "lag window per frequency"})
    shapes = [_vline(-maxlag, C["alt"]), _vline(maxlag, C["alt"])]
    note += (f"Each frequency starts one period after the lag start and lasts "
             f"{cyc:g} periods: long at low frequencies. Parts "
             f"beyond ±maxlag (red) are lost.")
    return [_fig(data, "Wavelet dt/t windows", {"title": {"text": "Lag time (s)"},
                                                "range": [-maxlag * 1.1, maxlag * 1.1]},
                 {"type": "log", "title": {"text": "Frequency (Hz)"}, "dtick": "D2"},
                 note, shapes, hovermode="closest")]


def _dvv_preview(ctx, title):
    d = ctx.get("dvv")
    if not d:
        return [_fig([], title, {}, {"visible": False},
                     "No dv/v computed yet for this step: run the workflow.",
                     height=140)]
    data = []
    for name, (x, y) in d["series"].items():
        data.append({"x": x, "y": y, "name": name, "mode": "lines+markers",
                     "line": {"width": 1.5}})
    return [_fig(data, title, {"title": {"text": ""}},
                 {"title": {"text": f"dv/v ({d.get('unit', '%')})"}},
                 d.get("note", ""), height=300)]


def preview_mwcs_dtt_dvv(p, ctx):
    """Network dv/v of this step, if computed."""
    return _dvv_preview(ctx, "Network dv/v (MWCS)")


def preview_stretching_dvv(p, ctx):
    """Network dv/v of this step, if computed."""
    return _dvv_preview(ctx, "Network dv/v (stretching)")


def preview_wavelet_dtt_dvv(p, ctx):
    """Network dv/v of this step, if computed."""
    return _dvv_preview(ctx, "Network dv/v (wavelet)")


def preview_psd_rms(p, ctx):
    """RMS frequency bands against the Nyquist frequency of the raw data."""
    lay = _layer(p, "psd_rms")
    import ast
    try:
        rngs = ast.literal_eval(str(_s(lay, "psd_rms_frequency_ranges", "[]")))
    except Exception:
        rngs = []
    sr = ctx.get("raw_sampling_rate") or 100.0
    data = []
    for k, (a, b) in enumerate(rngs):
        data.append({"x": [a, b], "y": [k, k], "mode": "lines+markers",
                     "line": {"width": 10, "color": C["main"] if b < sr / 2 else C["alt"]},
                     "name": f"{a:g}–{b:g} Hz", "showlegend": False,
                     "hovertemplate": f"{a:g}–{b:g} Hz<extra></extra>"})
    f = np.array([min([r[0] for r in rngs] + [0.1]) / 2,
                  max([r[1] for r in rngs] + [sr / 2 * 1.5, 1]) * 1.3])
    for k, d in enumerate(data):
        d["mode"] = "lines+markers+text"
        d["text"] = ["", d["name"]]
        d["textposition"] = "middle right"
    return [_fig(data, "RMS frequency bands", _logx(f),
                 {"visible": False, "range": [-1, max(len(rngs), 1)]},
                 f"Each bar is one band. Bands above the Nyquist frequency of the raw "
                 f"data ({sr / 2:g} Hz, red line) cannot be computed.",
                 [_vline(sr / 2, C["alt"])], height=100 + 30 * len(rngs),
                 hovermode="closest")]


def preview_psd(p, ctx):
    """PPSD segment length and period limits against the data sampling rate."""
    lay = _layer(p, "psd")
    import ast
    try:
        pl = ast.literal_eval(str(_s(lay, "psd_ppsd_period_limits", "(0.01,30)")))
    except Exception:
        pl = (0.01, 30)
    L = _f(lay, "psd_ppsd_length", 3600.0)
    sr = ctx.get("raw_sampling_rate") or 100.0
    per = np.logspace(-3, 4, 300)
    shapes = [{"type": "rect", "xref": "x", "yref": "paper", "x0": pl[0], "x1": pl[1],
               "y0": 0, "y1": 1, "fillcolor": C["band"], "line": {"width": 0}},
              _vline(2.0 / sr, C["alt"]), _vline(L / 10.0, C["warn"])]
    ann = [_label(np.sqrt(pl[0] * pl[1]), "period range", C["main"], log=True),
           _label(2.0 / sr, "Nyquist", C["alt"], y=0.1, log=True),
           _label(L / 10.0, "segment/10", C["warn"], y=0.2, log=True)]
    return [_fig([{"x": per.tolist(), "y": [0] * len(per), "showlegend": False,
                   "line": {"width": 0}, "hoverinfo": "skip"}],
                 "PSD period range", {"type": "log", "title": {"text": "Period (s)"},
                                      "dtick": "D2"}, {"visible": False},
                 f"Blue: periods kept. Below the red line ({2 / sr:g} s, Nyquist of "
                 f"the raw data) there is no signal; above the orange line "
                 f"({L / 10:g} s, a tenth of the {L:g} s segments) the estimate "
                 f"has few cycles.", shapes, height=200, annotations=ann)]


def preview_amplitude(p, ctx):
    """Envelope and stats bands (zero-phase Butterworth) against the raw sampling rate."""
    from ..core.amplitude import parse_bands, edge_seconds, taper_seconds
    lay = _layer(p, "amplitude")
    sr = ctx.get("raw_sampling_rate") or 100.0
    order = int(_f(lay, "amp_filter_order", 2.0))
    groups = []
    for key, dash in (("amp_envelope_bands", "solid"), ("amp_stats_bands", "dot")):
        try:
            groups.append((key, dash, parse_bands(_s(lay, key, "[]"), key)))
        except Exception:  # noqa: BLE001, S112 (an invalid list: config check says why)
            continue
    allb = [b for _, _, bs in groups for b in bs]
    if not allb:
        return []
    f = np.logspace(np.log10(min(b[0] for b in allb) / 4), np.log10(sr / 2 * 0.999), 600)
    data = []
    for key, dash, bands in groups:
        for a, b in bands:
            r = _response(order, [a, min(b, 0.999 * sr / 2)], "bandpass", sr, f, True)
            if r is not None:
                data.append({"x": f.tolist(), "y": r.tolist(),
                             "name": f"{'envelope' if 'envelope' in key else 'stats'} "
                                     f"{a:g}–{b:g} Hz",
                             "line": {"dash": dash, "width": 2}})
    w = _f(lay, "amp_stats_window", 600.0)
    note = (f"Zero-phase Butterworth (order {order}, forward and backward) at the raw "
            f"sampling rate ({sr:g} Hz). Solid: envelope bands; dotted: stats bands. "
            f"Taper {taper_seconds(allb):g} s; blocks within {edge_seconds(allb):g} s of "
            f"a gap or the archive ends are NaN. {int(86400 // w)} stats windows of "
            f"{w:g} s per day.")
    return [_fig(data, "Amplitude bands", _logx(f),
                 {"title": {"text": "Gain"}, "range": [0, 1.08]}, note,
                 [_vline(sr / 2, C["alt"])], annotations=[_nyq(sr / 2, C["alt"])])]


PREVIEWS = {k[len("preview_"):]: v for k, v in list(globals().items())
            if k.startswith("preview_") and callable(v)}


def previews_for(category, p, ctx):
    """Plotly figures for the step page of *category*; never raises."""
    fn = PREVIEWS.get(category)
    if fn is None:
        return []
    try:
        return fn(p, ctx)
    except Exception as e:  # a preview must never break the page
        return [_fig([], "Preview unavailable", {}, {"visible": False},
                     f"Could not build the preview: {e}", height=120)]


# data for the context

def find_reference(root, names):
    """Return a real REF correlation for lineage *names* (or None)."""
    try:
        import xarray as xr
        if "refstack" not in [n.rsplit("_", 1)[0] for n in names]:
            return None
        names = [n for n in names if n.rsplit("_", 1)[0] != "stack"]
        k = [n.rsplit("_", 1)[0] for n in names].index("refstack")
        base = os.path.join(root, *names[:k + 1], "_output", "REF")
        files = sorted(glob.glob(os.path.join(base, "ZZ", "*.nc"))) or \
            sorted(glob.glob(os.path.join(base, "*", "*.nc")))
        if not files:
            return None
        with xr.open_dataset(files[0]) as ds:
            da = ds[list(ds.data_vars)[0]].load()
        y = np.asarray(da.values, dtype=float).ravel()
        t = np.asarray(da["taxis"].values, dtype=float)
        if not np.any(np.isfinite(y)) or np.nanmax(np.abs(y)) == 0:
            return None
        y = np.nan_to_num(y) / np.nanmax(np.abs(y))
        comp = os.path.basename(os.path.dirname(files[0]))
        pair = os.path.basename(files[0])[:-3].replace("_", ":")
        return {"taxis": t, "data": y, "label": f"{pair} {comp}"}
    except Exception:
        return None
