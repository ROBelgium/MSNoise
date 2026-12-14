"""Draw the SVG diagrams of the docs (reference_fixed_rolling.svg, dvv_methods.svg).

Rerun after a change: ``python doc/.static/diagrams/make_diagrams.py`` (writes next to this file).
"""
import os
import sys
import numpy as np

OUT = sys.argv[1] if len(sys.argv) > 1 else os.path.dirname(os.path.abspath(__file__))
NAVY, BLUE, SOFT, PALE, GHOST = "#24467f", "#2563a8", "#4a7ab5", "#e8f0fa", "#f4f7fd"
TEAL, TEXT, MUTED, BORDER, ORANGE = "#0e7a8a", "#1c2733", "#555e6d", "#dde4ed", "#c0631c"
FONT = "font-family=\"Helvetica, Arial, sans-serif\""


def head(w, h, title, desc):
    return [f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 {w} {h}" '
            f'width="{w}" height="{h}" role="img" aria-labelledby="t d">',
            f'<title id="t">{title}</title><desc id="d">{desc}</desc>',
            '<defs><marker id="arr" viewBox="0 0 10 10" refX="9" refY="5" '
            'markerWidth="7" markerHeight="7" orient="auto-start-reverse">'
            f'<path d="M0,0 L10,5 L0,10 z" fill="{NAVY}"/></marker></defs>',
            f'<rect x="0.5" y="0.5" width="{w-1}" height="{h-1}" rx="10" '
            f'fill="#ffffff" stroke="{BORDER}"/>']


def text(x, y, s, size=13, color=TEXT, anchor="start", weight="normal", style="normal"):
    return (f'<text x="{x:.1f}" y="{y:.1f}" {FONT} font-size="{size}" fill="{color}" '
            f'text-anchor="{anchor}" font-weight="{weight}" font-style="{style}">{s}</text>')


def path(xs, ys, color, width=1.4, dash=None, fill="none"):
    d = "M" + " L".join(f"{x:.1f},{y:.1f}" for x, y in zip(xs, ys))
    da = f' stroke-dasharray="{dash}"' if dash else ""
    return f'<path d="{d}" fill="{fill}" stroke="{color}" stroke-width="{width}"{da}/>'


def line(x1, y1, x2, y2, color=MUTED, width=1, dash=None, arrow=False):
    da = f' stroke-dasharray="{dash}"' if dash else ""
    m = ' marker-end="url(#arr)"' if arrow else ""
    return (f'<line x1="{x1:.1f}" y1="{y1:.1f}" x2="{x2:.1f}" y2="{y2:.1f}" '
            f'stroke="{color}" stroke-width="{width}"{da}{m}/>')


def rect(x, y, w, h, fill, stroke="none", rx=3, width=1, opacity=1):
    return (f'<rect x="{x:.1f}" y="{y:.1f}" width="{w:.1f}" height="{h:.1f}" rx="{rx}" '
            f'fill="{fill}" stroke="{stroke}" stroke-width="{width}" fill-opacity="{opacity}"/>')


# ── 1. Fixed and rolling reference ───────────────────────────────────────────
def references():
    W, H = 960, 380
    o = head(W, H, "Fixed and rolling reference",
             "Moving stacks as a row of boxes. Fixed reference: one reference, the "
             "mean of the stacks of a date range, compared with every stack. "
             "Rolling reference with ref_begin -10 and ref_end -6: the reference of "
             "row i is the mean of rows i-10 to i-6, and it moves with the row.")
    n, x0, bw, gap = 26, 190, 25, 4

    def bx(i):
        return x0 + i * (bw + gap)

    def boxes(y, ref=(), cur=(), faded=()):
        s = []
        for i in range(n):
            if i in cur:
                s.append(rect(bx(i), y, bw, 22, TEAL))
            elif i in ref:
                s.append(rect(bx(i), y, bw, 22, SOFT))
            else:
                s.append(rect(bx(i), y, bw, 22, GHOST, BORDER))
        return s

    def brace(i0, i1, y, label):
        xa, xb = bx(i0), bx(i1) + bw
        return [path([xa, xa, xb, xb], [y + 8, y, y, y + 8], NAVY, 1.4),
                text((xa + xb) / 2, y - 6, label, 12, NAVY, "middle")]

    def arc(i_from0, i_from1, i_to, y):
        xa = (bx(i_from0) + bx(i_from1) + bw) / 2
        xb = bx(i_to) + bw / 2
        return (f'<path d="M{xa:.1f},{y:.1f} C{xa:.1f},{y+34:.1f} {xb:.1f},{y+34:.1f} '
                f'{xb:.1f},{y+4:.1f}" fill="none" stroke="{NAVY}" stroke-width="1.3" '
                f'marker-end="url(#arr)"/>')

    # fixed
    y = 62
    o.append(text(20, y + 16, "Fixed reference", 14, TEXT, weight="bold"))
    o.append(text(20, y + 34, "ref_begin, ref_end: dates", 12, MUTED))
    o += boxes(y, ref=range(2, 9), cur=(12, 17, 22))
    o += brace(2, 8, y - 6, "REF: mean of the stacks between two dates")
    for j in (12, 17, 22):
        xa = (bx(2) + bx(8) + bw) / 2
        xb = bx(j) + bw / 2
        o.append(f'<path d="M{xa:.1f},{y+24:.1f} C{xa:.1f},{y+62:.1f} {xb:.1f},{y+62:.1f} '
                 f'{xb:.1f},{y+26:.1f}" fill="none" stroke="{NAVY}" stroke-width="1.1" '
                 f'stroke-opacity="0.75" marker-end="url(#arr)"/>')
    o.append(text(bx(25) + bw, y + 70, "every stack is compared with the same REF:",
                  12, MUTED, "end"))
    o.append(text(bx(25) + bw, y + 86, "dv/v(t), up to a constant", 12, MUTED, "end"))

    # rolling
    for k, (i, yy) in enumerate(((16, 196), (17, 286))):
        o.append(text(20, yy + 16, "Rolling reference" if k == 0 else "Next row", 14,
                      TEXT, weight="bold"))
        o.append(text(20, yy + 34, "ref_begin = −10, ref_end = −6" if k == 0
                      else "the reference moves with it", 12, MUTED))
        o += boxes(yy, ref=range(i - 10, i - 5), cur=(i,))
        o += brace(i - 10, i - 6, yy - 6, f"mean of rows i−10 … i−6")
        o.append(arc(i - 10, i - 6, i, yy + 22))
        o.append(text(bx(i) + bw / 2, yy - 6, "row i" if k == 0 else "row i+1",
                      12, TEAL, "middle", "bold"))
    o.append(text(bx(25) + bw, 368, "each row is compared with its recent past: "
                  "the *_dvv steps reconstruct dv/v(t)", 12, MUTED, "end"))
    # legend
    lx = 20
    o.append(rect(lx, 136, 14, 12, TEAL)); o.append(text(lx + 20, 146, "current stack", 12, MUTED))
    o.append(rect(lx, 154, 14, 12, SOFT)); o.append(text(lx + 20, 164, "stacks in the reference", 12, MUTED))
    o.append("</svg>")
    return "\n".join(o)


# ── 2. How the three methods measure dt/t ────────────────────────────────────
def methods():
    W, H = 1270, 400
    o = head(W, H, "How MWCS, stretching, wavelet coherence and spectroscopy measure dv/v",
             "Four panels. MWCS: delays measured in moving windows along the lag, "
             "then a line through them whose slope is minus dv/v. Stretching: the "
             "reference is stretched by trial values and the one that correlates "
             "best with the current CCF gives dv/v. Wavelet coherence: delays per "
             "frequency and lag, then a line per frequency, giving dv/v per "
             "frequency. Spectroscopy: the fine fluctuations of the amplitude "
             "spectrum shift in frequency; divided by the smooth source shape, the "
             "reference fluctuations are stretched until they match: df/f = dv/v.")
    rng = np.random.default_rng(3)
    t = np.linspace(0, 1, 500)
    # a coda-like waveform
    sig = np.zeros_like(t)
    for f, a, p in zip(rng.uniform(9, 16, 7), rng.uniform(.5, 1, 7), rng.uniform(0, 6, 7)):
        sig += a * np.sin(2 * np.pi * f * t + p)
    env = np.exp(-t * 1.2)
    eps = 0.035   # exaggerated, so that it shows
    ref = sig * env
    cur = np.interp(t * (1 - eps) , t, sig) * env    # delayed: velocity drop

    pw, x0s = 280, (30, 340, 650, 960)
    titles = ("MWCS", "Stretching", "Wavelet coherence", "Spectroscopy (df/f)")
    subs = ("a delay in each window, then a line",
            "the trial stretch that fits best",
            "delays per frequency, a line for each",
            "the spectral wiggles shift, not the source")
    for k, x0 in enumerate(x0s):
        o.append(text(x0, 34, titles[k], 15, TEXT, weight="bold"))
        o.append(text(x0, 54, subs[k], 12, MUTED))
    # top waveforms
    ytop, amp = 120, 34

    def wave(x0, s, color, width=1.3, dash=None):
        return path(x0 + t * pw, ytop - s / np.abs(ref).max() * amp, color, width, dash)

    # MWCS
    x0 = x0s[0]
    for c in (0.18, 0.48, 0.78):
        o.append(rect(x0 + (c - .08) * pw, ytop - amp - 8, .16 * pw, 2 * amp + 16, PALE, rx=2))
    o.append(wave(x0, ref, NAVY)); o.append(wave(x0, cur, TEAL))
    # stretching
    x0 = x0s[1]
    o.append(rect(x0 + .1 * pw, ytop - amp - 8, .85 * pw, 2 * amp + 16, PALE, rx=2))
    o.append(wave(x0, ref, NAVY)); o.append(wave(x0, cur, TEAL))
    trial = np.interp(t * (1 - eps * 0.98), t, sig) * env
    o.append(wave(x0, trial, ORANGE, 1.3, "4 3"))
    # WCT: a lag-frequency grid of delays
    x0 = x0s[2]
    nf, nt = 7, 14
    for i in range(nf):
        for j in range(nt):
            lag = (j + .5) / nt
            dt = eps * lag                      # same dt/t at every frequency
            a = min(1, dt / (eps * .9))
            col = f"rgba(36,70,127,{0.08 + 0.8 * a:.2f})"
            o.append(f'<rect x="{x0 + j * pw / nt:.1f}" y="{ytop - amp - 8 + i * (2 * amp + 16) / nf:.1f}" '
                     f'width="{pw / nt - 1:.1f}" height="{(2 * amp + 16) / nf - 1:.1f}" '
                     f'fill="#24467f" fill-opacity="{0.08 + 0.75 * a:.2f}"/>')
    # lag window per frequency (later and longer at low frequency)
    ys = [ytop - amp - 8 + (i + .5) * (2 * amp + 16) / nf for i in range(nf)]
    starts = [0.12 + 0.05 * i for i in range(nf)]
    ends = [min(0.98, s + 0.25 + 0.08 * i) for i, s in enumerate(starts)]
    o.append(path([x0 + s * pw for s in starts], ys, "#ffffff", 2))
    o.append(path([x0 + e * pw for e in ends], ys, "#ffffff", 2, "4 3"))
    o.append(text(x0 - 6, ytop - amp, "high f", 11, MUTED, "end"))
    o.append(text(x0 - 6, ytop + amp + 6, "low f", 11, MUTED, "end"))
    # spectroscopy: amplitude spectra; the source shape changes, the wiggles
    # (echoes of the medium) move by df/f = dv/v (here a velocity drop: down)
    x0 = x0s[3]
    fq = np.linspace(0, 1, 600)
    taus = np.array([6.0, 8.5, 11.0])                             # echo delays → wiggles
    phases = np.array([0.4, 2.1, 4.0])

    def wiggles(ff):
        return sum(np.cos(2 * np.pi * tau * ff + ph) for tau, ph in zip(taus, phases)) / 2.0

    src_ref = 0.35 + np.exp(-((fq - 0.35) / 0.28) ** 2)
    src_cur = 0.35 + 0.75 * np.exp(-((fq - 0.6) / 0.33) ** 2)     # tremor, season…
    fl_ref = wiggles(fq)
    fl_cur = wiggles(fq / (1 - eps))                               # dv/v = −eps
    spec_ref = src_ref * (1 + 0.3 * fl_ref)
    spec_cur = src_cur * (1 + 0.3 * fl_cur)
    top = max(spec_ref.max(), spec_cur.max())

    def spec(s, color, width=1.3, dash=None):
        return path(x0 + fq * pw, ytop + amp - s / top * 2 * amp, color, width, dash)
    o.append(spec(spec_ref, NAVY))
    o.append(spec(spec_cur, TEAL))
    o.append(spec(src_ref, NAVY, 1.6, "5 3"))
    o.append(spec(src_cur, TEAL, 1.6, "5 3"))
    for k, x0 in enumerate(x0s):
        o.append(line(x0, ytop + amp + 14, x0 + pw, ytop + amp + 14, MUTED, 1, arrow=False))
        o.append(text(x0 + pw, ytop + amp + 30, "frequency" if k == 3 else "lag", 12, MUTED,
                      "end"))
    # legend of the waveforms
    o.append(line(30, 196, 52, 196, NAVY, 2)); o.append(text(58, 200, "reference", 12, MUTED))
    o.append(line(140, 196, 162, 196, TEAL, 2)); o.append(text(168, 200, "current", 12, MUTED))
    o.append(line(340, 196, 362, 196, ORANGE, 2, "4 3"))
    o.append(text(368, 200, "stretched reference", 12, MUTED))
    o.append(text(650, 200, "colour: delay δt (white: lag window)", 12, MUTED))
    o.append(line(960, 196, 982, 196, MUTED, 1.6, "5 3"))
    o.append(text(988, 200, "smooth part: the source", 12, MUTED))

    # arrows down
    for x0 in x0s:
        o.append(line(x0 + pw / 2, 210, x0 + pw / 2, 232, NAVY, 1.4, arrow=True))
    # bottom plots
    yb, hb = 250, 100
    # MWCS: dt vs lag
    x0 = x0s[0]
    o.append(line(x0, yb + hb, x0 + pw, yb + hb)); o.append(line(x0, yb, x0, yb + hb))
    lags = np.array([.18, .48, .78, .28, .38, .58, .68, .88])
    dts = eps * lags + rng.normal(0, .003, lags.size)
    sc = hb / (eps * 1.05)
    for L, d in zip(lags, dts):
        o.append(f'<circle cx="{x0 + L * pw:.1f}" cy="{yb + hb - d * sc:.1f}" r="3.6" fill="{TEAL}"/>')
    o.append(line(x0, yb + hb, x0 + pw, yb + hb - eps * sc, NAVY, 1.6))
    o.append(text(x0 + 6, yb + 12, "δt", 12, MUTED))
    o.append(text(x0 + pw, yb + hb + 16, "lag t", 12, MUTED, "end"))
    o.append(text(x0 + pw - 4, yb + hb - 12, "slope = δt/t = −dv/v", 12, NAVY, "end"))
    # stretching: correlation vs trial
    x0 = x0s[1]
    o.append(line(x0, yb + hb, x0 + pw, yb + hb)); o.append(line(x0, yb, x0, yb + hb))
    e = np.linspace(-1, 1, 200)
    cc = np.exp(-((e - 0.35) / 0.45) ** 2)
    o.append(path(x0 + (e + 1) / 2 * pw, yb + hb - cc * (hb - 10), TEAL, 2))
    xp = x0 + (0.35 + 1) / 2 * pw
    o.append(line(xp, yb + 4, xp, yb + hb, ORANGE, 1.4, "4 3"))
    o.append(text(x0 + 6, yb + 12, "correlation", 12, MUTED))
    o.append(text(x0 + pw, yb + hb + 16, "trial dv/v", 12, MUTED, "end"))
    o.append(text(xp, yb - 2, "best fit: dv/v", 12, NAVY, "middle"))
    # WCT: dv/v vs frequency
    x0 = x0s[2]
    o.append(line(x0, yb + hb, x0 + pw, yb + hb)); o.append(line(x0, yb, x0, yb + hb))
    fs = np.linspace(.06, .94, 12)
    dv = .5 + rng.normal(0, .05, fs.size)
    o.append(line(x0, yb + hb * .5, x0 + pw, yb + hb * .5, NAVY, 1, "4 3"))
    for f, v in zip(fs, dv):
        yv = yb + hb - v * hb
        o.append(line(x0 + f * pw, yv - 9, x0 + f * pw, yv + 9, TEAL, 1.2))
        o.append(f'<circle cx="{x0 + f * pw:.1f}" cy="{yv:.1f}" r="3.2" fill="{TEAL}"/>')
    o.append(text(x0 + 6, yb + 12, "dv/v", 12, MUTED))
    o.append(text(x0 + pw, yb + hb + 16, "frequency", 12, MUTED, "end"))
    # spectroscopy: normalised fluctuations, reference stretched to match
    x0 = x0s[3]
    o.append(line(x0, yb + hb, x0 + pw, yb + hb))
    o.append(line(x0, yb, x0, yb + hb))
    band = (fq > 0.1) & (fq < 0.9)
    fb = fq[band]
    ym = yb + hb / 2 + 8
    norm = np.abs(fl_ref[band]).max()

    def fluct(v, color, width=1.3, dash=None):
        return path(x0 + fb * pw, ym - v[band] / norm * (hb / 2 - 18), color, width, dash)
    o.append(fluct(fl_ref, NAVY))
    o.append(fluct(fl_cur, TEAL))
    o.append(fluct(wiggles(fq / (1 - eps * 0.98)), ORANGE, 1.3, "4 3"))
    o.append(text(x0 + 6, yb + 12, "fluctuations / source", 12, MUTED))
    o.append(text(x0 + pw, yb + hb + 16, "frequency", 12, MUTED, "end"))
    o.append(text(x0 + pw - 4, yb - 2, "best shift: df/f = dv/v", 12, NAVY, "end"))
    o.append(text(W / 2, 392, "MWCS, stretching and wavelet coherence measure δt/t = −dv/v "
                  "in a lag window of the coda; spectroscopy measures df/f = dv/v on the "
                  "spectrum, with the source shape divided out.", 12, MUTED, "middle"))
    o.append("</svg>")
    return "\n".join(o)


os.makedirs(OUT, exist_ok=True)
open(f"{OUT}/reference_fixed_rolling.svg", "w").write(references())
open(f"{OUT}/dvv_methods.svg", "w").write(methods())
print("ok")
