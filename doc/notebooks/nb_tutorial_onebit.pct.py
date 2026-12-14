# ---
# jupyter:
#   jupytext:
#     text_representation:
#       extension: .py
#       format_name: percent
#       format_version: '1.3'
#       jupytext_version: 1.19.1
#   kernelspec:
#     display_name: Python 3 (ipykernel)
#     language: python
#     name: python3
# ---

# %% [markdown]
r"""
# Tutorial 4: one-bit normalisation and its ringing

One-bit normalisation is often found to give "more stable" CCFs. Is that
because the non-linearity creates harmonics ("ringing") and those harmonics
are what we then measure? This tutorial answers with the theory, synthetics
and Ridgecrest records (CI.JRC2, CI.TOW2), following
[Tutorial 1](nb_tutorial_preprocessing.ipynb) (what each normalisation does
to a record).

**Short answer.** It depends on one number: $a$, the peak correlation
between the two *broadband* records in one window, in the band of the
strongest source. Small $a$ (most cross-correlations): one-bit is linear,
nothing rings, it only costs data. Large $a$ (autocorrelations at short
lags; a strong, coherent, narrow-band source such as the microseism at
close stations): one-bit applied to the broadband record copies that source
into the analysis band at $3f_0, 5f_0, \dots$, *with its lags*. The CCF
then looks stable, and its dv/v is that of the strong source.

**Background.** Van Vleck & Middleton (1966) give the correlation after
clipping, $\frac{2}{\pi}\arcsin r$, and the harmonics of one clipped
narrow-band record; Hanasoge & Branicki (2013) apply it to seismic noise
CCFs. This notebook adds a strong source outside the analysis band, the lags
of its harmonics, the order of filtering and one-bit, and the effect on dv/v.
"""

# %%
import os
import numpy as np
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
from scipy.signal import butter, sosfiltfilt, fftconvolve, hilbert
from scipy.fft import rfft, irfft, next_fast_len

plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
FS = 20.0
BAND = (0.5, 2.0)
MICRO = (0.15, 0.25)
OUT = os.environ.get("ONEBIT_OUT")


def bp(x, band, fs=FS, axis=-1):
    return sosfiltfilt(butter(4, band, "bandpass", fs=fs, output="sos"), x, axis=axis)


def xcorr(a, b, ml):
    """Correlation coefficient function sum a(t) b(t+tau) / sqrt(Ea Eb), lags -ml..ml samples."""
    n = next_fast_len(a.size + ml)
    c = irfft(np.conj(rfft(a, n)) * rfft(b, n), n)
    c = np.concatenate([c[-ml:], c[:ml + 1]])
    return c / np.sqrt(np.sum(a ** 2) * np.sum(b ** 2))


def onebit(a, b, ml):
    return xcorr(np.sign(a), np.sign(b), ml)


def harmonic_coef(a, k, n=4096):
    """k-th Fourier coefficient of (2/pi) arcsin(a cos theta)."""
    th = np.linspace(0, 2 * np.pi, n, endpoint=False)
    return 2 * np.mean(2 / np.pi * np.arcsin(a * np.cos(th)) * np.cos(k * th))


def savefig(fig, name):
    if OUT:   # keep the figures (paper, slides) when ONEBIT_OUT is set
        fig.savefig(os.path.join(OUT, name), dpi=110, bbox_inches="tight")

# %% [markdown]
r"""
## 1 · The arcsine law (Van Vleck)

For two zero-mean, jointly Gaussian records with normalised correlation
$\rho(\tau)$, the correlation of their signs is exactly

$$C_{1\mathrm{bit}}(\tau) = \frac{2}{\pi}\arcsin\rho(\tau)
 = \frac{2}{\pi}\Big(\rho + \frac{\rho^3}{6} + \frac{3\rho^5}{40} + \dots\Big).$$

Two consequences:

- where $|\rho| \ll 1$ the one-bit CCF is the classical CCF times $2/\pi$:
  same shape, same phase, no new arrivals;
- the odd powers create harmonics only where $|\rho|$ is large.
  If $\rho = a\cos\theta$, $\cos^3\theta = \tfrac34\cos\theta + \tfrac14\cos 3\theta$:
  a carrier at $f_0$ makes a copy at $3f_0$ (then $5f_0$, ...)
  **with the same lag structure** (the envelope cubed).

Note that $\rho$ is the correlation of the *broadband* records: its
normalisation is the total variance, dominated by the strongest band.
"""

# %%
rng = np.random.default_rng(1)
x = bp(rng.standard_normal(int(4 * 3600 * FS)), (0.3, 1.5))
ml = int(6 * FS)
lags = np.arange(-ml, ml + 1) / FS
rho = xcorr(x, x, ml)
c1 = onebit(x, x, ml)
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8), gridspec_kw=dict(width_ratios=[1.6, 1]))
ax[0].plot(lags, rho, color=tok("ink"), lw=1, label="classical (ACF)")
ax[0].plot(lags, c1, tok("alert"), lw=2.5, alpha=0.5, label="one-bit, measured")
ax[0].plot(lags, 2 / np.pi * np.arcsin(rho), "k:", lw=1.2, label=r"$\frac{2}{\pi}\arcsin\rho$ (theory)")
ax[0].set(xlim=(0, 6), xlabel="lag (s)", title="autocorrelation of 0.3–1.5 Hz Gaussian noise")
ax[0].legend()
r = np.linspace(-1, 1, 201)
ax[1].plot(rho, c1, ".", ms=3, color=tok("alert"), label="measured, every lag")
ax[1].plot(r, 2 / np.pi * np.arcsin(r), color=tok("ink"), lw=1, label=r"$\frac{2}{\pi}\arcsin\rho$")
ax[1].plot(r, 2 / np.pi * r, "k:", lw=1, label=r"$\frac{2}{\pi}\rho$ (linear)")
ax[1].set(xlabel=r"classical $\rho$", ylabel="one-bit", aspect="equal")
ax[1].legend()
fig.tight_layout()
savefig(fig, "ob1_arcsine.png")
plt.show()
print("max |measured - arcsine law|:", np.abs(c1 - 2 / np.pi * np.arcsin(rho)).max().round(4))

# %% [markdown]
r"""
### Clipping level: Van Vleck & Middleton's Table I

A narrow-band Gaussian record (0.9–1.1 Hz) clipped at $b$ times its RMS;
fraction of the output power in the harmonics ($3f_0, 5f_0, \dots$).
$b = 0$ is one-bit; MSNoise's default `cc.time_norm_before_whiten = 3` is $b = 3$.
"""

# %%
xn = bp(np.random.default_rng(2).standard_normal(int(4 * 3600 * FS)), (0.9, 1.1))
xn /= xn.std()
fq = np.fft.rfftfreq(xn.size, 1 / FS)
VVM = {0.0: 0.19, 0.5: 0.08, 1.0: 0.03, 2.0: 0.005}
print(" b    harmonic power, measured   Van Vleck & Middleton (1966)")
for b in (0.0, 0.5, 1.0, 2.0, 3.0):
    y = np.sign(xn) if b == 0 else np.clip(xn, -b, b)
    P = np.abs(np.fft.rfft(y)) ** 2
    harm = P[(fq > 0) & (np.abs(fq - 1.0) >= 0.5)].sum()   # all power outside the fundamental (harmonics, aliased ones included)
    ref = VVM.get(b, "")
    print(f"{b:3.1f}   {harm / P[fq > 0].sum():.4f}                     {ref}")

# %% [markdown]
r"""
## 2 · Weak signal: one-bit only costs data

For a cross-correlation of noise, $\rho$ of one 30-minute window is a few
percent: one-bit is linear and only scales the CCF by $2/\pi$; the noise of
the CCF does not shrink by the same factor. The price, in windows needed
for the same correlation with the truth, is $(1/\eta)^2$, with
$\eta = 2/\pi \approx 0.64$ for Nyquist-sampled data (radio astronomy's
two-level quantisation efficiency), up to ≈ 0.9 for data sampled well
above the band (here 20 Hz for 0.5–2 Hz).
"""

# %%
def gf(taxis, t0=7.0, decay=15.0, seed=5):
    """Causal Green's function: band-limited pulse at t0 and an exponential coda."""
    r_ = np.random.default_rng(seed)
    g = bp(r_.standard_normal(taxis.size), BAND) * np.exp(-np.clip(taxis - t0, 0, None) / decay)
    g[taxis < t0] = 0
    p = np.exp(-((taxis - t0) / 0.3) ** 2) * np.cos(2 * np.pi * 1.0 * (taxis - t0))
    g = g / np.abs(g).max() * 0.5 + p
    return g


tg = np.arange(int(60 * FS)) / FS
G = gf(tg)


def stretch_gf(eps):
    """G(t (1 + eps)): dv/v = eps."""
    return np.interp(tg * (1 + eps), tg, G, right=0)


def pair_inband(n, seed, g=G, local=1.0):
    r_ = np.random.default_rng(seed)
    src = bp(r_.standard_normal(n + g.size), BAND)
    b1 = src[g.size:]
    b2 = fftconvolve(src, g)[g.size:g.size + n] / np.sqrt(np.sum(g ** 2))
    return (b1 + local * bp(r_.standard_normal(n), BAND),
            b2 + local * bp(r_.standard_normal(n), BAND))


nw = int(600 * FS)
ml = int(60 * FS)
lags = np.arange(-ml, ml + 1) / FS
a_, b_ = pair_inband(int(6 * 3600 * FS), 999, local=0.0)
truth = xcorr(a_, b_, ml)
cc_w, ob_w = [], []
for k in range(1500):
    a, b = pair_inband(nw, k, local=3.0)
    cc_w.append(xcorr(a, b, ml))
    ob_w.append(bp(onebit(a, b, ml), BAND))
cc_w, ob_w = np.array(cc_w), np.array(ob_w)
Ns = np.unique(np.logspace(0, np.log10(1500), 25).astype(int))
win = np.abs(lags) <= 50
r_cc = [np.corrcoef(cc_w[:n].mean(0)[win], truth[win])[0, 1] for n in Ns]
r_ob = [np.corrcoef(ob_w[:n].mean(0)[win], truth[win])[0, 1] for n in Ns]
from scipy.optimize import curve_fit
def law(N, s1):
    """Correlation of an N-window stack with the Green's function, s1 = SNR of one window."""
    return 1 / np.sqrt(1 + 1 / (N * s1 ** 2))
s_cc = curve_fit(law, Ns, r_cc, p0=[0.2])[0][0]
s_ob = curve_fit(law, Ns, r_ob, p0=[0.2])[0][0]
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.semilogx(Ns, r_cc, "o", ms=4, color=tok("ink"), label=f"classical, one-window SNR {s_cc:.3f}")
ax.semilogx(Ns, r_ob, "s", ms=4, color=tok("alert"), label=f"one-bit (in band), {s_ob:.3f}")
NN = np.logspace(0, np.log10(1500), 100)
ax.semilogx(NN, law(NN, s_cc), color=tok("ink"), lw=0.8)
ax.semilogx(NN, law(NN, s_ob), tok("alert"), lw=0.8)
ax.set(xlabel="N windows (10 min)", ylabel="corr(stack, truth)",
       title=f"efficiency η = {s_ob / s_cc:.2f}: one-bit needs {(s_cc / s_ob) ** 2:.1f}× the windows")
ax.legend()
fig.tight_layout()
savefig(fig, "ob2_efficiency.png")
plt.show()

# %% [markdown]
r"""
## 3 · Strong coherent source: the harmonics carry its lags

Now add a microseism (0.15–0.25 Hz), 6 times stronger than the 0.5–2 Hz
noise, coherent between the two stations (coherence $\gamma$) and arriving
at **−4 s** (another direction, another path). The 0.5–2 Hz Green's
function is at **+7 s** and after. Three ways to get a 0.5–2 Hz CCF:
classical, one-bit after band-pass, one-bit on the broadband record.
"""

# %%
def pair(n, seed, g=G, gamma=0.7, amp=6.0, tm=-4.0, local=1.0):
    r_ = np.random.default_rng(seed)
    b1, b2 = pair_inband(n, seed + 10 ** 6, g=g, local=local)
    m = bp(r_.standard_normal(n + 1000), MICRO)
    m1 = m[500:500 + n]
    s = int(round(-tm * FS))   # station 2 records the microseism |tm| s earlier
    m2 = gamma * m[500 + s:500 + s + n] + np.sqrt(1 - gamma ** 2) * bp(r_.standard_normal(n), MICRO)
    sm, sb = m1.std(), b1.std()
    return amp * sb / sm * m1 + b1, amp * sb / sm * m2 + b2


def three(x1, x2, ml=ml):
    ob = onebit(x1, x2, ml)
    return {"classical": xcorr(bp(x1, BAND), bp(x2, BAND), ml),
            "one-bit, after band-pass": onebit(bp(x1, BAND), bp(x2, BAND), ml),
            "one-bit, broadband": bp(ob, BAND),
            "one-bit, broadband + inverse": bp(np.sin(np.pi / 2 * ob), BAND)}


nw30 = int(1800 * FS)
acc = {}
rho_bb = []
for k in range(48):
    x1, x2 = pair(nw30, 50 + k)
    for name, c in three(x1, x2).items():
        acc.setdefault(name, []).append(c)
    rho_bb.append(xcorr(x1, x2, ml))
rho_bb = np.array(rho_bb)
pred_lin = bp((2 / np.pi * rho_bb).mean(0), BAND)
pred_all = bp((2 / np.pi * np.arcsin(rho_bb)).mean(0), BAND)

SHOW = ("classical", "one-bit, after band-pass", "one-bit, broadband")
fig, ax = plt.subplots(4, 1, figsize=(11, 8.5), sharex=True)
for a_, name in zip(ax, SHOW):
    v = acc[name]
    s = np.mean(v, 0)
    a_.plot(lags, s, color=tok("ink"), lw=0.7)
    a_.set_title(name + " (one day, 48 × 30 min)", loc="left", fontsize=9)
a_ = ax[3]
a_.plot(lags, pred_lin, color="C0", lw=0.7, label=r"linear part $\frac{2}{\pi}\rho$")
a_.plot(lags, pred_all - pred_lin, color=tok("alert"), lw=0.7, label=r"non-linear part $\frac{2}{\pi}(\arcsin\rho-\rho)$")
a_.set_title("arcsine law applied to the broadband CCF, band-passed 0.5–2 Hz", loc="left", fontsize=9)
a_.legend(fontsize=8, loc="upper right")
for a_ in ax:
    a_.axvline(-4, color="C1", ls="--", lw=0.8)
    a_.axvline(7, color="C2", ls="--", lw=0.8)
ax[-1].set(xlim=(-30, 40), xlabel="lag (s); orange: microseism (−4 s), green: 0.5–2 Hz Green's function (+7 s)")
fig.tight_layout()
savefig(fig, "ob3_harmonics.png")
plt.show()
print("one-bit broadband vs arcsine prediction:",
      np.corrcoef(np.mean(acc["one-bit, broadband"], 0), pred_all)[0, 1].round(3))

# %% [markdown]
r"""
The broadband one-bit CCF has an arrival at −4 s that does not exist in
0.5–2 Hz: the microseism CCF, cubed. Its strength follows the
$\arcsin$ expansion: the $k$-th harmonic of $\frac{2}{\pi}\arcsin(a\cos\theta)$,
with $a$ the peak of the microseism CCF in one window.
"""

# %%
gammas = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 0.97]
meas3, meas5, amax = [], [], []
H3, H5 = (0.4, 0.8), (0.65, 1.35)
for g_ in gammas:
    c_, a__ = [], []
    for k in range(12):
        x1, x2 = pair(nw30, 7000 + k, gamma=g_, local=1.0)
        c_.append(onebit(x1, x2, ml))
        rr = xcorr(x1, x2, ml)
        a__.append(np.abs(hilbert(rr))[np.abs(lags + 4) < 2].max())
    c_ = np.mean(c_, 0)
    sel = np.abs(lags + 4) < 3
    meas3.append(np.abs(hilbert(bp(c_, H3)))[sel].max())
    meas5.append(np.abs(hilbert(bp(c_, H5)))[sel].max())
    amax.append(np.mean(a__))
aa = np.linspace(0, 1, 101)
fig, ax = plt.subplots(figsize=(7, 3.8))
ax.plot(amax, meas3, "o", color=tok("alert"), label="3rd harmonic, measured")
ax.plot(aa, [abs(harmonic_coef(v, 3)) for v in aa], color=tok("alert"), lw=1, label=r"theory $c_3(a)$")
ax.plot(amax, meas5, "s", color="C7", label="5th harmonic, measured")
ax.plot(aa, [abs(harmonic_coef(v, 5)) for v in aa], color="C7", lw=1, label=r"theory $c_5(a)$")
ax.plot(aa, 2 / np.pi * aa ** 3 / 24, "k:", lw=1, label=r"leading term $\frac{2}{\pi}\frac{a^3}{24}$")
ax.set(xlabel="a: peak of the microseism CCF in one window", ylabel="harmonic amplitude",
       title="harmonics grow as $a^3$, $a^5$: only strong coherent sources ring")
# (the 5th-harmonic band also catches the edges of the 3rd and 7th: measured > theory at large a)
ax.legend()
fig.tight_layout()
savefig(fig, "ob4_harmonic_vs_a.png")
plt.show()

# %% [markdown]
r"""
### Undoing it: the inverse transform (Hanasoge & Branicki, 2013)

$\rho = \sin(\pi\rho^1/2)$ inverts the arcsine law, and with it the
harmonics, **if** it is applied to the normalised one-bit CCF of the
*broadband* records, before any band-pass or whitening. Same day as above.
"""

# %%
truth_bb = bp(rho_bb.mean(0), BAND)
sel4 = np.abs(lags + 4) < 3
fig, ax = plt.subplots(figsize=(11, 4.5))
classical = np.mean(acc["classical"], 0)
names = ("classical", "one-bit, broadband", "one-bit, broadband + inverse",
         "one-bit, after band-pass")
for i, name in enumerate(names):
    s = np.mean(acc[name], 0)
    offset = 2.2 * (3 - i)
    ax.plot(lags, s / np.abs(s).max() + offset, lw=0.7, label=name)
    corr = np.corrcoef(s, classical)[0, 1]
    arrival = np.abs(s[sel4]).max() / np.abs(s).max()        # spurious −4 s arrival, relative
    print(f"{name:30s} corr with classical {corr:.2f};  arrival at −4 s / max {arrival:.2f}")
ax.axvline(-4, color="C1", ls="--", lw=0.8)
ax.axvline(7, color="C2", ls="--", lw=0.8)
ax.set(xlim=(-30, 40), yticks=[], xlabel="lag (s)", title="one day, 0.5–2 Hz, normalised")
ax.legend(fontsize=8, loc="upper right")
fig.tight_layout()
savefig(fig, "ob4b_inverse.png")
plt.show()

# %% [markdown]
r"""
## 4 · "More stable dv/v" — of the wrong thing

30 days. From day 15 the 0.5–2 Hz medium slows down: dv/v = −0.5 %
(the Green's function is stretched). The microseism path does not change.
dv/v by stretching, lags 3–40 s on both sides, reference = mean of all days.
"""

# %%
def stretching(cur, ref, sel, eps=np.linspace(-0.015, 0.015, 301)):
    best, cbest = 0.0, -2
    for e in eps:
        s = np.interp(lags * (1 + e), lags, ref)
        c = np.corrcoef(s[sel], cur[sel])[0, 1]
        if c > cbest:
            best, cbest = e, c
    return best * 100, cbest


DV = -0.005
days = np.arange(30)
CASES = [("γ = 0 (incoherent microseism), low SNR", 0.0, 4.0, -4.0),
         ("γ = 0.7, high SNR", 0.7, 1.0, -4.0),
         ("γ = 0.7, low SNR", 0.7, 4.0, -4.0),
         ("γ = 0.7, low SNR, microseism at −20 s", 0.7, 4.0, -20.0)]
res = {}
for ci, (label, gamma, local, tm) in enumerate(CASES):
    daily = {}
    for d in days:
        g = stretch_gf(DV if d >= 15 else 0.0)
        acc_d = {}
        for k in range(24):
            x1, x2 = pair(nw30, 10 ** 5 * (ci + 1) + 100 * d + k, g=g, gamma=gamma, local=local, tm=tm)
            for name, c in three(x1, x2).items():
                acc_d.setdefault(name, []).append(c)
        for name, v in acc_d.items():
            daily.setdefault(name, []).append(np.mean(v, 0))
    res[label] = {k: np.array(v) for k, v in daily.items()}

sel = (np.abs(lags) >= 3) & (np.abs(lags) <= 40)
fig, ax = plt.subplots(1, len(CASES), figsize=(18, 5), sharey=True)
summary = []
for a_, (label, gamma, local, tm) in zip(ax, CASES):
    for name, X in res[label].items():
        ref = X.mean(0)
        dvv = np.array([stretching(x, ref, sel)[0] for x in X])
        match = np.median([np.corrcoef(x[sel], ref[sel])[0, 1] for x in X])
        step = dvv[15:].mean() - dvv[:15].mean()
        scatter = np.std(np.r_[dvv[:15] - dvv[:15].mean(), dvv[15:] - dvv[15:].mean()])
        summary.append((label, name, match, step, scatter))
        a_.plot(days, dvv, "o-", ms=3, lw=0.8, label=f"{name}: step {step:+.2f} %, scatter {scatter:.2f} %, match {match:.2f}")
    a_.step(days, np.where(days >= 15, DV * 100, 0) - DV * 100 / 2, color=tok("ink"), where="mid", lw=1, alpha=0.4)
    a_.set(xlabel="day", title=label)
    a_.legend(fontsize=7, loc="lower left")
ax[0].set_ylabel("dv/v (%)  (truth: black, −0.5 % from day 15)")
fig.tight_layout()
savefig(fig, "ob5_dvv.png")
plt.show()
for row in summary:
    print("{:40s} {:30s} match {:.2f}  step {:+.3f} %  scatter {:.3f} %".format(*row))

# one day of each, low SNR coherent case
fig, ax = plt.subplots(3, 2, figsize=(14, 7), sharex=True)
for col, case in enumerate((CASES[2], CASES[3])):
  for a_, name in zip(ax[:, col], SHOW):
    X = res[case[0]][name]
    for j in range(0, 30, 3):
        a_.plot(lags, X[j] / np.abs(X[j]).max() + 1.5 * j / 3, lw=0.5, color=tok("muted") if j < 15 else tok("alert"))
    a_.set_title(f"{name} — {case[0]}", loc="left", fontsize=8)
    a_.set_yticks([])
    a_.axvline(case[3], color="C1", ls="--", lw=0.8)
    a_.axvline(7, color="C2", ls="--", lw=0.8)
for a_ in ax[-1]:
    a_.set(xlim=(-40, 40), xlabel="lag (s)")
fig.tight_layout()
savefig(fig, "ob6_daily.png")
plt.show()

# %% [markdown]
r"""
## 5 · Real records: which regime is Ridgecrest in?

CI.JRC2–CI.TOW2 (20 km), 14 days before the M6.4, 30-minute windows,
0.05–8 Hz "broadband". For each window: the peak $a$ of the microseism part
of $\rho$ (0.1–0.35 Hz), and the arcsine decomposition of the one-bit CCF.
"""

# %% [markdown]
r"""
<div class="alert alert-info">

**Data in this notebook**

**Shortcut for this documentation.** `fetch_ridgecrest` takes these days from the documentation data (`msnoise.demo.data.fetch_doc_data`: a release of `ROBelgium/msnoise-testdata`, sha256-checked, copied from SCEDC), not from the data centre: the pages build quickly, always from the same records. Other days, stations or channels come from SCEDC (`source="fdsn"` always does).

**With your own data.** Point MSNoise at your archive (`msnoise datasource set local --uri /path/to/SDS --structure SDS`) or at a data centre (`--uri fdsn://https://…`, FDSN or EIDA), then download the waveforms in bulk (`msnoise utils download`) or let the steps stream them: [Getting started](../getting_started.html), [Bulk waveform download](../workflow_000/002c_fdsn_download.html).

</div>
"""

# %%
import pandas as pd
from obspy import read, UTCDateTime
from msnoise.demo.data import fetch_ridgecrest

DAYS = pd.date_range("2019-06-20", "2019-07-03")
sds = fetch_ridgecrest(DAYS[0], DAYS[-1])   # documentation data (SCEDC records), cached
ml = int(60 * FS)
lags = np.arange(-ml, ml + 1) / FS
W = int(1800 * FS)
RHO, OB, CCB = [], [], []
RAA, OBA, CCA = [], [], []
for day in DAYS:
    u = UTCDateTime(day.strftime("%Y-%m-%d"))
    tr = []
    for sta in ("JRC2", "TOW2"):
        st = read(f"{sds}/{u.year}/CI/{sta}/BHZ.D/CI.{sta}..BHZ.D.{u.year}.{u.julday:03d}")
        st.merge(fill_value=0).detrend("demean").filter("lowpass", freq=8.0, corners=8, zerophase=True)
        st.decimate(2, no_filter=True).trim(u, u + 86400 - 1 / FS, pad=True, fill_value=0)
        tr.append(st[0].data.astype(float)[:int(86400 * FS)])
    x = np.array(tr)
    x = bp(x, (0.05, 8.0), axis=1)
    for w0 in range(0, x.shape[1] - W + 1, W):
        x1, x2 = x[0, w0:w0 + W], x[1, w0:w0 + W]
        if (x1 == 0).mean() > 0.01 or (x2 == 0).mean() > 0.01:
            continue
        RHO.append(xcorr(x1, x2, ml))
        OB.append(onebit(x1, x2, ml))
        CCB.append(xcorr(bp(x1, BAND), bp(x2, BAND), ml))
        RAA.append(xcorr(x1, x1, ml))
        OBA.append(onebit(x1, x1, ml))
        CCA.append(xcorr(bp(x1, BAND), bp(x1, BAND), ml))
RHO, OB, CCB, RAA, OBA, CCA = map(np.array, (RHO, OB, CCB, RAA, OBA, CCA))
print(len(RHO), "windows")

a_real = np.abs(hilbert(bp(RHO, (0.1, 0.35), axis=1), axis=1))[:, np.abs(lags) < 30].max(1)
lin = bp((2 / np.pi * RHO).mean(0), BAND)
nonlin = bp((2 / np.pi * (np.arcsin(RHO) - RHO)).mean(0), BAND)
meas = bp(OB.mean(0), BAND)
inv = bp(np.sin(np.pi / 2 * OB).mean(0), BAND)

fig, ax = plt.subplots(2, 2, figsize=(13, 7))
ax[0, 0].hist(a_real, bins=40, color=tok("muted"))
ax[0, 0].set(xlabel="a: microseism peak of ρ in one 30-min window", ylabel="windows",
             title=f"median a = {np.median(a_real):.2f}; 3rd harmonic $c_3$ ≈ {harmonic_coef(np.median(a_real), 3):.1e}")
idx = np.random.default_rng(0).choice(RHO.size, 20000, replace=False)
ax[0, 1].plot(RHO.ravel()[idx], OB.ravel()[idx], ".", ms=1, color=tok("alert"), alpha=0.5)
r = np.linspace(-1, 1, 201)
ax[0, 1].plot(r, 2 / np.pi * np.arcsin(r), color=tok("ink"), lw=1)
lim = np.abs(RHO).max() * 1.1
ax[0, 1].set(xlim=(-lim, lim), ylim=(-lim, lim), xlabel=r"classical broadband $\rho$", ylabel="one-bit broadband",
             title="every lag of every window vs the arcsine law")
parts = {"one-bit broadband, measured": meas,
         r"linear part $\frac{2}{\pi}\rho$": lin,
         "non-linear part (×10)": 10 * nonlin}
for name, v in parts.items():
    ax[1, 0].plot(lags, v, lw=0.7, label=name)
ax[1, 0].set(xlim=(-60, 60), xlabel="lag (s)", title="14-day stack, 0.5–2 Hz")
ax[1, 0].legend()
cin = CCB.mean(0)
ax[1, 1].plot(lags, cin / np.abs(cin).max(), color=tok("ink"), lw=0.7, label="classical, in band")
ax[1, 1].plot(lags, meas / np.abs(meas).max() + 2, tok("alert"), lw=0.7, label="one-bit broadband")
ax[1, 1].set(xlim=(-60, 60), yticks=[], xlabel="lag (s)", title="normalised stacks")
ax[1, 1].legend()
fig.tight_layout()
savefig(fig, "ob7_real.png")
plt.show()
def rms(v):
    """RMS over lags within ±60 s."""
    return np.sqrt(np.mean(v[np.abs(lags) < 60] ** 2))
print("median a:", np.median(a_real).round(3), " 90th pct:", np.percentile(a_real, 90).round(3))
print("non-linear / linear RMS in 0.5-2 Hz:", (rms(nonlin) / rms(lin)).round(4))
print("corr(measured, arcsine prediction):", np.corrcoef(meas, lin + nonlin)[0, 1].round(3))
print("corr(one-bit broadband stack, classical in-band stack):", np.corrcoef(meas, cin)[0, 1].round(3))
print("corr(inverse of one-bit broadband, classical in-band):", np.corrcoef(inv, cin)[0, 1].round(3))
print("corr(raw broadband CCF band-passed, classical in-band):", np.corrcoef(bp(RHO.mean(0), BAND), cin)[0, 1].round(3))
print("one-bit/arcsine residual RMS per window (median):",
      np.median(np.sqrt(np.mean((OB - 2 / np.pi * np.arcsin(RHO)) ** 2, 1))).round(5),
      " vs sampling std 1/sqrt(N):", (1 / np.sqrt(W)).round(5))

# %% [markdown]
r"""
## 6 · Autocorrelations: $\rho(0) = 1$

The ACF of a microseism-dominated record stays large for many seconds
(1 / bandwidth ≈ 10 s), right in the lag window of single-station dv/v.
"""

# %%
a_ac = np.abs(hilbert(bp(RAA, (0.1, 0.35), axis=1), axis=1))
lin_a = bp((2 / np.pi * RAA).mean(0), BAND)
non_a = bp((2 / np.pi * (np.arcsin(np.clip(RAA, -1, 1)) - RAA)).mean(0), BAND)
meas_a = bp(OBA.mean(0), BAND)
cin_a = CCA.mean(0)
def env(v):
    """Envelope (modulus of the analytic signal)."""
    return np.abs(hilbert(v))
fig, ax = plt.subplots(1, 2, figsize=(13, 3.8))
ax[0].plot(lags, np.median(a_ac, 0), color=tok("ink"))
ax[0].set(xlim=(0, 40), xlabel="lag (s)", ylabel="a(τ)", title="microseism envelope of the broadband ACF (median)")
ax[1].semilogy(lags, env(lin_a), lw=0.8, label=r"linear part $\frac{2}{\pi}\rho$ (the 0.5–2 Hz ACF)")
ax[1].semilogy(lags, env(non_a), lw=0.8, label="non-linear part (ringing of the microseism)")
ax[1].semilogy(lags, env(meas_a), color=tok("ink"), lw=0.5, alpha=0.6, label="one-bit broadband, measured")
inv_a = bp(np.sin(np.pi / 2 * OBA).mean(0), BAND)
ax[1].semilogy(lags, env(inv_a), color="C2", lw=0.6, label="one-bit broadband + inverse")
ax[1].axvline(5, color=tok("muted"), ls="--", lw=0.8)
ax[1].set(xlim=(0, 40), ylim=(1e-5, 0.2), xlabel="lag (s); dashed: cc.ac_minlag = 5 s",
          title="JRC2 one-bit broadband ACF, 0.5–2 Hz, 14 days (envelopes)")
ax[1].legend()
fig.tight_layout()
savefig(fig, "ob8_ac.png")
plt.show()
for lag in (5, 10, 20):
    i = np.argmin(np.abs(lags - lag))                           # sample closest to that lag
    print(f"AC: median a(τ) at {lag} s: {np.median(a_ac[:, i]):.2f}")
for lo, hi in ((5, 10), (10, 40)):
    pos = (lags >= lo) & (lags <= hi)
    def rmsp(v):
        return np.sqrt(np.mean(v[pos] ** 2))
    print(f"AC {lo}-{hi} s: non-linear/linear RMS {rmsp(non_a) / rmsp(lin_a):.2f};",
          f"corr(one-bit, classical in band) {np.corrcoef(meas_a[pos], cin_a[pos])[0, 1]:.2f};",
          f"corr(one-bit, its non-linear part) {np.corrcoef(meas_a[pos], non_a[pos])[0, 1]:.2f};",
          f"corr(inverse, classical in band) {np.corrcoef(inv_a[pos], cin_a[pos])[0, 1]:.2f}")

# %% [markdown]
r"""
## 7 · Band-pass first, then one-bit: which band?

Common practice: band-pass the records (e.g. 0.1–2 Hz), apply one-bit,
then whiten / filter in analysis bands. Whitening and filtering after
one-bit are linear: they cannot remove what one-bit put *inside* the
analysis band. What matters is whether the strongest source is inside the
band that was one-bit-ed. Ridgecrest, same 14 days, CC (JRC2–TOW2) and AC
(JRC2, lags 5–10 s and 10–40 s), against the classical CCF of each
analysis band.
"""

# %%
PRE = {"0.05–8 Hz (broadband)": (0.05, 8.0), "0.1–2 Hz": (0.1, 2.0), "0.3–2 Hz": (0.3, 2.0),
       "0.5–2 Hz (= analysis band)": (0.5, 2.0)}
ABANDS = {"0.5–1 Hz": (0.5, 1.0), "1–2 Hz": (1.0, 2.0), "0.5–2 Hz": (0.5, 2.0)}
acc7 = {}
for day in DAYS:
    u = UTCDateTime(day.strftime("%Y-%m-%d"))
    tr = []
    for sta in ("JRC2", "TOW2"):
        st = read(f"{sds}/{u.year}/CI/{sta}/BHZ.D/CI.{sta}..BHZ.D.{u.year}.{u.julday:03d}")
        st.merge(fill_value=0).detrend("demean").filter("lowpass", freq=8.0, corners=8, zerophase=True)
        st.decimate(2, no_filter=True).trim(u, u + 86400 - 1 / FS, pad=True, fill_value=0)
        tr.append(st[0].data.astype(float)[:int(86400 * FS)])
    xd = np.array(tr)
    xp = {k: bp(xd, b_, axis=1) for k, b_ in PRE.items()}
    xa = {k: bp(xd, b_, axis=1) for k, b_ in ABANDS.items()}
    for w0 in range(0, xd.shape[1] - W + 1, W):
        sl = slice(w0, w0 + W)
        if (xd[0, sl] == 0).mean() > 0.01 or (xd[1, sl] == 0).mean() > 0.01:
            continue
        for kp, v in xp.items():
            acc7.setdefault(("ob", "CC", kp), []).append(onebit(v[0, sl], v[1, sl], ml))
            acc7.setdefault(("ob", "AC", kp), []).append(onebit(v[0, sl], v[0, sl], ml))
            acc7.setdefault(("rho", "CC", kp), []).append(xcorr(v[0, sl], v[1, sl], ml))
            acc7.setdefault(("rho", "AC", kp), []).append(xcorr(v[0, sl], v[0, sl], ml))
        for ka, v in xa.items():
            acc7.setdefault(("cl", "CC", ka), []).append(xcorr(v[0, sl], v[1, sl], ml))
            acc7.setdefault(("cl", "AC", ka), []).append(xcorr(v[0, sl], v[0, sl], ml))
M7 = {k: np.mean(v, 0) for k, v in acc7.items()}
R7 = {k: np.array(v) for k, v in acc7.items() if k[0] == "rho"}

WINS = {"CC": np.abs(lags) <= 60,
        "AC 5–10 s": (lags >= 5) & (lags <= 10),
        "AC 10–40 s": (lags >= 10) & (lags <= 40)}
rows = []
for kp in PRE:
    for ka, bnd in ABANDS.items():
        if bnd[0] < PRE[kp][0] or bnd[1] > PRE[kp][1]:
            continue
        for wname, wsel in WINS.items():
            kind = "CC" if wname == "CC" else "AC"
            ob = bp(M7[("ob", kind, kp)], bnd)
            cl = M7[("cl", kind, ka)]
            rho_ = R7[("rho", kind, kp)]
            lin_ = bp((2 / np.pi * rho_).mean(0), bnd)
            non_ = bp((2 / np.pi * (np.arcsin(np.clip(rho_, -1, 1)) - rho_)).mean(0), bnd)
            def r_(v):
                return np.sqrt(np.mean(v[wsel] ** 2))
            rows.append(dict(one_bit_on=kp, analysis=ka, window=wname,
                             corr_with_classical=np.corrcoef(ob[wsel], cl[wsel])[0, 1],
                             ringing_over_linear=r_(non_) / r_(lin_)))
T7 = pd.DataFrame(rows)
print(T7.pivot_table(index=["one_bit_on", "analysis"], columns="window",
                     values=["corr_with_classical", "ringing_over_linear"]).round(2).to_string())

fig, ax = plt.subplots(1, 3, figsize=(15, 4), sharey=True)
for a_, wname in zip(ax, WINS):
    sub = T7[(T7.window == wname) & (T7.analysis == "0.5–2 Hz")]
    a_.bar(range(len(sub)), sub.corr_with_classical, color=tok("muted"))
    a_.set_xticks(range(len(sub)), sub.one_bit_on, rotation=20, ha="right", fontsize=8)
    a_.set(title=f"{wname}, analysis 0.5–2 Hz", ylim=(-0.2, 1))
ax[0].set_ylabel("corr with classical 0.5–2 Hz")
fig.tight_layout()
savefig(fig, "ob9_preband.png")
plt.show()

# %% [markdown]
r"""
Caveat on "corr with classical" for AC at 5–10 s: the classical in-band ACF
there is weak (about 4 % of its zero-lag peak), close to its noise level, so
the correlation is not a reliable score (even one-bit in the band gets only
0.12 in 0.5–2 Hz; in 0.5–1 Hz any oscillation at the lower band edge scores
high). Use the ringing ratio there: what one-bit on a wide band *adds* is
4–10 times what the 0.5–2 Hz ACF holds.

## 8 · Summary

| | value |
|---|---|
| arcsine law, Gaussian synthetic | max error 0.0045 |
| harmonic power vs clip level $b$ (×RMS) | 0.19 / 0.07 / 0.03 / 0.003 / 0.0001 for $b$ = 0 / 0.5 / 1 / 2 / 3 (Van Vleck & Middleton: 0.19 / 0.08 / 0.03 / 0.005) |
| one-bit in band, weak signal | efficiency 0.89 → 1.3× more windows |
| harmonics | $c_3(a)$, $c_5(a)$; negligible below $a \approx 0.4$ |
| synthetic, coherent microseism at −20 s, low SNR, broadband one-bit | match 0.96 (best), dv/v step −0.01 % instead of −0.50 % |
| same, after the inverse transform | match 0.36 (the stability *was* the ringing), step −0.29 ± 0.21 % |
| classical / one-bit after band-pass | −0.48 to −0.50 % in every case |
| Ridgecrest CC, $a$ | median 0.14 → no ringing (0.06 of linear); broadband or 0.1–2 Hz one-bit loses SNR (corr with classical 0.5) |
| Ridgecrest AC, 5–10 s, one-bit on 0.05–8 or 0.1–2 Hz | ringing 4.4–4.7 × the linear part (0.5–2 Hz), 10.5 × (0.5–1 Hz) |
| same, inverse transform on the broadband normalised ACF | corr with classical −0.09 → 0.67 |
| one-bit on 0.3–2 Hz / on the analysis band | CC corr 0.85–0.91 / 0.92–0.96; AC ringing ≤ 0.8 / ≤ 0.1 |

**Practical rules**

- Apply one-bit (or any strong normalisation) *after* the band-pass of the
  analysis band (`cc.time_norm_after_whiten = -1` in MSNoise), or at least on a
  band that excludes the dominant source (here the microseism).
- Whatever comes after one-bit (whitening, filtering, stacking, rotation)
  is linear and cannot remove what one-bit put inside the band.
- The only undo is the inverse $\sin(\pi\rho^1/2)$ on the normalised CCF of
  the one-bit records, before any band-pass or whitening.
- Clipping at 3 × RMS (MSNoise default) creates no measurable harmonics.
- Check $a$: the peak of the correlation of the *pre-normalisation*
  records, in the band of the strongest source. Autocorrelations always
  have $a$ = 1 at zero lag.

More: the order of the operations in MSNoise (the CC step,
`msnoise.s03_compute_no_rotation`; the one-bit recipe in
[How-tos](../how_tos.rst)), stacking ([Tutorial 2](nb_tutorial_stacking.ipynb)),
CC against PCC ([Tutorial 3](nb_tutorial_cc_pcc.ipynb)).

References: Van Vleck & Middleton (1966), *Proc. IEEE* 54, 2–19 (Harvard
Radio Research Lab report 51, 1943); Hanasoge & Branicki (2013), *GJI*
(arXiv:1308.3646).
"""
