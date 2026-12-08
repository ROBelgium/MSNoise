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
"""
# Measurement methods: fits, errors and tests

The figures of the pages on how dv/v is measured
([delays and fits](../methods_fits.rst), [the WCT phasor fit](../methods_phasor.rst),
[errors](../methods_errors.rst), [significance tests](../methods_tests.rst)),
made with the MSNoise kernels on synthetic correlations of known dv/v.

- Synthetic Green's function, 0.1–1 Hz, distance 10 km, 1 km/s lag window
  10–40 s (the defaults).
- About 3 minutes.
"""

# %%
import warnings

import matplotlib.pyplot as plt
from matplotlib.ticker import NullFormatter
import numpy as np
from obspy.core import AttribDict

from msnoise.core.compute import (coda_lag_start, compute_wct_dtt_batch,
                                  mwcs_dtt_fit, mwcs_windows)
from msnoise.core.signal import _wct_fit_phasor, _wct_fit_slope, xwt
from msnoise.demo import synth
from msnoise.demo.dvv import _params
from msnoise.s10_stretching import (apply_coda_mask, stretch_mat_creation,
                                    stretching_measure)

warnings.simplefilter("ignore")
plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
rng = np.random.default_rng(42)
BAND = (0.1, 1.0)
taxis = synth.lag_axis()
fs = 1.0 / (taxis[1] - taxis[0])
DIST = 10.0
ref = synth.greens_function(taxis, band=BAND, distance=DIST, velocity=2.0, decay=30.0, seed=1)

pm, pd_ = _params("mwcs", None), _params("mwcs_dtt", None)
ps = _params("stretching", None)
pw = _params("wavelet", None)
pdt = AttribDict(wavelet_dtt=_params("wavelet_dtt", None), wavelet=pw)
START = coda_lag_start(pd_.dtt_lag, pd_.dtt_minlag, pd_.dtt_v, DIST)
print(f"lag window {START:.0f}–{START + pd_.dtt_width:.0f} s")


def mwcs_rows(curs, fit="huber", pmax=0.05):
    """MWCS + dt/t of several current traces; returns the dict of mwcs_dtt_fit."""
    t, M, E, C, gd = mwcs_windows(np.atleast_2d(curs), ref, *BAND, fs, taxis[0],
                                   pm.mwcs_wlen, pm.mwcs_step,
                                   coh_smoothing=pm.mwcs_coh_smoothing,
                                   return_gamma=True)
    return mwcs_dtt_fit(M, E, C, t, start=START, width=pd_.dtt_width,
                        wlen=pm.mwcs_wlen, sides=pd_.dtt_sides,
                        mincoh=pd_.dtt_mincoh,
                        maxerr=pd_.dtt_maxerr_cycles * 2 / sum(BAND),
                        maxdtt=pd_.dtt_maxdtt, fit=fit, gamma=gd, pmax=pmax)


_rs = stretch_mat_creation(ref, ps.stretching_max, ps.stretching_nsteps)
apply_coda_mask(_rs[0], taxis.size // 2, START, START + ps.stretching_width, fs,
                sides=ps.stretching_sides)


def stretching_one(cur):
    c = apply_coda_mask(np.array(cur, float), taxis.size // 2, START,
                        START + ps.stretching_width, fs, sides=ps.stretching_sides)
    d, coeff, err, _ = stretching_measure(_rs[0], _rs[1], c, ps.stretching_max,
                                          ps.stretching_nsteps, band=BAND,
                                          sampling_rate=fs)
    return d[0] - 1, err[0]


def wct_one(cur, pmax=None):
    """dt/t, error and frequencies of the WCT of one current trace."""
    if pmax is not None:
        pdt.wavelet_dtt.wct_pmax = pmax
    r, c = ref / np.abs(ref).max(), cur / np.abs(cur).max()
    WXamp, _, _, Wcoh, WXdt, freqs, _, kappa = xwt(
        r, c, fs, float(pw.wct_ns_octaves), float(pw.wct_nt), int(pw.wct_vpo),
        pw.wct_freqmin, pw.wct_freqmax, ("Morlet", 6.0), return_kappa=True)
    dtt, err, _, fsub = compute_wct_dtt_batch(freqs, taxis, WXamp, Wcoh, WXdt,
                                              pdt, dist=DIST, kappa=kappa)
    return np.asarray(dtt), np.asarray(err), np.asarray(fsub)


def noisy(dvv, snr, seed):
    cur = synth.stretch(ref, taxis, dvv)
    return synth.add_noise(cur, taxis, snr, band=BAND,
                           window=(START, START + pd_.dtt_width), seed=seed)

# %% [markdown]
"""
## 1 · Least squares and Huber

Delays of 20 MWCS windows for dv/v = +0.2 % and a clock error of 0.05 s,
with three windows off the line (cycle slips at late lags). Huber weights
the residuals larger than $k s$ ($k$ = 1.345, $s$ the
scaled MAD) by $k s / |r|$.
"""

# %%
t = np.linspace(START + pm.mwcs_wlen / 2, START + pd_.dtt_width - pm.mwcs_wlen / 2, 20)
truth_m, clock = -0.002, 0.05
dt = truth_m * t + clock + rng.normal(0, 0.006, t.size)
dt[[15, 17, 19]] += [0.08, 0.10, 0.12]
err = np.full_like(t, 0.006)
both = np.concatenate([-t[::-1], t])
DT = np.concatenate([-(truth_m * t[::-1]) + clock + rng.normal(0, 0.006, t.size), dt])
EM = np.full_like(both, 0.006)
fits = {f: mwcs_dtt_fit(DT[None], EM[None], np.full((1, both.size), 0.9), both,
                        start=START, width=pd_.dtt_width, wlen=pm.mwcs_wlen,
                        mincoh=0.65, maxerr=0, maxdtt=0.02, fit=f)
        for f in ("ls", "huber")}
for f, d in fits.items():
    print(f"{f:5s}: dv/v = {-d['m'][0] * 100:+.3f} ± {d['em'][0] * 100:.3f} %, "
          f"clock = {d['a'][0]:+.4f} s   (truth +0.200 %, +0.05 s)")

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw=dict(width_ratios=[2.2, 1]))
ax[0].errorbar(both, DT, EM, fmt="o", ms=3, color="0.3", label="MWCS delays")
tt = np.linspace(-START - pd_.dtt_width, START + pd_.dtt_width, 2)
for (f, d), c in zip(fits.items(), ("tab:orange", "tab:blue")):
    ax[0].plot(tt, d["m"][0] * tt + d["a"][0], color=c,
               label=f"{'least squares' if f == 'ls' else 'Huber'}: dv/v {-d['m'][0] * 100:+.2f} %")
ax[0].set(xlabel="lag (s)", ylabel="delay (s)"); ax[0].legend(fontsize=8)
u = np.linspace(-5, 5, 400)
ax[1].plot(u, np.minimum(1, 1.345 / np.abs(u)), color="tab:blue")
ax[1].axvspan(-1.345, 1.345, color="tab:blue", alpha=0.08)
ax[1].set(xlabel="residual / s", ylabel="Huber weight factor", ylim=(0, 1.05))
fig.tight_layout(); plt.show()

# %% [markdown]
"""
## 2 · The WCT phasor fit

At 0.8 Hz (period 1.25 s) a dv/v of 2 % delays the lag 40 s by 0.8 s,
more than half a period from the lag 16 s on. The WCT gives
the delay modulo one period, so the measured delays wrap. A straight line
fits the wrapped points; the phasor fit maximises
$J(m) = \\sum_i w_i^2 \\cos 2\\pi f (\\delta t_i - m t_i)$.
"""

# %%
f0, m_true = 0.8, -0.02          # dt/t = -dv/v: dv/v = +2 %
tl = np.linspace(START, START + pd_.dtt_width, 120)
phase = 2 * np.pi * f0 * (m_true * tl) + rng.normal(0, 0.5, tl.size)
y = np.angle(np.exp(1j * phase)) / (2 * np.pi * f0)            # wrapped delays
w = np.full(tl.size, 1.0)
m_line, e_line = _wct_fit_slope(tl, y, w, fit="huber")
m_ph, e_ph = _wct_fit_phasor(tl, y, w, f0, maxdtt=0.04, m_start=m_line)
print(f"straight line (Huber): dv/v = {-m_line * 100:+.2f} %; phasor: "
      f"{-m_ph * 100:+.2f} ± {e_ph * 100:.2f} %   (truth +2.00 %)")
mm = np.linspace(-0.04, 0.04, 801)
J = np.array([np.sum(w ** 2 * np.cos(2 * np.pi * f0 * (y - m * tl))) for m in mm])

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].plot(tl, y, ".", color="0.4", label="WCT delays (wrapped)")
ax[0].plot(tl, m_line * tl, color="tab:orange", label=f"straight line: {-m_line * 100:+.2f} %")
for k in (-1, 0, 1):
    ax[0].plot(tl, m_ph * tl + k / f0, color="tab:blue", lw=1,
               label=f"phasor: {-m_ph * 100:+.2f} %" if k == 0 else None)
ax[0].set(xlabel="lag (s)", ylabel="delay (s)", ylim=(-0.7, 0.7)); ax[0].legend(fontsize=8)
ax[1].plot(-mm * 100, J / J.max(), color="tab:blue")
ax[1].axvline(-m_true * 100, color="k", ls=":", label="truth")
ax[1].set(xlabel="trial dv/v (%)", ylabel="J(m) / max"); ax[1].legend(fontsize=8); ax[1].xaxis.set_minor_formatter(NullFormatter())
fig.tight_layout(); plt.show()

# %% [markdown]
"""
## 3 · Errors against the actual scatter

100 realisations per SNR (40 for the WCT; noise in the lag window),
dv/v = 0.1 %. Reported:
the root mean square of the errors (an error is a standard deviation, so its
square is a variance); actual: the standard deviation of the dv/v. A ratio
of 1 means the error bars are right. Dashed: the median error instead of the
rms: at low SNR the MWCS errors are skewed (a few days with large errors),
so the median error is smaller than the scatter although the variance is
right.
"""

# %%
SNRS = (1, 2, 5)
N, NWCT = 100, 40
rows = []
for snr in SNRS:
    curs = [noisy(0.1, snr, 1000 * snr + k) for k in range(N)]
    d = mwcs_rows(np.array(curs), pmax=0)
    s = np.array([stretching_one(c) for c in curs])
    wv = [wct_one(c, pmax=0) for c in curs[:NWCT]]
    i = np.argmin(np.abs(wv[0][2] - 0.5))           # one frequency, 0.5 Hz
    wd = np.array([x[0][i] for x in wv]); we = np.array([x[1][i] for x in wv])
    rms = lambda e: np.sqrt(np.nanmean(np.asarray(e) ** 2))
    rows.append((snr,
                 rms(d["em"]) / np.nanstd(d["m"]),
                 rms(s[:, 1]) / np.nanstd(s[:, 0]),
                 rms(we) / np.nanstd(wd),
                 np.nanmedian(d["em"]) / np.nanstd(d["m"]),
                 np.nanmedian(s[:, 1]) / np.nanstd(s[:, 0]),
                 np.nanmedian(we) / np.nanstd(wd)))
    print(f"SNR {snr}: rms error / scatter  MWCS {rows[-1][1]:.2f}  stretching "
          f"{rows[-1][2]:.2f}  WCT (0.5 Hz) {rows[-1][3]:.2f}   (median error: "
          f"{rows[-1][4]:.2f}, {rows[-1][5]:.2f}, {rows[-1][6]:.2f})")
r = np.array(rows)
fig, ax = plt.subplots(figsize=(6, 3.6))
for j, (lab, c) in enumerate((("MWCS", "tab:blue"), ("stretching", "tab:green"),
                              ("WCT, 0.5 Hz", "tab:purple")), 1):
    ax.plot(r[:, 0], r[:, j], "o-", color=c, label=lab)
    ax.plot(r[:, 0], r[:, j + 3], "--", color=c, lw=0.8)
ax.axhline(1, color="k", lw=0.8); ax.axhspan(0.8, 1.25, color="0.85", alpha=0.5)
ax.set(xscale="log", xticks=SNRS, xticklabels=SNRS, xlabel="SNR in the lag window",
       ylabel="reported / actual error", ylim=(0, 2)); ax.legend(fontsize=8)
ax.xaxis.set_minor_formatter(NullFormatter())
fig.tight_layout(); plt.show()

# %% [markdown]
"""
## 4 · Significance tests

A current trace of pure noise, independent of the reference, still gives a
dv/v and an error. The tests compute the probability *p* that such a trace
agrees with one dt/t as well as the measured one. If the null distribution
is right, the fraction of noise days with *p* ≤ α is α: ``pmax`` = 0.05 keeps
5 % of them. The Rice formula is an upper bound that is exact for small *p*
(large maxima) and too large for large *p*: the curve follows the diagonal up
to about 0.5, then stays below. With signal, *p* falls to 0 and every day is
kept.
"""

# %%
NN = 600
noise = np.array([synth.band_noise(taxis.size, fs, BAND, seed=5000 + k) for k in range(NN)])
p_noise = mwcs_rows(noise, pmax=1)["p"]     # pmax 1: p computed, nothing rejected
print(f"MWCS on noise: kept at pmax 0.05: {np.mean(p_noise <= 0.05) * 100:.1f} %")
NW = 100
w_kept = np.mean([np.isfinite(wct_one(n, pmax=0.05)[0]).any() for n in noise[:NW]])
print(f"WCT on noise ({NW} traces): kept at wct_pmax 0.05: {w_kept * 100:.1f} %")
kept = []
for snr in (0.25, 0.5, 1, 2):
    curs = np.array([noisy(0.1, snr, 9000 + k) for k in range(40)])
    kept.append((snr, np.mean(mwcs_rows(curs, pmax=1)["p"] <= 0.05)))
    print(f"MWCS, SNR {snr}: kept {kept[-1][1] * 100:.0f} %")

fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
al = np.linspace(0, 1, 101)
ax[0].plot(al, [np.mean(p_noise <= a) for a in al], color="tab:blue", label=f"MWCS, {NN} noise traces")
ax[0].plot([0, 1], [0, 1], color="k", lw=0.8, ls=":", label="exact")
ax[0].plot([0.05], [w_kept], "s", color="tab:purple", label=f"WCT, {NW} traces")
ax[0].set(xlabel="α", ylabel="fraction of noise days with p ≤ α", xlim=(0, 1), ylim=(0, 1))
ax[0].legend(fontsize=8)
k_ = np.array(kept)
ax[1].plot(k_[:, 0], k_[:, 1] * 100, "o-", color="tab:blue", label="MWCS, signal + noise")
ax[1].axhline(5, color="k", ls=":", label="pure noise (expected 5 %)")
ax[1].set(xscale="log", xlabel="SNR in the lag window", ylabel="days kept (%)",
          xticks=[0.25, 0.5, 1, 2], xticklabels=["0.25", "0.5", "1", "2"], ylim=(0, 105))
ax[1].legend(fontsize=8); ax[1].xaxis.set_minor_formatter(NullFormatter())
fig.tight_layout(); plt.show()
