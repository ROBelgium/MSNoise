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
# Unit 05 · MWCS and dt/t — known delays in, dv/v out

**Steps:** `mwcs` (delay in moving windows) → `mwcs_dtt` (dt/t from the
delays).  **Functions used** (the ones the steps run):
`msnoise.core.compute.mwcs` and `msnoise.core.compute.mwcs_dtt_fit`.

## What the unit does

1. **MWCS.** The reference and the current CCF are cut in windows of
   `mwcs_wlen` seconds every `mwcs_step` seconds. In each window, the
   cross-spectrum $X(\nu) = F_{ref}(\nu)\,F^*_{cur}(\nu)$ is smoothed, its
   phase unwrapped in `[freqmin, freqmax]`, and the delay is the slope of a
   weighted fit $\phi(\nu) = 2\pi\,\delta t\,\nu$. Each window gives
   $\delta t$, its error and the mean coherence.
2. **dt/t.** The windows lying entirely inside the lag window (start
   `= distance/dtt_v + dtt_minlag`, length `dtt_width`, both sides) and with
   enough coherence are kept, and $\delta t(t)$ is fitted by a weighted line,
   with an intercept ($m$, $a$) and through the origin ($m_0$).

## The known answer

A homogeneous velocity change $\varepsilon$ = dv/v delays every arrival by
$\delta t = -\varepsilon\,t$; a clock error $\tau$ adds $\tau$ at every lag:

$$\delta t(t) = -\varepsilon\,t + \tau \quad\Rightarrow\quad
m = -\varepsilon,\; a = \tau .$$

Here $\varepsilon = +0.2\,\%$ and $\tau = 0.05$ s.
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt

from msnoise.core.compute import coda_lag_start, mwcs, mwcs_dtt_fit
from msnoise.demo import defaults, metrics, synth

fs = 20.0
taxis = synth.lag_axis(120.0, fs)
pm, pd_ = defaults("mwcs"), defaults("mwcs_dtt")       # MSNoise defaults
print("mwcs:", dict(pm))
print("mwcs_dtt:", dict(pd_))

# %% [markdown]
"""
## Input

A synthetic Green's function (0.1–1 Hz, stations 10 km apart, 1 km/s, coda
decaying over 30 s) is the reference; the current CCF is the same waveform
after the velocity change and the clock error, plus noise (SNR 4 in the lag
window, flat over all lags, like the noise of a real stack).
"""

# %%
dvv_true, clock_true = 0.2, 0.05            # percent, seconds
distance = 10.0
ref = synth.greens_function(taxis, band=(0.1, 1.0), distance=distance,
                            velocity=1.0, decay=30.0, seed=42)
start = coda_lag_start(pd_.dtt_lag, pd_.dtt_minlag, pd_.dtt_v, distance)
stop = start + pd_.dtt_width
print(f"lag window: {start:.1f} – {stop:.1f} s (both sides)")
cur = synth.add_noise(synth.shift(synth.stretch(ref, taxis, dvv_true), fs, clock_true),
                      taxis, 4.0, window=(start, stop), seed=1)

fig, ax = plt.subplots(2, 1, figsize=(10, 5))
for a, xl in zip(ax, [(-80, 80), (30, 34)]):
    a.plot(taxis, ref, "k", lw=1, label="reference")
    a.plot(taxis, cur, "C3", lw=1, label="current")
    a.set_xlim(xl)
for s in (-1, 1):
    ax[0].axvspan(*sorted((s * start, s * stop)), color="C2", alpha=.15)
ax[0].legend(loc="upper right")
ax[1].set_title("zoom: the current arrives earlier (faster medium)", loc="left")
ax[1].set_xlabel("lag (s)")
fig.tight_layout()

# %% [markdown]
"""
## Step 1 — MWCS: one delay per window
"""

# %%
out = mwcs(cur, ref, pm.freqmin, pm.freqmax, fs, taxis[0], pm.mwcs_wlen,
           pm.mwcs_step)
tc, dt, err, coh = out[:, 0], out[:, 1], out[:, 2], out[:, 3]

fig, ax = plt.subplots(2, 1, figsize=(10, 5), sharex=True)
ax[0].errorbar(tc, dt, err, fmt=".", ms=4, label="MWCS δt")
ax[0].plot(tc, -dvv_true / 100 * tc + clock_true, "k", lw=1,
           label="truth −ε·t + τ")
ax[0].set_ylim(-0.25, 0.25)
ax[0].set_ylabel("δt (s)")
ax[0].legend()
ax[1].plot(tc, coh, ".")
ax[1].axhline(pd_.dtt_mincoh, color="C3", ls="--", label="dtt_mincoh")
ax[1].set_ylabel("coherence")
ax[1].set_xlabel("window centre (s)")
ax[1].legend()
for a in ax:
    for s in (-1, 1):
        a.axvspan(*sorted((s * start, s * stop)), color="C2", alpha=.15)
fig.tight_layout()

# %% [markdown]
"""
Where the coda has decayed into the noise the coherence drops and the delays
scatter; around zero lag the windows mix both sides and the direct waves.
That is why the dt/t step keeps only the coherent windows inside the green
lag window.

## Step 2 — dt/t: lag window, rejection, weighted fits
"""

# %%
fit = mwcs_dtt_fit(dt[None], err[None], coh[None], tc, start=start,
                   width=pd_.dtt_width, wlen=pm.mwcs_wlen, sides=pd_.dtt_sides,
                   mincoh=pd_.dtt_mincoh, maxerr=pd_.dtt_maxerr,
                   maxdtt=pd_.dtt_maxdtt)
used = fit["valid"][0]
print(f"windows used: {used.sum()} of {len(tc)}")
print(f"truth      : m = {-dvv_true / 100:+.5f}   a = {clock_true:+.4f} s")
print(f"with a     : m = {fit['m'][0]:+.5f} ± {fit['em'][0]:.5f}   "
      f"a = {fit['a'][0]:+.4f} ± {fit['ea'][0]:.4f} s")
print(f"through 0  : m0 = {fit['m0'][0]:+.5f} ± {fit['em0'][0]:.5f}")
print(f"dv/v = -m  : {-fit['m'][0] * 100:+.4f} %   (truth {dvv_true:+.4f} %)")

fig, ax = plt.subplots(figsize=(10, 3.5))
ax.plot(tc[used], dt[used], "o", ms=4, label="windows used")
ax.plot(tc[~used], dt[~used], ".", color="0.7", label="rejected")
tt = np.linspace(-stop, stop, 10)
ax.plot(tt, fit["m"][0] * tt + fit["a"][0], "C3", label="fit m·t + a")
ax.plot(tt, fit["m0"][0] * tt, "C1--", label="fit m0·t (through 0)")
ax.set_xlim(-stop - 10, stop + 10)
ax.set_ylim(-0.15, 0.2)
ax.set_xlabel("lag (s)")
ax.set_ylabel("δt (s)")
ax.legend(fontsize=8)
fig.tight_layout()

# %% [markdown]
"""
The clock error is the intercept `a`, and `m` recovers dv/v. The
through-origin slope `m0` cannot represent a constant: a clock error cancels
in it only if the windows of the two sides weigh exactly the same, and leaks
into it otherwise (one side rejected, different coherences, `dtt_sides`
other than `both`). This is why inter-station pairs use `m`
(`dvv_cc_value=m`) and single-station pairs, which have no clock error, the
better-constrained `m0`.

## Parameter sweep 1 — noise: MWCS underestimates dv/v at low SNR

Noise is added to the current CCF (SNR measured in the lag window), 20
realisations per SNR; the slope of the recovered against the true dv/v is
the attenuation (1 = exact).
"""

# %%
def measure_mwcs(cur, wlen=pm.mwcs_wlen, step=pm.mwcs_step, mincoh=pd_.dtt_mincoh):
    o = mwcs(cur, ref, pm.freqmin, pm.freqmax, fs, taxis[0], wlen, step)
    f = mwcs_dtt_fit(o[None, :, 1], o[None, :, 2], o[None, :, 3], o[:, 0],
                     start=start, width=pd_.dtt_width, wlen=wlen,
                     sides="both", mincoh=mincoh, maxerr=pd_.dtt_maxerr,
                     maxdtt=pd_.dtt_maxdtt)
    return -f["m"][0] * 100


rng = np.random.default_rng(0)
truth = np.tile([-0.3, -0.1, 0.1, 0.3], 5)
rows = []
for snr in (np.inf, 4, 2, 1, 0.7):
    est = [measure_mwcs(synth.add_noise(synth.stretch(ref, taxis, d), taxis, snr,
                                        window=(start, stop), seed=rng))
           for d in truth]
    r = metrics.recovery(truth, est, demean=False)
    rows.append((snr, r["slope"], r["rms"]))
    print(f"SNR {snr:>4}: slope {r['slope']:.2f}   RMS {r['rms']:.3f} %")
snrs, slopes, _ = zip(*rows)

# %% [markdown]
"""
As the SNR drops, the slope falls below 1: the delays of noisy windows
scatter, and the weighted fit of noisy points is pulled towards 0 (regression
dilution). The attenuation grows with fewer or shorter windows and with
narrower bands (Unit 08). Stretching does not have this bias: **use stacks
long enough for a coherence ≳ 0.8 in the lag window**, or compare the methods
on your data.

## Parameter sweep 2 — window length and step
"""

# %%
for wlen in (6.0, 12.0, 24.0):
    for step in (wlen / 4, wlen / 2):
        est = [measure_mwcs(synth.add_noise(synth.stretch(ref, taxis, d), taxis, 2,
                                            window=(start, stop), seed=rng),
                            wlen=wlen, step=step) for d in truth]
        r = metrics.recovery(truth, est, demean=False)
        print(f"wlen {wlen:4.1f} s, step {step:4.1f} s: slope {r['slope']:.2f}  "
              f"RMS {r['rms']:.3f} %")

# %% [markdown]
"""
Longer windows average more cycles (less scatter) but fewer of them fit in
the lag window: with `dtt_width = 30` s, 24-s windows leave fewer than three
points per side and no fit (NaN). A step larger than half the window skips
data (`msnoise config check` warns).

## Real waveform

The same measurement on a real reference (3C test data, PF.FJS–PF.FOR, ZZ,
3 days): the coda is short, so coherence drops quickly with lag — the lag
window must sit where the CCF has energy.
"""

# %%
from msnoise.demo.data import reference_ccf

real, t_real = reference_ccf("CC")
cur_r = synth.shift(synth.stretch(real, t_real, dvv_true), fs, clock_true)
o = mwcs(cur_r, real, pm.freqmin, pm.freqmax, fs, t_real[0], pm.mwcs_wlen, pm.mwcs_step)
fig, ax = plt.subplots(figsize=(10, 3))
ax.plot(o[:, 0], o[:, 3], ".")
ax.set_xlabel("window centre (s)")
ax.set_ylabel("coherence (noise-free)")
ax.set_xlim(-80, 80)
fig.tight_layout()
for s_ in (5.0, 15.0):
    f = mwcs_dtt_fit(o[None, :, 1], o[None, :, 2], o[None, :, 3], o[:, 0],
                     start=s_, width=20.0, wlen=pm.mwcs_wlen, mincoh=pd_.dtt_mincoh,
                     maxerr=pd_.dtt_maxerr, maxdtt=pd_.dtt_maxdtt)
    print(f"lag {s_:.0f}–{s_ + 20:.0f} s: dv/v = {-f['m'][0] * 100:+.4f} % "
          f"(truth {dvv_true}), a = {f['a'][0]:+.4f} s (truth {clock_true})")

# %% [markdown]
"""
## Try it

- Change `dvv_true`, `clock_true`, the band (`pm.freqmin/freqmax`) or the
  lag window (`pd_.dtt_minlag`, `pd_.dtt_width`, `pd_.dtt_v`).
- Set `pd_.dtt_sides = "right"` with a clock error and compare `m` and `m0`.
- Lower `pd_.dtt_mincoh` at SNR 1 and watch the slope.
"""
