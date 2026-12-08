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
# Benchmark 05: MWCS and dt/t on a known delay

**Steps:** `mwcs` (delay in moving windows) → `mwcs_dtt` (dt/t from the
delays).  **Functions used** (the ones the steps run):
`msnoise.core.compute.mwcs` and `msnoise.core.compute.mwcs_dtt_fit`.

## What the step does

1. **MWCS.** The reference and the current CCF are cut in windows of
   `mwcs_wlen` seconds every `mwcs_step` seconds. In each window, the
   cross-spectrum $X(\nu) = F_{ref}(\nu)\,F^*_{cur}(\nu)$ is smoothed and
   the delay is the slope of $\phi(\nu) = 2\pi\,\delta t\,\nu$ in
   `[freqmin, freqmax]`, found as the delay that best aligns the weighted
   phases (`mwcs_delay = coherent`). The coherence is smoothed over
   `mwcs_coh_smoothing` independent frequencies. Each window gives
   $\delta t$, its error and the mean coherence.
2. **dt/t.** The windows lying entirely inside the lag window (start
   `= distance/dtt_v + dtt_minlag`, length `dtt_width`, both sides) and with
   enough coherence are kept, and $\delta t(t)$ is fitted by a weighted,
   robust (`dtt_fit = huber`) line, with an intercept ($m$, $a$) and through
   the origin ($m_0$).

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
# dtt_maxerr_cycles: a phase error, as s at the centre of the MWCS band
MAXERR = pd_.dtt_maxerr_cycles * 2 / (pm.freqmin + pm.freqmax)

# %% [markdown]
r"""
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
r"""
## Step 1: MWCS: one delay per window
"""

# %%
out = mwcs(cur, ref, pm.freqmin, pm.freqmax, fs, taxis[0], pm.mwcs_wlen,
           pm.mwcs_step, coh_smoothing=pm.mwcs_coh_smoothing, delay=pm.mwcs_delay)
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
r"""
Where the coda has decayed into the noise the coherence drops and the delays
scatter; around zero lag the windows mix both sides and the direct waves.
That is why the dt/t step keeps only the coherent windows inside the green
lag window.

## Step 2: dt/t: lag window, rejection, weighted fits
"""

# %%
fit = mwcs_dtt_fit(dt[None], err[None], coh[None], tc, start=start,
                   width=pd_.dtt_width, wlen=pm.mwcs_wlen, sides=pd_.dtt_sides,
                   mincoh=pd_.dtt_mincoh, maxerr=MAXERR,
                   maxdtt=pd_.dtt_maxdtt, fit=pd_.dtt_fit)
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
r"""
The clock error is the intercept `a`, and `m` recovers dv/v. The
through-origin slope `m0` cannot represent a constant: a clock error cancels
in it only if the windows of the two sides weigh exactly the same, and leaks
into it otherwise (one side rejected, different coherences, `dtt_sides`
other than `both`). This is why inter-station pairs use `m`
(`dvv_cc_value=m`) and single-station pairs, which have no clock error, the
better-constrained `m0`.

## Parameter sweep 1: noise: dv/v at low SNR, defaults vs MSNoise < 2.0

Noise is added to the current CCF over all lags (SNR measured in the lag
window), 40 realisations per SNR; the slope of the recovered against the
true dv/v is the attenuation (1 = exact). Two lag windows: the default
(30 s) and a long one (80 s) whose end is in the noise.

Two settings:

- **defaults**: coherence over `mwcs_coh_smoothing` = 7 independent
  frequencies, `mwcs_delay = coherent`, `dtt_fit = huber`;
- **MSNoise < 2.0**: `mwcs_coh_smoothing = 0` (coherence from the 5-bin
  phase smoothing), `mwcs_delay = unwrap`, `dtt_fit = ls`.
"""

# %%
LEGACY = dict(coh_smoothing=0, delay="unwrap", fit="ls")
DEFAULT = dict(coh_smoothing=pm.mwcs_coh_smoothing, delay=pm.mwcs_delay,
               fit=pd_.dtt_fit)


def measure_mwcs(cur, wlen=pm.mwcs_wlen, step=pm.mwcs_step, mincoh=pd_.dtt_mincoh,
                 width=pd_.dtt_width, how=DEFAULT):
    o = mwcs(cur, ref, pm.freqmin, pm.freqmax, fs, taxis[0], wlen, step,
             coh_smoothing=how["coh_smoothing"], delay=how["delay"])
    f = mwcs_dtt_fit(o[None, :, 1], o[None, :, 2], o[None, :, 3], o[:, 0],
                     start=start, width=width, wlen=wlen,
                     sides="both", mincoh=mincoh, maxerr=MAXERR,
                     maxdtt=pd_.dtt_maxdtt, fit=how["fit"])
    return -f["m"][0] * 100


truth = np.tile([-0.3, -0.1, 0.1, 0.3], 10)
snr_list = (np.inf, 4, 2, 1, 0.7)
slopes = {}
for name, how in (("defaults", DEFAULT), ("MSNoise < 2.0", LEGACY)):
    for width in (pd_.dtt_width, 80.0):
        rng = np.random.default_rng(0)          # same noise for both settings
        sl = []
        for snr in snr_list:
            est = [measure_mwcs(synth.add_noise(synth.stretch(ref, taxis, d), taxis,
                                                snr, window=(start, start + width),
                                                seed=rng), width=width, how=how)
                   for d in truth]
            sl.append(metrics.recovery(truth, est, demean=False)["slope"])
        slopes[(name, width)] = sl
        print(f"{name:14s} lag window {width:3.0f} s: " +
              "  ".join(f"SNR {s}: {v:.2f}" for s, v in zip(snr_list, sl)))

fig, ax = plt.subplots(figsize=(7, 3.5))
x = np.arange(len(snr_list))
for (name, width), sl in slopes.items():
    ax.plot(x, sl, "o-" if name == "defaults" else "s--",
            label=f"{name}, {width:.0f} s lag window")
ax.axhline(1, color="k", lw=0.8)
ax.set_xticks(x, [str(s) for s in snr_list])
ax.set_xlabel("SNR in the lag window")
ax.set_ylabel("recovered / true dv/v")
ax.set_ylim(0, 1.2)
ax.legend(fontsize=8)
fig.tight_layout()

# %% [markdown]
r"""
With the MSNoise < 2.0 settings the slope falls well below 1 as the SNR
drops, worst for the long lag window: with a 5-bin smoothing of a 4×-padded
spectrum (about one independent frequency), pure noise has a coherence near
0.8, so windows where the coda is below the noise pass `dtt_mincoh`, add
delays near zero and pull the fit towards 0. The defaults measure the
coherence over 7 independent frequencies (noise ≈ 0.4), find the delay
without unwrapping, and fit robustly: the bias stays small at low SNR.
Some attenuation remains at very low SNR: stack longer, or compare with
stretching (Benchmark 08).

## Parameter sweep 2: window length and step
"""

# %%
for wlen in (6.0, 12.0, 24.0):
    for step in (wlen / 4, wlen / 2):
        rng = np.random.default_rng(1)
        est = [measure_mwcs(synth.add_noise(synth.stretch(ref, taxis, d), taxis, 2,
                                            window=(start, stop), seed=rng),
                            wlen=wlen, step=step) for d in truth]
        r = metrics.recovery(truth, est, demean=False)
        print(f"wlen {wlen:4.1f} s, step {step:4.1f} s: slope {r['slope']:.2f}  "
              f"RMS {r['rms']:.3f} %")

# %% [markdown]
r"""
Longer windows average more cycles (less scatter) but fewer of them fit in
the lag window: with `dtt_width = 30` s, 24-s windows leave fewer than three
points per side and no fit (NaN). A step larger than half the window skips
data (`msnoise config check` warns).

## Real waveform

The same measurement on a real reference (3C test data, PF.FJS–PF.FOR, ZZ,
3 days): the coda is short, so coherence drops quickly with lag: the lag
window must sit where the CCF has energy.
"""

# %%
from msnoise.demo.data import reference_ccf

real, t_real = reference_ccf("CC")
cur_r = synth.shift(synth.stretch(real, t_real, dvv_true), fs, clock_true)
o = mwcs(cur_r, real, pm.freqmin, pm.freqmax, fs, t_real[0], pm.mwcs_wlen, pm.mwcs_step,
         coh_smoothing=pm.mwcs_coh_smoothing, delay=pm.mwcs_delay)
fig, ax = plt.subplots(figsize=(10, 3))
ax.plot(o[:, 0], o[:, 3], ".")
ax.set_xlabel("window centre (s)")
ax.set_ylabel("coherence (noise-free)")
ax.set_xlim(-80, 80)
fig.tight_layout()
for s_ in (5.0, 15.0):
    f = mwcs_dtt_fit(o[None, :, 1], o[None, :, 2], o[None, :, 3], o[:, 0],
                     start=s_, width=20.0, wlen=pm.mwcs_wlen, mincoh=pd_.dtt_mincoh,
                     maxerr=MAXERR, maxdtt=pd_.dtt_maxdtt, fit=pd_.dtt_fit)
    print(f"lag {s_:.0f}–{s_ + 20:.0f} s: dv/v = {-f['m'][0] * 100:+.4f} % "
          f"(truth {dvv_true}), a = {f['a'][0]:+.4f} s (truth {clock_true})")

# %% [markdown]
r"""
## Try it

- Change `dvv_true`, `clock_true`, the band (`pm.freqmin/freqmax`) or the
  lag window (`pd_.dtt_minlag`, `pd_.dtt_width`, `pd_.dtt_v`).
- Set `pd_.dtt_sides = "right"` with a clock error and compare `m` and `m0`.
- Lower `pd_.dtt_mincoh` at SNR 1 and watch the slope; then set
  `how=LEGACY` in `measure_mwcs`.
"""
