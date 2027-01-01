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
# Benchmark 07: wavelet coherence (WCT), dv/v per frequency

**Steps:** `wavelet` (cross-wavelet transform) → `wavelet_dtt` (dt/t per
frequency; fused into `wavelet` by default). **Functions used:**
`msnoise.core.signal.xwt` and `msnoise.core.compute.compute_wct_dtt_batch`
(which calls `compute_wct_dtt`), as in the steps.

## What the step does

1. Continuous wavelet transforms of the reference and the current CCF
   (Morlet), their cross-spectrum $W_{xy}(f, t)$ and the coherence
   $C(f, t)$ after smoothing in scale (`wct_ns_octaves`, in octaves) and
   time (`wct_nt`, in wavelet scales), on a grid of `wct_vpo` frequencies
   per octave.
2. The phase of $W_{xy}$ gives a delay $\delta t(f, t) = \phi / (2\pi f)$.
3. For each frequency, $\delta t(t)$ is fitted by $-\text{dv/v}\cdot t$ over
   the coda window: it starts one period after `distance/wct_v +
   wct_minlag` and lasts `wct_codacycles` periods (Mao et al., 2020).
4. The dv/v aggregation step averages dv/v over `dvv_freqmin–dvv_freqmax`.

## The known answer

dv/v = +0.2 % at every frequency.
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt
from obspy.core import AttribDict

from msnoise.core.signal import xwt
from msnoise.core.compute import compute_wct_dtt_batch, resolve_wct_lag_min
from msnoise.demo import defaults, metrics, synth

fs = 20.0
taxis = synth.lag_axis(120.0, fs)
pw = defaults("wavelet")
pdt = AttribDict(wavelet_dtt=defaults("wavelet_dtt"), wavelet=pw)
print(dict(pw))
print(dict(pdt.wavelet_dtt))

dvv_true, distance = 0.2, 10.0
ref = synth.greens_function(taxis, distance=distance, velocity=1.0, decay=30.0, seed=42)
lag0 = resolve_wct_lag_min(pdt, distance)
cur = synth.add_noise(synth.stretch(ref, taxis, dvv_true), taxis, 4.0,
                      window=(lag0, lag0 + 30), seed=1)


def wct(ref, cur):
    """The wavelet step for one current trace (normalised as wct_norm=Y)."""
    return xwt(ref / np.abs(ref).max(), cur / np.abs(cur).max(), fs, float(pw.wct_ns_octaves),
               float(pw.wct_nt), int(pw.wct_vpo), pw.wct_freqmin, pw.wct_freqmax,
               ("Morlet", 6.0), return_kappa=True, return_lagmap=True)


def dvv_per_freq(ref, cur, params=pdt, dist=distance):
    WXamp, _, _, Wcoh, WXdt, freqs, _, kappa, teff = wct(ref, cur)
    dtt, err, coh, f = compute_wct_dtt_batch(freqs, taxis, WXamp, Wcoh, WXdt,
                                             params, dist=dist, kappa=kappa, lagmap=teff)
    return f, -dtt * 100, err * 100, coh, (WXamp, Wcoh, WXdt, freqs)


# %% [markdown]
r"""
## Run: coherence, delays, lag window per frequency
"""

# %%
f, dvv_f, err_f, coh_f, (WXamp, Wcoh, WXdt, freqs) = dvv_per_freq(ref, cur)
cyc = pdt.wavelet_dtt.wct_codacycles
fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
im = ax[0].pcolormesh(taxis, freqs, np.abs(Wcoh), shading="auto", vmin=0, vmax=1)
ax[0].set_title("coherence", loc="left")
dt_shown = np.where(np.abs(Wcoh) > 0.6, WXdt, np.nan)
im2 = ax[1].pcolormesh(taxis, freqs, dt_shown, shading="auto",
                       cmap="RdBu_r", vmin=-0.16, vmax=0.16)
ax[1].set_title("δt where coherence > 0.6 (s); truth = −0.002·t", loc="left")
for a in ax:
    for s in (-1, 1):
        a.plot(s * (lag0 + 1 / freqs), freqs, "w", lw=1)
        a.plot(s * (lag0 + (1 + cyc) / freqs), freqs, "w--", lw=1)
    a.set_xlim(-80, 80)
    a.set_xlabel("lag (s)")
ax[0].set_ylabel("frequency (Hz)")
fig.colorbar(im, ax=ax[0])
fig.colorbar(im2, ax=ax[1])
fig.tight_layout()

# %% [markdown]
r"""
The delays grow linearly with lag, with the opposite sign on the two sides
(blue at positive lags: earlier arrivals). Only the part between the white
lines is used (solid: one period after `lag0`; dashed: `wct_codacycles`
periods later): at low frequency the window is long and late, at high
frequency short and early.
"""

# %%
fig, ax = plt.subplots(figsize=(8, 3.5))
ax.errorbar(f, dvv_f, err_f, fmt=".", label="WCT dv/v(f)")
ax.axhline(dvv_true, color="k", lw=1, label="truth")
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("dv/v (%)")
ax.set_ylim(dvv_true - 0.3, dvv_true + 0.3)
ax.legend()
fig.tight_layout()
print(f"band mean dv/v = {np.nanmean(dvv_f):+.4f} %, median {np.nanmedian(dvv_f):+.4f} %"
      f" (truth {dvv_true:+.4f} %)")

# %% [markdown]
r"""
The error bars are the errors of one realisation, corrected for the
correlation of the WCT samples along lag. The wiggles across frequency are
the noise: neighbouring frequencies share it, hence the smooth curve, and
the error bars have the size of the wiggles. Averaging over the band
(aggregation step, `dvv_freqmin–dvv_freqmax`) reduces them by about
$\sqrt{N_f}$, $N_f = \ln(f_{max}/f_{min})/0.46$ independent frequencies.
"""

# %% [markdown]
r"""
## Parameter sweep 1: noise
"""

# %%
rng = np.random.default_rng(0)
truth = np.tile([-0.3, 0.3], 6)
for snr in (np.inf, 4, 2, 1):
    est = [np.nanmean(dvv_per_freq(ref, synth.add_noise(
        synth.stretch(ref, taxis, d), taxis, snr, window=(lag0, lag0 + 30),
        seed=rng))[1]) for d in truth]
    r = metrics.recovery(truth, est, demean=False)
    print(f"SNR {snr:>4}: slope {r['slope']:.2f}   RMS {r['rms']:.3f} %")

# %% [markdown]
r"""
Like MWCS (Benchmark 05), the phase of noisy points scatters and the regression is
pulled towards zero as the SNR drops, less strongly when the coherence
threshold (`wct_mincoh`) removes them.

## Parameter sweep 2: coda length and time smoothing
"""

# %%
for cycles in (3, 5, 10):
    for nt in (0.25, 5.0):
        p = AttribDict(wavelet_dtt=AttribDict(dict(pdt.wavelet_dtt, wct_codacycles=cycles)))
        pw.wct_nt = nt
        est = [np.nanmean(dvv_per_freq(ref, synth.add_noise(
            synth.stretch(ref, taxis, d), taxis, 2, window=(lag0, lag0 + 30),
            seed=rng), params=p)[1]) for d in truth]
        r = metrics.recovery(truth, est, demean=False)
        print(f"codacycles {cycles:2d}, nt {nt:4.2f}: slope {r['slope']:.2f}   "
              f"RMS {r['rms']:.3f} %")
pw.wct_nt = defaults("wavelet").wct_nt

# %% [markdown]
r"""
More cycles use more of the coda as long as it has energy. Time smoothing
(`wct_nt`) trades bias for scatter: it mixes the delays of neighbouring lags
(noise-free, `wct_nt = 5` reads ~5 % low on this waveform; ~20 % in an
earlier comparison with noise on both traces), and averages noise. With
this number of realisations, differences smaller than the RMS are not
significant: run more realisations, with your band and lag window, before
changing the default (0.25).

## Parameter sweep 3: frequencies per octave and scale smoothing

The grid samples a continuous transform. With the smoothing in octaves, the
band dv/v should not depend on the number of frequencies per octave; the
cost does (time per trace, size of the per-frequency output).
"""

# %%
import time

rng = np.random.default_rng(5)
curs = [synth.add_noise(synth.stretch(ref, taxis, d), taxis, 2,
                        window=(lag0, lag0 + 30), seed=rng) for d in truth]
for vpo in (8, 12, 24):
    for ns in (0.25, 0.6):
        pw.wct_vpo, pw.wct_ns_octaves = vpo, ns
        t0 = time.perf_counter()
        out = [dvv_per_freq(ref, c) for c in curs]
        dt_ms = (time.perf_counter() - t0) / len(curs) * 1000
        r = metrics.recovery(truth, [np.nanmean(o[1]) for o in out], demean=False)
        print(f"vpo {vpo:2d}, ns {ns:4.2f} octave: {len(out[0][0]):3d} frequencies, "
              f"{dt_ms:5.0f} ms/trace, slope {r['slope']:.2f}, RMS {r['rms']:.3f} %")
pw.wct_vpo = defaults("wavelet").wct_vpo
pw.wct_ns_octaves = defaults("wavelet").wct_ns_octaves

# %% [markdown]
r"""
Slope and RMS do not change with `wct_vpo` (beyond the noise): the band holds
about $\ln(f_{max}/f_{min})/0.46$ independent frequencies whatever the grid,
and more points per octave only cost time and storage. A wider scale
smoothing gives a smoother dv/v(f) with fewer independent frequencies.
Earlier versions used a 100-point linear grid: as accurate, 4–7× slower,
and its band average weighted the high frequencies (more points per octave
there), which lowered the scatter at high SNR; on a log grid every octave
counts the same.

## Parameter sweep 4: dv/v that changes with frequency, and phase wrap

The reference is split below and above 0.4 Hz and the two parts are
stretched by different amounts. The WCT separates them, smeared over about
one independent frequency (≈ 0.66 octave).
"""

# %%
import scipy.signal as ss

lo = ss.sosfiltfilt(ss.butter(4, 0.4, "lowpass", fs=fs, output="sos"), ref)
hi = ref - lo
cur2 = synth.stretch(lo, taxis, 0.1) + synth.stretch(hi, taxis, 0.4)
f2, dvv2, err2, _, _ = dvv_per_freq(ref, cur2)
fig, ax = plt.subplots(figsize=(8, 3))
ax.errorbar(f2, dvv2, err2, fmt=".", label="WCT")
ax.step([0.1, 0.4, 1.0], [0.1, 0.4, 0.4], "k", where="post", label="truth")
ax.set_xscale("log")
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("dv/v (%)")
ax.legend()
fig.tight_layout()

# %% [markdown]
r"""
The delay is a phase: it is unambiguous only while
$|\delta t| = |dv/v|\, t < 1/(2f)$. At 1 Hz and 20 s of lag that is
2.5 %; at 8 Hz and 15 s, 0.4 %. Beyond, the delays wrap and a straight-line
fit (`wct_fit = huber` or `ls`) is pulled towards zero. The default,
`wct_fit = phasor`, fits on the phase circle at every frequency (maximises
$\sum w^2 \cos 2\pi f(\delta t - \epsilon t)$ over $|\epsilon| \le$
`wct_maxdtt`), until the delay is so large that the waveforms decorrelate. Below, dv/v = 3 % over a 40-period
window (`wct_codacycles = 40`):
"""

# %%
cur3 = synth.add_noise(synth.stretch(ref, taxis, 3.0), taxis, 4.0,
                       window=(lag0, lag0 + 30), seed=1)
fig, ax = plt.subplots(figsize=(8, 3))
for fit in ["auto", "huber"]:
    p3 = AttribDict(wavelet_dtt=AttribDict(dict(pdt.wavelet_dtt, wct_fit=fit,
                                                wct_maxdtt=0.05,
                                                wct_codacycles=40)), wavelet=pw)
    f3, dvv3, err3, _, _ = dvv_per_freq(ref, cur3, params=p3)
    ax.errorbar(f3, dvv3, err3, fmt=".", label=fit)
ax.axhline(3.0, color="k", lw=1, label="truth")
ax.set_xscale("log")
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("dv/v (%)")
ax.legend()
fig.tight_layout()

# %% [markdown]
r"""
With a straight-line fit, `msnoise config check` reports the largest
measurable dv/v of a `wavelet_dtt` lag window (code `wavelet_dtt.wrap`).

## Try it

- Make dv/v depend on frequency: stretch two band-passed parts of the
  reference by different amounts and add them.
- Change `wct_minlag`, `wct_v` and see the white lines move.
- Use the real reference: `from msnoise.demo.data import reference_ccf`.
"""
