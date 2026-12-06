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
# Unit 07 · Wavelet coherence (WCT) — dv/v per frequency

**Steps:** `wavelet` (cross-wavelet transform) → `wavelet_dtt` (dt/t per
frequency; fused into `wavelet` by default). **Functions used:**
`msnoise.core.signal.xwt` and `msnoise.core.compute.compute_wct_dtt_batch`
(which calls `compute_wct_dtt`), as in the steps.

## What the unit does

1. Continuous wavelet transforms of the reference and the current CCF
   (Morlet), their cross-spectrum $W_{xy}(f, t)$ and the coherence
   $C(f, t)$ after smoothing in scale (`wct_ns`) and time (`wct_nt`).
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
    return xwt(ref / np.abs(ref).max(), cur / np.abs(cur).max(), fs, int(pw.wct_ns),
               float(pw.wct_nt), int(pw.wct_vpo), pw.wct_freqmin, pw.wct_freqmax,
               int(pw.wct_nptsfreq), ("Morlet", 6.0), pw.wct_freq_grid)


def dvv_per_freq(ref, cur, params=pdt, dist=distance):
    WXamp, _, _, Wcoh, WXdt, freqs, _ = wct(ref, cur)
    dtt, err, coh, f = compute_wct_dtt_batch(freqs, taxis, WXamp, Wcoh, WXdt,
                                             params, dist=dist)
    return f, -dtt * 100, err * 100, coh, (WXamp, Wcoh, WXdt, freqs)


# %% [markdown]
"""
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
"""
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
"""
The error bars are the errors of one realisation, corrected for the
correlation of the WCT samples along lag. The wiggles across frequency are
the noise: neighbouring frequencies share it, hence the smooth curve, and
the error bars have the size of the wiggles. Averaging over the band
(aggregation step, `dvv_freqmin–dvv_freqmax`) reduces them by about
$\sqrt{N_f}$, $N_f = \ln(f_{max}/f_{min})/0.46$ independent frequencies.
"""

# %% [markdown]
"""
## Parameter sweep 1 — noise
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
"""
Like MWCS (Unit 05), the phase of noisy points scatters and the regression is
pulled towards zero as the SNR drops, less strongly when the coherence
threshold (`wct_mincoh`) removes them.

## Parameter sweep 2 — coda length and time smoothing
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
"""
More cycles use more of the coda as long as it has energy. Time smoothing
(`wct_nt`) trades bias for scatter: it mixes the delays of neighbouring lags
(noise-free, `wct_nt = 5` reads ~5 % low on this waveform; ~20 % in an
earlier comparison with noise on both traces), and averages noise. With
this number of realisations, differences smaller than the RMS are not
significant: run more realisations, with your band and lag window, before
changing the default (0.25).

## Try it

- Make dv/v depend on frequency: stretch two band-passed parts of the
  reference by different amounts and add them.
- Change `wct_minlag`, `wct_v` and see the white lines move.
- Use the real reference: `from msnoise.demo.data import reference_ccf`.
"""
