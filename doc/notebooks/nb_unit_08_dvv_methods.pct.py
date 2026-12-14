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
# Benchmark 08: three dv/v methods on the same input

**Steps:** `mwcs`+`mwcs_dtt`, `stretching`, `wavelet`+`wavelet_dtt`, each
with the option `*_whiten`. **Functions used:** `msnoise.demo.dvv.mwcs`,
`.stretching`, `.wct` (the kernels of Benchmarks 05–07 with the MSNoise default
parameters) and `msnoise.core.signal.whiten_ccf`.

Three experiments, each with a known answer:

1. **A dv/v time series** (step and exponential recovery) measured on noisy
   daily CCFs: amplitude (slope), scatter (RMS), shape (correlation).
2. **A change of the noise spectrum and no dv/v** (seasonal tilt of the
   spectrum): every non-zero value is spurious (Zhan et al., 2013).
3. **Whitening before measuring** (`*_whiten=Y`): each trace's amplitude
   spectrum is flattened in the measurement band, the phase is untouched
   ($\hat X(f) = X(f)\,/\,\overline{|X(f)|}$, zero phase).

The reference is the real CCF shipped with MSNoise (3C test data): its
spectrum is peaked, as real CCFs are.
"""

# %%
# %matplotlib inline
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok

warnings.filterwarnings("ignore", category=RuntimeWarning)  # coherence = 1 exactly

from msnoise.demo import dvv, metrics, synth
from msnoise.demo.data import reference_ccf

ref, taxis = reference_ccf("CC")
fs = 1 / (taxis[1] - taxis[0])
methods = {"MWCS": dvv.mwcs, "Stretching": dvv.stretching, "WCT": dvv.wct}
# lag window 5–35 s for all three (an autocorrelation: MSNoise default
# *_ac_minlag 5 s and width 30 s)

f = np.fft.rfftfreq(taxis.size, 1 / fs)
fig, ax = plt.subplots(1, 2, figsize=(11, 3))
ax[0].plot(taxis, ref, lw=.7)
ax[0].set_xlim(-60, 60)
ax[0].set_xlabel("lag (s)")
ax[1].semilogy(f, np.abs(np.fft.rfft(ref)))
ax[1].set_xlim(0, 1.5)
ax[1].set_xlabel("frequency (Hz)")
ax[1].set_title("peaked spectrum", loc="left")
fig.tight_layout()

# %% [markdown]
r"""
## 1 · A dv/v time series in noise

60 days, a drop of 0.3 % on day 30 recovering over 10 days, SNR 3 in the
lag window.
"""

# %%
days = pd.date_range("2024-01-01", periods=60)
truth = synth.scenario("step_recovery", days, amplitude=-0.3, tau=10.0)
series = synth.ccf_series(ref, taxis, days, truth, snr=3.0, window=(5, 35), seed=1)
est = {m: np.array([fn(ref, row, taxis) for row in series.values])
       for m, fn in methods.items()}

fig, ax = plt.subplots(figsize=(10, 3.5))
ax.plot(days, truth, color=tok("ink"), lw=2, label="truth")
for m, v in est.items():
    ax.plot(days, v, ".-", lw=.8, label=m)
ax.set_ylabel("dv/v (%)")
ax.legend()
fig.tight_layout()
metrics.compare(truth, demean=False, **est).round(3)

# %% [markdown]
r"""
## 2 · A change of the noise spectrum, no dv/v

The spectrum of the daily CCFs is tilted by $(f/f_0)^{\alpha}$ with
$\alpha$ following a seasonal cycle between −1 and +1; dv/v is 0
everywhere. Without whitening the methods see a spurious seasonal dv/v;
with whitening it disappears.
"""

# %%
alpha = synth.scenario("seasonal", days, amplitude=1.0, period=60)
series2 = synth.ccf_series(ref, taxis, days, 0.0, tilt=alpha, seed=2)
spur = {}
for m, fn in methods.items():
    for w in (False, True):
        spur[f"{m}{' whitened' if w else ''}"] = np.array(
            [fn(ref, row, taxis, whiten=w) for row in series2.values])

fig, ax = plt.subplots(1, 2, figsize=(11, 3.5), sharey=True)
for k, v in spur.items():
    ax[int("whitened" in k)].plot(days, v, label=k.replace(" whitened", ""))
ax[0].set_title("not whitened", loc="left")
ax[1].set_title("whitened (*_whiten=Y)", loc="left")
ax[0].set_ylabel("spurious dv/v (%)")
ax[0].legend()
fig.tight_layout()
pd.DataFrame({k: {"max |dv/v| (%)": np.abs(v).max(), "RMS (%)": np.sqrt(np.mean(v**2))}
              for k, v in spur.items()}).T.round(3)

# %% [markdown]
r"""
Whitening removes a change of the noise spectrum that is the same over the
whole lag axis. It cannot remove a change that differs between the direct
waves and the coda, or between the two sides (Daskalakis et al., 2016).

## 3 · Noise: does the method under- or over-estimate?

Slope of the measured against the true dv/v (±0.1, ±0.3 %, 40 noisy traces
per SNR) and RMS error. Slope 1 = exact amplitude.
"""

# %%
rng = np.random.default_rng(0)
true_vals = np.tile([-0.3, -0.1, 0.1, 0.3], 10)
rows = {}
for snr in (np.inf, 4, 2, 1):
    curs = [synth.add_noise(synth.stretch(ref, taxis, d), taxis, snr,
                            window=(5, 35), seed=rng) for d in true_vals]
    for m, fn in methods.items():
        r = metrics.recovery(true_vals, [fn(ref, c, taxis) for c in curs], demean=False)
        rows[(snr, m)] = {"slope": r["slope"], "RMS (%)": r["rms"]}
table = pd.DataFrame(rows).T.unstack()
table.index.name = "SNR"
table.round(3)

# %% [markdown]
r"""
On this waveform, stretching keeps its amplitude and has the lowest RMS;
WCT is attenuated already without noise (a peaked spectrum leaks into the
wavelet phase) and strongly at SNR ≤ 2; MWCS stays near 1 down to SNR 2 and
becomes erratic below. The numbers depend on the waveform, the band and the
lag window: run this cell with your own reference (`np.load`, or a REF file
read with `xarray`) and your parameters before choosing a method or a stack
length.

## Try it

- Replace the reference by a synthetic Green's function
  (`synth.greens_function`) with a flat spectrum: the spurious dv/v of
  experiment 2 almost vanishes.
- Change the method parameters: `dvv.mwcs(ref, cur, taxis,
  mwcs_params={"mwcs_wlen": 6})`, `dvv.stretching(..., params=...)`,
  `dvv.wct(..., dtt_params=...)`.
- Use the auto-correlation reference (`reference_ccf("AC")`): whitening an
  auto-correlation needs the zero-lag peak muted first (`mwcs_whiten_mute`).
"""
