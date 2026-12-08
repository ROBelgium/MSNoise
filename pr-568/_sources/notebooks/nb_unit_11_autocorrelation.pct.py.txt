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
# Benchmark 11: autocorrelations, CC or PCC, and the noise floor

**Step:** `cc` (single-station autocorrelations, `filter.AC = Y`).
**Settings:** `cc.cc_type_single_station_AC` (default `PCC`), and the
band-pass of the CC step (Butterworth, order 4).

An autocorrelation (AC) has no travel time between stations: the coda that
dv/v is measured on sits right after a zero-lag peak that is 10–100 times
larger. Two things matter more than for cross-correlations:

1. **What the AC of pure noise looks like.** Anything stable in it (filter
   ringing, for instance) is a coda that does not come from the medium, and
   dv/v measured on it means nothing.
2. **How stable the coda is from day to day.** A few transients (earthquakes,
   glitches) dominate a classic CC; the phase cross-correlation (PCC,
   Schimmel 1999) weighs every sample alike.

The traces here are random noise, so the right answer is known: no stable
coda, unless the noise source itself has a peaked spectrum (section 3).
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt
import scipy.fft as sf
from scipy.signal import butter, sosfilt

from msnoise.core.compute import pcc_xcorr

fs = 20.0
win = 1800.0                       # one CC window (s)
nwin = 48                          # windows per "day"
maxlag = 60.0
N, L = int(win * fs), int(maxlag * fs)
lag = np.arange(-L, L + 1) / fs
coda = (lag >= 5) & (lag <= 35)
zero = (lag >= 0) & (lag <= 2)


def ac_cc(x):
    """Classic autocorrelation of one window, normalised at zero lag."""
    X = sf.rfft(x, 2 * x.size)
    c = np.fft.fftshift(sf.irfft(np.abs(X) ** 2))[x.size - L:x.size + L + 1]
    return c / c.max()


def ac_pcc(x):
    return pcc_xcorr(x[None, :], L, None, [("a", 0, 0)])["a"]


def day(seed, kind, sos, bursts=0):
    """Stack of nwin windows of band-passed noise; optional transients."""
    rng = np.random.default_rng(seed)
    acc = 0.0
    for _ in range(nwin):
        x = rng.standard_normal(N)
        for _ in range(bursts):            # short, strong transients
            i = rng.integers(0, N - 400)
            x[i:i + 400] += 30 * rng.standard_normal(400) * np.hanning(400)
        x = sosfilt(sos, x)
        acc = acc + (ac_pcc(x) if kind == "PCC" else ac_cc(x))
    return acc / nwin


def coda_stats(a, b):
    """Day-to-day correlation of the coda (5–35 s), coda/zero-lag energy."""
    return np.corrcoef(a[coda], b[coda])[0, 1], np.mean(a[coda] ** 2) / np.mean(a[zero] ** 2)


# %% [markdown]
r"""
## 1 · The noise floor: filter ringing

Two independent "days" of white noise, band-passed 0.5–2 Hz. If their AC
codas correlate (X close to 1), the coda is deterministic: it is the
impulse response of the processing, not the medium.
"""

# %%
rows = []
for order in (8, 4):
    sos = butter(order, [0.5, 2.0], btype="band", fs=fs, output="sos")
    for kind in ("CC", "PCC"):
        X, E = coda_stats(day(1, kind, sos), day(2, kind, sos))
        rows.append((order, kind, X, E))
        print(f"order {order}  {kind:3s}  day-to-day X {X:5.2f}   coda / zero-lag energy {E:.0e}")

# %% [markdown]
r"""
An order-8 Butterworth rings: the noise ACs of two independent days share a
coda (X ≈ 0.45, CC and PCC alike). With order 4 it is gone (X ≈ 0).
MSNoise uses order 4 in the CC step.

Spectral whitening with a smoothed spectrum is worse for ACs: dividing a
trace by its own smoothed spectrum leaves the smoothing kernel in the AC,
the same on every day (X ≈ 0.98 on pure noise). MSNoise does not whiten
autocorrelations.
"""

# %%
sos = butter(4, [0.5, 2.0], btype="band", fs=fs, output="sos")
fig, ax = plt.subplots(1, 2, figsize=(11, 3), sharey=True)
for a, order in zip(ax, (8, 4)):
    s = butter(order, [0.5, 2.0], btype="band", fs=fs, output="sos")
    for seed in (1, 2):
        a.plot(lag, day(seed, "CC", s), lw=0.8, label=f"day {seed}")
    a.set_xlim(0, 40)
    a.set_ylim(-0.05, 0.05)
    a.set_title(f"CC autocorrelation of noise, order {order}", loc="left")
    a.set_xlabel("lag (s)")
ax[0].legend()
fig.tight_layout()

# %% [markdown]
r"""
## 2 · Transients: CC against PCC

Same noise, plus a few short bursts 30 times stronger (local earthquakes,
glitches) per window. A classic CC is dominated by them; the PCC uses only
the phase of each sample.
"""

# %%
for kind in ("CC", "PCC"):
    X, E = coda_stats(day(1, kind, sos, bursts=3), day(2, kind, sos, bursts=3))
    print(f"{kind:3s} with transients: day-to-day X {X:5.2f}   coda / zero-lag energy {E:.0e}")

# %% [markdown]
r"""
Neither shows a stable coda (it is noise). The coda energy of the CC
doubles with the transients; the PCC keeps the floor of plain noise. On
real data the transients differ from day to day, so the CC coda does too.

## 3 · A peaked source spectrum

Same white noise, through a narrow resonance at 1 Hz (a peaked source, a
pump, a resonance of the site) before the band-pass. The autocorrelation is
the transform of the power spectrum, so a peak in the spectrum is a stable
coda, whatever the medium does.
"""

# %%
peak = butter(2, [0.95, 1.05], btype="band", fs=fs, output="sos")


def day_peaked(seed, kind):
    rng = np.random.default_rng(seed)
    acc = 0.0
    for _ in range(nwin):
        x = sosfilt(sos, sosfilt(peak, rng.standard_normal(N)) + 0.3 * rng.standard_normal(N))
        acc = acc + (ac_pcc(x) if kind == "PCC" else ac_cc(x))
    return acc / nwin


for kind in ("CC", "PCC"):
    X, E = coda_stats(day_peaked(1, kind), day_peaked(2, kind))
    print(f"{kind:3s} peaked source: day-to-day X {X:5.2f}")

# %% [markdown]
r"""
The coda is the same every day for both: it belongs to the source, not the
medium, and a slow drift of that peak would look like a dv/v. Look at the
spectra of the raw data before trusting an autocorrelation coda.

## 4 · On real data

One example: Ridgecrest (CI network, five stations, 0.5–2 Hz, June–July
2019). A synthetic dv/v (sine, 0.3 %) was injected into the 1-day stacks
before the M6.4 event, by stretching the stacks: this tests the measurement
on real noise levels, not the processing that made the stacks.

| AC, lags 5–35 s       | coda X (day vs REF) | MWCS | stretching | WCT  |
|-----------------------|--------------------:|-----:|-----------:|-----:|
| PCC, order 4          | 0.89                | 0.94 | 1.00       | 0.90 |

(recovered fraction of the injected dv/v). The classic-CC codas correlated
at 0.19–0.28 with their reference. The classic-CC ACs are limited by
their signal-to-noise ratio: starting the window later did not help the
1-day stacks.

## Try it

- Raise `bursts` and watch the CC coda energy.
- Change the band (`butter(...)`): ringing lasts longer at low frequency.
- Compare `nwin` = 12 and 48: the floor of an independent-noise coda drops
  as 1/√(number of windows), a deterministic one does not.
"""
