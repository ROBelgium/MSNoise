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
# Benchmark 10: PSD and RMS of a known signal

**Steps:** `psd` (ObsPy PPSD, McNamara & Buland 2004) → `psd_rms` (RMS in
frequency bands). **Functions used:** `obspy.signal.PPSD` with the
parameters of the `psd` step, `msnoise.core.io.psd_ppsd_to_dataset` and
`msnoise.core.signal.psd_df_rms`, as in the steps.

## What the step does

- The PPSD cuts the day in windows of `psd_ppsd_length` seconds, removes the
  instrument response and returns the **acceleration** power spectral
  density in dB re 1 (m/s²)²/Hz, smoothed over
  `psd_ppsd_period_smoothing_width_octaves`.
- `psd_rms` integrates the PSD over each band of `psd_rms_frequency_ranges`
  after converting to `psd_rms_type` (DISP, VEL or ACC):
  $\text{rms}^2 = \int S(f)\,df$, $S_{vel} = S_{acc}/(2\pi f)^2$.

## The known answer

A day of velocity (instrument = flat response, 1 count = 1 m/s): white
noise of standard deviation $\sigma$ plus a 2-Hz sine of amplitude $A$.

- White noise: $S_{vel}(f) = 2\sigma^2/f_s$ (one-sided), so
  $S_{acc}(f) = (2\pi f)^2\, 2\sigma^2/f_s$.
- Band RMS of velocity: $\sqrt{\sigma^2\, 2B/f_s + A^2/2}$ (if the band
  of width $B$ contains 2 Hz), $\sigma\sqrt{2B/f_s}$ otherwise.
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt
from obspy import Trace, UTCDateTime
from obspy.signal import PPSD

from msnoise.core.io import psd_ppsd_to_dataset
from msnoise.core.signal import ppsd_max_period, psd_df_rms
from msnoise.demo import defaults

pp = defaults("psd")
print(dict(pp))

fs, sigma, A, f0 = 50.0, 1e-6, 2e-6, 2.0          # Hz, m/s, m/s, Hz
rng = np.random.default_rng(0)
n = int(86400 * fs)
t = np.arange(n) / fs
x = sigma * rng.standard_normal(n) + A * np.sin(2 * np.pi * f0 * t)
tr = Trace(x)
tr.stats.update(dict(network="SY", station="S1", location="00", channel="HHZ",
                     sampling_rate=fs, starttime=UTCDateTime("2024-01-01")))
flat = {"gain": 1.0, "poles": [], "zeros": [], "sensitivity": 1.0}   # m/s

# as the step: periods the segments cannot resolve at this smoothing are clipped
pmax = ppsd_max_period(pp.psd_ppsd_length, fs, pp.psd_ppsd_period_smoothing_width_octaves)
limits = (pp.psd_ppsd_period_limits[0], min(pp.psd_ppsd_period_limits[1], pmax))
ppsd = PPSD(tr.stats, metadata=flat, ppsd_length=pp.psd_ppsd_length,
            overlap=pp.psd_ppsd_overlap,
            period_smoothing_width_octaves=pp.psd_ppsd_period_smoothing_width_octaves,
            period_step_octaves=pp.psd_ppsd_period_step_octaves,
            period_limits=limits, db_bins=pp.psd_ppsd_db_bins)
ppsd.add(tr)
ds = psd_ppsd_to_dataset(ppsd)
print(ds)

# %% [markdown]
r"""
## The PSD level
"""

# %%
per = ds.periods.values
f = 1 / per
psd_db = ds.PSD.values.mean(axis=0)
theory = 10 * np.log10((2 * np.pi * f) ** 2 * 2 * sigma**2 / fs)
fig, ax = plt.subplots(figsize=(9, 4))
ax.semilogx(f, psd_db, label="PPSD (mean of the windows)")
ax.semilogx(f, theory, "k--", label="white noise, theory")
ax.axvline(f0, color="C3", lw=.8, label="2-Hz sine")
ax.set_xlabel("frequency (Hz)")
ax.set_ylabel("dB re 1 (m/s²)²/Hz")
ax.legend()
fig.tight_layout()
off = f0 * 0.7
sel = (f > 0.5) & (f < off)
print(f"noise level, 0.5–{off:.1f} Hz: PPSD − theory = "
      f"{np.mean(psd_db[sel] - theory[sel]):+.2f} dB")

# %% [markdown]
r"""
The noise level matches the theory (within a fraction of a dB).

## The band RMS
"""

# %%
bands = [(0.5, 1.5), (1.0, 4.0), (5.0, 15.0)]
rms = psd_df_rms(ds, freqs=bands, output="VEL")
for (lo, hi), b in zip(bands, rms.bands.values):
    th = np.sqrt(sigma**2 * 2 * (hi - lo) / fs + (A**2 / 2 if lo <= f0 <= hi else 0))
    print(f"{b:>9s} Hz: RMS {np.median(rms.RMS.sel(bands=b).values):.3e} m/s, "
          f"theory {th:.3e} m/s")

# %% [markdown]
r"""
The noise-only bands match the theory. The band with the sine does
**not**: the PPSD smooths over 1/8 octave by averaging in dB (a geometric
mean), which flattens a narrow spectral line: its power is largely lost.
PSD-RMS measures broadband noise levels well (the use it is meant for:
seismic noise, cultural noise, Lecocq et al. 2020); for monochromatic
signals (machines, a 50-Hz line), integrate a raw spectrum instead
(reducing `psd_ppsd_period_smoothing_width_octaves` to 0.01 only brings it
from ~25 % to ~35 % of the true RMS).

## Try it

- `psd_rms_type` DISP / ACC: divide or multiply by $(2\pi f)$ per order.
- Replace the sine by band-limited noise (`msnoise.demo.synth.band_noise`):
  its band RMS is then recovered.
"""
