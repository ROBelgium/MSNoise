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
# Benchmark 06: stretching on a known dilation

**Step:** `stretching`. **Functions used** (the ones the step runs):
`stretch_mat_creation`, `apply_coda_mask` and `stretching_measure` from
`msnoise.s10_stretching`.

## What the step does

1. The reference is resampled on dilated time axes,
   $s_k(t) = s_{ref}(t/(1+\varepsilon_k))$, for `stretching_nsteps` values of
   $\varepsilon_k$ in $\pm$ `stretching_max` (`stretch_mat_creation`).
2. Everything outside the coda window ($t_0 \le |t| \le t_0 + w$, with
   $t_0$ = distance/`stretching_v` + `stretching_minlag`, $w$ =
   `stretching_width`) is set to zero in the stretched references and in
   the current CCF (`apply_coda_mask`).
3. Each stretched reference is correlated with the current CCF (zero-mean,
   unit-variance); the best $\varepsilon_k$ gives
   `Delta` $= 1 + $ dv/v and its correlation coefficient `Coeff`
   (`stretching_measure`); the error `Error` (dv/v units) is the standard
   error of Weaver et al. (2011), from `Coeff`, the band and the lag window
   (`weaver_error`).

## The known answer

The current CCF is the reference after a homogeneous velocity change:
$s_{cur}(t) = s_{ref}(t\,(1+\text{dv/v}))$, here dv/v = +0.2 %.
"""

# %%
# %matplotlib inline
import numpy as np
import matplotlib.pyplot as plt

from msnoise.core.compute import coda_lag_start
from msnoise.s10_stretching import (apply_coda_mask, stretch_mat_creation,
                                    stretching_measure)
from msnoise.demo import defaults, metrics, synth

fs = 20.0
BAND = (0.1, 1.0)                      # band of the CCFs (filter band)
taxis = synth.lag_axis(120.0, fs)
mid = taxis.size // 2
ps = defaults("stretching")
print(dict(ps))

dvv_true, distance = 0.2, 10.0
ref = synth.greens_function(taxis, distance=distance, velocity=1.0, decay=30.0, seed=42)
start = coda_lag_start(ps.stretching_lag, ps.stretching_minlag, ps.stretching_v, distance)
stop = start + ps.stretching_width
cur = synth.add_noise(synth.stretch(ref, taxis, dvv_true), taxis, 4.0,
                      window=(start, stop), seed=1)
print(f"coda window {start:.0f}–{stop:.0f} s")


_cache = {}


def measure(cur, ref, smax=ps.stretching_max, nsteps=ps.stretching_nsteps,
            start=start, stop=stop, sides=ps.stretching_sides):
    """The stretching step for one current trace (as s10 does it)."""
    key = (id(ref), smax, nsteps, start, stop, sides)
    if key not in _cache:                    # stretched references: once
        rs, deltas = stretch_mat_creation(ref, smax, nsteps)
        _cache[key] = (apply_coda_mask(rs, mid, start, stop, fs, sides=sides), deltas)
    rs, deltas = _cache[key]
    c = apply_coda_mask(np.array(cur, float), mid, start, stop, fs, sides=sides)
    d, coef, err, corr = stretching_measure(rs, deltas, c, smax, nsteps,
                                            band=BAND, sampling_rate=fs)
    return (d[0] - 1) * 100, coef[0], err[0] * 100, deltas, corr[:, 0]


# %% [markdown]
r"""
## Run
"""

# %%
dvv, coef, err, deltas, corr = measure(cur, ref)
print(f"dv/v = {dvv:+.4f} ± {err:.4f} %  (truth {dvv_true:+.4f} %), Coeff = {coef:.3f}")

fig, ax = plt.subplots(1, 2, figsize=(11, 3.5), gridspec_kw={"width_ratios": [2, 1]})
masked = apply_coda_mask(np.array(cur), mid, start, stop, fs)
ax[0].plot(taxis, apply_coda_mask(ref.copy(), mid, start, stop, fs), "k", lw=.8,
           label="reference (masked)")
ax[0].plot(taxis, masked, "C3", lw=.8, alpha=.8, label="current (masked)")
ax[0].set_xlim(-stop - 5, stop + 5)
ax[0].set_xlabel("lag (s)")
ax[0].legend(fontsize=8)
ax[1].plot((deltas - 1) * 100, corr)
ax[1].axvline(dvv_true, color="k", lw=1, label="truth")
ax[1].axvspan(dvv - err, dvv + err, color="C1", alpha=.3, label="± Error")
ax[1].set_xlabel("trial dv/v (%)")
ax[1].set_ylabel("correlation")
ax[1].legend(fontsize=8)
fig.tight_layout()

# %% [markdown]
r"""
`Error` is the standard error of dv/v caused by the noise (Weaver et al.
2011): it grows as `Coeff` drops. The width of the correlation peak (about
1 % here) is a resolution of the grid search, not an uncertainty: it was the
`Error` before MSNoise 2.0. The sweep below checks `Error` against the
actual scatter.

## Parameter sweep 1: noise: no attenuation
"""

# %%
rng = np.random.default_rng(0)
truth = np.tile([-0.3, -0.1, 0.1, 0.3], 5)
for snr in (np.inf, 4, 2, 1, 0.7):
    out = [measure(synth.add_noise(synth.stretch(ref, taxis, d), taxis, snr,
                                   window=(start, stop), seed=rng), ref)
           for d in truth]
    est = [o[0] for o in out]
    r = metrics.recovery(truth, est, demean=False)
    print(f"SNR {snr:>4}: slope {r['slope']:.2f}   RMS {r['rms']:.3f} %   "
          f"median Error {np.median([o[2] for o in out]):.3f} %")

# %% [markdown]
r"""
The scatter grows as the SNR drops, but the slope only fluctuates around 1:
stretching correlates whole waveforms, and noise does not pull the estimate
towards zero (compare MWCS, Benchmark 05). The median `Error` follows the RMS
(it is larger, 1.2–1.7× on synthetic coda: conservative).

## Parameter sweep 2: range and number of steps

The trial values are spaced by $2\,$`stretching_max`$/($`nsteps`$-1)$: the
quantisation error is up to half that. A change larger than
`stretching_max` cannot be found (the peak is at the edge).
"""

# %%
for smax, nsteps in [(0.02, 1000), (0.02, 100), (0.005, 1000), (0.001, 1000)]:
    est = [measure(synth.stretch(ref, taxis, d), ref, smax=smax, nsteps=nsteps)[0]
           for d in truth[:4]]
    print(f"max {smax*100:.1f} %, {nsteps:4d} steps (spacing {2*smax/(nsteps-1)*100:.4f} %): "
          f"measured {np.round(est, 3)}  (truth {truth[:4]})")

# %% [markdown]
r"""
## Things stretching cannot tell apart

**A clock error.** A shift $\tau$ moves both sides the same way: one side
looks compressed, the other dilated. On both sides they cancel to first
order; on one side (`stretching_sides`) it biases dv/v by $\tau/\bar t$.

**A change of the noise spectrum** (no velocity change) changes the
waveform and can look like a dilation (Zhan et al., 2013): little on a flat
spectrum, a lot on a peaked (real) one. Whitening the CCFs before measuring
(`stretching_whiten`, Benchmark 08) removes it.
"""

# %%
for sides in ("both", "right"):
    c = synth.shift(ref, fs, 0.05)
    print(f"clock error 0.05 s, sides={sides:5s}: dv/v = "
          f"{measure(c, ref, sides=sides)[0]:+.4f} %  (truth 0)")
from msnoise.demo.data import reference_ccf

real, _ = reference_ccf("CC")
for tilt in (-1.0, 1.0):
    for name, r in (("synthetic (flat spectrum)", ref), ("real (peaked spectrum)", real)):
        c = synth.spectral_tilt(r, fs, tilt, band=(0.1, 1.0))
        print(f"spectral tilt {tilt:+.0f}, {name:26s}: dv/v = "
              f"{measure(c, r, start=5.0, stop=35.0)[0]:+.4f} %  (truth 0)")

# %% [markdown]
r"""
## Real waveform

The 3C test data reference (PF.FJS–PF.FOR, ZZ) stretched by the same
amount, with noise:
"""

# %%
for s0 in (5.0, 15.0):
    est = [measure(synth.add_noise(synth.stretch(real, taxis, d), taxis, 4,
                                   window=(s0, s0 + 20), seed=rng), real,
                   start=s0, stop=s0 + 20)[0] for d in truth]
    r = metrics.recovery(truth, est, demean=False)
    print(f"window {s0:.0f}–{s0 + 20:.0f} s: slope {r['slope']:.2f}  RMS {r['rms']:.3f} %")

# %% [markdown]
r"""
## Try it

- Narrow the band of the reference (`synth.greens_function(..., band=...)`)
  and watch `Error` (the correlation peak widens at low frequency).
- Shorten `stretching_width`: fewer cycles, broader peak, more scatter.
- Put dv/v beyond `stretching_max`.
"""
