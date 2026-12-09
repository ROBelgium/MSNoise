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
# Benchmark 02: cross-correlation of known records

**Steps:** `preprocess` → `cc` → `stack`, run by MSNoise itself on a
synthetic archive (`msnoise utils run-workflow`). Four `cc` config sets
are compared in **one** project (one lineage each).

## What the step does

For every window of `corr_duration` seconds and every station pair:
temporal normalisation of the broadband trace (`time_norm_before_whiten`:
clip at N × RMS, −1 = one-bit, −2 = running-mean normalisation), taper,
spectral whitening (`whitening`, `whitening_type`) in the filter band,
temporal normalisation again (`time_norm_after_whiten`, same values), then
the cross-correlation
$C_{ab}(\tau) = \sum_t r_a(t)\, r_b(t+\tau)$ (`cc_type=CC`) or the phase
cross-correlation (`PCC`); windows are stacked per day.

## The known answer

`msnoise.demo.synth.ambient_records` builds the records so that the
cross-correlation of stations *a* and *b* converges to a chosen two-sided
Green's function $h_{ab}$ (direct waves at $\pm d/v$, exponential coda):
each pair has its own noise source, recorded at *a* directly and at *b*
through $h_{ab}$. The records also carry large transients ("earthquakes",
4 per day, 50× the noise) and incoherent local noise.

Positive lags of `a:b` = waves arriving at *b* after *a*.
"""

# %%
# %matplotlib inline
import os
import tempfile

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import butter, sosfiltfilt

from msnoise.demo import project, synth

work = tempfile.mkdtemp(prefix="msnoise_unit02_")
stations = {"S1": (0.0, 0.0), "S2": (20.0, 0.0), "S3": (10.0, 15.0)}   # km
days = pd.date_range("2024-01-01", periods=2)
streams, truth = synth.ambient_records(stations, days, fs=20.0, maxlag=60.0,
                                       velocity=2.0, transients=4,
                                       transient_amp=50.0, local_snr=3.0, seed=1)
synth.write_sds(streams, os.path.join(work, "SDS"))

st = streams[days[0]]
fig, ax = plt.subplots(figsize=(10, 3))
for k, tr in enumerate(st):
    ax.plot(tr.times() / 3600, tr.data / np.abs(tr.data).max() + 2 * k, lw=.3)
ax.set_yticks([0, 2, 4], [tr.stats.station for tr in st])
ax.set_xlabel("hours")
ax.set_title("one day of synthetic records: noise + 4 transients", loc="left")
fig.tight_layout()

# %% [markdown]
r"""
## A project with four CC set-ups

| set | whitening | time_norm_before / after_whiten | cc_type |
|---|---|---|---|
| cc_1 | A (all pairs) | 3 (clip at 3 × RMS) / −2 (RAMN), defaults | CC |
| cc_2 | N | 0 / 0 (none) | CC |
| cc_3 | A | −1 (one-bit) / 0 | CC |
| cc_4 | A | 3 / −2 | PCC |
"""

# %%
p = project.create(os.path.join(work, "project"), os.path.join(work, "SDS"),
                   stations={f"SY.{k}": (x * 1000, y * 1000, "UTM")
                             for k, (x, y) in stations.items()},
                   startdate="2024-01-01", enddate="2024-01-02",
                   config={"cc.maxlag": 60, "cc.components_to_compute": "ZZ"})
setups = {2: {"whitening": "N", "time_norm_before_whiten": 0,
              "time_norm_after_whiten": 0},
          3: {"time_norm_before_whiten": -1, "time_norm_after_whiten": 0},
          4: {"cc_type": "PCC"}}
for n, values in setups.items():
    project.msnoise(p, "config", "copy-set", "cc", 1, "cc", n)
    for k, v in values.items():
        project.msnoise(p, "config", "set", f"cc.{n}.{k}", v)
log = project.msnoise(p, "utils", "run-workflow", "--until", "stack")
print(next(line for line in log.splitlines() if "Run complete" in line))

# %% [markdown]
r"""
## Daily CCFs against the truth
"""

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

os.chdir(p)
db = connect()
sos = butter(4, truth["band"], "bandpass", fs=20.0, output="sos")
labels = {1: "cc_1 defaults", 2: "cc_2 no normalisation", 3: "cc_3 one-bit",
          4: "cc_4 PCC"}
rows, ccfs = {}, {}
for n in labels:
    r = MSNoiseResult.from_ids(db, preprocess=1, cc=n, filter=1, stack=1)
    for a, b in (("S1", "S2"), ("S1", "S3"), ("S2", "S3")):
        da = r.get_ccf(f"SY.{a}.00:SY.{b}.00", "ZZ", ("1D", "1D"))
        x = da.values.mean(axis=0)
        g = sosfiltfilt(sos, truth["gf"][(a, b)])
        rows[(labels[n], f"{a}:{b}")] = np.corrcoef(x, g)[0, 1]
        ccfs[(n, a, b)] = x
table = pd.Series(rows).unstack()
table.round(3)

# %%
t = truth["taxis"]
g = sosfiltfilt(sos, truth["gf"][("S1", "S2")])
fig, ax = plt.subplots(len(labels), 1, figsize=(10, 8), sharex=True)
for a_, n in zip(ax, labels):
    x = ccfs[(n, "S1", "S2")]
    a_.plot(t, g / np.abs(g).max(), "k", lw=1.5, alpha=.5, label="truth")
    a_.plot(t, x / np.abs(x).max(), "C3", lw=.7, label=labels[n])
    a_.legend(fontsize=7, loc="upper right")
    for s in (-1, 1):
        a_.axvline(s * 20 / 2.0, color="0.6", ls=":", lw=1)
ax[-1].set_xlabel("lag (s)   (S1:S2, 20 km apart, 2 km/s: direct waves at ±10 s)")
fig.tight_layout()

# %% [markdown]
r"""
- Without temporal normalisation (cc_2), the transients dominate the
  windows they fall in and the 2-day CCF is far from the truth.
- The defaults (clip, then RAMN after the whitening) and one-bit both
  remove most of them. One-bit does better here: the transients are 50
  times the noise, so they inflate the RMS the clip is computed from, and
  the synthetic sources are white (no microseism for one-bit to ring
  from, see Tutorial 4). Whitening flattens the spectrum so all frequencies
  of the band count.
- PCC uses only the instantaneous phase: amplitude transients are
  ignored by construction.

The direct waves are at $\pm d/v$ and the codas follow the truth: the
processing recovers the Green's function, up to the band and the noise of
two days.

## Try it

- `ambient_records(..., transients=0)`: all set-ups agree.
- Add more days (convergence with time) or `local_snr=0.5`.
- `time_norm_before_whiten=-2` (running-mean normalisation, `ramn_window`).
- `time_norm_after_whiten=-1` (one-bit) or `0` with the clip before: the
  normalisation per filter, after the whitening, matters when a stronger
  microseism lies below the band (see the recipe "One-bit or RAMN
  normalisation").
- `clock={"S2": 0.1}`: the CCFs shift by 0.1 s, what MWCS's intercept
  measures (Benchmark 05).
"""
