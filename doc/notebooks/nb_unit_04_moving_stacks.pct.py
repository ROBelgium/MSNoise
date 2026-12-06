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
# Unit 04 · Moving stacks — which data is in which stack, and its time label

**Steps:** `cc` (windows of `corr_duration`) → `stack` (moving stacks,
`stack.mov_stack`), run by MSNoise on a synthetic archive.

## What the unit does

- Each CC window of `corr_duration` seconds is labelled by its **end**.
- A moving stack `(window, step)` is computed every `step`; the stack
  labelled $L$ holds the CC windows ending in $(L - \text{window}, L]$
  (right-closed bins, `origin="epoch"`).
- So the stack of 2024-01-03 with `('1D','1D')` holds 2024-01-02
  (00:00 → 24:00), and dv/v plotted at a label describes the period
  **before** it (centroid at $L - \text{window}/2$).

## The known answer

Every day has its own dv/v (constant within the day). The dv/v of a moving
stack must be the time-weighted mean of the daily values over
$(L - \text{window}, L]$. We measure each stack by stretching against the
reference stack of the project (the mean of all days, as MSNoise builds
it): the reference itself has the mean dv/v of the 6 days, so the expected
value is the window mean minus that mean.
"""

# %%
# %matplotlib inline
import os
import tempfile

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

from msnoise.demo import dvv, project, synth

work = tempfile.mkdtemp(prefix="msnoise_unit04_")
stations = {"S1": (0.0, 0.0), "S2": (18.0, 0.0)}
days = pd.date_range("2024-01-01", periods=6)
daily = np.array([0.0, 0.3, 0.3, -0.2, 0.5, 0.0])        # dv/v per day, %
streams, truth = synth.ambient_records(stations, days, fs=20.0, maxlag=60.0,
                                       velocity=2.0, dvv=daily, seed=4)
synth.write_sds(streams, os.path.join(work, "SDS"))

p = project.create(os.path.join(work, "project"), os.path.join(work, "SDS"),
                   stations={f"SY.{k}": (x * 1000, y * 1000, "UTM")
                             for k, (x, y) in stations.items()},
                   startdate=str(days[0].date()), enddate=str(days[-1].date()),
                   config={"cc.maxlag": 60, "cc.components_to_compute": "ZZ",
                           "stack.mov_stack": "(('1D','1D'),('2D','1D'),('12h','6h'))"})
log = project.msnoise(p, "utils", "run_workflow", "--until", "refstack")
print(next(line for line in log.splitlines() if "Run complete" in line))

# %% [markdown]
"""
## Measure every stack
"""

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

os.chdir(p)
db = connect()
r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1)
ref = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1,
                             refstack=1).get_ref("SY.S1.00:SY.S2.00", "ZZ").values
taxis = truth["taxis"]
hours = pd.date_range(days[0], days[-1] + pd.Timedelta("1D"), freq="1h", inclusive="left")
hourly = np.repeat(daily, 24)                      # truth per hour (start-labelled)


def expected(label, window):
    w = pd.Timedelta(window)
    sel = (hours + pd.Timedelta("1h") > label - w) & (hours + pd.Timedelta("1h") <= label)
    return hourly[sel].mean() - hourly.mean() if sel.any() else np.nan


results = {}
for ms in (("1D", "1D"), ("2D", "1D"), ("12h", "6h")):
    da = r.get_ccf("SY.S1.00:SY.S2.00", "ZZ", ms)
    labels = pd.to_datetime(da.times.values)
    meas = [dvv.stretching(ref, row, taxis, distance=18.0) for row in da.values]
    exp = [expected(L, ms[0]) for L in labels]
    results[ms] = pd.DataFrame({"expected dv/v": exp, "measured dv/v": meas},
                               index=labels)
    print(f"\n{ms}")
    print(results[ms].round(3).to_string())

# %%
fig, ax = plt.subplots(figsize=(10, 4))
d0 = daily - daily.mean()              # relative to the reference
ax.step(list(days) + [days[-1] + pd.Timedelta("1D")], list(d0) + [d0[-1]],
        where="post", color="k", lw=2, label="truth (per day, minus the reference)")
for (ms, df), m in zip(results.items(), "osd"):
    ax.plot(df.index, df["measured dv/v"], m, ms=7, mfc="none",
            label=f"stack {ms[0]}/{ms[1]} at its label (window end)")
ax.set_ylabel("dv/v (%)")
ax.legend(fontsize=8)
fig.tight_layout()

# %% [markdown]
"""
Each marker sits at the **end** of the period it describes: the 1-day
stack labelled 2024-01-03 shows the value of 2024-01-02; the 2-day stacks
average two days; the 12-hour stacks resolve each day twice.
`expected` and `measured` agree within the precision of one day of noise.

To plot at the centre of the window instead, shift the labels by
$-\text{window}/2$.

## Try it

- `stack.mov_stack` with `('3D','12h')`: overlapping windows, labelled
  every 12 h.
- Change `cc.corr_duration` (e.g. 3600): the windows still end on the
  labels.
"""
