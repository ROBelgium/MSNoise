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
# Benchmark 99: a known dv/v through the whole workflow

The whole workflow, run by MSNoise (`msnoise utils run-workflow`) on a
synthetic archive whose answer is known: preprocessing, cross-correlation,
moving stacks, reference (fixed **and** rolling), MWCS + dt/t, stretching,
WCT, and the network dv/v aggregation.

## The known answer

Three stations, 20 days. The Green's functions between them change with a
**drop of 0.3 % on day 8 recovering over 4 days**; the records also carry
incoherent local noise and two transients per day
(`msnoise.demo.synth.ambient_records`).

What the workflow should return, at each moving-stack label $L$:
the mean of the daily dv/v over $(L - \text{window}, L]$, minus the mean
dv/v of the reference period (fixed reference: all days; a constant is not
measured).
"""

# %%
# %matplotlib inline
import os
import tempfile

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok

from msnoise.demo import metrics, synth
from msnoise.project import MSNoiseProject

work = tempfile.mkdtemp(prefix="msnoise_unit99_")
stations = {"S1": (0.0, 0.0), "S2": (12.0, 0.0), "S3": (5.0, 9.0)}    # km
days = pd.date_range("2024-01-01", periods=20)
truth_daily = synth.scenario("step_recovery", days, amplitude=-0.3,
                             t0="2024-01-08", tau=4.0)
streams, truth = synth.ambient_records(stations, days, fs=20.0, maxlag=120.0,
                                       velocity=2.0, decay=30.0, dvv=truth_daily,
                                       local_snr=2.0, transients=2, seed=11)
synth.write_sds(streams, os.path.join(work, "SDS"))

fig, ax = plt.subplots(figsize=(10, 2.5))
ax.step(days, truth_daily, where="post", color=tok("ink"))
ax.set_ylabel("true dv/v (%)")
fig.tight_layout()

# %% [markdown]
r"""
## The project

Defaults everywhere, except: ZZ only, moving stacks of 1 and 5 days, and a
second reference set `refstack_2`, rolling (`ref_begin=-10`, `ref_end=-6`),
whose dv/v is reconstructed by the aggregation steps (Benchmark 09).
"""

# %%
p = MSNoiseProject.create(os.path.join(work, "project"), os.path.join(work, "SDS"), overwrite=True,
                   stations={f"SY.{k}": (x * 1000, y * 1000, "UTM")
                             for k, (x, y) in stations.items()},
                   startdate=str(days[0].date()), enddate=str(days[-1].date()),
                   config={"cc.components_to_compute": "ZZ",
                           "stack.mov_stack": "(('1D','1D'),('5D','1D'))"})
p.run("config", "copy-set", "refstack", 1, "refstack", 2)
p.config_set("refstack.2.ref_begin", -10)
p.config_set("refstack.2.ref_end", -6)
log = p.run_workflow()
print(next(line for line in log.splitlines() if "Run complete" in line))
# every job must be Done: the worker of a step exits 0 even when some jobs
# fail (run-workflow exits 1 then, see Troubleshooting): check the counts
jobs = p.info()
assert "Failed: 0" in jobs, jobs

# %% [markdown]
r"""
## dv/v of the network against the truth
"""

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

os.chdir(p.project_dir)
db = connect()
hours = pd.date_range(days[0], days[-1] + pd.Timedelta("1D"), freq="1h", inclusive="left")
hourly = np.repeat(truth_daily, 24)


def expected(labels, window, ref_mean):
    w = pd.Timedelta(window)
    end = hours + pd.Timedelta("1h")
    return np.array([hourly[(end > L - w) & (end <= L)].mean() for L in labels]) - ref_mean


chains = {"MWCS": dict(mwcs=1, mwcs_dtt=1, mwcs_dtt_dvv=1),
          "Stretching": dict(stretching=1, stretching_dvv=1),
          "WCT": dict(wavelet=1, wavelet_dtt=1, wavelet_dtt_dvv=1)}
rows, curves = {}, {}
for ref_set, ref_name in ((1, "fixed"), (2, "rolling -10..-6")):
    for m, ids in chains.items():
        r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1,
                                   refstack=ref_set, **ids)
        for ms in (("1D", "1D"), ("5D", "1D")):
            try:
                ds = r.get_dvv("CC", "ZZ", ms)
            except Exception as e:                       # noqa: BLE001
                print(m, ref_name, ms, "no output:", e)
                continue
            labels = pd.to_datetime(ds.times.values)
            meas = ds["median"].values
            exp = expected(labels, ms[0], truth_daily.mean())
            # a rolling reference is anchored on the whole series: compare
            # shapes (means removed); the fixed one directly
            rec = metrics.recovery(exp, meas, demean=(ref_set == 2))
            rows[(ref_name, m, f"{ms[0]}_{ms[1]}")] = rec
            curves[(ref_name, m, ms)] = (labels, meas, exp)
pd.DataFrame(rows).T[["slope", "rms", "corr", "n"]].round(3)

# %%
fig, ax = plt.subplots(2, 2, figsize=(12, 6), sharex=True, sharey=True)
for j, ms in enumerate((("1D", "1D"), ("5D", "1D"))):
    for i, ref_name in enumerate(("fixed", "rolling -10..-6")):
        a = ax[i, j]
        first = True
        for m in chains:
            if (ref_name, m, ms) not in curves:
                continue
            labels, meas, exp = curves[(ref_name, m, ms)]
            if first:
                a.plot(labels, exp - (np.nanmean(exp) if i else 0), color=tok("ink"), lw=2,
                       label="expected")
                first = False
            a.plot(labels, meas - (np.nanmean(meas) if i else 0), ".-", lw=.8, label=m)
        a.set_title(f"{ref_name} reference, stacks {ms[0]}/{ms[1]}", loc="left")
        a.set_ylabel("dv/v (%)")
ax[0, 0].legend()
fig.autofmt_xdate()
fig.tight_layout()

# %% [markdown]
r"""
Everything above was computed by the MSNoise steps from raw records; the
only inputs were the archive and the parameters.

- With a fixed reference the three methods follow the truth closely; 5-day
  stacks smooth the drop and are labelled at the end of their window. MWCS
  reads a little low (slope below 1), as in Benchmarks 05 and 08.
- With the rolling reference, the first |`ref_end`| = 6 days get no
  measurement, and the first reconstructed values are the least
  constrained (here the drop comes right after them): the level before the
  drop is only known through the few rows that saw it (Benchmark 09). Afterwards
  the reconstructed series follows the truth.

## Try it

- `local_snr=0.5` and compare the methods (Benchmark 08).
- `clock={"S2": 0.2}` from day 10 (create two archives), a clock jump: MWCS
  absorbs it in the intercept, stretching does not.
- `source_tilt=` a seasonal series and no dv/v: spurious dv/v, then set
  `stretching.stretching_whiten Y` and rerun (`msnoise reset stretching -a -d
  --clear`).
- More stations: the network median gets closer to the truth.
"""
