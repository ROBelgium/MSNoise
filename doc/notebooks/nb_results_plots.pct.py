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
# Results: plotting a project

How to look at the outputs of a finished project: the reference stacks, the
moving stacks as an interferogram, and the dv/v of every pair as an
aurelogram (pairs against time). Each figure is made twice when MSNoise has
a command for it: once with the `msnoise ... plot` command, once from
Python with `MSNoiseResult`, so you can change it.

## The project

The synthetic archive of [Benchmark 99](nb_unit_99_end_to_end.ipynb), with
four stations instead of three (six pairs) and 20 days. The Green's
functions change with a drop of 0.3 % on day 8, recovering over 4 days.
Nothing is downloaded. MSNoise runs the whole workflow with its default
parameters, except ZZ only and moving stacks of 1 and 5 days. This takes
about 2 minutes.
"""

# %%
# %matplotlib inline
import os
import tempfile

import numpy as np
import pandas as pd
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
from IPython.display import Image, display

from msnoise.demo import synth
from msnoise.project import MSNoiseProject

work = os.environ.get("MSNOISE_NB_WORK", tempfile.gettempdir())
work = os.path.join(work, "msnoise_nb_results")
stations = {"S1": (0.0, 0.0), "S2": (12.0, 0.0), "S3": (5.0, 9.0),
            "S4": (14.0, 10.0)}                                        # km
days = pd.date_range("2024-01-01", periods=20)
truth_daily = synth.scenario("step_recovery", days, amplitude=-0.3,
                             t0="2024-01-08", tau=4.0)
streams, _ = synth.ambient_records(stations, days, fs=20.0, maxlag=120.0,
                                   velocity=2.0, decay=30.0, dvv=truth_daily,
                                   local_snr=2.0, transients=2, seed=11)
synth.write_sds(streams, os.path.join(work, "SDS"))

p = MSNoiseProject.create(os.path.join(work, "project"), os.path.join(work, "SDS"), overwrite=True,
                   stations={f"SY.{k}": (x * 1000, y * 1000, "UTM")
                             for k, (x, y) in stations.items()},
                   startdate=str(days[0].date()), enddate=str(days[-1].date()),
                   config={"cc.components_to_compute": "ZZ",
                           "stack.mov_stack": "(('1D','1D'),('5D','1D'))"})
p.run_workflow()
jobs = p.info()
assert "Failed: 0" in jobs, jobs
os.chdir(p.project_dir)


def run_plot(*args, png):
    """Run an ``msnoise`` plot command in the project and show its PNG."""
    p.run(*args, "--no-show", "-o", png)
    display(Image(filename=os.path.join(p.project_dir, png)))


# %% [markdown]
r"""
## Finding the results

Every output of a project belongs to a lineage: the chain of steps and
configuration sets that produced it, such as
`preprocess_1/cc_1/filter_1/stack_1`. `MSNoiseResult.list` gives the
lineages that exist for one step. `MSNoiseResult.from_ids` builds one from
the set numbers. The `get_*` methods of the result read its files, without
you having to know the folders.
"""

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

db = connect()
for category in ("refstack", "stack", "mwcs_dtt_dvv", "stretching_dvv",
                 "wavelet_dtt_dvv"):
    for r in MSNoiseResult.list(db, category):
        print(f"{category:16s}", "/".join(r.lineage_names))

result = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1,
                                refstack=1)
params = result.params
print("mov_stack:", params.stack.mov_stack)

# %% [markdown]
r"""
## Reference stacks

The reference of a pair (REF) is the stack of its CCFs over the reference
period; here the whole 20 days. `msnoise cc plot distance` draws the
references of all pairs at their interstation distance, with lines for
three velocities. The synthetic medium has a velocity of 2 km/s: the
direct waves sit on the green line.
"""

# %%
run_plot("cc", "plot", "distance", png="distance.png")

# %% [markdown]
r"""
`result.get_ref()` without arguments gives all references as a dictionary
keyed by `(pair, components)`. With a pair and a component it returns one
`xarray.DataArray`, with the lag times (`taxis`, in seconds) as coordinate.
"""

# %%
refs = result.get_ref()
fig, axes = plt.subplots(len(refs), 1, figsize=(10, 1.4 * len(refs)),
                         sharex=True)
for ax, ((pair, comp), ref) in zip(axes, sorted(refs.items())):
    ax.plot(ref.taxis, ref / abs(ref).max(), color=tok("ink"), lw=0.6)
    ax.set_ylabel(pair.replace(":", "\n"), rotation=0, ha="right",
                  va="center", fontsize=7)
    ax.set_yticks([])
axes[-1].set_xlim(-40, 40)
axes[-1].set_xlabel("lag (s)")
axes[0].set_title("REF, ZZ, 0.1-1.0 Hz, normalised", loc="left")
fig.tight_layout()

# %% [markdown]
r"""
## Interferogram

The moving stacks of one pair as an image: lag on the vertical axis, time
on the horizontal axis, amplitude in colour. Gaps, sudden changes and slow
drifts of the coda are easier to see than on wiggles.
"""

# %%
run_plot("cc", "plot", "interferogram", "SY.S1.00", "SY.S2.00",
         png="interferogram.png")

# %% [markdown]
r"""
From Python, `result.get_ccf(pair, components, mov_stack)` returns the
moving stacks as a DataArray with dimensions `times` and `taxis`; xarray
plots it directly. `robust=True` sets the colour scale on the 2nd and 98th
percentiles, so one large value does not hide the rest.
"""

# %%
pair = "SY.S1.00:SY.S2.00"
ccf = result.get_ccf(pair=pair, components="ZZ",
                     mov_stack=params.stack.mov_stack[0])
fig, ax = plt.subplots(1, 2, figsize=(12, 4.5), sharey=True)
ccf.T.plot(ax=ax[0], robust=True, cmap=tok("div"), add_colorbar=False)
ax[0].set_title(f"{pair}, 1-day stacks", loc="left")
# a 5-step running mean along time, with xarray's rolling
ccf.rolling(times=5, center=True).mean().T.plot(ax=ax[1], robust=True,
                                                cmap=tok("div"),
                                                add_colorbar=False)
ax[1].set_title("5-day running mean of the same", loc="left")
for a in ax:
    a.set_ylim(-30, 30)
    a.set_ylabel("lag (s)")
fig.autofmt_xdate()
fig.tight_layout()

# %% [markdown]
r"""
The second moving stack (5 days) of the same pair, zoomed on the direct
waves (±20 s). The mean of the moving stacks over time is close to the
reference: both are stacks of the same daily CCFs.
"""

# %%
ccf5 = result.get_ccf(pair=pair, components="ZZ",
                      mov_stack=params.stack.mov_stack[-1])
ref = result.get_ref(pair=pair, components="ZZ")
fig, ax = plt.subplots(1, 2, figsize=(12, 4), width_ratios=(2, 1))
ccf5.sel(taxis=slice(-20, 20)).T.plot(ax=ax[0], robust=True, cmap=tok("div"))
ax[0].set_title(f"{pair}, 5-day stacks", loc="left")
ax[0].set_ylabel("lag (s)")
mean = ccf5.mean("times")
ax[1].plot(mean.taxis, mean / abs(mean).max(), label="mean of the 5-day stacks")
ax[1].plot(ref.taxis, ref / abs(ref).max(), "k--", lw=0.8, label="REF")
ax[1].set_xlim(-20, 20)
ax[1].set_xlabel("lag (s)")
ax[1].legend()
fig.autofmt_xdate()
fig.tight_layout()

# %% [markdown]
r"""
## dv/v of the network

Each dv/v method has its aggregation step (`mwcs_dtt_dvv`,
`stretching_dvv`, `wavelet_dtt_dvv`) and a plot command. The plot shows the
statistics over pairs (mean, weighted mean, median, trimmed mean), one
panel per moving stack.
"""

# %%
run_plot("cc", "dtt", "dvv", "plot", "stretching-dvv", png="stretching_dvv.png")

# %% [markdown]
r"""
## Aurelogram: dv/v of every pair

An aurelogram is a heatmap of dv/v with the pairs on the vertical axis and
time on the horizontal axis. It shows at once which pairs follow the
others and which carry no usable signal. `get_dvv_pairs` reads the per-pair
dv/v written by the aggregation step: a Dataset with dimensions `pair` and
`times`, and the variables `dvv` and `err`, in percent when
`dvv_output_percent = Y` (the default).

Values whose error is above `MAX_ERR` are masked. The black curve under
each map is the expected answer at the end of each day: the true dv/v of
the day minus its mean over the reference period (here all 20 days).
"""

# %%
METHODS = {"mwcs_dtt_dvv": "MWCS", "stretching_dvv": "Stretching",
           "wavelet_dtt_dvv": "WCT"}
MAX_ERR = 0.5           # %, mask the values with a larger error
MOV_STACK = ("1D", "1D")

maps = {}
for category, label in METHODS.items():
    found = MSNoiseResult.list(db, category)
    if not found:
        print(f"{label}: not computed")
        continue
    ds = found[0].get_dvv_pairs("CC", "ZZ", MOV_STACK)
    if ds is None:
        print(f"{label}: no per-pair file")
        continue
    to_pct = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
    dvv = ds["dvv"] * to_pct
    maps[label] = dvv.where(abs(ds["err"] * to_pct) <= MAX_ERR)
    print(f"{label}: {int(maps[label].count())} of {dvv.size} values kept "
          f"(error <= {MAX_ERR} %)")

expected = pd.Series(truth_daily - truth_daily.mean(),
                     index=days + pd.Timedelta("1D"))
vmax = max(float(np.nanpercentile(abs(m.values), 98)) for m in maps.values())
fig, axes = plt.subplots(2 * len(maps), 1, figsize=(11, 3.2 * len(maps)),
                         sharex=True, layout="constrained",
                         height_ratios=[3, 1.2] * len(maps))
for i, (label, m) in enumerate(maps.items()):
    ax, ax2 = axes[2 * i], axes[2 * i + 1]
    times = pd.DatetimeIndex(m.times.values)
    im = ax.pcolormesh(times, np.arange(m.sizes["pair"]), m.values,
                       cmap=tok("div"), vmin=-vmax, vmax=vmax, shading="nearest")
    ax.set_yticks(np.arange(m.sizes["pair"]))
    ax.set_yticklabels([str(x) for x in m.pair.values], fontsize=7)
    ax.set_title(f"{label}, dv/v per pair, stacks {MOV_STACK[0]}", loc="left")
    fig.colorbar(im, ax=[ax, ax2], pad=0.01, label="dv/v (%)")
    ax2.plot(expected.index, expected.values, color=tok("ink"), lw=2, label="expected")
    ax2.plot(times, m.median("pair"), ".-", color="C3", lw=0.8,
             label="median of the pairs")
    ax2.set_ylabel("dv/v (%)")
    ax2.legend(fontsize=7, loc="lower right")
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))

# %% [markdown]
r"""
With many stations, one row per pair gets too tall. Grouping the pairs by
station (mean or median over the pairs that include it) gives one row per
station. A station with a problem (clock, sensor) then stands out as a row
that differs from the others.
"""

# %%
m = maps["Stretching"]
codes = sorted({s for pr in m.pair.values for s in str(pr).split(":")})
by_sta = np.array([m.sel(pair=[pr for pr in m.pair.values
                               if sta in str(pr).split(":")]).median("pair")
                   for sta in codes])
fig, ax = plt.subplots(figsize=(11, 2.8))
im = ax.pcolormesh(pd.DatetimeIndex(m.times.values), np.arange(len(codes)),
                   by_sta, cmap=tok("div"), vmin=-vmax, vmax=vmax,
                   shading="nearest")
ax.set_yticks(np.arange(len(codes)))
ax.set_yticklabels(codes, fontsize=8)
ax.set_title("Stretching, median dv/v of the pairs of each station", loc="left")
ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))
fig.colorbar(im, ax=ax, pad=0.01, label="dv/v (%)")
db.close()

# %% [markdown]
r"""
## What to read in these figures

- The references have their direct waves at the lag expected for 2 km/s:
  the stacks are correct.
- The interferograms are stable in time: the change of 0.3 % in velocity is
  too small to see by eye in the coda at these lags. dv/v measurements are
  needed.
- In the aurelograms all pairs show the drop of day 8 and the recovery.
  The median of the pairs follows the expected curve. The individual pairs
  scatter around it, which is why MSNoise aggregates over pairs.
- The synthetic records have one source distribution and one medium change
  for all pairs. On real data, a pair that disagrees with the others in the
  aurelogram deserves a look at its interferogram first.

## Try it

- `local_snr=0.5` when making the records: more pairs get masked.
- `MAX_ERR = 0.1`: which method keeps the most values?
- `MOV_STACK = ("5D", "1D")`: smoother, labelled at the end of the window.
- The other plot commands of a project are listed on
  [the plots page](../plotting.rst); the `MSNoiseResult`
  methods on [its API page](../results.html).
"""
