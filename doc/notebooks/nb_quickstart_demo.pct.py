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
# Quickstart: your first dv/v in 15 minutes

This notebook runs the **whole MSNoise workflow** on a small real dataset and
shows the two figures every MSNoise user should be able to produce:

1. the **cross-correlation function (CCF)** between two stations — the
   "virtual earthquake" dug out of continuous seismic noise;
2. the **dv/v time series** — the relative velocity change measured from the
   coda of that CCF.

- **Data:** the "3C" test dataset: network PF (Piton de la Fournaise volcano
  observatory, La Réunion), stations CSS, FJS and FOR a few km apart,
  channels HH? at 20 Hz (the defaults correlate ZZ), 3 days (2014-06-20 to 06-22), with StationXML
  responses. Downloaded once and cached (~180 MB,
  `msnoise.demo.data.fetch_testdata`).
- **Config:** all defaults — ZZ correlations, 0.1–1.0 Hz, daily moving
  stacks, MWCS dv/v. Nothing to tune for a first run.
- **Runtime:** about 5 minutes.

Three days are enough to *show* the method, not to interpret the result —
real monitoring needs months of data. The tutorials and benchmarks listed at
the end go much deeper.
"""

# %% [markdown]
r"""
## 1 · Create the project and run the workflow

`MSNoiseProject.create` builds the project exactly as the
`msnoise` command line would (`db init`, `datasource set`,
`utils import-stationxml`, `scan-archive`, `new-jobs`), and
`utils run-workflow` runs every step until no job is left: preprocessing,
cross-correlation, filtering, moving stacks, reference stack, MWCS, dt/t,
and the dv/v aggregation.
"""

# %% [markdown]
r"""
<div class="alert alert-info">

**Data in this notebook**

**Shortcut for this documentation.** `fetch_testdata` downloads a small prepared archive (miniSEED + responses) from `ROBelgium/msnoise-testdata`, once.

**With your own data.** Point MSNoise at your archive (`msnoise datasource set local --uri /path/to/SDS --structure SDS`) or at a data centre (`--uri fdsn://https://…`, FDSN or EIDA), then download the waveforms in bulk (`msnoise utils download`) or let the steps stream them: [Getting started](../getting_started.html), [Bulk waveform download](../workflow_000/002c_fdsn_download.html).

</div>
"""

# %%
# %matplotlib inline
import glob
import os
import tempfile
import warnings

import pandas as pd
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok

from msnoise.project import MSNoiseProject
from msnoise.demo.data import fetch_testdata

warnings.simplefilter("ignore")
plt.style.use("ggplot")

work = os.environ.get("MSNOISE_NB_WORK", tempfile.gettempdir())
work = os.path.join(work, "msnoise_nb_quickstart")
data, resp = fetch_testdata("3C")          # cached after the first run

p = MSNoiseProject.create(
    os.path.join(work, "project"), data, structure="SDS",
    stationxml=sorted(glob.glob(os.path.join(resp, "*.xml"))),
    startdate="2014-06-20", enddate="2014-06-22", overwrite=True)

p.run_workflow()
jobs = p.info()
assert "Failed: 0" in jobs, jobs
print("All jobs done, none failed.")

# %% [markdown]
r"""
## 2 · The cross-correlation function

Correlating the noise of station A with the noise of station B, day after
day, and stacking the daily results gives the **CCF**: the seismic wave
that would travel from A to B, reconstructed from ambient noise. The
*ballistic* (direct) wave arrives at about distance / velocity (dashed lines
below) on the positive side, its mirror (the wave from B to A) on the
negative side. The wiggles after them are the *coda* — scattered waves,
where dv/v is measured.

`MSNoiseResult.get_ccf` reads the stacked CCF from the project's NetCDF
output, as an xarray object with `times` (the stack dates) and `taxis`
(the lag) coordinates.
"""

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

os.chdir(p.project_dir)
db = connect()
result = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1)

pair = "PF.FJS.00:PF.FOR.00"
ccf = result.get_ccf(pair=pair, components="ZZ", mov_stack=("1D", "1D"))
lag = ccf.coords["taxis"].values
stack = ccf.mean("times")                 # average the 3 daily stacks

fig, ax = plt.subplots(figsize=(10, 4))
ax.plot(lag, stack.values, color="C0", lw=1.4)
ax.axvline(0, color=tok("ink"), lw=0.8, ls=":")
ax.annotate("zero lag", (0, stack.max()), ha="left", va="bottom", fontsize=9)

dist = result.get_distance(pair)           # km
v = 2.0                                   # assumed surface-wave velocity, km/s
t_arr = dist / v
ax.axvline(t_arr, color="C3", lw=1, ls="--")
ax.axvline(-t_arr, color="C3", lw=1, ls="--")
ax.annotate(f"ballistic wave\n≈ {dist:.1f} km / {v:.0f} km/s = {t_arr:.1f} s",
            (t_arr, 0.6 * stack.max()), ha="left", va="top", fontsize=9, color="C3")
ax.set_xlabel("lag (s)")
ax.set_ylabel("stacked CCF (a.u.)")
ax.set_title(f"CCF {pair} — 0.1–1.0 Hz, daily stacks averaged", loc="left")
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 3 · From CCF to dv/v

If the medium between A and B gets 1 % slower, the coda of the CCF arrives
1 % later: a delay $\delta t$ growing linearly with the lag $t$. The MWCS
step measures that delay in sliding windows of the coda, and the dt/t step
fits `delay = m · lag`: the slope is $\delta t / t = -dv/v$. So **dv/v is
minus the slope** of delay vs lag.

`get_dvv_pairs` returns the per-pair dv/v (here in %), `get_dvv` the
network aggregate.
"""

# %%
dvv_result = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1,
                                    refstack=1, mwcs=1, mwcs_dtt=1,
                                    mwcs_dtt_dvv=1)
MOV = ("1D", "1D")
pairs = dvv_result.get_dvv_pairs("CC", "ZZ", MOV)   # dims (pair, times)
net = dvv_result.get_dvv(pair_type="CC", components="ZZ", mov_stack=MOV)

fig, ax = plt.subplots(figsize=(10, 4))
for pr in pairs.coords["pair"].values:      # (p is the project)
    s = pairs.sel(pair=pr)
    t = pd.to_datetime(s["times"].values)
    ax.plot(t, s["dvv"].values, "o-", ms=4, lw=0.9, alpha=0.8, label=str(pr))
t = pd.to_datetime(net["times"].values)
ax.errorbar(t, net["mean"].values, yerr=net["mean_err"].values, fmt="s-",
            color=tok("ink"), ms=6, lw=1.6, capsize=3, label="network mean (all pairs)")
ax.axhline(0, color=tok("ink"), lw=0.8, ls=":")
ax.set_ylabel("dv/v (%)")
ax.set_title("dv/v from MWCS dt/t — 0.1–1.0 Hz, 1-day moving stacks", loc="left")
ax.legend(fontsize=8, ncol=2)
fig.autofmt_xdate()
fig.tight_layout()
plt.show()

print(f"network dv/v over the 3 days: {float(net['mean'].mean()):+.3f} % "
      f"± {float(net['mean_err'].mean()):.3f} % (mean ± mean error)")

# %% [markdown]
r"""
## 4 · How to read this — and what next

- **Three days** are too short to interpret: the reference is the mean of
  the same three days, so dv/v stays close to zero by construction, even
  though an eruption of Piton de la Fournaise started on 2014-06-20. A real
  signal needs months of data and a reference outside the event.
- The **error bars** come from the MWCS delay errors propagated through the
  fit — they are what tells you whether an excursion is real.
- dv/v = −dt/t: a **negative** dv/v means the medium got **slower** (delays
  increase with lag).

**Next steps:**

- [Preprocessing tutorial](nb_tutorial_preprocessing.html), [Stacking tutorial](nb_tutorial_stacking.html),
  [CC and PCC tutorial](nb_tutorial_cc_pcc.html) — what each processing choice does;
- the `nb_unit_*` benchmarks — one step at a time, on data with a known
  answer;
- [Three components](nb_case_three_components.html) — real data with 3 components, H/V and
  rotated correlations;
- [Result plots](nb_results_plots.html) — all the plots, from Python (`MSNoiseResult`).
"""
