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
# Reading results: a project, an archive or a published paper

`MSNoiseProject` opens the results of an MSNoise project in three ways:

- a project folder on your disk (`MSNoiseProject.from_project_dir(path)` or
  `from_current()` in the folder that holds `db.ini`);
- a project archive (`MSNoiseProject.from_archive("level_stack.tar.zst")`,
  made by `msnoise project export`);
- a published paper of the MSNoise Reproducible Papers registry (MRP), whose
  results are downloaded once and cached.

The rest is the same whatever the source. Here: De Plaen et al. (2016),
Piton de la Fournaise, single-station cross-components and autocorrelations
in 4 bands, at the `stack` (0.24 GB) and `dvv` (1 MB) levels; then the
network dv/v of Lecocq et al. (2014).
"""

# %% [markdown]
r"""
<div class="alert alert-info">

**Data in this notebook**

**Shortcut for this documentation.** The result levels of the paper are read from a mirror (`msnoise.demo.data.fetch_doc_data("mrp")`, same sha256 as the originals); outside the documentation `MRP().get_paper(...)` downloads them from the Royal Observatory of Belgium, once. With your own project, read its results with `MSNoiseResult.from_ids(...)` instead ([Results](../results.html)).

</div>
"""

# %%
import os

import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
import numpy as np

from msnoise.papers import MRP
from msnoise.project import MSNoiseProject

local = os.environ.get("MSNOISE_NB_PROJECT")     # a project folder, to test offline
if local:
    project = MSNoiseProject.from_project_dir(local)
else:
    paper = MRP().get_paper("2016_DePlaen_PitonDeLaFournaise")
    paper.info()
    project = paper.get_project(["stack", "dvv"])   # downloaded once, then cached
print(project.project_dir)

# %% [markdown]
r"""
## 1 · What the project holds

Each result is one lineage of steps (e.g. `preprocess_1/cc_1/filter_1/stack_1`);
a project with two filters has two of each.
"""

# %%
for category in ("stack", "refstack", "mwcs_dtt_dvv"):
    for r in project.list(category):
        print(f"{category:14s} {'/'.join(r.lineage_names)}")

# %% [markdown]
r"""
## 2 · Reference CCFs

`get_ref()` returns one reference per (pair, component); here all of
them for the first filter, each normalised to its maximum.
"""

# %%
ref_result = project.list("refstack")[0]
refs = ref_result.get_ref()
keys = sorted(refs)[:40]                     # at most 40 traces
fig, ax = plt.subplots(figsize=(10, max(3, 0.35 * len(keys))))
for i, k in enumerate(keys):
    da = refs[k]
    ax.plot(da.taxis, da / np.abs(da).max() + i, lw=0.6, color=tok("muted"))
ax.set_yticks(range(len(keys)), [f"{k[0]} {k[1]}" for k in keys], fontsize=7)
ax.set(xlabel="lag (s)", xlim=(-60, 60), title="/".join(ref_result.lineage_names))
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 3 · Moving stacks of one pair

`get_ccf()` returns a dictionary {(pair, component, moving stack): CCFs}, each
an array (time × lag).
"""

# %%
stack_result = project.list("stack")[0]
ccfs = stack_result.get_ccf()
key = sorted(ccfs)[0]
da = ccfs[key]
X = da.values / np.nanmax(np.abs(da.values), axis=1, keepdims=True)
fig, ax = plt.subplots(figsize=(10, 4))
ax.pcolormesh(da.taxis, da.times, X, cmap=tok("div"), vmin=-1, vmax=1, shading="auto")
ax.set(xlim=(-60, 60), xlabel="lag (s)", title=f"{key[0]} {key[1]}, moving stack {key[2]}")
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 4 · dv/v

`get_dvv()` returns the network dv/v, {(pair type, component, moving stack):
Dataset} with the mean, median, weighted mean, their errors and the number
of pairs per day.
"""

# %%
dvv_results = project.list("mwcs_dtt_dvv")
fig, axes = plt.subplots(len(dvv_results), 1, figsize=(11, 2.6 * len(dvv_results)),
                         sharex=True, squeeze=False)
for ax, res in zip(axes[:, 0], dvv_results):
    dvv = res.get_dvv()
    first_ms = sorted({k[2] for k in dvv})[0]          # one moving stack per panel
    for (ptype, comp, ms), ds in sorted(dvv.items()):
        if ms != first_ms:
            continue
        k = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
        ax.plot(ds.times, ds["median"] * k, lw=0.8, label=f"{ptype} {comp}")
    ax.axhline(0, color=tok("ink"), lw=0.5)
    ax.set_ylabel("dv/v (%)")
    ax.set_title(f"{res.lineage_names[2]}, moving stack {first_ms[0]}", loc="left", fontsize=9)
    ax.legend(fontsize=7, ncol=6)
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 5 · A second paper: Lecocq et al. (2014), UnderVolc

Lecocq, T., Caudron, C. and Brenguier, F. (2014). MSNoise, a Python package
for monitoring seismic velocity changes using ambient seismic noise.
*Seismological Research Letters*, 85(3), 715–726,
[doi:10.1785/0220130073](https://doi.org/10.1785/0220130073).

The same calls on another paper: the network dv/v of UnderVolc (Piton de la
Fournaise, ZZ pairs), its `dvv` level only (4 MB). Median over the pairs for
each moving stack, the 5–95 % range of the pairs for the longest one, and
the number of pairs per day. The paper's result: an increase from late 2009
to mid 2010, a decrease in the weeks before the October 2010 eruption, then
a recovery (about 0.3 % peak to peak).
"""

# %%
import matplotlib.dates as mdates
import pandas as pd

local2 = os.environ.get("MSNOISE_NB_PROJECT2")   # a second project folder, offline
if local2:
    uv = MSNoiseProject.from_project_dir(local2)
else:
    uv = MRP().get_paper("2014_Lecocq_MSNoiseUndervolc").get_project("dvv")
dvv = uv.list("mwcs_dtt_dvv")[0].get_dvv(pair_type="CC", components="ZZ")
keys = sorted(dvv, key=lambda k: pd.Timedelta(k[-1][0]))
colors = plt.cm.viridis(np.linspace(0.1, 0.85, len(keys)))
fig, ax = plt.subplots(2, 1, figsize=(12, 6), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
for key, c in zip(keys, colors):
    ds = dvv[key]
    k = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
    ax[0].plot(ds.times, ds["median"] * k, color=c, lw=1, label=key[-1][0])
    ax[1].plot(ds.times, ds["n_pairs"], color=c, lw=0.8)
ds = dvv[keys[-1]]
k = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
if "q05" in ds and "q95" in ds:
    ax[0].fill_between(ds.times, ds["q05"] * k, ds["q95"] * k, color=colors[-1], alpha=0.15)
ax[0].axhline(0, color=tok("ink"), lw=0.5)
ax[0].set(ylabel="dv/v (%)", title="UnderVolc, network dv/v (MWCS)")
ax[0].legend(title="moving stack", ncol=len(keys), fontsize=8)
ax[1].set(ylabel="pairs")
ax[1].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
MSNoise 1.6.5 and 2.0 give the same UnderVolc curve (stretching: correlation
0.96–1.00; MWCS 0.95–0.97 for 5- and 10-day stacks;
[comparison](../comparison.rst)). More: the dv/v of each pair
([per-pair dv/v](nb_dvv_pairs.ipynb)) and the `MSNoiseResult` methods
(`get_ccf_raw`, `get_dvv_pairs`, `get_mwcs`, `export_dvv`) in
[the results page](../results.html).
"""
