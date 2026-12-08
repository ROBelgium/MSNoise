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
Piton de la Fournaise, at the `stack` (0.24 GB) and `dvv` (1 MB) levels.
"""

# %%
import os

import matplotlib.pyplot as plt
import numpy as np

from msnoise.project import MSNoiseProject

local = os.environ.get("MSNOISE_NB_PROJECT")     # a project folder, to test offline
if local:
    project = MSNoiseProject.from_project_dir(local)
else:
    from msnoise.papers import MRP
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

`get_ref()` returns one reference per (pair, component); here all
station pairs of the first filter, each normalised to its maximum.
"""

# %%
ref_result = project.list("refstack")[0]
refs = ref_result.get_ref()
keys = sorted(k for k in refs if k[0].split(":")[0] != k[0].split(":")[1])   # no autocorrelations
fig, ax = plt.subplots(figsize=(10, max(3, 0.35 * len(keys))))
for i, k in enumerate(keys):
    da = refs[k]
    ax.plot(da.taxis, da / np.abs(da).max() + i, lw=0.6, color="0.2")
ax.set_yticks(range(len(keys)), [f"{k[0]} {k[1]}" for k in keys], fontsize=7)
ax.set(xlabel="lag (s)", xlim=(-60, 60), title="/".join(ref_result.lineage_names))
fig.tight_layout(); plt.show()

# %% [markdown]
r"""
## 3 · Moving stacks of one pair

`get_ccf()` returns a dictionary {(pair, component, moving stack): CCFs}, each
an array (time × lag).
"""

# %%
stack_result = project.list("stack")[0]
ccfs = stack_result.get_ccf()
key = next(k for k in sorted(ccfs) if k[0].split(":")[0] != k[0].split(":")[1])
da = ccfs[key]
X = da.values / np.nanmax(np.abs(da.values), axis=1, keepdims=True)
fig, ax = plt.subplots(figsize=(10, 4))
ax.pcolormesh(da.taxis, da.times, X, cmap="RdBu_r", vmin=-1, vmax=1, shading="auto")
ax.set(xlim=(-60, 60), xlabel="lag (s)", title=f"{key[0]} {key[1]}, moving stack {key[2]}")
fig.tight_layout(); plt.show()

# %% [markdown]
r"""
## 4 · dv/v

`get_dvv()` returns the network dv/v, {(pair type, component, moving stack):
Dataset} with the mean, median, weighted mean, their errors and the number
of pairs per day.
"""

# %%
dvv_results = project.list("mwcs_dtt_dvv")
fig, ax = plt.subplots(figsize=(11, 4))
for res in dvv_results:
    for (ptype, comp, ms), ds in sorted(res.get_dvv(pair_type="CC").items()):
        k = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
        lab = f"{res.lineage_names[2]} {comp} {ms[0]}"
        ax.plot(ds.times, ds["median"] * k, lw=0.8, label=lab)
ax.axhline(0, color="k", lw=0.5)
ax.set(ylabel="dv/v (%)", title="network dv/v (median over pairs), MWCS")
ax.legend(fontsize=7, ncol=2); fig.tight_layout(); plt.show()

# %% [markdown]
r"""
More: the reproducible paper of Lecocq et al. (2014)
([this notebook](nb_mrp_2014_lecocq.ipynb)); the `MSNoiseResult` methods
(`get_ccf_raw`, `get_dvv_pairs`, `get_mwcs`, `export_dvv`) in
[the results page](../results.rst).
"""
