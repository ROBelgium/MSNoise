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
# Reproducible paper: Lecocq et al. (2014), UnderVolc

Lecocq, T., Caudron, C. and Brenguier, F. (2014). MSNoise, a Python package
for monitoring seismic velocity changes using ambient seismic noise.
*Seismological Research Letters*, 85(3), 715–726,
[doi:10.1785/0220130073](https://doi.org/10.1785/0220130073).

The dv/v of the UnderVolc network (Piton de la Fournaise, YA, ZZ pairs) was
recomputed with MSNoise 2.0 and published in the MSNoise Reproducible Papers
registry (MRP). This notebook downloads its `dvv` level (4 MB, cached) and
plots the network dv/v for every moving stack. The stacks behind it (7.8 GB)
are the `stack` level; reading a stack level is shown on a smaller paper in
[Reading results](nb_mrp_analysis.ipynb).
"""

# %%
import os

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np

from msnoise.project import MSNoiseProject

local = os.environ.get("MSNOISE_NB_PROJECT")     # a project folder, to test offline
if local:
    project = MSNoiseProject.from_project_dir(local)
else:
    from msnoise.papers import MRP
    paper = MRP().get_paper("2014_Lecocq_MSNoiseUndervolc")
    paper.info()
    project = paper.get_project("dvv")
res = project.list("mwcs_dtt_dvv")[0]
dvv = res.get_dvv(pair_type="CC", components="ZZ")
print("/".join(res.lineage_names))
print("moving stacks:", [k[-1] for k in sorted(dvv)])

# %% [markdown]
r"""
## Network dv/v

Median over the station pairs, for each moving stack, with the 5–95 %
range of the pairs for the longest one. The paper's result: an increase of
dv/v from late 2009 to mid 2010, a decrease in the weeks before the
October 2010 eruption, then a recovery (about 0.3 % peak to peak).
"""

# %%
import pandas as pd
keys = sorted(dvv, key=lambda k: pd.Timedelta(k[-1][0]))
colors = plt.cm.viridis(np.linspace(0.1, 0.85, len(keys)))
fig, ax = plt.subplots(2, 1, figsize=(12, 7), sharex=True, gridspec_kw=dict(height_ratios=[3, 1]))
for key, c in zip(keys, colors):
    ds = dvv[key]
    k = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
    ax[0].plot(ds.times, ds["median"] * k, color=c, lw=1, label=f"{key[-1][0]}")
    ax[1].plot(ds.times, ds["n_pairs"], color=c, lw=0.8)
ds = dvv[keys[-1]]
k = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
if "q05" in ds and "q95" in ds:
    ax[0].fill_between(ds.times, ds["q05"] * k, ds["q95"] * k, color=colors[-1], alpha=0.15)
ax[0].axhline(0, color="k", lw=0.5)
ax[0].set(ylabel="dv/v (%)", title="UnderVolc, network dv/v (MWCS), MSNoise 2.0")
ax[0].legend(title="moving stack", ncol=len(keys), fontsize=8)
ax[1].set(ylabel="pairs")
ax[1].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m"))
fig.tight_layout(); plt.show()

# %% [markdown]
r"""
The same data run with MSNoise 1.6.5 and 2.0 give the same curve (stretching:
correlation 0.96–1.00 between versions; MWCS 0.95–0.97 for 5- and 10-day
stacks); see [the comparison page](../comparison.rst).
"""
