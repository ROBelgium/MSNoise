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
# Case study: clustering correlation functions, Ridgecrest 2019

Hierarchical clustering groups correlation functions (CCFs) by shape,
without a reference period (Yates et al., 2023,
https://doi.org/10.1093/gji/ggac469). Here it is applied to the 30-minute
window CCFs of one station pair across the 2019 Ridgecrest sequence
(M6.4 on July 4, M7.1 on July 6).

- **Data:** CI.JRC2 and CI.TOW2 (20 km apart), vertical, 2019-06-20 → 07-20,
  SCEDC records (from the documentation data, see below).
- **MSNoise:** preprocessing and cross-correlation only, with
  ``keep_all = Y`` (the CCF of every 30-minute window is kept), 0.5–2 Hz.
- **Clustering:** each window CCF (lags ±30 s) normalised to unit length;
  Ward linkage on Euclidean distances (``scipy.cluster.hierarchy``).

The question: is the change of the CCFs after the earthquakes a change of
the medium, or of the noise sources?
"""

# %%
import os
import tempfile
import warnings

import numpy as np
import pandas as pd
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
from scipy.cluster.hierarchy import dendrogram, fcluster, linkage

from msnoise.project import MSNoiseProject

warnings.simplefilter("ignore")
work = os.environ.get("MSNOISE_NB_WORK", os.path.join(tempfile.gettempdir(), "msnoise_nb_clustering"))
START, END = "2019-06-20", "2019-07-20"
from msnoise.demo.data import RIDGECREST, fetch_ridgecrest

STATIONS = RIDGECREST
EVENTS = {"M6.4": "2019-07-04 17:33", "M7.1": "2019-07-06 03:19"}

# %% [markdown]
r"""
## 1 · Download the data (cached)
"""

# %% [markdown]
r"""
<div class="alert alert-info">

**Data in this notebook**

**Shortcut for this documentation.** `fetch_ridgecrest` takes these days from the documentation data (`msnoise.demo.data.fetch_doc_data`: a release of `ROBelgium/msnoise-testdata`, sha256-checked, copied from SCEDC), not from the data centre: the pages build quickly, always from the same records. Other days, stations or channels come from SCEDC (`source="fdsn"` always does).

**With your own data.** Point MSNoise at your archive (`msnoise datasource set local --uri /path/to/SDS --structure SDS`) or at a data centre (`--uri fdsn://https://…`, FDSN or EIDA), then download the waveforms in bulk (`msnoise utils download`) or let the steps stream them: [Getting started](../getting_started.html), [Bulk waveform download](../workflow_000/002c_fdsn_download.html).

</div>
"""

# %%
from obspy import UTCDateTime

sds = fetch_ridgecrest(START, END)   # documentation data (SCEDC records), cached
print("archive:", sds)

# %% [markdown]
r"""
## 2 · Preprocessing and cross-correlation
"""

# %%
p = MSNoiseProject.create(os.path.join(work, "project"), sds, stations=STATIONS, overwrite=True,
                   startdate=START, enddate=END,
                   config={"preprocess.preprocess_components": "Z",
                           "preprocess.remove_response": "N",
                           "cc.components_to_compute": "ZZ",
                           "cc.keep_all": "Y",
                           "filter.freqmin": 0.5, "filter.freqmax": 2.0,
                           "filter.CC": "Y", "filter.AC": "N"})
p.run("cc preprocess")
p.run("cc compute-cc")

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

os.chdir(p.project_dir)
db = connect()
res = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1)
raw = res.get_ccf_raw(components="ZZ", kind="all")
pair = sorted({k[0] for k in raw})[0]
das = [raw[k] for k in sorted(raw) if k[0] == pair]
times = pd.DatetimeIndex(np.concatenate([d.times.values for d in das]))
taxis = das[0].taxis.values
X = np.vstack([d.values for d in das]).astype(float)
print(pair, X.shape, "windows × lags")

# %% [markdown]
r"""
## 3 · Hierarchical clustering
"""

# %%
lags = np.abs(taxis) <= 30
Y = X[:, lags]
ok = np.isfinite(Y).all(1) & (np.abs(Y).sum(1) > 0)
ok &= times < pd.Timestamp(END) + pd.Timedelta("1D")
Y, times = Y[ok], times[ok]
Y = Y / np.linalg.norm(Y, axis=1, keepdims=True)
Z = linkage(Y, "ward")
for k in (2, 3, 4, 5):
    print(k, "clusters, sizes:", np.bincount(fcluster(Z, k, "maxclust"))[1:])

# %%
K = 4
labels = fcluster(Z, K, "maxclust")
# number the clusters by the median time of their windows
mid = {c: np.median(times[labels == c].asi8) for c in range(1, K + 1)}
order = {c: i + 1 for i, c in enumerate(sorted(mid, key=mid.get))}
labels = np.array([order[c] for c in labels])
colors = plt.cm.tab10(np.arange(10))

fig, ax = plt.subplots(figsize=(10, 3))
dendrogram(Z, ax=ax, no_labels=True, truncate_mode="lastp", p=30,
           color_threshold=0, above_threshold_color=tok("muted"))
ax.axhline((Z[-K, 2] + Z[-K + 1, 2]) / 2, color=tok("alert"), ls="--", lw=1)
ax.set_ylabel("Ward distance")
ax.set_title(f"{pair}: {len(Y)} window CCFs, cut at {K} clusters")
plt.show()

# %% [markdown]
r"""
## 4 · When does each cluster occur?
"""

# %%
day = times.floor("D")
counts = pd.crosstab(day, labels)
fig, ax = plt.subplots(figsize=(10, 3.5))
bottom = np.zeros(len(counts))
for c in counts.columns:
    ax.bar(counts.index, counts[c], bottom=bottom, color=colors[c - 1], width=0.8, label=f"cluster {c}")
    bottom += counts[c].values
for i, (name, t) in enumerate(EVENTS.items()):
    ax.axvline(pd.Timestamp(t), color=tok("ink"), ls=":")
    ax.text(pd.Timestamp(t), bottom.max() * (1.02 + 0.08 * i), name, ha="center", fontsize=8)
ax.set_ylabel("30-min windows per day")
ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))
ax.legend(loc="lower left", ncol=K)
plt.show()

# %%
fig, ax = plt.subplots(figsize=(10, 4))
for c in range(1, K + 1):
    s = Y[labels == c].mean(0)
    ax.plot(taxis[lags], s / np.abs(s).max() + 2.2 * (c - 1), color=colors[c - 1])
    ax.text(-29, 2.2 * (c - 1) + 0.6, f"cluster {c}: {np.sum(labels == c)} windows", fontsize=8)
ax.set_xlabel("lag (s)")
ax.set_yticks([])
ax.set_title("Mean CCF of each cluster")
plt.show()

# %% [markdown]
r"""
## 5 · Stacking one cluster only

The reference is the mean of the pre-event cluster before the M6.4 (so the
pre-event days are partly compared with themselves). The daily stack of all
windows loses its match with it after the M7.1; the daily stack of the
windows of the pre-event cluster keeps part of it.
"""

# %%
c0 = pd.Series(labels[times < EVENTS["M6.4"]]).mode()[0]   # the pre-event cluster
ref = Y[(labels == c0) & (times < EVENTS["M6.4"])].mean(0)
rows = []
for d in day.unique():
    allw = day == d
    sel = allw & (labels == c0)
    rows.append((d, np.corrcoef(Y[allw].mean(0), ref)[0, 1],
                 np.corrcoef(Y[sel].mean(0), ref)[0, 1] if sel.sum() >= 3 else np.nan, sel.sum()))
r = pd.DataFrame(rows, columns=["day", "all windows", f"cluster {c0} only", "n"]).set_index("day")
fig, ax = plt.subplots(figsize=(10, 3))
for col in ("all windows", f"cluster {c0} only"):
    ax.plot(r.index, r[col], marker="o", label=col)
for t in EVENTS.values():
    ax.axvline(pd.Timestamp(t), color=tok("ink"), ls=":")
ax.set_ylabel("correlation with reference")
ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))
ax.legend()
plt.show()

# %% [markdown]
r"""
## Reading the result

- Cluster 1 holds about two thirds of the windows before the M6.4: the
  ambient noise. Cluster 2 is present before (about a third of the windows)
  and takes over after the M6.4.
- Clusters 3 and 4 appear only after the M7.1. Their mean CCFs have
  arrivals that are not in the noise CCF (near +15 to +17 s): aftershocks
  along the rupture become a dominant, localised source.
- 4 to 15 windows a day still belong to the noise cluster after the M7.1.
  Their stack keeps part of the match with the pre-event reference (0.1–0.3,
  0.75–0.85 before), where the stack of all windows loses it.
- The change of the daily CCFs after the earthquakes is mainly a change of
  source. A dv/v measured across the event with a pre-event reference
  compares two different wavefields; MSNoise returns NaN for most of these
  days (see [the comparison with 1.x](../comparison.rst)).

## Try it

- Change ``K``: the noise cluster stays, the aftershock windows split.
- Restrict ``lags`` to the coda (|lag| > 20 s), or use ``"average"`` linkage
  on ``1 − correlation``.
- Add a station (CI.CLC, CI.WRC2 or CI.SLA).
"""
