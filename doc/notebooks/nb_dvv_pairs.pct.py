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
# Per-pair dv/v: select, group, compare

The `*_dvv` steps write the network curve **and** the dv/v of every pair. This
notebook works with the pairs: one pair, a close pair against a distant one,
removing the seasonal signal pair by pair, and virtual sources (all the pairs of
one station).

Data: the recommended run of Taira & Brenguier (2016), Lassen Volcanic Center,
from the MSNoise Reproducible Papers registry: 4 stations (6 pairs, 3–9 km),
2012–2016, three bands, MWCS, stretching and WCT, 5-day and 30-day stacks. The
dv/v level is 2.5 MB ([doi:10.5281/zenodo.25124027](https://doi.org/10.5281/zenodo.25124027)).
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
import pandas as pd

from msnoise.project import MSNoiseProject

local = os.environ.get("MSNOISE_NB_PROJECT")      # a project folder, to test offline
if local:
    project = MSNoiseProject.from_project_dir(local)
else:
    from msnoise.papers import MRP
    project = MRP().get_paper("2016_Taira_Lassen").get_project("dvv")

BANDS = {"filter_1": "0.1–0.9 Hz", "filter_2": "0.5–0.9 Hz", "filter_3": "0.3–0.7 Hz"}


def result(method, band):
    """The dv/v result of one method (mwcs_dtt_dvv, stretching_dvv,
    wavelet_dtt_dvv) and one band (filter_1/2/3)."""
    return next(r for r in project.list(method) if band in r.lineage_names)


r = result("stretching_dvv", "filter_2")
pairs = r.get_dvv_pairs("CC", "ZZ", ("5D", "1D"))
print(pairs)

# %% [markdown]
r"""
## 1 · One pair

`get_dvv_pair` takes the two stations in any order and form (`STA`,
`NET.STA`, `NET.STA.LOC`) and returns a `times` Dataset with `dvv` and its
error `err`. Here the closest pair, LDH–LME (3 km), 0.5–0.9 Hz, 30-day
stacks, for the three methods. The axis is clipped at ±0.4 %: MWCS has an
excursion of −3 % on this pair in April 2013 (and at the very start), the kind
of outlier a single pair shows and the network median hides; stretching and
WCT do not have it.
"""

# %%
fig, ax = plt.subplots(figsize=(11, 3.8))
for method, color in (("mwcs_dtt_dvv", "C0"), ("stretching_dvv", "C1"), ("wavelet_dtt_dvv", "C2")):
    s = result(method, "filter_2").get_dvv_pair("LDH:LME", "ZZ", ("30D", "1D"))
    t = pd.to_datetime(s["times"].values)
    ax.plot(t, s["dvv"], color=color, lw=0.8, label=method.split("_")[0])
    ax.fill_between(t, s["dvv"] - s["err"], s["dvv"] + s["err"], color=color, alpha=0.2, lw=0)
ax.set_ylim(-0.4, 0.4)
ax.axvline(pd.Timestamp("2014-08-24"), color=tok("ink"), ls="--", lw=0.8)
ax.text(pd.Timestamp("2014-08-24"), 0.38, " South Napa M6.0", va="top", fontsize=8)
ax.set(ylabel="dv/v (%)", title="LDH–LME, 0.5–0.9 Hz, 30-day stacks (± error)")
ax.legend(fontsize=8, ncol=3, loc="lower left")
plt.show()

# %% [markdown]
r"""
## 2 · The pairs at a glance

Distance, days with a value, and the median error of each pair.
"""

# %%
rows = []
for p in pairs["pair"].values:
    s = pairs.sel(pair=p)
    rows.append({"pair": str(p), "distance (km)": round(r.get_distance(str(p)), 1),
                 "days": int(s["dvv"].count()), "median error (%)": float(s["err"].median())})
table = pd.DataFrame(rows).sort_values("distance (km)").reset_index(drop=True)
table

# %% [markdown]
r"""
## 3 · A close pair and a distant pair

LDH–LME (3 km) and LEL–LME (9.4 km), 0.3–0.7 Hz, 30-day stacks. Both follow
the seasonal cycle; their difference shows what one pair sees that the other
does not.
"""

# %%
r3 = result("stretching_dvv", "filter_3")
near = r3.get_dvv_pair("LDH:LME", "ZZ", ("30D", "1D"))["dvv"].to_series()
far = r3.get_dvv_pair("LEL:LME", "ZZ", ("30D", "1D"))["dvv"].to_series()
fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 5), sharex=True)
a1.plot(near, label="LDH–LME, 3 km")
a1.plot(far, label="LEL–LME, 9.4 km")
a1.set(ylabel="dv/v (%)", title="0.3–0.7 Hz, 30-day stacks")
a1.legend()
a2.plot(near - far, color=tok("ink"), lw=0.8)
a2.axhline(0, color=tok("faint"), lw=0.8)
a2.set(ylabel="near − far (%)")
plt.show()

# %% [markdown]
r"""
## 4 · Removing the seasonal signal, pair by pair

For each pair, `robust_trend` (:mod:`msnoise.core.tsa`) fits a trend and an
annual sine,
$dv/v(t) = a + b\,t + c \cos(2\pi t / 1\,\mathrm{yr}) + d \sin(2\pi t / 1\,\mathrm{yr})$,
Under the hood:

- **The fit** is linear in $a, b, c, d$. Least squares minimises
  $\sum r_i^2$ (residuals $r_i$); a few bad days then pull the whole fit.
  The Huber estimator minimises $\sum \rho(r_i/\sigma)$ with $\rho(u) =
  u^2/2$ for $|u| \le 1.345$ and linear beyond: small residuals count as in
  least squares, large ones only linearly. It is solved by iteratively
  reweighted least squares (weight 1 inside, $1.345/|u|$ outside), with the
  scale $\sigma$ from the median absolute residual.
- **The interval of the trend.** Consecutive values of a 30-day moving
  stack share 29 days of data: the residuals are strongly autocorrelated,
  and the usual formula, which assumes independent residuals, gives an
  interval several times too narrow. The variance is computed instead with a
  sandwich estimator and a Newey–West long-run variance of the residual
  terms: their autocovariances up to a lag chosen from the data (Andrews
  1991), down-weighted linearly with the lag.
- **Amplitude and phase**: $c \cos\omega t + d \sin\omega t =
  A \cos(\omega t - \varphi)$ with $A = \sqrt{c^2+d^2}$ and $\varphi =
  \arctan2(d, c)$: the peak comes $\varphi / 2\pi$ of a year after the first
  sample of the fit (a 30-day stack, labelled at the end of its window,
  peaks about 15 days after the dv/v itself).

The residual is what the model leaves.
"""

# %%
from msnoise.core.tsa import robust_trend

p30 = r3.get_dvv_pairs("CC", "ZZ", ("30D", "1D"))
resid, rows = {}, []
for p in p30["pair"].values:
    s = p30["dvv"].sel(pair=p).to_series()
    fit = robust_trend(s, harmonics=("365.25D",))
    resid[str(p)] = fit["fit"]["resid"]
    co = fit["coef"]["estimate"]
    c, d = co["cos 365.25D"], co["sin 365.25D"]
    peak = (np.degrees(np.arctan2(d, c)) % 360) / 360 * 365.25     # days after the first sample
    lo, hi = (x * 365.25 for x in fit["ci95"])
    rows.append({"pair": str(p), "distance (km)": round(r3.get_distance(str(p)), 1),
                 "trend (%/yr)": round(fit["slope_per_day"] * 365.25, 3),
                 "trend 95 %": f"{lo:.3f} to {hi:.3f}",
                 "annual amplitude (%)": round(float(np.hypot(c, d)), 3),
                 "annual p": float(f"{fit['harmonics'].loc['365.25D', 'p']:.2g}"),
                 "peak (day of record year)": int(peak)})
pd.DataFrame(rows).sort_values("distance (km)")

# %%
resid = pd.DataFrame(resid)
raw = p30["dvv"].to_pandas().T
fig, (a1, a2) = plt.subplots(2, 1, figsize=(11, 5.5), sharex=True, sharey=True)
a1.plot(raw, color=tok("faint"), lw=0.6)
a1.plot(raw.median(axis=1), color=tok("ink"), lw=1.5)
a1.set(ylabel="dv/v (%)", title="0.3–0.7 Hz, 30-day stacks: pairs (grey) and median (black)")
a2.plot(resid, color=tok("faint"), lw=0.6)
a2.plot(resid.median(axis=1), color="C3", lw=1.5)
a2.set(ylabel="residual (%)", title="after removing a robust trend and an annual sine per pair")
for ax in (a1, a2):
    ax.axvline(pd.Timestamp("2014-08-24"), color=tok("ink"), ls="--", lw=0.8)
plt.show()

# %% [markdown]
r"""
## 5 · Virtual sources

`get_dvv_pairs(..., stations="LRR")` keeps the pairs of one station.
`plot_virtual_sources` draws one panel per station: a change that every pair
of one station shows, and the other pairs do not, points to that station (its
instrument, its site) rather than to the medium between the stations.
"""

# %%
from msnoise.plots.virtual_source import plot_virtual_source, plot_virtual_sources

plot_virtual_sources(r, "ZZ", ("30D", "1D"))


# %% [markdown]
r"""
A change in mid-2013 stands out on some panels. The step of each pair (mean of
August–September 2013 minus April–May 2013), and its median over the pairs of
each station, show which pairs carry it:
"""

# %%
p30b = r.get_dvv_pairs("CC", "ZZ", ("30D", "1D"))["dvv"].to_pandas().T
step = p30b["2013-08-01":"2013-09-30"].mean() - p30b["2013-04-01":"2013-05-31"].mean()
stations = sorted({s.split(".")[1] for p in step.index for s in p.split(":")})
print("step per pair (%):")
print(step.round(3).sort_values().to_string())
print("\nmedian step of each station's pairs (%):")
print(pd.Series({st: step[[p for p in step.index if f".{st}." in p]].median()
                 for st in stations}).round(3).to_string())

# %% [markdown]
r"""
Here the three pairs with LRR drop by 0.07–0.13 % and LDH–LEL by 0.17 %,
while the two pairs with LME but not LRR do not drop: the change is not
shared by all pairs, so it is not a change of the whole medium. The map shows
LRR's pairs coloured by their mean dv/v after the step, the curves each pair
against time.
"""

# %%
plot_virtual_source(r, "LRR", "ZZ", ("30D", "1D"), period=("2013-08-01", "2013-12-31"))


# %% [markdown]
r"""
The network median with and without the pairs of one station. Without LRR the
step is still there (LDH–LEL carries it); without LME it is larger: the pairs
that do not drop are those with LME. Either the paths away from LME changed,
or LME itself changed in the other direction. The station metadata and the
waveforms decide, not the dv/v alone.
"""

# %%
p5 = r.get_dvv_pairs("CC", "ZZ", ("30D", "1D"))
t5 = pd.to_datetime(p5["times"].values)
fig, ax = plt.subplots(figsize=(11, 3.5))
ax.plot(t5, p5["dvv"].median("pair"), color=tok("ink"), lw=1.5, label="all 6 pairs")
for st, color in (("LRR", "C3"), ("LME", "C0")):
    keep = [str(p) for p in p5["pair"].values if f".{st}." not in str(p)]
    ax.plot(t5, p5["dvv"].sel(pair=keep).median("pair"), color=color, lw=0.9,
            label=f"without {st} ({len(keep)} pairs)")
ax.axvline(pd.Timestamp("2014-08-24"), color=tok("ink"), ls="--", lw=0.8)
ax.set(ylabel="dv/v (%)", title="0.5–0.9 Hz, 30-day stacks, median of the pairs")
ax.legend()
plt.show()

# %% [markdown]
r"""
## Reading the pairs

- Single pairs scatter much more than the network curve: a step of 0.1 % can
  have either sign on individual pairs at 30-day stacks. Read the network
  median (or a weighted mean with `1/err²`) for small changes, the pairs to
  find where a change comes from.
- A change on the pairs of one station only, absent elsewhere, is a station
  (or local) effect first: compare the station medians before interpreting.
- The CCFs of one station sorted by distance (a virtual-source gather):
  `msnoise cc plot distance --virtual-source LRR`.

API: `get_dvv_pair`,
`get_dvv_pairs` (`pairs=`, `stations=`),
`msnoise.results.select_pairs`, `msnoise.plots.virtual_source`.
"""
