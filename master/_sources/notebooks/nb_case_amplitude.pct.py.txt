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
# Amplitude: RSAM, DSAR, SARA and noise classes at Ridgecrest 2019

The `amplitude` step (:mod:`msnoise.s22_amplitude_compute`) on CI.JRC2 and
CI.TOW2 (BHZ, 40 Hz), June 25 – July 15, 2019, across the M6.4 of July 4 and
the M7.1 of July 6:

1. RSAM and SSAM: the band envelopes, 10-min means;
2. DSAR: the ratio of two bands at one station;
3. SARA: the ratio of one band at two stations;
4. the noise classes of Groos & Ritter (2009) per window and per day;
5. the same windows classified as in the SKIENCE 2025 notebook
   ("03 - Noise statistics - i95 and friends"), and where the two differ.

The amplitude step reads the raw data (40 Hz here): no preprocessing, no
cross-correlation. Recipe: :ref:`recipe_volcano_amplitude`.
"""

# %%
import os
import tempfile

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from msnoise.core.amplitude import CLASS_NAMES
from msnoise.demo.data import RIDGECREST, fetch_ridgecrest
from msnoise.project import MSNoiseProject
from msnoise.results import MSNoiseResult

plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
work = os.environ.get("MSNOISE_NB_WORK", os.path.join(tempfile.gettempdir(), "msnoise_nb_ridgecrest"))
START, END = "2019-06-25", "2019-07-15"
EVENTS = {"M6.4": "2019-07-04 17:33", "M7.1": "2019-07-06 03:19"}
A, B = "CI.JRC2..BHZ", "CI.TOW2..BHZ"
sds = fetch_ridgecrest(START, END)   # SCEDC, cached after the first run

p = MSNoiseProject.create(os.path.join(work, "amplitude"), sds, stations=RIDGECREST,
                          overwrite=True, startdate=START, enddate=END)
# the amplitude step is opt-in: one set for the defaults (600-s windows),
# a second one with 60-s windows as in the SKIENCE notebook
for n, window in ((1, 600), (2, 60)):
    p.run("config", "create-set", "amplitude")
    p.config_set(f"amplitude.{n}.amp_envelope_bands", "[(1.0, 5.0), (4.5, 8.0), (8.0, 16.0)]")
    p.config_set(f"amplitude.{n}.amp_stats_bands", "[(1.0, 18.0)]")   # 40 Hz data
    p.config_set(f"amplitude.{n}.amp_stats_window", str(window))
p.config_set("amplitude.2.amp_compute_envelope", "N")
for n in (1, 2):
    p.run("utils", "create-jobs", "amplitude", "--set-number", str(n),
          "--date-range", START, END)
p.run("stats", "compute-amplitude")
os.chdir(p.project_dir)
r = MSNoiseResult.from_ids(p.db, amplitude=1)
r60 = MSNoiseResult.from_ids(p.db, amplitude=2)


def shade(ax):
    for t in EVENTS.values():
        ax.axvline(pd.Timestamp(t), color="tab:red", lw=0.8, alpha=0.7)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))


# %% [markdown]
r"""
## 1 · RSAM and SSAM

The envelope of each band, averaged over 10 minutes (``get_ssam``; one band:
``get_rsam``). The aftershocks raise all bands; their decay over the
following days follows the aftershock rate.
"""

# %%
ssam = r.get_ssam(A, window="10min")
fig, ax = plt.subplots(figsize=(11, 3.5))
for b in ssam.band.values:
    ax.semilogy(ssam.times, ssam.sel(band=b), lw=0.7, label=f"{b} Hz")
shade(ax)
ax.set(ylabel=f"RSAM, 10 min [{ssam.attrs.get('units', 'counts')}]", title=A)
ax.legend(fontsize=8); fig.tight_layout(); plt.show()

# %% [markdown]
r"""
## 2 · DSAR

Low band (4.5–8 Hz) over high band (8–16 Hz), 10-min windows, then daily
medians, as Caudron et al. (2019). They use displacement
(``amp_envelope_integrate = Y`` with the response removed); here the ratio
is on counts of velocity, enough to compare days. A change of DSAR is a
change of the spectral content between the two bands (source or path).
"""

# %%
dsar = r.get_dsar(A, "4.5-8", "8-16")
daily = dsar.resample(times="1D").median()
fig, ax = plt.subplots(figsize=(11, 3.2))
ax.plot(dsar.times, dsar, lw=0.4, color="0.6", label="10 min")
ax.plot(daily.times + pd.Timedelta("12h"), daily, "o-", color="k", label="daily median")
shade(ax)
ax.set(ylabel="DSAR (4.5–8 / 8–16 Hz)", title=A)
ax.legend(fontsize=8); fig.tight_layout(); plt.show()

# %% [markdown]
r"""
## 3 · SARA

The 8–16 Hz envelope of JRC2 over that of TOW2, 10-min means, each divided by
its median over the period (``normalise="median"``: removes constant site and
instrument differences; it is not the coda-calibrated site amplification of
Taisne et al. 2011). A source that moves towards one station changes the
ratio; a steady source keeps it constant.
"""

# %%
sara = r.get_sara_ratio(A, B, "8-16", window="10min")
fig, ax = plt.subplots(figsize=(11, 3.2))
ax.semilogy(sara.times, sara, lw=0.6, color="k")
ax.axhline(1, color="0.5", ls="--", lw=0.8)
shade(ax)
ax.set(ylabel="SARA JRC2 / TOW2, 8–16 Hz")
fig.tight_layout(); plt.show()

# %% [markdown]
r"""
## 4 · Noise classes

Each 600-s window of the 1–18 Hz band gets a class from the decision tree of
Groos & Ritter (2009, Table 5). Ambient noise gives Gaussian or nearly
Gaussian windows (NC1, NC2); transients such as aftershocks give positive
kurtosis (NC3, NC4) or asymmetric windows (NC6).
``msnoise stats plot-amplitude CI.JRC2..BHZ`` draws the same panels.
"""

# %%
from msnoise.plots.amplitude import main as plot_amplitude   # noqa: E402

fig = plot_amplitude(A, plot_type="all", window="10min")
for ax in fig.axes:
    for t in EVENTS.values():
        ax.axvline(pd.Timestamp(t), color="tab:red", lw=0.8, alpha=0.7)
plt.show()
frac = r.get_noise_class_counts(A)
frac.columns = [c.split()[0] for c in frac.columns]     # NC1, NC2, …
frac.round(2)

# %% [markdown]
r"""
## 5 · Comparison with the SKIENCE 2025 notebook

The SKIENCE notebook "03 - Noise statistics - i95 and friends" computes the
same percentile intervals on 60-s windows and classifies them with a shorter
tree: NC1 on σ2, σ3 and the peak factor only, NC2–NC5 on the peak factor
alone, NC6 last. MSNoise follows Table 5 of the paper: NC1 also needs P84STD
and tight symmetry (no peak-factor test), NC2–NC5 need a symmetric window,
and every asymmetric window is NC6. The intervals are the same (the 60-s
windows of `amplitude_2`); only the decision trees differ.
"""


# %%
def skience_class(s):
    """The decision tree of the SKIENCE notebook, on one window."""
    pf = s["pf"]
    if abs(s["sigma2"] - 2) <= 0.05 and abs(s["sigma3"] - 3) <= 0.15 and abs(pf - 1.5) <= 0.1:
        return 1
    if abs(pf - 1.5) <= 0.1:
        return 2
    if 1.5 < pf <= 2:
        return 3
    if pf > 2:
        return 4
    if pf < 1.4:
        return 5
    if abs(1 - s["SI68"]) > 0.03 or abs(1 - s["SI95"]) > 0.047:
        return 6
    return 0


st60 = r60.get_amplitude_stats(A).isel(band=0)
df = st60[["sigma2", "sigma3", "pf", "SI68", "SI95"]].to_dataframe().dropna()
df["msnoise"] = st60["noise_class"].to_series().loc[df.index]
df["skience"] = [skience_class(row) for _, row in df.iterrows()]
name = {k: v.split()[0] for k, v in CLASS_NAMES.items()}
tab = pd.crosstab(df["msnoise"].map(name), df["skience"].map(name),
                  rownames=["MSNoise (Table 5)"], colnames=["SKIENCE notebook"])
print(f"{len(df)} windows of 60 s; same class: {(df.msnoise == df.skience).mean():.0%}")
tab

# %% [markdown]
r"""
Where they differ:

- **Asymmetric windows**: the SKIENCE tree reaches NC6 only when no
  peak-factor class matched, which almost never happens (the peak-factor
  ranges cover everything but 1.4–1.6 without NC2); asymmetric windows are
  then NC2–NC5. Table 5 tests symmetry in every class: they are NC6.
- **NC1**: Table 5 also asks P84STD = 1 ± 0.01 and SI68, SI95 within
  ± 0.015, and no peak-factor test; some SKIENCE NC1 windows are NC2 here.
- **Short windows**: the thresholds were derived on 4-h windows at 100 Hz
  (1.44 M samples); 60 s at 40 Hz is 2 400 samples, so the 0.135 and
  99.865 percentiles rest on 3 samples each and the ratios scatter: fewer
  windows reach NC1 with either tree. Prefer the default 600 s, or longer.
"""
