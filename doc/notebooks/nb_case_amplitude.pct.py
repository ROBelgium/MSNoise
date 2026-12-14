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

The `amplitude` step (`msnoise.s22_amplitude_compute`) on CI.JRC2 and
CI.TOW2 (BHZ, 40 Hz), June 25 – July 15, 2019, across the M6.4 of July 4 and
the M7.1 of July 6:

1. RSAM and SSAM: the band envelopes, 10-min means;
2. DSAR: the ratio of two bands at one station;
3. SARA: the ratio of one band at two stations;
4. the noise classes of Groos & Ritter (2009) per window and per day.

The amplitude step reads the raw data (40 Hz here): no preprocessing, no
cross-correlation. Recipe: [Follow a volcano (recipe)](../how_tos.html#recipe-volcano-amplitude).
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
import os
import tempfile

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
import pandas as pd

from msnoise.demo.data import RIDGECREST, fetch_ridgecrest
from msnoise.project import MSNoiseProject
from msnoise.results import MSNoiseResult

plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
work = os.environ.get("MSNOISE_NB_WORK", os.path.join(tempfile.gettempdir(), "msnoise_nb_ridgecrest"))
START, END = "2019-06-25", "2019-07-15"
EVENTS = {"M6.4": "2019-07-04 17:33", "M7.1": "2019-07-06 03:19"}
A, B = "CI.JRC2..BHZ", "CI.TOW2..BHZ"
sds = fetch_ridgecrest(START, END)   # documentation data (SCEDC records), cached

p = MSNoiseProject.create(os.path.join(work, "amplitude"), sds, stations=RIDGECREST,
                          overwrite=True, startdate=START, enddate=END)
# the amplitude step is opt-in: one set with the defaults (600-s windows)
p.run("config", "create-set", "amplitude")
p.config_set("amplitude.1.amp_envelope_bands", "[(1.0, 5.0), (4.5, 8.0), (8.0, 16.0)]")
p.config_set("amplitude.1.amp_stats_bands", "[(1.0, 18.0)]")   # 40 Hz data
p.run("utils", "create-jobs", "amplitude", "--set-number", "1", "--date-range", START, END)
p.run("stats", "compute-amplitude")
os.chdir(p.project_dir)
r = MSNoiseResult.from_ids(p.db, amplitude=1)


def shade(ax):
    for t in EVENTS.values():
        ax.axvline(pd.Timestamp(t), color=tok("alert"), lw=0.8, alpha=0.7)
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
ax.legend()
fig.tight_layout()
plt.show()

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
ax.plot(dsar.times, dsar, lw=0.4, color=tok("faint"), label="10 min")
ax.plot(daily.times + pd.Timedelta("12h"), daily, "o-", color=tok("ink"), label="daily median")
shade(ax)
ax.set(ylabel="DSAR (4.5–8 / 8–16 Hz)", title=A)
ax.legend()
fig.tight_layout()
plt.show()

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
ax.semilogy(sara.times, sara, lw=0.6, color=tok("ink"))
ax.axhline(1, color=tok("muted"), ls="--", lw=0.8)
shade(ax)
ax.set(ylabel="SARA JRC2 / TOW2, 8–16 Hz")
fig.tight_layout()
plt.show()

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
        ax.axvline(pd.Timestamp(t), color=tok("alert"), lw=0.8, alpha=0.7)
plt.show()
frac = r.get_noise_class_counts(A)
frac.columns = [c.split()[0] for c in frac.columns]     # NC1, NC2, …
frac.round(2)
