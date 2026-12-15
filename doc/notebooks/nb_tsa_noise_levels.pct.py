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
# Time-series analysis: noise levels, RSAM, breaks and cycles

The tools of [Time-series analysis](../tsa.html) (`msnoise.core.tsa`, `msnoise.plots.tsa`)
on two series:

1. a synthetic urban noise level whose truth is known (weekday traffic, a
   lockdown on 16 March 2020, a holiday, a gap, a small tide): what each tool
   finds, with numbers;
2. the RSAM (1–5 Hz) of CI.JRC2 around the 2019 Ridgecrest earthquakes
   (``amplitude`` step, raw data): cycles before, aftershocks after.

The functions take any `pandas.Series` with a time index: PSD RMS,
RSAM, DSAR, SARA, dv/v.
"""

# %%
import os
import tempfile

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from msnoise.core import tsa
from msnoise.demo.data import RIDGECREST, fetch_ridgecrest, synthetic_noise_levels
from msnoise.plots import tsa as tp

plt.rcParams.update({"figure.dpi": 100})
s = synthetic_noise_levels()
LOCK = "2020-03-16"
print(s.attrs)

# %% [markdown]
r"""
## 1 · Synthetic noise level

### Cycles

The overview page: the series with its daytime median, the grid map (days ×
time of day), the weekday curves before (solid) and after (dashed) the
lockdown, violins per weekday and the hourly band, the periodogram.
"""

# %%
tp.overview(s, scale=1e9, unit="nm", split=LOCK)
plt.show()

# %% [markdown]
r"""
### How much quieter? Three ways

- **Daily medians**, before against after (bootstrap interval, Cliff's δ);
- **change from the same hour of the week** before the lockdown: the cycles
  cancel, the change per hour remains (Lecocq et al. 2020);
- the change per **time of day**: daytime only, as built into the synthetic
  series (night noise unchanged).
"""

# %%
before, after = ("2020-01-06", "2020-03-15"), (LOCK, "2020-06-27")
c = tsa.compare_periods(s, before, after)
print(f"daily median: {c['change_pct']:+.1f} % (95 % CI of the change "
      f"{c['ci95'][0] * 1e9:+.3f} to {c['ci95'][1] * 1e9:+.3f} nm), Cliff's delta {c['cliffs_delta']:+.2f}")
ch = tsa.baseline_change(s, before)
per_hour = ch.loc[after[0]:after[1]].groupby(ch.loc[after[0]:after[1]].index.hour).median()
print("change by hour of day (%), after the lockdown:")
print(per_hour.round(0).astype(int).to_string())
tp.baseline(s, before, annotations={LOCK: "lockdown"})
plt.show()

# %% [markdown]
r"""
### Is the weekend different? Is Monday different from Tuesday?

Tests on **daily** medians (``freq="auto"`` for weekday groups), each week
compared with itself (a slow evolution cancels). Weekend against weekdays:
Wilcoxon signed-rank of the weekly differences (``median_diff``: weekend
minus weekdays). Pairs: Wilcoxon of the week-paired days, with the Holm
correction for 21 tests (26 weeks: read which pairs stand out, not just
the p values).
"""

# %%
print(tsa.group_test(s, "weekend"))
pw = tsa.pairwise(s, "weekday")
pw.assign(median_a=pw.median_a * 1e9, median_b=pw.median_b * 1e9).round(
    {"median_a": 2, "median_b": 2, "p": 4, "p_holm": 4})

# %% [markdown]
r"""
### Breaks, trend, decomposition, periodicities

- Optimal breaks of the daily medians (weekly cycle removed, penalty from the
  day-to-day scatter and correlation) find the lockdown on 16 March; any other
  break is a candidate to check (the 12.42-h tide aliased by daily medians
  gives a slow 14.8-day oscillation).
- The Theil–Sen "trend" is negative, but it is the step: a trend test on a
  series with a break answers a question nobody asked.
- The decomposition (log) separates the hour-of-week cycle from the slow part.
- The periodogram: 24 h (traffic), 7 days, and M2 (12.42 h) next to 12 h.
  K1 (23.93 h) cannot be told from 24 h in six months of data.
"""

# %%
seg = tsa.change_points(s, log=True)
print(seg.assign(level=seg.level * 1e9).round({"level": 3}))
print({k: v for k, v in tsa.trend(s).items() if k in ("slope_per_day", "p", "r1")})
tp.decomposition(s, log=True, scale=1e9, unit="nm")
plt.show()
p = tsa.periodogram(s, "10h", "10D")
for name in ("7 d", "1 d", "12 h", "M2"):      # K1 and O1 need longer records
    per = tsa.KNOWN_PERIODS[name]
    near = p[(p.index > per * 0.997) & (p.index < per * 1.003)]
    print(f"{name:>4}: power {near.max():.3f} at {near.idxmax():.2f} h")

# %% [markdown]
r"""
## 2 · RSAM at Ridgecrest, June 20 – August 10, 2019

The 1–5 Hz RSAM of CI.JRC2 (BHZ, 40 Hz), 10-min means, local time
(America/Los_Angeles). The ``amplitude`` step reads the raw data; no
cross-correlation. M6.4 on July 4 17:33 UTC, M7.1 on July 6 03:19 UTC.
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
from msnoise.project import MSNoiseProject   # noqa: E402
from msnoise.results import MSNoiseResult     # noqa: E402

work = os.environ.get("MSNOISE_NB_WORK", os.path.join(tempfile.gettempdir(), "msnoise_nb_ridgecrest"))
START, END = "2019-06-20", "2019-08-10"
TZ = "America/Los_Angeles"
sds = fetch_ridgecrest(START, END)                     # documentation data (SCEDC records), cached
p = MSNoiseProject.create(os.path.join(work, "tsa"), sds,
                          stations={"CI.JRC2": RIDGECREST["CI.JRC2"]}, overwrite=True,
                          startdate=START, enddate=END)
p.run("config", "create-set", "amplitude")
p.config_set("amplitude.1.amp_envelope_bands", "[(1.0, 5.0), (5.0, 15.0)]")
p.config_set("amplitude.1.amp_compute_stats", "N")
p.run("utils", "create-jobs", "amplitude", "--date-range", START, END)
p.run("stats", "compute-amplitude")
os.chdir(p.project_dir)
amp = MSNoiseResult.from_ids(p.db, amplitude=1)
rsam = amp.get_rsam("CI.JRC2..BHZ", "1-5", window="10min").to_series().rename("RSAM 1-5 Hz (counts)")
EV = {"2019-07-04 17:33": "M6.4", "2019-07-06 03:19": "M7.1"}

# %% [markdown]
r"""
The grid map (log colours): the aftershock sequence fills every hour after
July 4 and decays over weeks; before, the daily cycle is weak (a rural
station).
"""

# %%
tp.gridmap(rsam, time_zone=TZ, log=True, annotations=EV, unit="counts")
plt.show()

# %% [markdown]
r"""
Breaks of the daily median (log): the jump of the M6.4 and M7.1 (July 4–6),
then the decay as a few steps (a decay is approximated by steps). Before the
events, the daily cycle by hour, as violins.
"""

# %%
seg = tsa.change_points(rsam, log=True, deseason=None, min_size=3)
print(seg.round({"level": 1}))
tp.breaks(rsam, segments=seg, log=True, unit="counts")
plt.show()
quiet = rsam.loc[:"2019-07-04 12:00"]
tp.seasonal(quiet, by="hour", time_zone=TZ, log=True, unit="counts",
            title="Before the M6.4: RSAM per hour of day (local time)")
plt.show()
prof = tsa.cycle_table(tsa.to_local(quiet, TZ), "hour", None)
print(f"median RSAM, noisiest hour / quietest hour: {prof.iloc[:, 0].max() / prof.iloc[:, 0].min():.2f}")

# %% [markdown]
r"""
The change from the same hour of the week before the events: after the M7.1
the RSAM is tens of times the usual level, and still several times it a month
later.
"""

# %%
ch = tsa.baseline_change(rsam, (START, "2019-07-03"), relative=False)
ratio = rsam / (rsam - ch)
print(ratio.resample("7D").median().round(1).to_string())
