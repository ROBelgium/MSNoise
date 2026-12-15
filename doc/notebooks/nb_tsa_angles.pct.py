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
# Time-series analysis of angles: polarisation and H/V directions

Directions and axes over time with `msnoise.core.tsa_circular` and
`msnoise.plots.tsa_circular` (guide: [Time-series analysis](../tsa.html)), on synthetic data
whose truth is known:

1. a polarisation azimuth (an axis, period 180°): the microseism axis swings
   with the season (125° in winter, 90° in summer), a road at 20° dominates on
   weekdays 07–19 h local time, the sensor is re-installed 25° rotated on
   1 March 2022, two weeks are missing in August 2021;
2. the direction of the H/V maximum per frequency: the microseism below 1 Hz,
   the road above 2 Hz in the daytime.

Why not the ordinary tools: the mean of 179° and 1° (two nearly equal axes)
is 90°, the opposite of the truth.
"""

# %%
import warnings

import matplotlib.pyplot as plt
import numpy as np

from msnoise.core import tsa
from msnoise.demo.data import synthetic_azimuths, synthetic_hv_azimuths
from msnoise.plots import tsa_circular as tc

warnings.simplefilter("ignore", UserWarning)
TZ = "Europe/Brussels"
print("linear mean:", np.mean([179, 1]), "| circular mean (axes):",
      round(tsa.circ_stats([179, 1], 180)["mean"], 3))

d = synthetic_azimuths()
az, rect = d["azimuth"], d["rectilinearity"]
d.describe().round(2)

# %% [markdown]
r"""
## Overview

Roses of all data, daytime and night (local time), the daily means ± the
circular standard deviation with the breaks of the mean direction, and the
grid map (day × time of day; colour = direction, faded where the directions
disagree). All data together point between the sources (R 0.12): split first.
"""

# %%
tc.circ_overview(az, 180, rect, TZ)
plt.show()

# %% [markdown]
r"""
## Daily and weekly cycle

The circular clock plot: the road (orange-brown, 20°) on weekdays 07–19 h;
the microseism (blue) at night and at weekends.
"""

# %%
tc.circ_clockplot(az, 180, rect, TZ)
plt.show()
loc, w = tsa.local_index(az, TZ), tsa.local_index(rect, TZ)
g = tsa.circ_group_test(loc, "daynight", 180, w)
print(f"day vs night: permutation p = {g['p']:.1e} ({g['statistic']}, labels "
      f"permuted within days; the smallest p of {g['n_perm']} permutations)")
g["groups"].round(2)

# %% [markdown]
r"""
## The re-installation

Nights only (the microseism), daily means: the change of the mean axis between
February and March 2022 (the sensor turned 25°, but the seasonal swing of
the microseism axis between the two months subtracts about 6°), with a
block-bootstrap interval; the breaks of the night axis.
"""

# %%
is_night = tsa.groups(loc.index, "daynight").values == "night"
night, wn = loc[is_night], w[is_night]
c = tsa.circ_compare_periods(night, ("2022-02-01", "2022-02-28"), ("2022-03-01", "2022-03-31"),
                             180, wn)
print({k: (round(float(v), 2) if isinstance(v, (float, np.floating)) else v) for k, v in c.items()})
seg = tsa.circ_change_points(night, 180, wn)
seg.round({"mean": 1, "R": 2})

# %%
tc.circ_timeseries(night, 180, wn, segments=seg, title="Night axis, breaks")
plt.show()

# %% [markdown]
r"""
Breaks also follow the seasonal swing (as for levels: breaks are candidates).
The seasonal effect by month (labels permuted within years; with 3 runs per
month the test also reacts to a change of spread alone):
"""

# %%
gm = tsa.circ_group_test(night, "month", 180, wn)
print(f"month: p = {gm['p']:.2g} ({gm['statistic']}, {gm['n']} runs, one per month and year)")
gm["groups"].round(2)

# %% [markdown]
r"""
## Relation with a linear driver

A synthetic "swell height" that follows the season: the circular–linear
correlation of the night axis with it (Mardia), and with a lag.
"""

# %%
doy = night.index.day_of_year.values
swell = night.copy() * 0 + np.cos(2 * np.pi * (doy - 15) / 365.25)
print(tsa.circ_lin_corr(night, swell, 180, wn))
lc = tsa.circ_lagged_corr(night, swell, "30D", "1D", 180)
print("best lag:", lc.idxmax())

# %% [markdown]
r"""
## Directions per frequency

The H/V maximum direction per frequency: time × frequency (daily means),
direction × frequency (rose per frequency) and time of day × frequency (the
circular spectrogram of directions).
"""

# %%
hv, hw = synthetic_hv_azimuths()
tc.circ_tf(hv, 180, hw, "1D", title="Mean direction of the H/V maximum, daily")
plt.show()
tc.circ_rose_freq(hv, 180, hw)
plt.show()
tc.circ_cycle_spectrogram(hv, 180, hw, "hour", TZ)
plt.show()
