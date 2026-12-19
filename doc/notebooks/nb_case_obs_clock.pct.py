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
# Clock errors from noise: ocean-bottom and land stations (RHUM-RUM)

An ocean-bottom seismometer (OBS) has no GPS on the seafloor: its clock runs
free for the whole deployment, and the drift is at best corrected linearly
from the GPS time at recovery. A land station loses its timing too when the
GNSS receiver stops locking (antenna buried in snow, cable, firmware). Noise
correlations measure these errors: a clock error moves a whole correlation
function, a velocity change stretches it.

This notebook uses one year of the RHUM-RUM experiment around La Réunion
(network YV, October 2012 – November 2013, ZZ, 1 Hz):

- **ETAN, SGIL, STPI**: GPS-timed land stations, the references;
- **MAID**: a land station whose GPS timing failed (Hable et al. 2018);
- **RR06**: an OBS whose drift was not corrected in the archive;
- **RR17**: an OBS corrected linearly from the end GPS time;
- **RR07**: an OBS with a clock jump.

Methods: [Ocean-bottom tools](../core/ocean_bottom.html).
"""

# %% [markdown]
r"""
<div class="alert alert-info">

**Data in this notebook**

**Shortcut for this documentation.** The daily correlations and 10-day stacks
come from the MSNoise Reproducible Papers registry (example
`2012_RHUMRUM_Clock`, sha256-checked, downloaded once). They were computed
from the YV records at RESIF (doi:10.15778/RESIF.YV2011) with the project
file of that example.

**With your own data.** Point MSNoise at your archive or at a data centre
(FDSN or EIDA), compute the cross-correlations with `keep_days = Y` and a
moving stack of a few days, then call `get_clock` and `get_clock_jumps` on
the stack result: [Getting started](../getting_started.html).

</div>
"""

# %%
import os

import matplotlib.dates as mdates
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from msnoise.papers import MRP
from msnoise.project import MSNoiseProject
from msnoise.results import _shift_line

plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
local = os.environ.get("MSNOISE_NB_PROJECT")     # a project folder, to test offline
if local:
    project = MSNoiseProject.from_project_dir(local)
else:
    project = MRP().get_example("2012_RHUMRUM_Clock").get_project(["cc", "stack"])
r = project.list("stack")[0]
print("/".join(r.lineage_names))
LAND = ["YV.ETAN.00", "YV.SGIL.00", "YV.STPI.00", "YV.MAID.00"]

# %% [markdown]
r"""
## 1 · Clock or velocity?

MSNoise correlates a pair as $C_{ij}(\tau) = \sum_t u_i(t)\,u_j(t+\tau)$.
A clock error $\delta$ (a sample stamped $t$ holds the motion of $t-\delta$)
moves the correlation towards positive lags by

$$\Delta_{ij} = \delta_j - \delta_i ,$$

on **both** sides. A velocity change moves the causal and acausal arrivals
in **opposite** directions. Measuring the shifts $s^\pm$ of the two sides
against a reference separates them:
$\Delta = (s^+ + s^-)/2$, $\varepsilon T = (s^+ - s^-)/2$.

Below: 10-day stacks of a land–OBS pair (ETAN–RR06) and an OBS–OBS pair
(RR06–RR17), 0.08–0.2 Hz, zoomed on one zero crossing of the main arrival.
"""

# %%
from scipy.signal import hilbert, resample
from msnoise.core.workflow import get_t_axis

tax = np.asarray(get_t_axis(r.params))
fs = float(r.params.cc.cc_sampling_rate)


def band(x, f1, f2):
    X = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1 / fs)
    X[(f < f1) | (f > f2)] = 0
    return np.fft.irfft(X, len(x))


def stacks(pair):
    return r.get_ccf(pair=pair, components="ZZ", mov_stack=("10D", "5D")).to_pandas().dropna()


def zoom(ax, X, t, side, model=None, up=40, half=1.0):
    """Image of the stacks X (rows: epochs) around one zero crossing."""
    m = X.mean(0)
    env = np.abs(hilbert(m))
    w = (side * tax > 20) & (side * tax < 300)
    tp = tax[w][np.argmax(env[w])]
    z = (tax >= tp - 6) & (tax <= tp + 6)
    tz = np.linspace(tax[z][0], tax[z][-1] + 1 / fs - 1 / (fs * up), z.sum() * up)
    mu = resample(m[z], z.sum() * up)
    zc = np.where(np.diff(np.sign(mu)) != 0)[0]
    tp = tz[zc[np.argmin(np.abs(tz[zc] - tp))]]
    zz = (tz >= tp - half) & (tz <= tp + half)
    Y = np.array([resample(x[z], z.sum() * up) for x in X])[:, zz]
    Y /= np.abs(Y).max(1, keepdims=True)
    td = mdates.date2num(t)
    ax.pcolormesh(tz[zz], td, Y, cmap="RdBu_r", vmin=-1, vmax=1, shading="nearest",
                  rasterized=True)
    if model is not None:
        ax.plot(tp + model, td, "k--", lw=1.2)
    ax.yaxis_date()
    ax.invert_yaxis()
    ax.set_xlabel("lag (s)")


# %% [markdown]
r"""
## 2 · Clock errors of the network

`get_clock` measures every pair against a reference correlation, inverts
each 10-day epoch for station clock errors with the references fixed at
zero, and fits a drift per station. The four land stations are given as
references; the reference check compares them with each other first.
The RR07 jump is located on the daily correlations by `get_clock_jumps`
(section 4) and passed as known.
"""

# %%
jumps = r.get_clock_jumps("YV.RR07.00")
print("RR07 jumps:", [(str(t)[:10], round(s, 2)) for t, s in jumps["jumps"]])
clk = r.get_clock(mov_stack=("10D", "5D"), fmin=0.05, fmax=0.3, vmin=1.0, vmax=4.5,
                  mode="lapse", reference=LAND, iterations=4,
                  jumps={"RR07": [str(t)[:10] for t, _ in jumps["jumps"]]})
print("references kept:", clk["reference"])
clk["reference_qc"]

# %%
fit = clk["fit"].copy()
fit["drift (ms/day)"] = fit.drift_s_per_day.astype(float) * 1e3
fit["scatter (ms)"] = fit.residual_std.astype(float) * 1e3
fit[["drift (ms/day)", "scatter (ms)", "jumps"]].round(2)

# %%
delta = clk["delta"]
fig, ax = plt.subplots(figsize=(11, 4))
for s in fit.index:
    x = delta[s].dropna()
    ax.plot(x.index, x - x.iloc[:6].median(), ".-", ms=3, lw=0.8, label=s.split(".")[1])
ax.set(ylabel="clock error vs references (s)", title="Clock error per 10-day epoch")
ax.legend(ncol=6, fontsize=8)
plt.show()

# %% [markdown]
r"""
RR06 drifts by about 1.1 ms/day (its clock was not corrected in the
archive), RR17 stays flat (corrected linearly from the end GPS time),
RR07 jumps in June 2013, and MAID, a land station, starts to drift in
mid-2013.

## 3 · What a drift looks like in the correlations

10-day stacks of a land–OBS pair (ETAN–RR06) and an OBS–OBS pair
(RR06–RR17), 0.08–0.2 Hz, zoomed on one zero crossing of the main arrival.
Raw, the arrival tilts with time on both sides in the same direction:
a clock error. Shifted by the clock model $-\Delta(t)$, it is vertical.
"""

# %%
def model(pair, idx):
    s1, s2 = pair.split(":")
    out = np.zeros(len(idx))
    for s, sign in ((s2, 1), (s1, -1)):
        if s in fit.index:
            t = (idx - idx[0]).days.values
            out += sign * float(fit.loc[s, "drift_s_per_day"]) * t
    return out - out.mean()


pairs = ["YV.ETAN.00:YV.RR06.00", "YV.RR06.00:YV.RR17.00"]
fig, axes = plt.subplots(len(pairs), 4, figsize=(14, 4.2 * len(pairs)), sharey="row")
for row, pair in zip(axes, pairs):
    df = stacks(pair)
    dl = model(pair, df.index)
    raw = np.array([band(x, 0.08, 0.2) for x in df.values])
    cor = np.array([band(_shift_line(x, -d, fs), 0.08, 0.2) for x, d in zip(df.values, dl)])
    for k, side in enumerate((1, -1)):
        zoom(row[2 * k], raw, df.index, side, model=dl)
        zoom(row[2 * k + 1], cor, df.index, side, model=0 * dl)
        name = "causal" if side > 0 else "acausal"
        row[2 * k].set_title(f"{name}, raw", fontsize=9)
        row[2 * k + 1].set_title(f"{name}, corrected", fontsize=9)
    row[0].set_ylabel(pair.replace("YV.", "").replace(".00", ""))
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 4 · A jump, located on the daily correlations

A jump inside a 10-day stack is smeared over two epochs. `get_clock_jumps`
compares each daily correlation of the station's pairs with the mean of
all days (time-domain lag), takes the median over the pairs, and detects
steps.
"""

# %%
fig, ax = plt.subplots(figsize=(11, 3.5))
d = jumps["daily"]
for c in d.columns:
    ax.plot(d.index, d[c], ".", ms=2, color="0.7")
ax.plot(jumps["median"].index, jumps["median"], "k.-", ms=3, lw=0.8, label="median of the pairs")
for t, s in jumps["jumps"]:
    ax.axvline(t, color="C3", ls="--", label=f"jump {s:+.2f} s, {str(t)[:10]}")
ax.set(ylim=(-3, 3), ylabel="RR07 clock change (s)")
ax.legend()
plt.show()

# %% [markdown]
r"""
## 5 · A land station losing its timing

A GPS-timed land station is a reference only while its receiver locks.
The reference check estimates each reference with another one fixed:
MAID disagrees with the three others, so `get_clock` estimated it as an
unknown. Its clock series is flat, then drifts: a hinge fit gives the onset.
The same happens when snow covers a GNSS antenna, or when a data logger
loses its synchronisation (Hable et al. 2018; Takano & Nishida 2024).
"""

# %%
x = delta["YV.MAID.00"].dropna()
t = (x.index - x.index[0]).days.values.astype(float)


def hinge(t0):
    X = np.c_[np.ones_like(t), np.clip(t - t0, 0, None)]
    c, *_ = np.linalg.lstsq(X, x.values, rcond=None)
    return ((X @ c - x.values) ** 2).sum(), c


grid = np.arange(30, t.max() - 30)
t0 = grid[np.argmin([hinge(g)[0] for g in grid])]
c = hinge(t0)[1]
onset = x.index[0] + pd.Timedelta(days=float(t0))
fig, ax = plt.subplots(figsize=(11, 3.5))
ax.plot(x.index, x.values, ".", label="MAID clock error (noise)")
ax.plot(x.index, np.c_[np.ones_like(t), np.clip(t - t0, 0, None)] @ c, "k-",
        label=f"onset {onset.date()}, then {c[1] * 1e3:.2f} ms/day")
ax.set(ylabel="clock error vs references (s)")
ax.legend()
plt.show()

# %% [markdown]
r"""
## 6 · Using the result

The clock errors are not applied automatically. Typical next steps:

- write the corrections into the data (time stamps, or a time-correction
  table of the data centre), then rerun the cross-station steps;
- or keep the stations with bad timing out of the cross-station dv/v and use
  autocorrelations and single-station cross-components there, which do not
  depend on the clock.

Orientation, pressure channels and tilt cleaning: [Ocean-bottom tools](../core/ocean_bottom.html).
"""
