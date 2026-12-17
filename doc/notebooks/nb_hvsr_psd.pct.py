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
# H/V from the PSDs, with or without the instrument response

The H/V spectral ratio of ambient noise, from the PSDs of the `psd` step.
With the diffuse-field definition (Sánchez-Sesma et al., 2011,
https://doi.org/10.1111/j.1365-246X.2011.05064.x) the horizontal powers are
summed:

$$H/V(f) = \sqrt{\frac{P_E(f) + P_N(f)}{P_Z(f)}}$$

When the three components share one instrument response (one
three-component sensor and digitizer), the response multiplies the three
powers by the same factor and cancels in the ratio. The PSDs then need no
response: `psd.psd_response = counts` (or `auto`, the default, which falls
back to counts where no response can be evaluated) computes them on the raw
counts, in dB relative to 1 count²/Hz.

This notebook computes the PSDs twice, with the response removed and in
counts, gathers them per station, and checks that both give the same H/V.
Then the H/V curves, the peak frequency against time, and a comparison of
stations in counts relative to their own median spectrum.

- **Data:** the "3C" test dataset of MSNoise: network PF (Piton de la
  Fournaise), stations CSS, FJS and FOR, channels HHE, HHN, HHZ at 20 Hz, 3
  days (2014-06-20 to 06-22), with StationXML responses. About 180 MB,
  downloaded once and cached.
- **MSNoise:** only the `psd` step, two parameter sets. About 2 minutes.

Three days show the method, not a site response: H/V needs weeks of data
and a selection of the windows where the wavefield is diffuse (here the
eruption tremor of June 20–21 is not).
"""

# %% [markdown]
r"""
<div class="alert alert-info">

**Data in this notebook**

**Shortcut for this documentation.** `fetch_testdata` downloads a small prepared archive (miniSEED + responses) from `ROBelgium/msnoise-testdata`, once.

**With your own data.** Point MSNoise at your archive (`msnoise datasource set local --uri /path/to/SDS --structure SDS`) or at a data centre (`--uri fdsn://https://…`, FDSN or EIDA), then download the waveforms in bulk (`msnoise utils download`) or let the steps stream them: [Getting started](../getting_started.html), [Bulk waveform download](../workflow_000/002c_fdsn_download.html).

</div>
"""

# %%
# %matplotlib inline
import glob
import os
import tempfile
import warnings

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
from matplotlib.ticker import NullFormatter, ScalarFormatter

from msnoise.project import MSNoiseProject
from msnoise.demo.data import fetch_testdata

warnings.simplefilter("ignore")
work = os.environ.get("MSNOISE_NB_WORK", tempfile.gettempdir())
work = os.path.join(work, "msnoise_nb_hvsr_psd")
data, resp = fetch_testdata("3C")     # cached after the first run

# %% [markdown]
r"""
## The project: two PSD sets

`psd_1` removes the response (acceleration, the default when a response is
available); `psd_2` is a copy with `psd_response = counts`. Everything else
of the workflow is removed: only the PSDs are needed.
"""

# %%
p = MSNoiseProject.create(
    os.path.join(work, "project"), data, structure="SDS",
    stationxml=sorted(glob.glob(os.path.join(resp, "*.xml"))),
    startdate="2014-06-20", enddate="2014-06-22", overwrite=True,
    config={"psd.psd_response": "remove"})
for category in ("psd_rms", "mwcs_dtt_dvv", "mwcs_dtt", "mwcs", "stretching_dvv",
                 "stretching", "wavelet_dtt_dvv", "wavelet_dtt", "wavelet",
                 "refstack", "stack", "filter", "cc", "preprocess"):
    p.run("config", "delete-set", category, 1, "--confirm", "--cascade",
                    check=False)
p.run("config", "copy-set", "psd", 1, "psd", 2)
p.config_set("psd.2.psd_response", "counts")
p.run("utils create-jobs psd --date-range 2014-06-20 2014-06-22",
                "--set-number", 2)
p.run("stats compute-psd")
print(p.info())
os.chdir(p.project_dir)

# %% [markdown]
r"""
## Gather the PSDs

`get_hvsr(station, method="psd")` of a `psd` result gives the H/V of every
PSD window (`freq=None`). Under the hood:

1. `get_psd` for the Z, E and N channels: one Dataset per day, dimensions
   `times` (the windows) and `periods`; the unit is in the `psd_unit`
   attribute;
2. keep the windows present on the three channels;
3. dB to power, $P = 10^{\mathrm{dB}/10}$;
4. $H/V = \sqrt{(P_E + P_N) / P_Z}$ per window and period (shown against
   frequency, 1/period).

`gather` below does steps 1–3 by hand: the sensitivity correction and the
relative levels need the powers themselves, not only their ratio.

Three days fit in memory easily. Over years, keeping every window of three
channels takes gigabytes (about 2.4 GB for one station and two years of
600-s windows): reduce day by day instead, e.g. `get_hvsr(freq="1D")`
(one curve per day, a few tens of MB); see "Large datasets" in the
results guide.
"""

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

db = connect()
STATIONS = ["PF.CSS.00", "PF.FJS.00", "PF.FOR.00"]
FMIN, FMAX = 0.2, 8.0


def gather(result, sta, chan="HH"):
    """Power (linear) of the three components of *sta* on common windows.

    :returns: ``{"Z": DataFrame, "E": ..., "N": ...}`` (windows x Hz) and the unit.
    """
    out, units = {}, set()
    for c in "ZEN":
        days = result.get_psd(seed_id=f"{sta}.{chan}{c}")
        units |= {days[d].attrs.get("psd_unit", "acceleration") for d in days}
        df = pd.concat([days[d].PSD.to_pandas() for d in sorted(days)])
        df = df[~df.index.duplicated()]          # days overlap at midnight
        df.columns = 1.0 / df.columns            # periods (s) to Hz
        out[c] = 10 ** (df.sort_index(axis=1) / 10)
    common = out["Z"].index.intersection(out["E"].index).intersection(out["N"].index)
    return {c: v.loc[common] for c, v in out.items()}, units.pop()


def hv(P):
    """H/V per window (diffuse field: E and N powers summed)."""
    r = np.sqrt((P["E"] + P["N"]) / P["Z"])
    return r.loc[:, (r.columns >= FMIN) & (r.columns <= FMAX)]


psd_acc = MSNoiseResult.from_ids(db, psd=1)
psd_cnt = MSNoiseResult.from_ids(db, psd=2)
HV = {}
for sta in STATIONS:
    HV[sta] = {unit: res.get_hvsr(sta, method="psd", freq=None, fmin=FMIN,
                                  fmax=FMAX).to_pandas()
               for unit, res in (("acceleration", psd_acc), ("counts", psd_cnt))}
    print(sta, len(HV[sta]["counts"]), "windows")

# %% [markdown]
r"""
## Same H/V with and without the response

The ratio of the two H/V estimates, window by window: in counts and with the
response removed. It is not exactly 1: the three channels have the same
sensor model but their calibrated sensitivities differ by up to 1–2 %
(StationXML). The sensitivity is the one part of the response that does not
cancel; it is often in the StationXML even when the poles and zeros are not.
Dividing each counts PSD by its channel's sensitivity squared removes it.
"""

# %%
from obspy import UTCDateTime, read_inventory

inv = read_inventory(os.path.join(resp, "*.xml"))


def sensitivity(seed_id):
    net, sta, loc, cha = seed_id.split(".")
    return inv.select(network=net, station=sta, location=loc, channel=cha,
                      time=UTCDateTime("2014-06-21"))[0][0][0].response.instrument_sensitivity.value


for sta in STATIONS:
    a, c = HV[sta]["acceleration"], HV[sta]["counts"]
    Pc, _ = gather(psd_cnt, sta)
    Pg = {k: v / sensitivity(f"{sta}.HH{k}") ** 2 for k, v in Pc.items()}
    HV[sta]["counts, sensitivity"] = hv(Pg)
    q, qg = (c / a).values, (hv(Pg) / a).values
    print(f"{sta}: counts / response removed: median {np.nanmedian(q):.4f}; "
          f"with the sensitivities: {np.nanmedian(qg):.5f} "
          f"(1-99 % {np.nanpercentile(qg, 1):.5f}-{np.nanpercentile(qg, 99):.5f})")


def log_freq_axis(ax, ticks=(0.2, 0.5, 1, 2, 5)):
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())


# %% [markdown]
r"""
## H/V curves

The median over the windows and its 5–95 % range (the robust estimate of
the site H/V), from the counts corrected by the sensitivities; the dashed
line is the same from the response-removed PSDs.
The peak frequency $f_0$ is the maximum of the median curve.
"""

# %%
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
f0 = {}
for ax, sta in zip(axes, STATIONS):
    r = HV[sta]["counts, sensitivity"]
    q05, q50, q95 = r.quantile([0.05, 0.5, 0.95]).values
    ax.fill_between(r.columns, q05, q95, color=tok("fill"), label="5–95 %")
    ax.plot(r.columns, q50, color=tok("ink"), label="median, counts / sensitivity")
    ax.plot(r.columns, HV[sta]["acceleration"].median().values, "C3--", lw=1,
            label="median, response removed")
    f0[sta] = r.columns[np.argmax(q50)]
    ax.axvline(f0[sta], color="C0", lw=0.8)
    ax.set_title(f"{sta}   f0 = {f0[sta]:.2f} Hz", loc="left")
    log_freq_axis(ax)
    ax.set_xlabel("frequency (Hz)")
axes[0].set_ylabel("H/V")
axes[0].legend(loc="upper left")

# %% [markdown]
r"""
## H/V against time

One ratio per window gives a time-frequency map. Its peak against time:
the plain maximum of each window jumps between peaks of similar height.
`track_peak` (:mod:`msnoise.core.peaks`) follows one peak instead:

1. in each window, find the local maxima of H/V between 0.5 and 5 Hz (a
   value higher than its two neighbours), refined by a parabola through the
   maximum and its neighbours (on ln H/V, in log frequency);
2. score each maximum by its contrast, ln(H/V at the peak / median H/V in
   the band);
3. choose one maximum per window so that the sum of the contrasts minus a
   penalty on the steps is largest: penalty $(d/0.3)^2$ for a step of $d$
   octaves, and a fixed 2 beyond 0.3 octave (flagged `jump`). The best path
   over all windows is found exactly by dynamic programming (Viterbi):
   for each window and candidate, keep the best score of a path ending
   there and where it came from, then walk back from the end.

A strong but isolated maximum does not pull the track away, but a peak that
really moves is followed. During the tremor (evening of June 20 to the
afternoon of June 21) a strong localised source dominates: the wavefield is
not diffuse, and H/V there says more about the source than about the site.
With weeks of data, such windows are removed before taking the median (e.g.
by their PSD level, or by the spread of H/V).
"""

# %%
from msnoise.core.peaks import track_peak

fig, axes = plt.subplots(2, 3, figsize=(13, 6.5), sharex="col",
                         gridspec_kw={"height_ratios": [3, 1]})
for k, sta in enumerate(STATIONS):
    r = HV[sta]["counts"]
    im = axes[0, k].pcolormesh(r.columns, r.index, r.values, vmin=0, vmax=4,
                               shading="nearest", rasterized=True)
    log_freq_axis(axes[0, k])
    axes[0, k].set_title(sta, loc="left")
    peak = r.columns.values[np.argmax(r.values, axis=1)]
    tr = track_peak(r, (0.5, 5.0), log=True, max_jump=0.3)
    axes[1, k].plot(peak, r.index, ".", ms=3, color=tok("faint"), label="maximum")
    axes[1, k].plot(tr["peak"], tr.index, ".", ms=3, color="C0", label="track_peak")
    axes[1, k].set_xlabel("frequency (Hz)")
    log_freq_axis(axes[1, k])
axes[0, 0].set_ylabel("time (UTC)")
axes[1, 0].set_ylabel("time of the\nwindow peak")
axes[1, 0].legend(fontsize=7, markerscale=3)
fig.colorbar(im, ax=axes[0], pad=0.01, label="H/V")

# %% [markdown]
r"""
## Stations compared without responses

In counts, the absolute PSD of two stations is comparable only if they have
the same sensor and gain. Relative to its own median spectrum, each station's
PSD is in decibels of change, and the response cancels: here the vertical
component of each station, hour by hour, relative to its 3-day median. The
tremor stands out the same way at the three stations.
"""

# %%
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
for ax, sta in zip(axes, STATIONS):
    Pc, _ = gather(psd_cnt, sta)
    db_rel = 10 * np.log10(Pc["Z"] / Pc["Z"].median())
    band = (db_rel.columns >= 0.05) & (db_rel.columns <= 8)
    im = ax.pcolormesh(db_rel.columns[band], db_rel.index, db_rel.loc[:, band].values,
                       vmin=-15, vmax=15, cmap=tok("div"), shading="nearest", rasterized=True)
    log_freq_axis(ax, (0.05, 0.2, 1, 5))
    ax.set_title(f"{sta}.HHZ", loc="left")
    ax.set_xlabel("frequency (Hz)")
axes[0].set_ylabel("time (UTC)")
fig.colorbar(im, ax=axes, pad=0.01, label="PSD relative to the median (dB)")

# %% [markdown]
r"""
## Notes

- **Same response on the three components** is what makes the counts H/V
  valid. Here the sensitivities of the components differ by up to 2 %: H/V
  in raw counts is off by up to 0.7 %, and correcting by the sensitivities of the
  StationXML (often present even when the poles and zeros are not) removes
  it. Different sensor models per component need the full responses.
- **Diffuse-field H/V** (powers summed) is √2 larger than the quadratic-mean
  convention $\sqrt{(P_E+P_N)/2P_Z}$; the peak frequency is the same.
- The PSD windows (`psd.psd_ppsd_length`, 1 h) are each the mean of 13
  overlapping segments, smoothed over 1/8 octave
  (`psd.psd_ppsd_period_smoothing_width_octaves`), close to the
  Konno–Ohmachi smoothing used for H/V.
- The same ratio from the autocorrelations: the notebook "Case study: three-component records".
"""
