# -*- coding: utf-8 -*-
"""
Aurelogram — per-pair dv/v heatmap (pairs x time)
==================================================

An *aurelogram* is a 2-D heatmap of dv/v with station pairs on the y-axis
and time on the x-axis, giving an instantaneous picture of which pairs carry
usable signal.  This example re-implements the idea on top of the modern
:class:`~msnoise.results.MSNoiseResult` API (the original contribution used
the legacy 1.x file layout and ``xr_get_dtt``/CSV readers).

For each available DVV method (``mwcs_dtt_dvv``, ``stretching_dvv``,
``wavelet_dtt_dvv``) and each ``(components, mov_stack)`` combination, the
per-pair dv/v time series are read with
:meth:`MSNoiseResult.get_dvv_pairs` and drawn as a heatmap.  Pairs whose
relative error exceeds ``max_err`` are masked (NaN), and the figure can
optionally be collapsed per station (mean or median over that station's
pairs).

This example is designed to run after the full MSNoise test workflow (all
compute steps completed, including a DVV aggregation step).

"""

import os

if "SPHINX_DOC_BUILD" in os.environ:
    if "MSNOISE_DOC" in os.environ:
        os.chdir(os.environ["MSNOISE_DOC"])

import matplotlib
matplotlib.use("agg")

import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import numpy as np
import pandas as pd
import xarray as xr

from msnoise.api import connect
from msnoise.results import MSNoiseResult
from msnoise.core.config import lineage_to_plot_tag, build_plot_outfile

# ── palette & style ──────────────────────────────────────────────────────────
plt.style.use("ggplot")

DVV_METHODS = ("mwcs_dtt_dvv", "stretching_dvv", "wavelet_dtt_dvv")
METHOD_LABEL = {
    "mwcs_dtt_dvv": "MWCS",
    "stretching_dvv": "Stretching",
    "wavelet_dtt_dvv": "WCT",
}

PAIR_TYPE = "CC"          # cross-correlation pairs (use "SC"/"AC" for single-station)
MAX_ERR = 5.0             # mask pairs whose |err| exceeds this (in %)
BY_STATION = None         # None = all pairs; "mean" or "median" = collapse per station
SHOW = False
OUTDIR = "figures"

# ── connect ───────────────────────────────────────────────────────────────────
db = connect()

# ── discover available DVV results ───────────────────────────────────────────
results_by_method = {}
for category in DVV_METHODS:
    found = MSNoiseResult.list(db, category)
    if found:
        results_by_method[category] = found[0]
        print(f"  {category}: {lineage_to_plot_tag(found[0].lineage_names)}")
    else:
        print(f"  {category}: not computed — skipping")

if not results_by_method:
    print("No DVV results found — run the full pipeline first (incl. a DVV step).")
    db.close()
    raise SystemExit(0)


def pair_to_station(pair: str) -> str:
    """``NET.STA.LOC:NET.STA.LOC`` -> the first station ``NET.STA.LOC``."""
    return pair.split(":")[0].replace("--", ":")


def aurelogram(dvv_pairs: xr.Dataset, title: str, outfile: str = None):
    """Draw one aurelogram from a per-pair dv/v Dataset (dims pair x times)."""
    # in % (dvv_output_percent = Y, the default) or as a fraction
    to_pct = 1.0 if dvv_pairs.attrs.get("dvv_unit") == "percent" else 100.0
    dvv = dvv_pairs["dvv"] * to_pct
    err = abs(dvv_pairs["err"] * to_pct)
    dvv = dvv.where(err <= MAX_ERR)         # mask noisy pairs

    pairs = [str(p) for p in dvv.coords["pair"].values]
    times = pd.DatetimeIndex(dvv.coords["times"].values)

    if BY_STATION in ("mean", "median"):
        stations = sorted({pair_to_station(p) for p in pairs})
        rows = []
        for sta in stations:
            sel = [p for p in pairs if pair_to_station(p) == sta]
            sub = dvv.sel(pair=sel)
            agg = sub.median("pair") if BY_STATION == "median" else sub.mean("pair")
            rows.append(agg)
        grid = xr.concat(rows, dim="pair")
        grid = grid.assign_coords(pair=stations)
        ylabel = f"station ({BY_STATION} over pairs)"
    else:
        grid = dvv
        ylabel = "station pair"

    fig, ax = plt.subplots(figsize=(11, max(4, 0.25 * grid.sizes["pair"] + 2)))
    vmax = float(np.nanpercentile(np.abs(grid.values), 95)) or 1.0
    im = ax.pcolormesh(times, np.arange(grid.sizes["pair"]), grid.values,
                       cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="nearest")
    ax.set_yticks(np.arange(grid.sizes["pair"]))
    ax.set_yticklabels([str(p) for p in grid.coords["pair"].values], fontsize=7)
    ax.set_ylabel(ylabel)
    ax.xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))
    fig.autofmt_xdate()
    ax.set_title(title)
    cbar = fig.colorbar(im, ax=ax, pad=0.01)
    cbar.set_label("dv/v (%)")
    # credit line (kept from the original contribution)
    fig.text(0.99, 0.01, "MSNoise — aurelogram example", ha="right", va="bottom",
             fontsize=7, color="gray")
    fig.tight_layout()
    if outfile:
        fig.savefig(outfile, dpi=150)
        print(f"  saved {outfile}")
    if SHOW:
        plt.show()
    plt.close(fig)


# ── one figure per method x (components, mov_stack) ──────────────────────────
for category, result in results_by_method.items():
    label = METHOD_LABEL[category]
    data = result.get_dvv_pairs(pair_type=PAIR_TYPE)
    if not data:
        print(f"  {label}: no per-pair DVV files — skipping")
        continue
    for (pt, comp, ms), ds in sorted(data.items()):
        if pt != PAIR_TYPE or ds is None:
            continue
        ms_label = f"{ms[0]}-{ms[1]}"
        tag = lineage_to_plot_tag(result.lineage_names)
        title = f"Aurelogram — {label} dv/v | comp={comp} | mov_stack={ms_label} | {tag}"
        outfile = build_plot_outfile(
            os.path.join(OUTDIR, "?.png"), "aurelogram",
            result.lineage_names,
            components=comp, mov_stack=ms, extra=label.lower(),
        )
        os.makedirs(os.path.dirname(outfile), exist_ok=True)
        aurelogram(ds, title, outfile=outfile)

db.close()
print("done.")
