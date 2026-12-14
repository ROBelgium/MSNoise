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
# dv/v across a large earthquake: Ridgecrest 2019

The M6.4 of July 4 and the M7.1 of July 6, 2019, recorded at CI.JRC2 and
CI.TOW2 (20 km apart, 10–20 km from the rupture), 0.5–2 Hz, June 20 to
August 10. After the M7.1 the aftershocks replace the noise as the source of
the correlations: the CCFs no longer look like a reference taken before the
event, and dv/v against that reference cannot be measured. This notebook
shows it, then measures dv/v against a second reference taken after the
event.

- One project, two `refstack` config sets: `refstack_1` before the event
  (June 20 – July 3), `refstack_2` after it (July 21 – August 10). Every dv/v
  step then runs once per reference (one lineage each).
- Recipe: [dv/v across a large earthquake (recipe)](../how_tos.html#recipe-large-earthquake).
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
import numpy as np
import pandas as pd

from msnoise.demo.data import RIDGECREST, fetch_ridgecrest
from msnoise.project import MSNoiseProject

plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
work = os.environ.get("MSNOISE_NB_WORK", os.path.join(tempfile.gettempdir(), "msnoise_nb_ridgecrest"))
START, END = "2019-06-20", "2019-08-10"
EVENTS = {"M6.4": "2019-07-04 17:33", "M7.1": "2019-07-06 03:19"}
sds = fetch_ridgecrest(START, END)   # documentation data (SCEDC records), cached

p = MSNoiseProject.create(os.path.join(work, "large_earthquake"), sds, stations=RIDGECREST, overwrite=True,
                   startdate=START, enddate=END,
                   config={"preprocess.preprocess_components": "Z",
                           "preprocess.remove_response": "N",
                           "cc.components_to_compute": "ZZ",
                           "cc.components_to_compute_single_station": "",
                           "cc.keep_all": "N",
                           "filter.freqmin": 0.5, "filter.freqmax": 2.0, "filter.AC": "N",
                           "stack.mov_stack": "(('1D','1D'),('5D','1D'))",
                           "refstack.ref_begin": "2019-06-20", "refstack.ref_end": "2019-07-03",
                           "mwcs.freqmin": 0.5, "mwcs.freqmax": 2.0,
                           "wavelet.wct_freqmin": 0.5, "wavelet.wct_freqmax": 2.0,
                           "wavelet_dtt.wct_dtt_freqmin": 0.5, "wavelet_dtt.wct_dtt_freqmax": 2.0})
# the second reference: a new refstack set, wired like the first one
p.run("config", "create-set", "refstack")
p.config_set("refstack.2.ref_begin", "2019-07-21")
p.config_set("refstack.2.ref_end", "2019-08-10")
log = p.run_workflow()
print(next(line for line in log.splitlines() if "Run complete" in line))

os.chdir(p.project_dir)   # the output folder is relative to the project
proj = p   # create() returns the live project
PAIR, COMP = "CI.JRC2.--:CI.TOW2.--", "ZZ"


def one(x):
    """The single value of a result dictionary."""
    return next(iter(x.values())) if isinstance(x, dict) else x


def ref_name(res):
    return next(n for n in res.lineage_names if n.startswith("refstack"))


def shade(ax):
    for t in EVENTS.values():
        ax.axvline(pd.Timestamp(t), color="tab:red", lw=0.8, alpha=0.7)


# %% [markdown]
r"""
## 1 · Do the stacks still look like the reference?

The correlation of each daily stack with each reference, in the lag window
3–30 s on both sides. Before the event the daily stacks resemble the
pre-event reference; after the M7.1 the correlation with both references
drops to about zero, then rises towards the post-event reference over the
following weeks, and only partly towards the pre-event one.
"""

# %%
stacks = one(proj.list("stack")[0].get_ccf(pair=PAIR, components=COMP, mov_stack=("1D", "1D")))
lag = stacks.taxis.values
win = (np.abs(lag) >= 3) & (np.abs(lag) <= 30)
fig, ax = plt.subplots(figsize=(11, 3.5))
for res, c in zip(proj.list("refstack"), ("tab:blue", "tab:orange")):
    ref = one(res.get_ref(pair=PAIR, components=COMP)).values
    r = [np.corrcoef(s[win], ref[win])[0, 1] if np.isfinite(s).all() else np.nan
         for s in stacks.values]
    b, e = (res.params.refstack.ref_begin, res.params.refstack.ref_end)
    ax.plot(stacks.times, r, "o-", ms=3, color=c, label=f"{ref_name(res)} ({b} to {e})")
shade(ax)
ax.set(ylabel="correlation with the reference", ylim=(-0.3, 1))
ax.xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))
ax.legend(fontsize=8); fig.tight_layout(); plt.show()

# %% [markdown]
r"""
## 2 · dv/v against each reference

Stretching and the WCT, 5-day moving stacks, against each reference.

- **Stretching** returns NaN for most days after the M7.1 against the
  pre-event reference: the correlation with the stretched reference is
  below :confval:`stretching_dvv.dvv_quality_min`. That is the right answer:
  the stacks are not a stretched version of that reference. Against the
  post-event reference it gives values again once the stacks resemble it
  (section 1), and shows the slow recovery.
- **The WCT** keeps more days: its phase test
  (:confval:`wavelet_dtt.wct_pmax`) is passed by the frequencies where some
  of the noise wavefield survives. In the first weeks its values jump by
  several 0.1 % from one day to the next: with one pair they are not usable;
  on a network, read them with `n_pairs` and the error bars.
"""

# %%
fig, axes = plt.subplots(2, 1, figsize=(11, 6), sharex=True, sharey=True)
rows = []
for ax, cat in zip(axes, ("stretching_dvv", "wavelet_dtt_dvv")):
    for res, c in zip(sorted(proj.list(cat), key=ref_name), ("tab:blue", "tab:orange")):
        dvv = res.get_dvv(pair_type="CC", components=COMP)
        ds = next(v for k, v in dvv.items() if k[-1][0] == "5D")
        k = 1.0 if ds.attrs.get("dvv_unit") == "percent" else 100.0
        y = ds["mean"].to_series() * k
        ax.plot(y.index, y, "o-", ms=3, color=c, label=ref_name(res))
        after = y[y.index > pd.Timestamp(EVENTS["M7.1"])]
        rows.append((cat.split("_")[0], ref_name(res), f"{after.notna().mean():.0%}"))
    shade(ax)
    ax.axhline(0, color="k", lw=0.5)
    ax.set(ylabel="dv/v (%)", title=f"{cat.split('_')[0]}, 5-day stacks")
    ax.legend(fontsize=8)
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%m-%d"))
fig.tight_layout(); plt.show()
print(pd.DataFrame(rows, columns=["method", "reference", "days with a value after the M7.1"])
      .to_string(index=False))

# %% [markdown]
r"""
## Reading the result

- **No value is often the right value.** When the stacks no longer match
  the reference, stretching returns NaN rather than a dv/v that is noise.
  Read the number of days with a value (and `n_pairs` on a network) with
  every curve, and check the WCT values right after the event pair by pair.
- **A reference after the event** makes the post-event evolution
  measurable. Its dv/v is relative to that period: it shows the recovery,
  not the coseismic drop.
- **The coseismic change** is the offset between the two references, which
  only means something if the wavefield has returned to its pre-event state
  (section 1: the correlation with the pre-event reference recovers). At
  these stations and in this band it does not within a month; a longer
  record, a lower band or the WCT per frequency
  (`msnoise cc dtt dvv plot wavelet-dvv -v heatmap`) see more.
- A rolling reference does not help here: consecutive days after the M7.1 do
  not correlate in this band either.
"""
