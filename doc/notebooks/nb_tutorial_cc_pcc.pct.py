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
# Tutorial 3: classical correlation (CC) against phase correlation (PCC)

MSNoise computes two kinds of correlation (`cc.cc_type`):

- **CC**, the classical cross-correlation, computed in the frequency domain
  on records that were normalised in time and whitened
  ([Tutorial 1](nb_tutorial_preprocessing.ipynb));
- **PCC**, the phase cross-correlation of Schimmel (1999), in the fast
  version of Ventosa et al. (2019): each record is replaced by its
  *instantaneous phase*, so all amplitudes are discarded.

This tutorial shows what PCC does to a record, how CC and PCC react to an
earthquake, and how they compare on real data (Ridgecrest 2019, the pair of
Tutorial 1).
"""

# %%
import os
import tempfile
import warnings

import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
import numpy as np
import pandas as pd
from scipy.fft import irfft, rfft, rfftfreq
from scipy.signal import butter, hilbert, sosfiltfilt

from msnoise.core.compute import pcc_xcorr
from msnoise.core.signal import winsorizing

warnings.simplefilter("ignore")
plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
FS = 20.0
BAND = (0.5, 2.0)
rng = np.random.default_rng(7)


def bp(x, band=BAND, fs=FS):
    return sosfiltfilt(butter(4, band, "bandpass", fs=fs, output="sos"), x)


def spectrum(x, fs=FS):
    return rfftfreq(x.size, 1 / fs), np.abs(rfft(x * np.hanning(x.size))) / x.size


def cc(a, b, maxlag):
    """Classical cross-correlation, normalised by the energies (lags ±maxlag samples).

    A short version of msnoise.core.compute.myCorr2 (zero padded here),
    written out to show the operation; part 2 runs the package on real data.
    """
    n = a.size + maxlag
    c = irfft(np.conj(rfft(a, n)) * rfft(b, n), n)
    c = np.concatenate([c[-maxlag:], c[:maxlag + 1]])
    return c / np.sqrt(np.sum(a ** 2) * np.sum(b ** 2))


def pcc(a, b, maxlag):
    """PCC2, as computed by MSNoise (msnoise.core.compute.pcc_xcorr)."""
    return pcc_xcorr(np.vstack([a, b]), maxlag, None, [("ab", 0, 1)])["ab"]

# %% [markdown]
r"""
## 1 · What PCC does to a record

PCC uses the analytic signal $x_a(t) = x(t) + i\,\mathcal{H}[x](t)$
($\mathcal{H}$: Hilbert transform) and keeps only its phase:

$$\phi(t) = \frac{x_a(t)}{|x_a(t)|}, \qquad
\mathrm{PCC}(\tau) = \frac{1}{N}\,\mathrm{Re}\sum_t \phi_1^*(t)\,\phi_2(t+\tau).$$

$|\phi| = 1$ at every sample: a large earthquake and quiet noise weigh the
same. It is close to one-bit normalisation, with two differences: it uses
the phase of the *band-passed* record (MSNoise band-passes before PCC), and
the phase varies smoothly, so the real part of $\phi$ stays a band-limited
oscillation that rings much less than a square wave.
"""

# %%
n = int(600 * FS)
t = np.arange(n) / FS
x = bp(rng.standard_normal(n))
k = np.arange(int(60 * FS))
i0 = int(300 * FS)
x[i0:i0 + k.size] += 30 * np.exp(-k / FS / 10) * bp(rng.standard_normal(k.size))
phi = hilbert(x) / np.abs(hilbert(x))

fig, ax = plt.subplots(3, 2, figsize=(12, 7), gridspec_kw=dict(width_ratios=[1.6, 1]))
for i, (name, y) in enumerate((("band-passed record", x),
                               ("one-bit", np.sign(x)),
                               ("PCC: Re φ(t)", phi.real))):
    ax[i, 0].plot(t, y, lw=0.4, color=tok("muted"))
    ax[i, 0].set_ylabel(name, rotation=0, ha="right", fontsize=9)
    ax[i, 0].set_xlim(280, 330)
    f, a = spectrum(y)
    ax[i, 1].semilogy(f, a / a.max(), lw=0.6)
    ax[i, 1].axvspan(*BAND, color="C2", alpha=0.1)
    ax[i, 1].set(xlim=(0, 8), ylim=(1e-4, 1.5))
ax[-1, 0].set_xlabel("time (s), around the start of the earthquake")
ax[-1, 1].set_xlabel("frequency (Hz)")
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
The earthquake, 30 times larger than the noise, is gone from both the
one-bit and the phase records. Both leak energy out of the band, the phase
record five to ten times less than one-bit. One side effect: the Hilbert
transform is not local in time, so a few seconds *before* the earthquake the
phase already follows the earthquake (the smooth stretch before 300 s).

## 2 · An earthquake in one window

Two stations record the same noise, the second with a delay of 7 s (the
"Green's function" we want), plus some local noise. In window 1 an
earthquake reaches station 2 three seconds *before* station 1, with 30
times the noise amplitude.
"""

# %%
lag_true, lag_eq, maxlag = 7.0, -3.0, int(30 * FS)
taxis = np.arange(-maxlag, maxlag + 1) / FS


def window(quake, seed):
    r = np.random.default_rng(seed)
    src = bp(r.standard_normal(n + int(lag_true * FS)))
    s1 = src[int(lag_true * FS):] + 0.5 * bp(r.standard_normal(n))
    s2 = src[:n] + 0.5 * bp(r.standard_normal(n))
    if quake:
        q = np.zeros(n + int(abs(lag_eq) * FS))
        q[i0:i0 + k.size] = 30 * np.exp(-k / FS / 10) * bp(r.standard_normal(k.size))
        s2 = s2 + q[int(abs(lag_eq) * FS):][:n]
        s1 = s1 + q[:n]
    return s1, s2


a, b = window(True, 1)
res = {"CC, no normalisation": cc(a, b, maxlag),
       "CC, clip 3 × RMS": cc(winsorizing(a.copy(), 3.0), winsorizing(b.copy(), 3.0), maxlag),
       "CC, one-bit": cc(np.sign(a), np.sign(b), maxlag),
       "PCC": pcc(a, b, maxlag)}
fig, ax = plt.subplots(len(res), 1, figsize=(10, 7), sharex=True)
for a_, (name, c) in zip(ax, res.items()):
    a_.plot(taxis, c, lw=0.8, color=tok("muted"))
    a_.axvline(lag_true, color="C0", ls="--", lw=1)
    a_.axvline(lag_eq, color=tok("alert"), ls="--", lw=1)
    a_.set_title(name, loc="left", fontsize=9)
ax[-1].set_xlabel("lag (s); blue: the noise (+7 s), red: the earthquake (−3 s)")
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
Without normalisation, the CC is the correlation of the earthquake: one
peak at −3 s, nothing at +7 s. Clipping at 3 × RMS keeps a part of it (the
clipped earthquake still lasts a minute at three times the noise). One-bit
and PCC give the noise peak back.

## 3 · Stacking windows

A day holds 48 windows of 30 minutes; say 5 of them contain an earthquake.
The fraction of the stack that is noise, not earthquake, is what matters for
the Green's function.
"""

# %%
W = {name: [] for name in ("CC, clip 3 × RMS", "CC, one-bit", "PCC")}
for j in range(48):
    a, b = window(j % 10 == 0, 100 + j)
    W["CC, clip 3 × RMS"].append(cc(winsorizing(a.copy(), 3.0), winsorizing(b.copy(), 3.0), maxlag))
    W["CC, one-bit"].append(cc(np.sign(a), np.sign(b), maxlag))
    W["PCC"].append(pcc(a, b, maxlag))
fig, ax = plt.subplots(figsize=(10, 3.5))
for i, (name, v) in enumerate(W.items()):
    s = np.mean(v, 0)
    ax.plot(taxis, s / np.abs(s).max() + 2.2 * i, lw=0.8, label=name)
    ip, iq = np.argmin(np.abs(taxis - lag_true)), np.argmin(np.abs(taxis - lag_eq))
    print(f"{name:18s} peak at +7 s / peak at −3 s: {abs(s[ip]) / abs(s[iq]):5.1f}")
ax.axvline(lag_true, color="C0", ls="--", lw=1)
ax.axvline(lag_eq, color=tok("alert"), ls="--", lw=1)
ax.set(yticks=[], xlabel="lag (s)", title="stack of 48 windows, 5 with an earthquake")
ax.legend(fontsize=8, loc="upper left")
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 4 · Real records: Ridgecrest 2019

The pair and days of [Tutorial 1](nb_tutorial_preprocessing.ipynb) (CI.JRC2
and CI.TOW2, 2019-06-27 to 07-09, 0.5–2 Hz). Three `cc` sets:

| set | cc_type | time_norm_before / after_whiten | whitening |
|---|---|---|---|
| cc_1 | CC | 3 (clip at 3 × RMS) / −2 (RAMN) | A (**defaults**) |
| cc_2 | PCC | 3 / −2 (no effect on PCC: phase only) | A |
| cc_3 | PCC | 0 / 0 (none) | N (PCC alone) |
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
from msnoise.demo.data import RIDGECREST, fetch_ridgecrest

work = os.environ.get("MSNOISE_NB_WORK", os.path.join(tempfile.gettempdir(), "msnoise_nb_ridgecrest"))
STATIONS = RIDGECREST
DAYS = list(pd.date_range("2019-06-27", "2019-07-09"))
sds = fetch_ridgecrest(DAYS[0], DAYS[-1])   # documentation data (SCEDC records), cached

from msnoise.project import MSNoiseProject

p = MSNoiseProject.create(os.path.join(work, "tutorial3"), sds, stations=STATIONS, overwrite=True,
                   startdate=str(DAYS[0].date()), enddate=str(DAYS[-1].date()),
                   config={"preprocess.preprocess_components": "Z",
                           "preprocess.remove_response": "N",
                           "cc.components_to_compute": "ZZ",
                           "cc.components_to_compute_single_station": "",
                           "cc.keep_all": "N",
                           "filter.freqmin": BAND[0], "filter.freqmax": BAND[1],
                           "filter.AC": "N"})
setups = {2: {"cc_type": "PCC"},
          3: {"cc_type": "PCC", "time_norm_before_whiten": 0,
              "time_norm_after_whiten": 0, "whitening": "N"}}
for n_, values in setups.items():
    p.run("config", "copy-set", "cc", 1, "cc", n_)
    for k_, v in values.items():
        p.config_set(f"cc.{n_}.{k_}", v)
log = p.run_workflow("--until", "stack")
print(next(line for line in log.splitlines() if "Run complete" in line))

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

os.chdir(p.project_dir)
db = connect()
labels = {1: "CC (defaults)", 2: "PCC, clip + whitening", 3: "PCC alone"}
ccf = {n_: MSNoiseResult.from_ids(db, preprocess=1, cc=n_, filter=1, stack=1)
       .get_ccf("CI.JRC2.--:CI.TOW2.--", "ZZ", ("1D", "1D")) for n_ in labels}
lags = ccf[1].taxis.values
times = pd.DatetimeIndex(ccf[1].times.values)
pre = times < "2019-07-04"
post = times >= "2019-07-07"

fig, ax = plt.subplots(1, len(labels), figsize=(13, 5), sharey=True)
for a_, (n_, name) in zip(ax, labels.items()):
    for j, xx in enumerate(ccf[n_].values):
        if np.isfinite(xx).all():
            col = "0.4" if pre[j] else (tok("alert") if post[j] else "C1")
            a_.plot(lags, xx / np.abs(xx).max() + 1.2 * j, lw=0.5, color=col)
    a_.set(xlim=(-60, 60), yticks=[], xlabel="lag (s)", title=name)
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
Grey: before the M6.4; orange: July 4–6; red: aftershocks, from July 7.
The same measures as in Tutorial 1: **match** (correlation with the mean of
the other pre-event days, ±60 s) and **SNR** (direct-wave window over long
lags).
"""

# %%
def metrics(X):
    sig = (np.abs(lags) >= 3) & (np.abs(lags) <= 15)
    noi = (np.abs(lags) >= 60) & (np.abs(lags) <= 110)
    win = np.abs(lags) <= 60
    ok = np.isfinite(X).all(1)
    rows = []
    for j in np.where(ok)[0]:
        ref = X[ok & pre & (np.arange(len(X)) != j)].mean(0)
        rows.append(dict(pre=pre[j], post=post[j],
                         match=np.corrcoef(X[j][win], ref[win])[0, 1],
                         snr=np.abs(X[j][sig]).max() / np.sqrt(np.mean(X[j][noi] ** 2))))
    return pd.DataFrame(rows)


tab = {}
for n_, name in labels.items():
    m = metrics(ccf[n_].values)
    tab[name] = {"match, before": m[m.pre].match.median(),
                 "match, aftershocks": m[m.post].match.median(),
                 "SNR, before": m[m.pre].snr.median(),
                 "SNR, aftershocks": m[m.post].snr.median()}
pd.DataFrame(tab).T.round(2)

# %% [markdown]
r"""
## Reading the result

- **PCC needs no normalisation in time.** It is amplitude-free by
  construction: on the synthetic, PCC alone removes the earthquake as well
  as one-bit, much better than clipping (section 3).
- **Whitening changes what the CCF is made of.** The two whitened sets
  (CC and PCC) look alike: flat spectra over 0.5–2 Hz, with arrivals at
  35–50 s, probably from a persistent local source that whitening brings
  up. "PCC alone" keeps the natural spectrum, dominated by the low end of
  the band: smoother CCFs, mostly the direct waves, and the best day-to-day
  match on this pair. Which is better depends on the use: whitening gives a
  broader band for dv/v at several frequencies.
- **SNR again is not quality.** During the aftershocks CC has the highest
  SNR and a match of zero: the "signal" is the aftershocks.
- **PCC amplitudes are not CC amplitudes.** PCC is bounded by 1 and the
  biased estimator tapers it with the lag: compare shapes and arrival
  times, not amplitudes. For dv/v (a relative measure) this does not matter.
- **During the aftershocks neither recovers the pre-event CCF.** The
  aftershocks are not a short transient in one window but the dominant
  source for days: amplitude normalisation, of any kind, cannot turn them
  into diffuse noise.
- **Autocorrelations** use PCC by default
  (`cc.cc_type_single_station_AC`): the amplitude changes of one station
  over time do not enter the CCF.

References: Schimmel (1999), *BSSA* 89; Ventosa, Schimmel and Stutzmann
(2019), *SRL* 90. More: [Tutorial 2](nb_tutorial_stacking.ipynb) (stacking).
"""
