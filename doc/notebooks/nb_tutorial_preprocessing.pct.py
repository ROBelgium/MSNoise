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
# Tutorial 1: from noise records to a correlation function

Before two records are correlated, MSNoise normalises them in time
(clipping, one-bit or running-mean normalisation) and flattens their
spectrum (whitening). This tutorial shows what each choice does to the
records, in time and in frequency, and then to the correlation functions
(CCFs) of real data.

1. **Synthetic records**: each operation on one hour of noise, and why
   one-bit and clipping "ring".
2. **Real records** (Ridgecrest 2019, two stations 20 km apart): the same
   choices run by MSNoise, compared on CCFs before the M6.4 and during the
   aftershocks.

The parameters are in the `cc` step (`cc.time_norm_before_whiten`,
`cc.time_norm_after_whiten`, `cc.whitening`); the checks of the
cross-correlation against a known answer are in the benchmark
[Benchmark 02](nb_unit_02_cross_correlation.ipynb).
"""

# %%
import os
import tempfile
import warnings

import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
import numpy as np
import pandas as pd
from obspy.core import AttribDict
from scipy.fft import irfft, rfft, rfftfreq
from scipy.signal import butter, sosfiltfilt

from msnoise.core.signal import _ramn, winsorizing

warnings.simplefilter("ignore")
plt.rcParams.update({"figure.dpi": 100, "axes.grid": True, "grid.alpha": 0.3})
FS = 20.0
BAND = (0.5, 2.0)           # the analysis band of the real-data part
rng = np.random.default_rng(3)


def bp(x, band, fs=FS):
    return sosfiltfilt(butter(4, band, "bandpass", fs=fs, output="sos"), x)


def params(**kw):
    """Minimal parameter object for the MSNoise functions used here."""
    cc = dict(cc_sampling_rate=FS, ramn_window=2.5, ramn_eqfilt="")
    cc.update(kw)
    return AttribDict(cc=AttribDict(cc))


def whiten(x, band, fs=FS, taper=0.1):
    """Spectral whitening: unit amplitude in *band* (cosine edges), phase kept.

    A short version of what MSNoise does (msnoise.core.compute.whiten2,
    whitening_type B), written out to show the operation; part 2 runs the
    package itself on real data.
    """
    X = rfft(x)
    f = rfftfreq(x.size, 1 / fs)
    w = np.zeros_like(f)
    w[(f >= band[0]) & (f <= band[1])] = 1
    lo = (f >= band[0] - taper) & (f < band[0])
    hi = (f > band[1]) & (f <= band[1] + taper)
    w[lo] = 0.5 * (1 - np.cos(np.pi * (f[lo] - band[0] + taper) / taper))
    w[hi] = 0.5 * (1 + np.cos(np.pi * (f[hi] - band[1]) / taper))
    return irfft(w * np.exp(1j * np.angle(X)), x.size)


def spectrum(x, fs=FS):
    return rfftfreq(x.size, 1 / fs), np.abs(rfft(x * np.hanning(x.size))) / x.size

# %% [markdown]
r"""
## 1 · One hour of synthetic noise

A record like most seismic stations see: a strong secondary microseism
(0.2 Hz), weaker noise above 0.5 Hz (the band we will correlate), and one
earthquake 50 times larger than the noise.
"""

# %%
n = int(3600 * FS)
t = np.arange(n) / FS
micro = 6 * bp(rng.standard_normal(n), (0.15, 0.25))
high = bp(rng.standard_normal(n), (0.5, 4.0))
quake = np.zeros(n)
i0 = int(1500 * FS)
k = np.arange(int(120 * FS))
quake[i0:i0 + k.size] = 50 * np.exp(-k / FS / 20) * bp(rng.standard_normal(k.size), (0.5, 5))
x = micro + high + quake

schemes = {
    "raw": lambda d: d,
    "clip 3 × RMS (default, before the whitening)": lambda d: winsorizing(d.copy(), 3.0),
    "one-bit, broadband": lambda d: np.sign(d),
    "one-bit, after band-pass": lambda d: np.sign(bp(d, BAND)),
    "RAMN 2.5 s (Bensen 2007)": lambda d: _ramn(d.copy(), params()),
    "whitening only": lambda d: whiten(d, BAND),
}
out = {k_: f(x) for k_, f in schemes.items()}

fig, ax = plt.subplots(len(out), 2, figsize=(12, 13), gridspec_kw=dict(width_ratios=[1.6, 1]))
for i, (name, y) in enumerate(out.items()):
    ax[i, 0].plot(t / 60, y, lw=0.3, color=tok("muted"))
    ax[i, 0].set_ylabel(name, rotation=0, ha="right", fontsize=9)
    f, a = spectrum(y)
    ax[i, 1].loglog(f[1:], a[1:] / a[1:].max(), lw=0.6)
    ax[i, 1].axvspan(*BAND, color="C2", alpha=0.1)
    ax[i, 1].set_ylim(1e-5, 2)
ax[-1, 0].set_xlabel("minutes")
ax[-1, 1].set_xlabel("frequency (Hz)")
ax[0, 1].set_title("amplitude spectrum (normalised); green: 0.5–2 Hz", fontsize=9)
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
What to see:

- **Clipping at 3 × RMS** cuts the earthquake to the level of the
  microseism, which dominates the RMS: the earthquake still stands out in
  0.5–2 Hz, where the noise is weaker.
- **One-bit on the broadband trace** keeps only the sign. The microseism
  sets the sign almost everywhere, so the record becomes a square wave of the
  microseism: the 0.5–2 Hz noise is mostly lost.
- **One-bit after the band-pass** and **RAMN** equalise the amplitude in
  time without that loss.
- **Whitening** flattens the spectrum in the band; it does not remove the
  earthquake (its spectrum is flattened like the rest).

## 2 · Why one-bit and clipping ring

The sign of a sine is a square wave, whose Fourier series has the odd
harmonics only:

$$
\mathrm{sign}(\sin \omega t) = \frac{4}{\pi}\left(\sin \omega t +
\frac{1}{3}\sin 3\omega t + \frac{1}{5}\sin 5\omega t + \dots\right).
$$

For a 0.2 Hz microseism the harmonics are at 0.6, 1.0, 1.4, 1.8 Hz: inside
the analysis band. Clipping does the same, with weaker harmonics the less of
the waveform is cut. These harmonics are correlated between stations (they
come from the microseism, which is correlated), so they add an extra,
spurious signal to the CCF in the band, with the timing of the microseism.
"""

# %%
s = np.sin(2 * np.pi * 0.2 * t)
cases = {"sine 0.2 Hz": s, "one-bit": np.sign(s),
         "clip at 0.5 × amplitude": np.clip(s, -0.5, 0.5),
         "clip at 0.9 × amplitude": np.clip(s, -0.9, 0.9)}
fig, ax = plt.subplots(1, 2, figsize=(12, 3.6), gridspec_kw=dict(width_ratios=[1, 1.4]))
for name, y in cases.items():
    ax[0].plot(t[:int(10 * FS)], y[:int(10 * FS)], label=name)
    f, a = spectrum(y)
    ax[1].semilogy(f, a / spectrum(s)[1].max(), label=name, lw=0.8)
ax[0].set(xlabel="s", title="time")
ax[0].legend(fontsize=7, loc="lower left")
ax[1].axvspan(*BAND, color="C2", alpha=0.1)
ax[1].set(xlim=(0, 3), ylim=(1e-4, 2), xlabel="frequency (Hz)",
          title="spectrum, relative to the sine")
fig.tight_layout()
plt.show()
for name, y in cases.items():
    f, a = spectrum(y)
    a /= spectrum(s)[1].max()
    print(f"{name:25s} amplitude at 0.6 / 1.0 / 1.4 Hz: " +
          " / ".join(f"{a[np.argmin(abs(f - h))]:.3f}" for h in (0.6, 1.0, 1.4)))

# %% [markdown]
r"""
One-bit puts 42 % of the microseism amplitude at 0.6 Hz ($4/3\pi$) and
25 % at 1 Hz; clipping at half the amplitude, 14 % and 3 %; at 90 %, about
3 % and 2 %. This is the reason for
`cc.time_norm_after_whiten`: normalising *after* the whitening in the
analysis band removes the microseism first.

## 3 · Real records: Ridgecrest 2019

Two stations of the CI network, JRC2 and TOW2, 20 km apart, vertical.
2019-06-27 to 07-09: seven days before the M6.4 (July 4), the two
earthquakes, and three days of aftershocks after the M7.1 (July 6). The data
are SCEDC records (from the documentation data, see the box below).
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

from obspy import read
day_pre, day_post = DAYS[3], DAYS[-2]
fig, ax = plt.subplots(2, 1, figsize=(12, 4.5), sharex=True)
for a_, d in zip(ax, (day_pre, day_post)):
    u = UTCDateTime(d.strftime("%Y-%m-%d"))
    tr = read(f"{sds}/{u.year}/CI/JRC2/BHZ.D/CI.JRC2..BHZ.D.{u.year}.{u.julday:03d}")[0]
    tr.detrend("demean")
    a_.plot(tr.times() / 3600, tr.data, lw=0.2, color=tok("muted"))
    a_.set_title(f"CI.JRC2, {d.date()}", loc="left", fontsize=9)
ax[-1].set_xlabel("hours")
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 4 · The same choices, run by MSNoise

One project, one `cc` config set per choice (``msnoise config copy-set``),
the same preprocessing, filter (0.5–2 Hz) and daily stacks:

| set | time_norm_before_whiten | time_norm_after_whiten | whitening |
|---|---|---|---|
| cc_1 | 3 (clip at 3 × RMS) | −2 (RAMN, in the band) | A (**defaults**) |
| cc_2 | 0 (none) | 0 | N (raw) |
| cc_3 | −1 (one-bit, broadband) | 0 | A |
| cc_4 | 0 | −1 (one-bit, in the band) | A |
| cc_5 | −2 (RAMN, broadband, 2.5 s) | 0 | A |
"""

# %%
from msnoise.project import MSNoiseProject

p = MSNoiseProject.create(os.path.join(work, "tutorial1"), sds, stations=STATIONS, overwrite=True,
                   startdate=str(DAYS[0].date()), enddate=str(DAYS[-1].date()),
                   config={"preprocess.preprocess_components": "Z",
                           "preprocess.remove_response": "N",
                           "cc.components_to_compute": "ZZ",
                           "cc.components_to_compute_single_station": "",
                           "cc.keep_all": "N",
                           "filter.freqmin": BAND[0], "filter.freqmax": BAND[1],
                           "filter.AC": "N"})
setups = {2: {"time_norm_before_whiten": 0, "time_norm_after_whiten": 0,
              "whitening": "N"},
          3: {"time_norm_before_whiten": -1, "time_norm_after_whiten": 0},
          4: {"time_norm_before_whiten": 0, "time_norm_after_whiten": -1},
          5: {"time_norm_before_whiten": -2, "time_norm_after_whiten": 0,
              "ramn_window": 2.5}}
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
labels = {1: "defaults (clip, RAMN in the band)", 2: "raw", 3: "one-bit broadband",
          4: "one-bit in the band", 5: "RAMN broadband"}
ccf = {}
for n_ in labels:
    r = MSNoiseResult.from_ids(db, preprocess=1, cc=n_, filter=1, stack=1)
    da = r.get_ccf("CI.JRC2.--:CI.TOW2.--", "ZZ", ("1D", "1D"))
    ccf[n_] = da
taxis = ccf[1].taxis.values
times = pd.DatetimeIndex(ccf[1].times.values)
pre = times < "2019-07-04"
post = times >= "2019-07-07"

# %% [markdown]
r"""
## 5 · Daily CCFs, in time and frequency

Grey: the seven days before the M6.4; orange: July 4–6 (the two
earthquakes); red: the aftershocks, from July 7. Each trace is normalised to
its maximum.
"""

# %%
fig, ax = plt.subplots(len(labels), 2, figsize=(12, 13), gridspec_kw=dict(width_ratios=[1.6, 1]))
for i, (n_, name) in enumerate(labels.items()):
    X = ccf[n_].values
    for j, (d, x) in enumerate(zip(times, X)):
        if not np.isfinite(x).all():
            continue
        col = "0.4" if pre[j] else (tok("alert") if post[j] else "C1")
        ax[i, 0].plot(taxis, x / np.abs(x).max() + 1.2 * j, lw=0.5, color=col)
        f, a = spectrum(x)
        ax[i, 1].semilogy(f, a / a.max(), lw=0.5, color=col)
    ax[i, 0].set(xlim=(-60, 60), yticks=[])
    ax[i, 0].set_ylabel(name, rotation=0, ha="right", fontsize=9)
    ax[i, 1].set(xlim=(0, 4), ylim=(1e-3, 1.5))
    ax[i, 1].axvspan(*BAND, color="C2", alpha=0.1)
ax[-1, 0].set_xlabel("lag (s)")
ax[-1, 1].set_xlabel("frequency (Hz)")
fig.tight_layout()
plt.show()

# %% [markdown]
r"""
## 6 · An honest comparison

Three measures per choice, on the daily CCFs:

- **Match**: correlation of a day with the mean of the *other* pre-event
  days (lags ±60 s). How reproducible the CCF is from one day to the next;
  for dv/v, the higher the better.
- **SNR**: largest amplitude in the direct-wave window (|lag| 3–15 s) over
  the RMS at long lags (|lag| 60–110 s), where the CCF holds only noise.
"""

# %%
def metrics(X):
    sig = (np.abs(taxis) >= 3) & (np.abs(taxis) <= 15)
    noi = (np.abs(taxis) >= 60) & (np.abs(taxis) <= 110)
    win = np.abs(taxis) <= 60
    ok = np.isfinite(X).all(1)
    rows = []
    for j in np.where(ok)[0]:
        others = ok & pre & (np.arange(len(X)) != j)
        ref = X[others].mean(0)
        x = X[j]
        rows.append(dict(
            day=times[j], pre=pre[j], post=post[j],
            match=np.corrcoef(x[win], ref[win])[0, 1],
            snr=np.abs(x[sig]).max() / np.sqrt(np.mean(x[noi] ** 2))))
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

The table gives the numbers for this pair and band; the general points:

- **Some normalisation is needed.** Without it ("raw"), a few hours with
  large signals (local earthquakes) dominate each day: the daily CCF is that
  of those events, different every day (match about 0), although its SNR
  is high. SNR alone is not a measure of quality.
- **Where one-bit is applied matters.** On the broadband trace it is
  controlled by the microseism (section 2): it rings into the band and loses
  the 0.5–2 Hz noise. Applied in the band (``time_norm_after_whiten = -1``) it
  behaves like the others.
- **During the aftershocks no choice restores the pre-event CCF**: the
  aftershocks are the dominant, localised source, not the noise (see
  [the large-earthquake recipe](../how_tos.rst#dv-v-across-a-large-earthquake)). Normalisation reduces their
  weight; it does not remove them.

More: the convergence of the CCFs with the number of windows
([Tutorial 2](nb_tutorial_stacking.ipynb)), CC against PCC
([Tutorial 3](nb_tutorial_cc_pcc.ipynb)), and why one-bit on a broadband
record "rings" ([Tutorial 4](nb_tutorial_onebit.ipynb)).
"""
