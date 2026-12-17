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
# Case study: three-component records

What MSNoise gives from three-component stations, beyond ZZ correlations:
noise levels (PSD and RMS), the H/V spectral ratio computed two ways, and
cross-correlations rotated to the radial and transverse directions with
their particle motion.

- **Data:** the "3C" test dataset of MSNoise: network PF (Piton de la
  Fournaise volcano observatory, La Reunion), stations CSS, FJS and FOR,
  3.6 to 4.3 km apart, channels HHE, HHN, HHZ at 20 Hz, 3 days
  (2014-06-20 to 06-22), with StationXML responses. About 180 MB,
  downloaded once and cached (`msnoise.demo.data.fetch_testdata`).
- **MSNoise:** one project, the whole workflow, then `msnoise cc rotate`.
  About 4 minutes.

Three days are enough to show the methods, not to interpret the results:
the daily and weekly noise cycles, and the stability of H/V, need weeks to
months of data.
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
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from msnoise.plots.theme import tok
from matplotlib.ticker import NullFormatter, ScalarFormatter
from scipy.signal.windows import parzen
from IPython.display import Image, display

from msnoise.project import MSNoiseProject
from msnoise.demo.data import fetch_testdata

warnings.simplefilter("ignore")
work = os.environ.get("MSNOISE_NB_WORK", tempfile.gettempdir())
work = os.path.join(work, "msnoise_nb_3c")
data, resp = fetch_testdata("3C")     # cached after the first run
print(data)

# %% [markdown]
r"""
## The project

The responses, station coordinates and channels come from the StationXML
files. The parameters differ from the defaults where the three components
must keep their relative amplitudes, which both H/V and the rotation
need:

- `preprocess.remove_response = Y`: the three channels in the same physical
  unit.
- `cc.whitening = N` and both `cc.time_norm_before_whiten` and
  `cc.time_norm_after_whiten` = 0: no spectral or temporal
  normalisation, which would act on each component separately.
- `cc.cc_type_single_station_AC = CC`: the phase cross-correlation (PCC,
  the default for autocorrelations) discards the amplitudes, and H/V would
  be close to 1.
- `cc.components_to_compute`: the nine combinations of Z, E and N, needed
  for the rotation; `cc.components_to_compute_single_station = ZZ,EE,NN`,
  the three autocorrelations for H/V.
- `cc.rotation_components`: the rotated components that `msnoise cc rotate`
  writes.
- Two filters: filter 1, 0.1 to 1.0 Hz, for the cross-correlations between
  stations (`filter.CC = Y`); filter 2, 0.2 to 8.0 Hz, for the
  autocorrelations (`filter.AC = Y`).
- Moving stacks of 1 day and 2 hours.
- `psd_rms.psd_rms_frequency_ranges`: bands below the Nyquist frequency of
  10 Hz (the default bands go up to 40 Hz).

The dv/v steps are removed from the workflow: three days are too short for
a dv/v time series. `msnoise config check` then reports no problem.
"""

# %%
p = MSNoiseProject.create(
    os.path.join(work, "project"), data, structure="SDS",
    stationxml=sorted(glob.glob(os.path.join(resp, "*.xml"))),
    startdate="2014-06-20", enddate="2014-06-22", overwrite=True,
    config={"preprocess.remove_response": "Y",
            "cc.whitening": "N",
            "cc.time_norm_before_whiten": 0,
            "cc.time_norm_after_whiten": 0,
            "cc.cc_type_single_station_AC": "CC",
            "cc.components_to_compute": "ZZ,ZE,ZN,EZ,EE,EN,NZ,NE,NN",
            "cc.components_to_compute_single_station": "ZZ,EE,NN",
            "cc.rotation_components": "ZZ,ZR,ZT,RZ,RR,RT,TZ,TR,TT",
            "stack.mov_stack": "(('1D','1D'),('2h','2h'))",
            "filter.CC": "Y", "filter.AC": "N",
            "psd_rms.psd_rms_frequency_ranges":
                "[(0.1, 1.0), (1.0, 4.0), (4.0, 9.0)]"})
p.run("config", "copy-set", "filter", 1, "filter", 2)
for key, value in {"freqmin": 0.2, "freqmax": 8.0, "CC": "N", "AC": "Y"}.items():
    p.config_set(f"filter.2.{key}", value)
for category in ("mwcs_dtt_dvv", "mwcs_dtt", "mwcs", "stretching_dvv",
                 "stretching", "wavelet_dtt_dvv", "wavelet_dtt", "wavelet"):
    p.run("config", "delete-set", category, 1, "--confirm",
                    "--cascade")
print(p.config_check())

p.run_workflow()
jobs = p.info()
assert "Failed: 0" in jobs, jobs
# rotate the stacks and references of filter 1 (the inter-station band)
log = p.run("cc rotate -f 1 -m 1")
print("\n".join(line.split("]: ")[-1] for line in log.splitlines()
                if "refstack" in line))
os.chdir(p.project_dir)


def run_plot(*args, png):
    """Run an ``msnoise`` plot command in the project and show its PNG(s).

    Some commands add a suffix to the file name (``rms_timeseries.png``).
    """
    p.run(*args, "--no-show", "-o", png)
    for fn in sorted(glob.glob(os.path.join(p.project_dir, os.path.splitext(png)[0] + "*.png"))):
        display(Image(filename=fn))


def log_freq_axis(ax, ticks=(0.2, 0.5, 1, 2, 5)):
    """Log frequency axis with plain tick labels."""
    ax.set_xscale("log")
    ax.set_xticks(ticks)
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.xaxis.set_minor_formatter(NullFormatter())


# %% [markdown]
r"""
## Noise levels: PSD

The `psd` step computes the power spectral density of each channel in
segments of `psd.psd_ppsd_length` = 3600 s, after removing the response
(acceleration, in dB relative to 1 (m/s²)²/Hz). `msnoise stats plot-psd` draws
the percentiles over all segments and the spectrogram of one channel.

The spectrogram has strong energy between 1 and 10 Hz (periods 0.1 to 1 s)
from the evening of June 20 to the afternoon of June 21 (UTC). This is
most likely the volcanic tremor of the eruption of Piton de la Fournaise
that started on 2014-06-20. It is a strong, localised source: keep it in
mind for every result below.
"""

# %%
run_plot("stats", "plot-psd", "PF.FJS.00.HHZ", png="psd_FJS_HHZ.png")

# %% [markdown]
r"""
From Python, `get_psd` of the `psd` result returns one Dataset per day,
with dimensions `times` (the segments) and `periods` (s). Here the median
PSD of the three components of each station.
"""

# %%
from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

db = connect()
psd = MSNoiseResult.from_ids(db, psd=1)
STATIONS = ["PF.CSS.00", "PF.FJS.00", "PF.FOR.00"]


def load_psd(seed_id):
    """All days of one channel as a DataFrame (segments x frequency), dB."""
    days = psd.get_psd(seed_id=seed_id)
    df = pd.concat([days[d].PSD.to_pandas() for d in sorted(days)])
    df.columns = 1.0 / df.columns                # periods (s) to Hz
    return df.sort_index(axis=1)


psds = {f"{sta}.HH{c}": load_psd(f"{sta}.HH{c}") for sta in STATIONS
        for c in "ZEN"}
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
for ax, sta in zip(axes, STATIONS):
    for c, color in zip("ZEN", (tok("ink"), "C0", "C3")):
        med = psds[f"{sta}.HH{c}"].median()
        ax.semilogx(med.index, med.values, color=color, label=f"HH{c}")
    ax.set_title(sta, loc="left")
    ax.set_xlabel("frequency (Hz)")
    ax.set_xlim(0.02, 10)
    log_freq_axis(ax, (0.02, 0.1, 1, 10))
axes[0].set_ylabel("PSD, median (dB re 1 (m/s²)²/Hz)")
axes[0].legend()
fig.tight_layout()

# %% [markdown]
r"""
The horizontals are 5 to 10 dB above the vertical above 0.2 Hz at the three
stations. Below 0.1 Hz, the HHN channel of FJS is about 30 dB above its
HHE channel: a sensor problem (tilt or a mass off centre) on that
component, which matters for any use of FJS at long periods.
"""

# %% [markdown]
r"""
## Noise levels: RMS in frequency bands

The `psd_rms` step integrates each PSD over the bands of
`psd_rms.psd_rms_frequency_ranges` and stores the root-mean-square
amplitude, here in displacement (`psd_rms.psd_rms_type = DISP`), one value
per PSD segment. `msnoise stats plot-psd-rms` plots them; `--type` chooses the
figure. The PSD segments are 1 hour long, so the RMS is resampled to
1 hour (`--resample-freq 1h`; with the default of 30 minutes, every second
bin would be empty).
"""

# %%
run_plot("stats", "plot-psd-rms", "PF.CSS.00.HHZ", "PF.FJS.00.HHZ",
         "PF.FOR.00.HHZ", "--type", "timeseries", "--band", "4.0-9.0",
         "--timezone", "Indian/Reunion", "--resample-freq", "1h", png="rms.png")

# %% [markdown]
r"""
The same functions are in `msnoise.plots.psd_rms`. `load_rms` returns one
DataFrame per channel (index: UTC times, columns: the bands). A table of
the median and the 5th and 95th percentiles per channel shows at once
which station is the noisiest.
"""

# %%
from msnoise.plots.psd_rms import (DayNightWindow, load_rms, plot_gridmap,
                                   plot_timeseries)

rms_result = MSNoiseResult.from_ids(db, psd=1, psd_rms=1)
rms = load_rms(rms_result, None)
print("bands:", list(next(iter(rms.values())).columns))
BAND, SCALE, UNIT = "1.0-4.0", 1e9, "nm"
rows = []
for sid, df in rms.items():
    col = df[BAND] * SCALE
    rows.append({"channel": sid, "segments": len(col),
                 f"median ({UNIT})": round(col.median(), 2),
                 f"P5 ({UNIT})": round(col.quantile(0.05), 2),
                 f"P95 ({UNIT})": round(col.quantile(0.95), 2)})
pd.DataFrame(rows).set_index("channel")

# %% [markdown]
r"""
The time series of the three components of one station, and the
date x hour-of-day map of the vertical, in local time (UTC+4). The
day/night window (`DayNightWindow`) sets the hours used for the daytime
median. In the 1 to 4 Hz band the tremor raises the level by a factor of
about 10 for a day; the daily cycle of human noise is not visible under
it.

The clock plot and the daily plot (`--type clockplot`, `dailyplot`) show the
median per weekday and hour. With three days (a Friday, a Saturday and a
Sunday), each weekday has one day only: they are not shown here.
"""

# %%
day_night = DayNightWindow(day_start=7, day_end=19)
fjs = {sid: df for sid, df in rms.items() if sid.startswith("PF.FJS")}
plot_timeseries(fjs, band=BAND, scale=SCALE, unit=UNIT, day_night=day_night,
                time_zone="Indian/Reunion", resample_freq="1h", show=False)
plt.show()
fig = plot_gridmap({"PF.FJS.00.HHZ": rms["PF.FJS.00.HHZ"]}, band=BAND,
                   scale=SCALE, unit=UNIT, day_night=day_night,
                   time_zone="Indian/Reunion", resample_freq="1h", show=False)
# the function puts one tick per week; one per day for three days
fig.axes[0].xaxis.set_major_locator(mdates.DayLocator())
fig.axes[0].xaxis.set_major_formatter(mdates.DateFormatter("%Y-%m-%d"))
plt.show()

# %% [markdown]
r"""
## H/V from the PSDs

The H/V spectral ratio compares the horizontal and vertical noise power.
Following the diffuse-field definition (Sanchez-Sesma et al., 2011,
https://doi.org/10.1111/j.1365-246X.2011.05064.x), the horizontal powers are
summed, without the factor 1/2 of the quadratic mean:

$$H/V(f) = \sqrt{\frac{P_E(f) + P_N(f)}{P_Z(f)}}$$

`get_hvsr` of the `psd` result does, for each station:

1. read the PSDs of Z, E and N (dB, one row per one-hour segment) and keep
   the segments present on the three components;
2. convert to power, $P = 10^{\mathrm{dB}/10}$: averages and ratios are taken
   on power, not on dB (a mean of dB is a geometric mean of power);
3. take the ratio above for each segment (`freq=None`: a time-frequency map),
   or per group of segments (`freq="1D"`: one curve per day) with an
   `estimator`: `mean` (ratio of the mean powers, the default), `median` or
   `geometric` (of the segment ratios).

The unit (acceleration here) is the same on the three components and
cancels in the ratio.
"""

# %%
FMIN, FMAX = 0.2, 8.0
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
for ax, sta in zip(axes, STATIONS):
    hourly = psd.get_hvsr(sta, method="psd", freq=None, fmin=FMIN, fmax=FMAX).to_pandas()
    im = ax.pcolormesh(hourly.columns, hourly.index, hourly.values,
                       vmin=0, vmax=4, shading="nearest", rasterized=True)
    log_freq_axis(ax)
    ax.set_title(sta, loc="left")
    ax.set_xlabel("frequency (Hz)")
axes[0].set_ylabel("time (UTC)")
fig.colorbar(im, ax=axes, pad=0.01, label="H/V (PSD)")

# %% [markdown]
r"""
## H/V from the autocorrelations

Under the same diffuse-field assumption, the power spectrum of the
autocorrelation of a component is proportional to the imaginary part of
the Green's function at the station, for that component. The H/V ratio is
then computed from the autocorrelations EE, NN and ZZ, with the same
formula.

What `get_hvsr(method="ac")` does with each stack of ZZ, EE and NN
(:mod:`msnoise.core.hvsr`):

1. An autocorrelation $c(\tau)$ is real and even, $c(-\tau) = c(\tau)$,
   so its Fourier transform is real: the power spectrum
   $P(f) = \sum_\tau w(\tau)\, c(\tau)\, e^{-2\pi i f \tau}$.
2. MSNoise stores lags from −`maxlag` to +`maxlag`, lag 0 in the middle.
   The FFT expects lag 0 first: the positive lags go to the start of the
   buffer, the negative lags wrap to its end. The real part of the FFT is
   $P(f)$ (the imaginary part is zero, up to rounding).
3. $w(\tau)$, a Parzen window over ±`maxlag`, keeps $P(f) \ge 0$ and
   does not leak the strong microseism into the weak bands: this is the
   Blackman–Tukey estimate of the power spectrum.
   `maxlag` = 120 s sets the frequency resolution to about 1/120 Hz.
4. $H/V = \sqrt{(P_E + P_N) / P_Z}$, at each frequency.

The FFT is linear: the spectrum of a linear stack is the mean of the
spectra of its windows, so `estimator="mean"` on windows and the H/V of a
linear stack are the same thing. The next cell does steps 1–4 by hand for
one stack and compares with `get_hvsr`.

This only holds if the relative amplitudes of Z, E and N survive the
processing: no whitening, no temporal normalisation, CC (not PCC), linear
stacks, response removed (the project above). The autocorrelations are
read from filter 2 (0.2 to 8.0 Hz); outside that band the ratio is noise.
"""

# %%
ac = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=2, stack=1)


def hv_ac(sta, mov_stack):
    return ac.get_hvsr(sta, method="ac", mov_stack=mov_stack, fmin=FMIN,
                       fmax=FMAX).to_pandas()


# %% the same, by hand, for one 1-day stack of one station
sta = STATIONS[1]
fs = float(ac.params.cc.cc_sampling_rate)
nfft = 32 * 1024
power = {}
for comp in ("ZZ", "EE", "NN"):
    stacks = ac.get_ccf(pair=f"{sta}:{sta}", components=comp, mov_stack=("1D", "1D"))
    c = stacks.isel(times=0).values                   # lags −maxlag … +maxlag
    c = c * parzen(len(c))                            # step 3
    m = len(c) // 2                                   # index of lag 0
    buf = np.zeros(nfft)
    buf[:m + 1] = c[m:]                               # lags 0 … +maxlag
    buf[nfft - m:] = c[:m]                            # lags −maxlag … −dt, at the end
    power[comp] = np.fft.rfft(buf).real               # steps 1–2
freqs = np.fft.rfftfreq(nfft, 1 / fs)
by_hand = np.sqrt((power["EE"] + power["NN"]) / power["ZZ"])      # step 4

helper = ac.get_hvsr(sta, method="ac", mov_stack=("1D", "1D"), nfft=nfft).isel(times=0)
by_hand = np.interp(helper.frequency.values, freqs, by_hand)
print("largest relative difference:", float(np.max(np.abs(helper.values / by_hand - 1))))

# %%
hv_2h = {sta: hv_ac(sta, ("2h", "2h")) for sta in STATIONS}
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
for ax, sta in zip(axes, STATIONS):
    X = hv_2h[sta]
    im = ax.pcolormesh(X.columns, X.index, X.values, vmin=0, vmax=4,
                       shading="nearest", rasterized=True)
    log_freq_axis(ax)
    ax.set_title(sta, loc="left")
    ax.set_xlabel("frequency (Hz)")
axes[0].set_ylabel("end of the 2-hour stack (UTC)")
fig.colorbar(im, ax=axes, pad=0.01, label="H/V (autocorrelations)")

# %% [markdown]
r"""
The two maps show the same pattern. H/V is stable outside the tremor, and
changes during it, above 1 Hz: the tremor comes from one direction and one
source, and the wavefield is no longer diffuse. The diffuse-field
definition of H/V does not hold there, whatever the method. On a longer
dataset, such periods are excluded before averaging.
"""

# %% [markdown]
r"""
## The two estimates side by side

The mean H/V of each station over the three days, tremor included: the
mean of the daily curves, from the 1-day autocorrelation stacks and from
the PSDs.
"""

# %%
fig, axes = plt.subplots(1, 3, figsize=(13, 4), sharey=True)
for ax, sta in zip(axes, STATIONS):
    hv_day = hv_ac(sta, ("1D", "1D"))
    hv_psd = psd.get_hvsr(sta, method="psd", freq="1D", fmin=FMIN, fmax=FMAX).to_pandas()
    ax.semilogx(hv_day.columns, hv_day.mean(), color=tok("ink"), label="autocorrelations")
    ax.semilogx(hv_psd.columns, hv_psd.mean(), "C1", label="PSD ratio")
    log_freq_axis(ax)
    ax.set_xlim(FMIN, FMAX)
    ax.set_title(sta, loc="left")
    ax.set_xlabel("frequency (Hz)")
axes[0].set_ylabel("H/V")
axes[0].legend()
fig.tight_layout()

# %% [markdown]
r"""
## Rotated cross-correlations

`msnoise cc rotate` combines the nine Z/E/N correlations of a pair into the
radial (R, along the line between the stations) and transverse (T)
directions, with the azimuths from the station coordinates. It writes the
components listed in `cc.rotation_components` next to the others, for the
moving stacks and for the references. The dv/v steps then read them like
any other component.

The references of the pair FJS-FOR (3.6 km), 0.1 to 1.0 Hz: the base
tensor (Z, E, N) and the rotated one (Z, R, T), on the same amplitude
scale.
"""

# %%
ref = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1,
                             refstack=1)
pair = "PF.FJS.00:PF.FOR.00"
refs = ref.get_ref(pair=pair)
taxis = next(iter(refs.values())).taxis.values
amax = max(float(abs(refs[a + b]).max()) for a in "ZEN" for b in "ZEN")
print(f"{pair}: {ref.get_distance(pair):.1f} km")

fig, axes = plt.subplots(3, 6, figsize=(15, 6), sharex=True, sharey=True)
for k, (labels, color) in enumerate((("ZEN", "C0"), ("ZRT", "C3"))):
    for i, a in enumerate(labels):
        for j, b in enumerate(labels):
            ax = axes[i, 3 * k + j]
            if a + b in refs:
                ax.plot(taxis, refs[a + b] / amax, color=color, lw=0.7)
            ax.set_title(a + b, fontsize=9, color=color)
            ax.set_xlim(-20, 20)
for ax in axes[-1]:
    ax.set_xlabel("lag (s)")
fig.suptitle(f"{pair}: base tensor (blue) and rotated tensor (red)")
fig.tight_layout()

# %% [markdown]
r"""
## Particle motion

In the Z-R plane, the curve $(C_{ZZ}(t), C_{ZR}(t))$ over the direct wave
traces the motion of a Rayleigh wave, an ellipse. In the R-T plane,
$(C_{RR}(t), C_{RT}(t))$ shows where the horizontal energy is: along R for
Rayleigh waves, along T for Love waves. The window covers the causal
direct wave: lags from 1 to 8 s, apparent velocities of 3.6 to 0.45 km/s at
3.6 km.
"""

# %%
win = (taxis >= 1) & (taxis <= 8)
fig, axes = plt.subplots(1, 3, figsize=(14, 4.5), width_ratios=(1.6, 1, 1))
for comp, color in (("ZZ", tok("ink")), ("ZR", "C0"), ("RR", "C3"), ("TT", "C2")):
    axes[0].plot(taxis, refs[comp] / amax, color=color, lw=0.8, label=comp)
axes[0].axvspan(1, 8, color=tok("fill"))
axes[0].set_xlim(-15, 15)
axes[0].set_xlabel("lag (s)")
axes[0].legend()
for ax, (x, y) in zip(axes[1:], (("ZZ", "ZR"), ("RR", "RT"))):
    xs, ys = refs[x].values[win] / amax, refs[y].values[win] / amax
    ax.plot(xs, ys, lw=1)
    ax.plot(xs[0], ys[0], "o", color="C1", label="1 s")
    ax.set_xlabel(f"C_{x}")
    ax.set_ylabel(f"C_{y}")
    ax.set_aspect("equal", "datalim")
    ax.legend()
axes[1].set_title("Z-R plane", loc="left")
axes[2].set_title("R-T plane", loc="left")
fig.tight_layout()
db.close()

# %% [markdown]
r"""
## What to read here, and the limits

- PSD and RMS: the levels of the three stations and of the three
  components can be compared directly, because the responses are removed.
  These three days are dominated by the eruption tremor; the daily and
  weekly cycles of human noise need weeks of quieter data.
- H/V: the two estimates use different data (one-hour PSD segments of the
  raw records; stacked autocorrelations of the preprocessed records) and
  the same definition. Their curves agree closely at the three stations,
  so the shape is a property of the sites and not of the processing. The
  autocorrelation curve is noisier: its frequency resolution, about
  1/`maxlag`, is finer than the 1/8-octave smoothing of the PSDs
  (`psd.psd_ppsd_period_smoothing_width_octaves`).
- The tremor changes H/V above 1 Hz. Three days, one of them with tremor,
  are not enough to give a site H/V curve.
- Rotation: the T terms that mix with Z or R (ZT, TZ, RT, TR) are close to
  zero, as expected for surface waves between the two stations. TT is
  nearly as large as RR: Love waves carry a good part of the horizontal
  energy. The particle motion in the Z-R plane is a loop, as for a Rayleigh
  wave. At 3.6 km and 0.1 to 1.0 Hz the stations are less than one
  wavelength apart, and the direct waves overlap with lag 0: the particle
  motion is only indicative.
- All the methods here need the relative amplitudes of the components.
  Whitening, clipping, 1-bit normalisation and PCC remove them.
  `msnoise cc rotate` refuses to run (without `--force`) when the
  configuration does not keep them, and `msnoise config check` says why.

## Try it

- Set `cc.time_norm_before_whiten = 3` and compare the H/V curves from the
  autocorrelations ([Tutorial 1](nb_tutorial_preprocessing.ipynb) explains
  the clipping).
- Average the 2-hour H/V without the tremor (before 2014-06-20 18:00 and
  after 2014-06-21 18:00, UTC) and compare with the mean curve above.
- Another pair: `pair = "PF.CSS.00:PF.FJS.00"`.
"""
