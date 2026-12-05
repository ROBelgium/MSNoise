# -*- coding: utf-8 -*-
"""
Compare temporal normalisation methods on the cross-correlation
=================================================================

Shows the effect of the ``cc.winsorizing`` setting on the daily CCF of one
station pair:

* ``0``  — no normalisation (raw traces)
* ``3``  — Winsorising / clipping at 3 x RMS (the default)
* ``-1`` — one-bit (sign) normalisation
* ``-2`` — RAMN: running absolute mean normalisation (Bensen et al. 2007)

For each method, the preprocessed day of both stations is windowed,
normalised with :func:`msnoise.core.signal.winsorizing`, spectrally whitened,
and cross-correlated with :func:`msnoise.core.compute.myCorr2`; the
sub-daily CCFs are then stacked linearly.

"""

import os
if "SPHINX_DOC_BUILD" in os.environ:
    if "MSNOISE_DOC" in os.environ:
        os.chdir(os.environ["MSNOISE_DOC"])

import matplotlib
matplotlib.use("agg")

import matplotlib.pyplot as plt
import numpy as np

plt.style.use("ggplot")

from obspy.core.util.attribdict import AttribDict

from msnoise.core.db import connect
from msnoise.core.compute import myCorr2, whiten2
from msnoise.core.signal import winsorizing, get_preprocessed_stream
from msnoise.results import MSNoiseResult

# connect to the database
db = connect()

# any result object at the cc step gives us the params (sampling rate, ...)
params = MSNoiseResult.from_ids(db, preprocess=1, cc=1).params

fs = params.cc.cc_sampling_rate
maxlag = int(params.cc.maxlag * fs)          # output half-length, samples
corr_duration = int(params.cc.corr_duration * fs)  # sub-daily window, samples

# the two stations of the first configured pair
stations = ["PF.FJS.00", "PF.FOR.00"]
# first preprocessed day (any processed day works)
_pre = os.path.join(params.global_.output_folder, params.lineage_names[0], "_output")
day = sorted(os.listdir(_pre))[0]

stream = get_preprocessed_stream(params.global_.output_folder,
                                 params.lineage_names[0], day, stations)

# bandpass used for whitening (same for all methods)
freqmin, freqmax = 0.5, 4.0

METHODS = [
    (0.0,  "off (raw)"),
    (3.0,  "clip 3x RMS (default)"),
    (-1.0, "one-bit"),
    (-2.0, "RAMN"),
]


def ccf_for_method(win_data, method):
    """Normalise, whiten and cross-correlate one window; return the CCF."""
    import scipy.fft as sf
    p = AttribDict({"cc": AttribDict({
        "winsorizing": method,
        "cc_sampling_rate": fs,
        "ramn_window": 10.0,   # seconds; rule of thumb: ~half max target period
        "ramn_eqfilt": "",     # e.g. "0.01,0.1" to weight by the earthquake band
    })})
    normed = winsorizing(win_data.copy(), p)          # (2, n) array
    delta = 1.0 / fs
    nfft = normed.shape[1]
    # same pipeline as s03: FFT of the normalised traces, then in-place
    # spectral whitening (brutal) band-limited to [freqmin, freqmax]
    ffts = sf.fftn(normed, [nfft, ], axes=[1])
    pos = np.abs(sf.fftfreq(nfft, d=delta))[:nfft // 2 + 1]
    J = np.where((pos >= freqmin) & (pos <= freqmax))[0]
    napod = 100
    low = max(J[0] - napod, 0)
    high = min(J[-1] + napod, nfft // 2)
    whiten2(ffts, nfft, low, high, J[0], J[-1], None, "B")  # inplace
    energy = np.real(np.sqrt(np.mean(sf.ifft(ffts, n=nfft, axis=1) ** 2,
                                     axis=1)))
    ccfs = myCorr2(ffts, maxlag, energy, [(0, 0, 1)], normalized="NO")
    return ccfs[0]


# loop over the sub-daily windows of the day and stack the CCFs
stacks, snr = {}, {}
for method, label in METHODS:
    acc = None
    n = 0
    d1 = stream.select(station=stations[0].split(".")[1], channel="*Z")[0].data
    d2 = stream.select(station=stations[1].split(".")[1], channel="*Z")[0].data
    m = min(len(d1), len(d2))
    for start in range(0, m - corr_duration, corr_duration):
        win = np.vstack([d1[start:start + corr_duration],
                         d2[start:start + corr_duration]])
        ccf = ccf_for_method(win, method)
        acc = ccf if acc is None else acc + ccf
        n += 1
    stacks[label] = acc / max(n, 1)
    # SNR proxy: zero-lag peak over the RMS of the coda (30-60 s lags)
    mid = maxlag
    coda = np.r_[stacks[label][mid + int(30 * fs):mid + int(60 * fs)],
                 stacks[label][mid - int(60 * fs):mid - int(30 * fs)]]
    peak = abs(stacks[label][mid])
    snr[label] = peak / coda.std()

taxis = np.arange(-maxlag, maxlag + 1) / fs

##############################################################
# Plot the four stacked CCFs (each panel autoscaled)

fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
for ax, (method, label) in zip(axes.flat, METHODS):
    ax.plot(taxis, stacks[label])
    ax.set_title(f"winsorizing={method:g} - {label}")
    ax.set_xlim(-params.cc.maxlag, params.cc.maxlag)
    ax.grid()
axes[1, 0].set_xlabel("Lag (s)")
axes[1, 1].set_xlabel("Lag (s)")
axes[0, 0].set_ylabel("CCF amplitude")
axes[1, 0].set_ylabel("CCF amplitude")
fig.suptitle(f"Effect of temporal normalisation on the CCF of "
             f"{stations[0]} : {stations[1]} ({day})")
plt.show()

##############################################################
# Overlay of the CCF shapes (normalised to their zero-lag peak)

plt.subplots(figsize=(10, 6))
for method, label in METHODS:
    ccf = stacks[label]
    plt.plot(taxis, ccf / abs(ccf[maxlag]), label=label, lw=1.5)
plt.xlim(-params.cc.maxlag, params.cc.maxlag)
plt.xlabel("Lag (s)")
plt.ylabel("CCF (normalised to zero-lag peak)")
plt.ylim(-1.5, 1.6)  # one-bit spikes above 1; clip the view to compare shapes
plt.legend(loc="upper right", bbox_to_anchor=(1.0, 0.88))
plt.title("CCF shape comparison")
plt.show()

##############################################################
# SNR comparison (zero-lag peak / coda RMS)

plt.subplots(figsize=(8, 5))
plt.bar([label for _, label in METHODS], [snr[label] for _, label in METHODS])
plt.ylabel("SNR (zero-lag peak / coda RMS)")
plt.title("CCF signal-to-noise ratio per normalisation method")
plt.xticks(rotation=15, ha="right")
plt.tight_layout()
plt.show()

#EOF
