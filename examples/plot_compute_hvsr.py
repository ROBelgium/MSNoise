# -*- coding: utf-8 -*-
"""
Compute the H/V spectral ratio from the power spectra of the autocorrelations
==============================================================================

The ZZ/EE/NN CCFs of a station with itself are autocorrelations: real and
even about zero lag, so their Fourier transform is real (Wiener-Khinchin:
FFT of the autocorrelation = power spectrum). The imaginary part is
identically zero and must NOT be used here (the Im(G) HVSR method of
Sanchez-Sesma & Perton applies to H-V *cross*-correlations, not
autocorrelations).

"""

###########################################################################
# Import & getting the data from the computed autocorrelations (ZZ, EE, NN)

import os
if "SPHINX_DOC_BUILD" in os.environ:
    if "MSNOISE_DOC" in os.environ:
        os.chdir(os.environ["MSNOISE_DOC"])

import matplotlib
matplotlib.use("agg")

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

plt.style.use("ggplot")

from msnoise.core.db import connect
from msnoise.results import MSNoiseResult


# connect to the database
db = connect()

# Build a result object at the stack step (filter 2 for HVSR)
result = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=2, stack=1)
params = result.params

# Get the first mov_stack configured:
mov_stack = params.stack.mov_stack[0]

# Get the autocorrelation CCFs (ZZ, EE, NN) for station PF.FJS.00
ZZ = result.get_ccf(pair="PF.FJS.00:PF.FJS.00", components="ZZ",
                    mov_stack=mov_stack)
EE = result.get_ccf(pair="PF.FJS.00:PF.FJS.00", components="EE",
                    mov_stack=mov_stack)
NN = result.get_ccf(pair="PF.FJS.00:PF.FJS.00", components="NN",
                    mov_stack=mov_stack)

##############################################################
# Checking the data has the same time base (index) and joining

r = "1D"
rZZ = MSNoiseResult.to_dataframe(ZZ).resample(r).mean()
rEE = MSNoiseResult.to_dataframe(EE).resample(r).mean()
rNN = MSNoiseResult.to_dataframe(NN).resample(r).mean()

merged = pd.concat({"ZZ": rZZ, "EE": rEE, "NN": rNN}, axis=0)
merged.index.names = ["channel", "date"]

# Swap the levels of the MultiIndex
result_df = merged.swaplevel("channel", "date").sort_index(level="date")

##############################################################
# Helper functions


def get_psd(d, fs):
    """Power spectrum of a CCF via Wiener-Khinchin.

    The CCF is stored with zero lag at the *center* index (taxis runs from
    -maxlag to +maxlag), while np.fft.fft assumes t=0 at index 0, so the raw
    FFT carries a exp(-i*w*t0) phase ramp. De-phase before taking the real
    part: an autocorrelation is real and even, hence its spectrum is real.
    """
    NFFT = 1024 * 32
    freqs = np.fft.fftfreq(NFFT, d=1 / fs)[:NFFT // 2]
    t0 = (len(d) // 2) / fs  # zero lag sits at the center of the CCF window
    X = np.fft.fft(d, n=NFFT)[:NFFT // 2] * np.exp(2j * np.pi * freqs * t0)
    return freqs, X.real

##############################################################
# Doing the job!


HVSRs = {}
for date, group in result_df.groupby(level="date"):
    print(f"Date: {date}")
    group = group.droplevel(0)
    try:
        f, sZZ = get_psd(group.loc["ZZ"].values, 20)
        f, sEE = get_psd(group.loc["EE"].values, 20)
        f, sNN = get_psd(group.loc["NN"].values, 20)
    except Exception:
        continue
    # two horizontal components averaged vs one vertical -> factor 2
    hvsr = np.sqrt((sEE + sNN) / (2.0 * np.maximum(sZZ, 1e-12)))
    hvsr[sZZ < 1e-12] = np.nan
    HVSRs[date] = hvsr

HVSR = pd.DataFrame(HVSRs, index=f)
X = HVSR.copy().fillna(0.0)
X = X.T.resample(r).mean().T


##############################################################
# Plotting

plt.subplots(figsize=(8, 10))
plt.pcolormesh(X.index, X.columns, X.T, rasterized=True, vmax=5)
plt.xlabel("Frequency (Hz)")
plt.ylabel("Date")
plt.grid()
plt.xlim(1, 10)
plt.show()


##############################################################
# Plotting & zooming around 1-4 Hz

plt.subplots(figsize=(8, 10))
plt.pcolormesh(X.index, X.columns, X.T, rasterized=True, vmax=3)
plt.xlabel("Frequency (Hz)")
plt.ylabel("Date")
plt.grid()
plt.xlim(1, 4)
plt.show()

##############################################################
# Plotting the HVSR curve

plt.subplots(figsize=(8, 10))
hvsr = X.mean(axis=1)
plt.plot(hvsr.index, hvsr)
plt.show()


#EOF
