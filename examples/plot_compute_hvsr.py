# -*- coding: utf-8 -*-
r"""
Compute the H/V spectral ratio from the autocorrelations (diffuse field)
=========================================================================

Under the diffuse field assumption (DFA; :footcite:t:`SanchezSesma2011`), the average energy density of each component at a point
``x`` is proportional to the imaginary part of the Green's function with
source and receiver at that same point, and the H/V ratio is::

    H/V(w) = sqrt( (Im G11(x,x;w) + Im G22(x,x;w)) / Im G33(x,x;w) )

The single-station autocorrelations EE, NN and ZZ are exactly these
coincident-point quantities: the power spectrum of the m-m autocorrelation
(Wiener-Khinchin) is P_mm(w) ~ -Im G_mm(x,x;w) / w. An autocorrelation is
real and even, so its spectrum is real: move lag 0 to index 0 and keep the
real part, never the imaginary part of the raw FFT. A Bartlett lag window
keeps P_mm >= 0 (Blackman-Tukey); ``maxlag`` sets the frequency resolution
(~ 1/maxlag).

The DFA definition has **no factor 1/2** on the horizontals (the Nakamura
quadratic mean divides by 2, i.e. a sqrt(2) lower level).

**Configuration requirements** - the ratio only survives if the relative
amplitudes of Z, E and N are preserved:

* ``cc.cc_type_single_station_AC = CC`` (PCC discards amplitude: H/V ~ 1)
* ``cc.cc_normalisation = NO`` (POW/MAX/ABSMAX normalise each component)
* ``cc.winsorizing = 0`` (no temporal normalisation). Clipping at N x RMS
  is non-linear and depends on each component's own transients: on test
  data, ``winsorizing = 3`` moved H/V peaks by up to ~50 %, while
  ``winsorizing = 0`` matched the H/V of the raw waveforms within ~6 %.
  1-bit (``-1``) and RAMN (``-2``) remove amplitude altogether.
* ``cc.stack_method = stack.stack_method = linear`` (PWS is not a power
  average)
* ``preprocess.remove_response = Y``, or identical gains on Z/E/N
* whitening is irrelevant: the AC branch never whitens


.. footbibliography::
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

# Result object at the stack step: the first stack computed from filter 2
# (the HVSR band), else from filter 1
stacks = MSNoiseResult.list(db, "stack")
result = next((r for r in stacks if "filter_2" in r.lineage_names), stacks[0])
print("Using", "/".join(result.lineage_names))
params = result.params

# warn when the configuration does not preserve relative amplitudes
_issues = []
if str(params.cc.cc_type_single_station_AC).upper() != "CC":
    _issues.append("cc_type_single_station_AC should be CC")
if str(params.cc.cc_normalisation).upper() not in ("NO", "N", "", "NONE", "FALSE"):
    _issues.append("cc_normalisation should be NO")
if float(params.cc.winsorizing) != 0:
    _issues.append("winsorizing should be 0 (clipping / 1-bit / RAMN distort H/V)")
for _sec in ("cc", "stack"):
    if str(getattr(params, _sec).stack_method).lower() != "linear":
        _issues.append(f"{_sec}.stack_method should be linear")
if _issues:
    print("WARNING: H/V not DFA-compatible with this config: " + "; ".join(_issues))

fs = float(params.cc.cc_sampling_rate)
fmin, fmax = float(params.filter.freqmin), float(params.filter.freqmax)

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
# Daily averages on a common time base

r = "1D"
acs = {c: da.resample(times=r).mean() for c, da in
       {"ZZ": ZZ, "EE": EE, "NN": NN}.items()}
common = sorted(set.intersection(*[set(a.times.values) for a in acs.values()]))
acs = {c: a.sel(times=common) for c, a in acs.items()}

##############################################################
# Helper functions


def get_psd(c, fs, nfft=32 * 1024):
    """Power spectrum of a two-sided, zero-lag-centred autocorrelation.

    MSNoise stores lag 0 at the *centre* index (taxis runs from -maxlag to
    +maxlag). Lag 0 is moved to index 0 and the negative lags are wrapped to
    the end of the zero-padded buffer, so the FFT of the even ACF is real.
    The Bartlett lag window has a non-negative transform, so the PSD stays
    >= 0 (Blackman-Tukey estimate).
    """
    c = np.nan_to_num(np.asarray(c, dtype=float)) * np.bartlett(len(c))
    n = len(c)
    m = n // 2
    buf = np.zeros(nfft)
    buf[:n - m] = c[m:]       # 0 ... +maxlag
    buf[nfft - m:] = c[:m]    # -maxlag ... -dt, wrapped
    return np.fft.rfftfreq(nfft, 1 / fs), np.fft.rfft(buf).real

##############################################################
# Doing the job!


HVSRs = {}
for date in common:
    trio = [acs[c].sel(times=date).values for c in ("ZZ", "EE", "NN")]
    if any(np.all(np.isnan(t)) for t in trio):
        continue
    f, sZZ = get_psd(trio[0], fs)
    f, sEE = get_psd(trio[1], fs)
    f, sNN = get_psd(trio[2], fs)
    # DFA: H/V = sqrt((Im G11 + Im G22) / Im G33) -- no factor 1/2
    band = (f >= fmin) & (f <= fmax)
    floor = 1e-6 * sZZ[band].max() if band.any() else 0.0  # relative threshold
    with np.errstate(divide="ignore", invalid="ignore"):
        hvsr = np.sqrt((sEE + sNN) / sZZ)
    hvsr[(sZZ <= floor) | ~band] = np.nan
    HVSRs[date] = hvsr

HVSR = pd.DataFrame(HVSRs, index=f)
X = HVSR.loc[(HVSR.index >= fmin) & (HVSR.index <= fmax)]

##############################################################
# Plotting (limited to the filter band: outside it the ratio is noise)

plt.subplots(figsize=(8, 10))
plt.pcolormesh(X.index, X.columns, X.T, rasterized=True)
plt.colorbar(label="H/V (DFA)")
plt.xlabel("Frequency (Hz)")
plt.ylabel("Date")
plt.xscale("log")
plt.xlim(fmin, fmax)
plt.show()

##############################################################
# Plotting the mean HVSR curve

plt.subplots(figsize=(8, 5))
hvsr = X.mean(axis=1)
plt.plot(hvsr.index, hvsr)
plt.xscale("log")
plt.xlim(fmin, fmax)
plt.xlabel("Frequency (Hz)")
plt.ylabel("H/V (DFA)")
plt.show()


#EOF
