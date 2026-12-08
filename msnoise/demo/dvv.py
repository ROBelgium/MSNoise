"""dv/v of one current trace against a reference, with each MSNoise method.

Thin wrappers around the kernels of the workflow steps, with the MSNoise
default parameters unless given, to compare methods on the same input
(benchmark notebooks). Each returns dv/v in **percent**.

- :func:`mwcs` — ``mwcs`` + ``mwcs_dtt`` (slope ``m``, with intercept).
- :func:`stretching` — ``stretching``.
- :func:`wct` — ``wavelet`` + ``wavelet_dtt``, averaged over the band (as the
  aggregation step with ``dvv_freq_agg=mean``).

``distance`` (km) places the lag window as in the steps: distance /
``*_v`` + ``*_minlag`` for a station pair; ``distance = 0`` is a
single-station pair (window from ``*_ac_minlag``).

``whiten=True`` whitens both traces first, as ``*_whiten=Y`` does in the
steps (:func:`msnoise.core.signal.whiten_ccf`, band = method band).
"""
import numpy as np

from . import defaults

__all__ = ["mwcs", "stretching", "wct"]


def _params(category, overrides):
    p = defaults(category)
    p.update(overrides or {})
    return p


def _whiten(x, taxis, band, smooth, mute=None):
    from ..core.signal import whiten_ccf
    fs = 1.0 / (taxis[1] - taxis[0])
    return whiten_ccf(np.asarray(x, float), taxis, fs, band[0], band[1],
                      smooth=smooth, mute=mute)


def mwcs(ref, cur, taxis, distance=0.0, whiten=False, mwcs_params=None,
         dtt_params=None, column="m"):
    """dv/v (%) by MWCS + dt/t (``column`` ``m`` or ``m0``)."""
    from ..core.compute import coda_lag_start, mwcs as _mwcs, mwcs_dtt_fit
    pm = _params("mwcs", mwcs_params)
    pd_ = _params("mwcs_dtt", dtt_params)
    fs = 1.0 / (taxis[1] - taxis[0])
    if whiten:
        ref = _whiten(ref, taxis, (pm.freqmin, pm.freqmax), pm.mwcs_whiten_smooth)
        cur = _whiten(cur, taxis, (pm.freqmin, pm.freqmax), pm.mwcs_whiten_smooth)
    o = _mwcs(cur, ref, pm.freqmin, pm.freqmax, fs, taxis[0], pm.mwcs_wlen,
              pm.mwcs_step, coh_smoothing=pm.mwcs_coh_smoothing,
              delay=pm.mwcs_delay)
    start = coda_lag_start(pd_.dtt_lag, pd_.dtt_minlag, pd_.dtt_v, distance,
                           single=not distance, ac_minlag=pd_.dtt_ac_minlag)
    f = mwcs_dtt_fit(o[None, :, 1], o[None, :, 2], o[None, :, 3], o[:, 0],
                     start=start, width=pd_.dtt_width, wlen=pm.mwcs_wlen,
                     sides=pd_.dtt_sides, mincoh=pd_.dtt_mincoh,
                     maxerr=pd_.dtt_maxerr_cycles * 2 / (pm.freqmin + pm.freqmax),
                     maxdtt=pd_.dtt_maxdtt,
                     fit=pd_.dtt_fit)
    return -f[column][0] * 100


_STR_CACHE = {}


def stretching(ref, cur, taxis, distance=0.0, whiten=False, params=None,
               band=(0.1, 1.0)):
    """dv/v (%) by stretching (*band*: whitening band = filter band)."""
    from ..core.compute import coda_lag_start
    from ..s10_stretching import (apply_coda_mask, stretch_mat_creation,
                                  stretching_measure)
    p = _params("stretching", params)
    fs = 1.0 / (taxis[1] - taxis[0])
    mid = taxis.size // 2
    if whiten:
        ref = _whiten(ref, taxis, band, p.stretching_whiten_smooth)
        cur = _whiten(cur, taxis, band, p.stretching_whiten_smooth)
    start = coda_lag_start(p.stretching_lag, p.stretching_minlag, p.stretching_v,
                           distance, single=not distance,
                           ac_minlag=p.stretching_ac_minlag)
    stop = start + p.stretching_width
    ref = np.asarray(ref, float)
    key = (ref.tobytes(), p.stretching_max, p.stretching_nsteps, start, stop,
           p.stretching_sides)
    if key not in _STR_CACHE:
        if len(_STR_CACHE) > 8:
            _STR_CACHE.clear()
        rs, deltas = stretch_mat_creation(ref, p.stretching_max, p.stretching_nsteps)
        apply_coda_mask(rs, mid, start, stop, fs, sides=p.stretching_sides)
        _STR_CACHE[key] = (rs, deltas)
    rs, deltas = _STR_CACHE[key]
    c = apply_coda_mask(np.array(cur, float), mid, start, stop, fs,
                        sides=p.stretching_sides)
    d, _, _, _ = stretching_measure(rs, deltas, c, p.stretching_max,
                                    p.stretching_nsteps, band=band,
                                    sampling_rate=fs)
    return (d[0] - 1) * 100


def wct(ref, cur, taxis, distance=0.0, whiten=False, params=None,
        dtt_params=None):
    """dv/v (%) by the wavelet coherence, mean over the dt/t band."""
    from obspy.core import AttribDict
    from ..core.compute import compute_wct_dtt_batch
    from ..core.signal import xwt
    pw = _params("wavelet", params)
    pdt = AttribDict(wavelet_dtt=_params("wavelet_dtt", dtt_params), wavelet=pw)
    fs = 1.0 / (taxis[1] - taxis[0])
    if whiten:
        ref = _whiten(ref, taxis, (pw.wct_freqmin, pw.wct_freqmax), pw.wct_whiten_smooth)
        cur = _whiten(cur, taxis, (pw.wct_freqmin, pw.wct_freqmax), pw.wct_whiten_smooth)
    ref = np.asarray(ref, float)
    cur = np.asarray(cur, float)
    if pw.wct_norm:
        ref, cur = ref / np.abs(ref).max(), cur / np.abs(cur).max()
    WXamp, _, _, Wcoh, WXdt, freqs, _, kappa = xwt(
        ref, cur, fs, float(pw.wct_ns_octaves), float(pw.wct_nt), int(pw.wct_vpo),
        pw.wct_freqmin, pw.wct_freqmax, ("Morlet", 6.0), return_kappa=True)
    dtt, _, _, _ = compute_wct_dtt_batch(freqs, taxis, WXamp, Wcoh, WXdt, pdt,
                                         dist=distance, kappa=kappa,
                                         single_station=not distance)
    return -np.nanmean(dtt) * 100
