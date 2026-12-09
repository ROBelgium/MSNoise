"""s03._correlate: one path for every pair type (CC, AC, SC)."""
from types import SimpleNamespace as NS

import numpy as np
import pytest
import scipy.fft as sf
from scipy.signal import butter, sosfilt

from msnoise.s03_compute_no_rotation import _correlate

FS, F1, F2 = 20.0, 1.0, 4.0


def _setup(clip):
    rng = np.random.default_rng(0)
    raw = rng.standard_normal((2, 4000))
    raw[0, 2000:2050] *= 40                      # a transient to clip
    bp = sosfilt(butter(4, [F1, F2], "band", fs=FS, output="sos"), raw, axis=1)
    nfft = sf.next_fast_len(2 * raw.shape[1])
    freq = sf.fftfreq(nfft, 1 / FS)[: nfft // 2]
    sel = np.where((freq >= F1) & (freq <= F2))[0]
    band = (sel[0] - 10, sel[-1] + 10, sel[0], sel[-1], None)
    params = NS(cc=NS(maxlag=20.0, cc_normalisation="NO",
                      time_norm_after_whiten=-1 if clip else 0,
                      whitening_type="B"))
    return raw, bp, nfft, band, params


def _oob(ccf):
    P = np.abs(np.fft.rfft(ccf)) ** 2
    f = np.fft.rfftfreq(len(ccf), 1 / FS)
    return 1 - P[(f >= F1 - 0.3) & (f <= F2 + 0.3)].sum() / P.sum()


def test_autocorrelation_clip_is_band_limited_again():
    """A one-bit clip spreads energy out of the band; the AC path removes it,
    as the CC path does (it used to keep it for autocorrelations)."""
    raw, bp, nfft, band, params = _setup(clip=True)
    ac = _correlate(raw, bp, [["A_A_ZZ", 0, 0]], "CC", False, params, 1 / FS,
                    nfft, band)["A_A_ZZ"]
    clipped = np.sign(bp[0])                    # the old path: clip, no band window
    old = np.real(sf.ifft(np.abs(sf.fft(clipped, nfft)) ** 2))
    assert _oob(ac) < 0.5 * _oob(np.r_[old[-400:], old[:401]])


def test_unknown_cc_type():
    raw, bp, nfft, band, params = _setup(clip=False)
    with pytest.raises(ValueError):
        _correlate(raw, bp, [["A_B_ZZ", 0, 1]], "XC", False, params, 1 / FS,
                   nfft, band)
