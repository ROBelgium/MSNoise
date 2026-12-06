"""Autocorrelations of pure noise must have no stable coda: otherwise a
processing artefact looks like a stable (and perfectly 'stretchable') signal.
Same band-pass as the CC step (order 4), 0.5-2 Hz, 20 Hz, 5-35 s lag window."""
import numpy as np
import pytest
import scipy.fft as sf
from scipy.signal import iirfilter, sosfilt, zpk2sos

FS, FMIN, FMAX = 20.0, 0.5, 2.0
N, MAXLAG = int(600 * FS), int(60 * FS)
T = np.arange(-MAXLAG, MAXLAG + 1) / FS
SOS = zpk2sos(*iirfilter(4, [2 * FMIN / FS, 2 * FMAX / FS], btype="band",
                         ftype="butter", output="zpk"))


def _day(seed, kind, nwin=12):
    from msnoise.core.compute import pcc_xcorr
    rng = np.random.default_rng(seed)
    acc = 0.0
    for _ in range(nwin):
        x = sosfilt(SOS, rng.standard_normal(N))[None, :]
        if kind == "pcc":
            c = pcc_xcorr(x, MAXLAG, None, [("a", 0, 0)])["a"]
        else:
            X = sf.rfft(x[0], 2 * N)
            c = np.fft.fftshift(sf.irfft(np.abs(X) ** 2))[N - MAXLAG:N + MAXLAG + 1]
            c = c / c.max()
        acc = acc + c
    return acc / nwin


@pytest.mark.parametrize("kind", ["pcc", "cc"])
def test_ac_coda_of_pure_noise_is_not_stable(kind):
    a, b = _day(1, kind), _day(2, kind)
    m = (T >= 5) & (T <= 35)
    assert abs(np.corrcoef(a[m], b[m])[0, 1]) < 0.3


def test_cc_step_uses_order_4_bandpass():
    import inspect
    import msnoise.s03_compute_no_rotation as s03
    src = inspect.getsource(s03)
    assert "_iirfilter(\n                4," in src
