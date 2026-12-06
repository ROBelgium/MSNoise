"""The dv/v kernels give the same answer at any sampling rate and band:
nothing in them should be tuned to 20 Hz, 0.1-1 Hz or maxlag 120 s."""
import numpy as np
import pytest

from msnoise.demo import synth


@pytest.mark.parametrize("fs,band,wlen,maxlag", [
    (20.0, (0.1, 1.0), 12.0, 120.0),
    (100.0, (0.1, 1.0), 12.0, 120.0),
    (100.0, (2.0, 8.0), 3.0, 30.0),
    (5.0, (0.02, 0.2), 60.0, 600.0),
])
def test_mwcs_recovers_dvv_at_any_scale(fs, band, wlen, maxlag):
    from msnoise.core.compute import mwcs_dtt_fit, mwcs_windows
    taxis = np.arange(-maxlag, maxlag + 1 / fs, 1 / fs)
    period = 1 / band[0]
    g = synth.greens_function(taxis, band=band, distance=0, decay=maxlag / 4,
                              direct=0, seed=1)
    dvv = 0.3
    cur = synth.add_noise(synth.stretch(g, taxis, dvv), taxis, 10, band=band, seed=2)
    t, M, E, C = mwcs_windows(cur, g, band[0], band[1], fs, taxis[0], wlen, wlen / 4)
    start = 2 * period
    f = mwcs_dtt_fit(M, E, C, t, start=start, width=maxlag / 2, wlen=wlen,
                     mincoh=0.65, maxerr=1e9, maxdtt=0.1)
    assert -f["m0"][0] * 100 == pytest.approx(dvv, rel=0.1)
    assert np.isfinite(f["em0"][0]) and f["em0"][0] > 0
