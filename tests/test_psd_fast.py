"""Fast Welch PSD used inside ObsPy's PPSD (s20)."""
import numpy as np
import pytest



class TestWelchPsdLinear:
    """welch_psd_linear == matplotlib.mlab.psd as ObsPy's PPSD calls it."""

    @pytest.mark.parametrize("n,nfft,nlap", [(72000, 16384, 12288),
                                             (5000, 4096, 3072),
                                             (4097, 4096, 3072),
                                             (3000, 4096, 0),
                                             (9001, 2047, 1500)])
    def test_matches_mlab(self, n, nfft, nlap):
        from matplotlib import mlab
        from obspy.signal.spectral_estimation import fft_taper
        from msnoise.core.signal import welch_psd_linear
        rng = np.random.default_rng(0)
        x = np.cumsum(rng.standard_normal(n)) + 0.3 * np.arange(n)
        a, fa = mlab.psd(x, nfft, 20.0, detrend=mlab.detrend_linear,
                         window=fft_taper, noverlap=nlap, sides="onesided",
                         scale_by_freq=True)
        b, fb = welch_psd_linear(x, nfft, 20.0, fft_taper, nlap)
        np.testing.assert_allclose(b, a, rtol=1e-9)
        np.testing.assert_array_equal(fb, fa)

    def test_ppsd_uses_it(self):
        from obspy.signal import spectral_estimation as se
        from msnoise.s20_psd_compute import _use_fast_psd, _FastMlab
        _use_fast_psd()
        assert isinstance(se.mlab, _FastMlab)
        assert se.mlab.detrend_linear is se.mlab._mlab.detrend_linear
