"""Linear daily stack in the frequency domain (cross_spectra + ccf_from_cross)
equals the mean of the per-window myCorr2 CCFs."""
import numpy as np
import pytest
import scipy.fft as sf

from msnoise.core.compute import myCorr2, cross_spectra, ccf_from_cross


@pytest.mark.parametrize("band", [None, (40, 300)])
@pytest.mark.parametrize("norm", ["NO", "POW"])
def test_frequency_domain_stack_equals_mean_of_windows(band, norm):
    rng = np.random.default_rng(1)
    nsta, n, nwin, maxlag = 5, 1000, 6, 120
    nfft = 2 * n
    index = [[f"p{i}{j}", i, j] for i in range(nsta) for j in range(i + 1, nsta)]
    b0, b1 = (0, nfft // 2 + 1) if band is None else band
    mean_ref, acc = 0.0, 0.0
    for _ in range(nwin):
        X = sf.rfft(rng.standard_normal((nsta, n)), n=nfft, axis=1)
        if band is not None:            # zero outside the band, as whitening
            X[:, :b0] = 0
            X[:, b1:] = 0
        energy = np.sqrt((np.abs(X) ** 2).sum(axis=1)) if norm == "POW" else None
        ref = myCorr2(X, maxlag, energy, index, nfft=nfft, normalized=norm)
        mean_ref = mean_ref + np.array([ref[k[0]] for k in index]) / nwin
        acc = acc + cross_spectra(X, energy, index, nfft, b0, b1)
    got = ccf_from_cross(acc / nwin, b0, nfft, maxlag)
    np.testing.assert_allclose(got, mean_ref, rtol=1e-10,
                               atol=1e-12 * np.abs(mean_ref).max())
