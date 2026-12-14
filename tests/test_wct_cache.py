"""xwt keeps the prepared reference of the last few calls (same results)."""
import numpy as np

from msnoise.core import signal as S


def test_xwt_reuses_the_prepared_reference():
    rng = np.random.default_rng(0)
    fs = 20.0
    t = np.arange(0, 60, 1 / fs)
    ref = np.sin(2 * np.pi * t) * np.exp(-t / 20) + 0.1 * rng.normal(size=t.size)
    cur = np.roll(ref, 3) + 0.1 * rng.normal(size=t.size)
    S._REF_WCT_CACHE.clear()
    first = S.xwt(ref, cur, fs, 0.6, 0.25, 8, 0.2, 5.0)
    assert len(S._REF_WCT_CACHE) == 1
    again = S.xwt(ref, cur, fs, 0.6, 0.25, 8, 0.2, 5.0)
    assert len(S._REF_WCT_CACHE) == 1
    direct = S.apply_wct(S.prepare_ref_wct(ref, fs, 0.6, 0.25, 8, 0.2, 5.0,
                                           S.get_wavelet_type(("Morlet", 6.0))), cur)
    for a, b, c in zip(first, again, direct):
        assert np.array_equal(np.asarray(a), np.asarray(b), equal_nan=True)
        assert np.array_equal(np.asarray(a), np.asarray(c), equal_nan=True)
    for k in range(6):                                   # other references: evicted
        S.xwt(ref + k + 1, cur, fs, 0.6, 0.25, 8, 0.2, 5.0)
    assert len(S._REF_WCT_CACHE) == S._REF_WCT_CACHE_SIZE
    S.xwt(ref, cur, fs, 0.7, 0.25, 8, 0.2, 5.0)          # other parameters: new entry
    assert len(S._REF_WCT_CACHE) == S._REF_WCT_CACHE_SIZE
