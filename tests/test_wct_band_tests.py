"""WCT band value: a dead part of the band, and errors known from few samples."""
import numpy as np
import xarray as xr

from msnoise.core.io import _freq_average_wct, _wct_shared_errors
from msnoise.core.signal import (_wct_octave_groups, compute_wct_dtt,
                                 wct_independent_frequencies, xwt)

FS = 10.0
T = np.arange(-120, 120 + 1 / FS, 1 / FS)


def _coda(rng, dvv=0.0):
    f = np.arange(0.09, 1.1, 1 / 960)
    a = rng.normal(size=(2, f.size))
    x = np.exp(2j * np.pi * np.outer(T * (1 + dvv), f)) @ (a[0] + 1j * a[1])
    return x.real * np.exp(-np.abs(T) / 40), a


def _band(x, lo, hi):
    X, f = np.fft.rfft(x), np.fft.rfftfreq(x.size, 1 / FS)
    X[(f < lo) | (f >= hi)] = 0
    return np.fft.irfft(X, x.size)


def test_dead_part_of_the_band_gives_no_dvv():
    """Coherent below 0.32 Hz only: the band passed the phase test as a whole
    and random dv/v stayed at the other frequencies."""
    kept = {"coherent": [], "dead": []}
    for seed in range(8):
        ref, _ = _coda(np.random.default_rng(seed))
        cur, _ = _coda(np.random.default_rng(seed), 0.001)
        other, _ = _coda(np.random.default_rng(100 + seed))
        cur = _band(cur, 0, 0.32) + _band(other, 0.32, 9)
        A, _, _, C, D, freqs, _, kappa = xwt(ref, cur, FS, 0.6, 0.25, 8, 0.1, 1.0,
                                             ("Morlet", 6.0), return_kappa=True)
        dtt, err, _ = compute_wct_dtt(freqs, T, A, C, D, lag_min=5, coda_cycles=5, width=30,
                                      mincoh=0.0, min_nonzero=0.1,
                                      freqmin=0.1, freqmax=1.0, kappa=kappa)
        f = freqs[(freqs >= 0.1) & (freqs <= 1.0)]
        kept["coherent"].append(np.isfinite(dtt[f < 0.21]).mean())
        kept["dead"].append(np.isfinite(dtt[f > 0.5]).mean())
    assert np.mean(kept["coherent"]) > 0.95
    assert np.mean(kept["dead"]) < 0.08


def test_octave_without_any_fit():
    """High wct_mincoh: no frequency of an octave is fitted. It crashed."""
    fitted = []
    for seed in range(12):
        ref, _ = _coda(np.random.default_rng(seed))
        other, _ = _coda(np.random.default_rng(100 + seed))
        cur = _band(ref, 0, 0.24) + _band(other, 0.24, 0.44) + _band(ref, 0.44, 9)
        A, _, _, C, D, freqs, _, kappa = xwt(ref, cur, FS, 0.6, 0.25, 8, 0.1, 1.0,
                                             ("Morlet", 6.0), return_kappa=True)
        dtt, _, _ = compute_wct_dtt(freqs, T, A, C, D, lag_min=5, coda_cycles=5, width=30,
                                    mincoh=0.9, min_nonzero=0.1,
                                    freqmin=0.1, freqmax=1.0, kappa=kappa)
        fitted.append(np.isfinite(dtt).any())
    assert np.mean(fitted) > 0.5


def test_octave_groups():
    freqs = np.geomspace(1.0, 0.1, 28)
    g = _wct_octave_groups(range(28), freqs)
    assert len(g) == 3 and sum(map(len, g)) == 28 and set.union(*g) == set(range(28))
    assert len(_wct_octave_groups(range(4), freqs)) == 1


def test_errors_from_few_samples():
    """ERR² with 1.5 degrees of freedom: the band error was too small."""
    rng = np.random.default_rng(1)
    nt, nf, dof, block = 200, 24, 1.5, 8            # 8 neighbours move together
    f = np.geomspace(0.1, 1.0, nf)
    sig = (1 + rng.random(nt))[:, None] * (0.1 / f) ** 0.5            # time and frequency
    d = sig * np.repeat(rng.normal(size=(nt, nf // block)), block, axis=1)
    e = sig * np.repeat(np.sqrt(rng.chisquare(dof, (nt, nf // block)) / dof), block, axis=1)
    ds = xr.Dataset({"DTT": (("times", "frequency"), d), "ERR": (("times", "frequency"), e),
                     "COH": (("times", "frequency"), np.full((nt, nf), 0.9))},
                    coords={"times": np.arange(nt), "frequency": f})
    corr = np.sqrt(wct_independent_frequencies(0.1, 1.0, 0.0) / (nf / block))

    def ratio(x):
        dv, er = _freq_average_wct(x, 0.1, 1.0, 0.0, "wmean", ns=0.0)
        return np.sqrt(np.mean(er.values ** 2)) * corr / np.std(dv.values), np.std(dv.values)
    raw, sd0 = ratio(ds)
    new, sd1 = ratio(_wct_shared_errors(ds))
    assert raw < 0.6 and new > 1.4 * raw and sd1 < sd0
    few = ds.isel(times=slice(0, 5))
    assert _wct_shared_errors(few) is few
    # one bad value stays marked: the product alone would hide it
    bad = ds.copy(deep=True)
    bad["ERR"][50, 10] = 100 * ds["ERR"][50, 10]
    r = _wct_shared_errors(bad)["ERR"][50, 10] / _wct_shared_errors(ds)["ERR"][50, 10]
    assert r > 8
