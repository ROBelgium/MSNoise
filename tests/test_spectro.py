"""df/f by ambient noise spectroscopy: msnoise.core.spectro and the spectro steps."""
from types import SimpleNamespace

import numpy as np
import pytest

from msnoise.core import spectro as S

F = np.fft.rfftfreq(2 ** 15, 1 / 25.0)
BAND, QB = (0.7, 3.0), (1.0, 5.0)


def _path(f, seed=0):
    """Spectral fluctuations of a scattering medium: scatterers at 0.5–6 s."""
    r = np.random.default_rng(seed)
    lags, amps, ph = r.uniform(0.5, 6, 40), r.normal(0, 0.08, 40), r.uniform(0, 2 * np.pi, 40)
    return 1 + sum(a * np.cos(2 * np.pi * f * lag + p) for a, lag, p in zip(amps, lags, ph))


def _source(f, tilt=0.0):
    return np.exp(-((f - 1.5 - 0.3 * tilt) / (1.5 + 0.4 * tilt)) ** 2)


def test_qfilter_splits_the_spectrum():
    a = _source(F) * _path(F)
    df = F[1] - F[0]
    low = S.qfilter(a, df, None, 1.0)
    high = S.qfilter(a, df, 1.0, None)
    assert np.allclose(low + high, a, atol=1e-10)          # complementary edges
    assert np.std(np.diff(low)) < np.std(np.diff(high))    # the smooth part is smooth


@pytest.mark.parametrize("true, tilt", [(0.005, 0.0), (0.005, 0.8), (-0.008, -0.6), (0.002, 1.5)])
def test_measure_unbiased_by_source_change(true, tilt):
    ref = _source(F) * _path(F)
    cur = _source(F, tilt) * _path(F / (1 + true))
    delta, coeff, err = S.spectro_measure(cur[None], ref, F, BAND, QB, 0.02, 401)
    assert abs((delta[0] - 1) - true) < 0.0003
    assert coeff[0] > 0.98 and np.isfinite(err[0])


def test_plain_stretching_is_biased_by_source_change():
    """The reason for the method: stretching the whole spectrum reads a source change."""
    ref = _source(F) * _path(F)
    cur = _source(F, 1.5) * _path(F / 1.002)
    eps = np.linspace(-0.02, 0.02, 401)
    sel = (F >= BAND[0]) & (F <= BAND[1])
    rs = np.array([np.interp(F[sel] / (1 + e), F, ref) for e in eps])
    rs = (rs - rs.mean(1, keepdims=True)) / rs.std(1, keepdims=True)
    c = (cur[sel] - cur[sel].mean()) / cur[sel].std()
    plain = eps[np.argmax(rs @ c)]
    good = S.spectro_measure(cur[None], ref, F, BAND, QB)[0][0] - 1
    assert abs(plain - 0.002) > 1.5 * abs(good - 0.002)   # ~20 % vs ~10 % here


def test_edge_and_invalid_are_nan():
    ref = _source(F) * _path(F)
    far = _source(F) * _path(F / 1.05)                       # beyond ±2 %
    d, c, e = S.spectro_measure(far[None], ref, F, BAND, QB, 0.02, 401)
    assert np.isnan(d[0]) and np.isnan(e[0])
    bad = ref.copy()
    bad[(F > 1) & (F < 1.2)] = 0                             # smooth part ≤ 0 in the band
    d, c, e = S.spectro_measure(-bad[None], ref, F, BAND, QB)
    assert np.isnan(d[0])


def test_error_is_calibrated():
    rng = np.random.default_rng(3)
    ref = _source(F) * _path(F)
    rows = np.array([_source(F) * _path(F / 1.004) * (1 + 0.05 * rng.standard_normal(F.size))
                     for _ in range(100)])
    d, c, e = S.spectro_measure(rows, ref, F, BAND, QB)
    assert abs(np.nanmean(d - 1) - 0.004) < 3e-5
    ratio = np.nanstd(d - 1) / np.nanmean(e)
    assert 0.5 < ratio < 1.5


def test_amp_spectrum_maxlag():
    taxis = np.arange(-600, 601) / 10.0
    x = np.zeros(taxis.size)
    x[600] = 1.0
    f, a = S.amp_spectrum(x, 10.0, maxlag=20.0, taxis=taxis)
    assert np.allclose(a, a[0], rtol=1e-6)                 # a spike: flat spectrum
    assert len(f) == 4 * 512 // 2 + 1                        # 401 lags → nfft 4 × 512


def test_registered_as_opt_in_dvv_method():
    from msnoise.core.config import csv_parameters
    from msnoise.core.workflow import OPT_IN_CATEGORIES, get_workflow_chains
    from msnoise.s07_compute_dvv import PARENT_CATEGORY
    ch = get_workflow_chains()
    assert "spectro" in ch["refstack"]["next_steps"]
    assert ch["spectro"]["next_steps"] == ["spectro_dvv"]
    assert {"spectro", "spectro_dvv"} <= set(OPT_IN_CATEGORIES)
    assert PARENT_CATEGORY["spectro_dvv"] == "spectro"
    assert {r["name"] for r in csv_parameters("spectro")} >= {"spectro_qmin", "spectro_qmax"}


def test_config_rule():
    from msnoise.core.checks import _rule_spectro
    lay = dict(spectro=SimpleNamespace(spectro_qmin=1.0, spectro_qmax=80.0, spectro_maxlag=0.0,
                                       spectro_freqmin=0.7, spectro_freqmax=3.0, spectro_max=0.02),
               cc=SimpleNamespace(maxlag=60.0),
               filter=SimpleNamespace(freqmin=0.5, freqmax=4.0))
    p = SimpleNamespace(_layers=lay)
    codes = [i.code for i in _rule_spectro(p, ["spectro_1"], None)]
    assert "spectro.qmax" in codes
    lay["spectro"].spectro_qmax = 5.0
    codes = [i.code for i in _rule_spectro(p, ["spectro_1"], None)]
    assert codes == ["spectro.amplitudes"]                 # defaults: whitening A, PCC AC
    lay["cc"] = SimpleNamespace(maxlag=60.0, whitening="N", cc_type_single_station_AC="CC")
    assert _rule_spectro(p, ["spectro_1"], None) == []
