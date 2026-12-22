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
    assert codes == ["spectro.dof", "spectro.qmin", "spectro.amplitudes"]   # N ≈ 18 < 20
    lay["spectro"].spectro_qmin, lay["spectro"].spectro_qmax = 2.0, 15.0
    lay["cc"] = SimpleNamespace(maxlag=60.0, whitening="N", cc_type_single_station_AC="CC")
    assert _rule_spectro(p, ["spectro_1"], None) == []
    lay["spectro"].spectro_freqmin, lay["spectro"].spectro_freqmax = 0.5, 4.0   # = filter
    assert [i.code for i in _rule_spectro(p, ["spectro_1"], None)] == ["spectro.band_edge"]
    lay["spectro"].spectro_freqmin, lay["spectro"].spectro_freqmax = 0.0, 0.0   # auto: inset
    assert _rule_spectro(p, ["spectro_1"], None) == []


def _scatter_ac(h, kind, par, seed, flt=(0.7, 3.0), fs=20.0, ng=2 ** 14, maxlag=60.0):
    """Autocorrelation (noise-free expectation) of a point-scatterer medium with
    velocity change *h*, a log-normal source changed by *kind*/*par*, band-passed."""
    from scipy.signal import butter, sosfreqz
    r = np.random.default_rng(seed)
    tau = np.r_[0.0, np.sort(r.uniform(0.2, 90.0, 1500))] / (1 + h)
    amp = np.r_[1.0, r.standard_normal(1500) * np.exp(-tau[1:] * (1 + h) / 24) * 0.16]
    f = np.fft.rfftfreq(ng, 1 / fs)
    G = np.exp(-2j * np.pi * f[None, :] * tau[:, None]).T @ amp
    fc = 2.5 * (1 + par if kind == "shift" else 1)
    src = np.exp(-np.log(np.maximum(f, 1e-6) / fc) ** 2 / (2 * 0.55 ** 2))
    if kind == "tilt":
        src = src * (np.maximum(f, 1e-6) / 2.5) ** par
    _, hb = sosfreqz(butter(4, flt, "band", fs=fs, output="sos"), worN=f, fs=fs)
    ac = np.fft.fftshift(np.fft.irfft((src * np.abs(G) * np.abs(hb)) ** 2, n=ng))
    t = (np.arange(ng) - ng // 2) / fs
    k = np.abs(t) <= maxlag
    return S.amp_spectrum(ac[k], fs, taxis=t[k])


@pytest.mark.parametrize("kind, par", [("base", 0.0), ("tilt", 1.0), ("tilt", -1.0)])
def test_band_at_filter_corners_source_change(kind, par):
    """Paper eqs 12–13: valid even with the band at the filter corners and a
    changed source. The former normalisation (ã/√(ā ā_ref) against
    ã_ref/ā_ref) gave NaN (tilt +1, seed 3) or 0.25–1.61 × the truth (tilt −1)
    on these media. Per pair, q 1–5 s leaves ±35 % scatter under a source
    change (a limit of the method; q 2–15 s: ±5 %)."""
    out = []
    for seed in range(4):
        f, ref = _scatter_ac(0.0, "base", 0.0, seed)
        for h in (0.004, -0.003):
            _, cur = _scatter_ac(h, kind, par, seed)
            d, c, e = S.spectro_measure(cur[None], ref, f, (0.7, 3.0), (1.0, 5.0))
            out.append((d[0] - 1) / h)
    out = np.array(out)
    assert np.isfinite(out).all()
    if kind == "base":
        assert np.all(np.abs(out - 1) < 0.03)
    else:
        assert np.all(np.abs(out - 1) < 0.36) and abs(out.mean() - 1) < 0.05


def test_fluctuations_eqs_12_13():
    df = F[1] - F[0]
    sa, sr = _source(F, 0.6), _source(F)
    p = _path(F) - 1
    phi, phi_r, w = S.fluctuations(sa * (1 + p), sr * (1 + p), df, QB)
    k = (F > 0.8) & (F < 2.5)
    ratio = w[0, k] / np.sqrt(sa * sr)[k]                    # w ∝ √(ā ā_ref), same for both
    assert np.all(np.abs(ratio / np.median(ratio) - 1) < 0.12)
    assert np.corrcoef(phi[0, k], p[k])[0, 1] > 0.95 and np.corrcoef(phi_r[k], p[k])[0, 1] > 0.95


def test_default_band_inset():
    assert S.default_band((0.0, 0.0), (1.0, 6.0)) == (1.2, 5.0)
    assert S.default_band((0.9, 0.0), (1.0, 6.0)) == (0.9, 5.0)


def test_error_is_calibrated_for_a_peaked_spectrum():
    """The weights follow the spectrum: a peak uses fewer independent
    frequencies than the width of the band, and the error must say so."""
    fs, n = 20.0, 4801
    t = (np.arange(n) - n // 2) / fs
    f0 = np.fft.rfftfreq(2 ** 13, 1 / fs)
    spec = ((f0 > 0.7) & (f0 < 3)) * (np.exp(-0.5 * ((f0 - 1.2) / 0.25) ** 2) + 0.05)
    rng = np.random.default_rng(5)

    def noise(k):
        z = rng.standard_normal((k, f0.size)) + 1j * rng.standard_normal((k, f0.size))
        x = np.fft.irfft(z * np.sqrt(spec), 2 ** 13)[:, 900:900 + n]
        return x / x.std()

    pulse = np.roll(np.fft.irfft(spec, 2 ** 13), n // 2)[:n]
    ratios = []
    for _ in range(8):
        base = pulse / pulse.max() + 0.25 * noise(1)[0] * np.exp(-np.abs(t) / 8)
        f, a = S.amp_spectrum(base + 0.01 * noise(30), fs)
        ref = S.amp_spectrum(base, fs)[1]
        delta, _, err = S.spectro_measure(a, ref, f, (0.84, 2.5), (1.0, 12.0))
        ratios.append(np.sqrt(np.mean(err ** 2)) / np.std(delta))
    assert 0.9 < np.median(ratios) < 1.3


def test_rows_do_not_depend_on_the_blocks():
    """The blocks shrink with the band (memory): same result row by row."""
    ref = _source(F) * _path(F)
    a = np.array([_source(F) * _path(F / (1 + e)) for e in (0.002, -0.004, 0.006)])
    all_rows = S.spectro_measure(a, ref, F, BAND, QB)
    for i in range(3):
        one = S.spectro_measure(a[i:i + 1], ref, F, BAND, QB)
        assert [x[0] for x in one] == pytest.approx([x[i] for x in all_rows], rel=1e-9)
