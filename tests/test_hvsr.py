"""H/V (diffuse field): msnoise.core.hvsr and MSNoiseResult.get_hvsr."""
from types import SimpleNamespace

import numpy as np
import pandas as pd
import pytest
import xarray as xr

from msnoise.core import hvsr as H
from msnoise.core.io import xr_save_ccf_all, xr_save_psd
from msnoise.results import MSNoiseResult

FS, MAXLAG, WIN = 20.0, 10.0, 600.0


def _ac(x, maxlag_n):
    """Two-sided biased autocorrelation of x, lags −maxlag…+maxlag."""
    n = len(x)
    c = np.fft.irfft(np.abs(np.fft.rfft(x, 2 * n)) ** 2)[: maxlag_n + 1] / n
    return np.concatenate([c[:0:-1], c])


def test_ac_power_white_and_tone():
    rng = np.random.default_rng(0)
    m = int(MAXLAG * FS)
    f, p = H.ac_power(_ac(rng.standard_normal(200_000), m), FS)
    assert np.allclose(np.median(p[(f > 1) & (f < 9)]), 1.0, rtol=0.1)   # flat at σ² = 1
    t = np.arange(200_000) / FS
    f, p = H.ac_power(_ac(np.cos(2 * np.pi * 3.0 * t), m), FS)
    assert abs(f[np.argmax(p)] - 3.0) < 0.1
    assert (p >= -1e-12).all()                           # Bartlett: non-negative


def test_hv_estimators():
    z = np.ones((4, 3))
    e = n = np.ones((4, 3))
    for est in H.ESTIMATORS:
        assert np.allclose(H.hv_ratio(z, e, n, est), np.sqrt(2))
    e = n = np.ones((4, 3)); e = e.copy(); e[0] = 97.0       # one loud window on E
    assert np.allclose(H.hv_ratio(z, e, n, "mean"), np.sqrt((98 + 3 * 2) / 4))
    assert np.allclose(H.hv_ratio(z, e, n, "median"), np.sqrt(2))
    g = np.sqrt(10 ** (np.mean(np.log10([98, 2, 2, 2]))))
    assert np.allclose(H.hv_ratio(z, e, n, "geometric"), g)
    with pytest.raises(ValueError):
        H.hv_ratio(z, e, n, "mode")


def test_octave_smooth_is_db_mean():
    f = np.linspace(0, 10, 1001)
    assert np.allclose(H.octave_smooth(f, np.full(f.size, 4.0), [1, 2, 4], 0.5), 4.0)
    p = np.where(np.arange(f.size) % 2, 1.0, 100.0)            # alternating 1, 100
    s = H.octave_smooth(f, p, [5.0], 0.2)
    assert np.isclose(s[0], 10.0, rtol=0.05)                  # geometric, not 50.5


def test_select_windows_time_zone_and_weekday():
    t = pd.date_range("2016-01-04 00:00", periods=48, freq="1h")   # Monday 00 UTC
    # nights 22–04 in Costa Rica (UTC−6) = 04–10 UTC
    k = H.select_windows(t, [(-1, 0, 4), (-1, 22, 24)], "America/Costa_Rica")
    hours = t[k].hour
    assert set(hours) == set(range(4, 11))
    k = H.select_windows(t, [(1, 0, 24)])                      # Monday, UTC
    assert (t[k].dayofweek == 0).all() and k.sum() == 24
    assert H.select_windows(t).all()


def test_reject_transients_any_component():
    p = np.ones((10, 3))
    p[2, 1] = 50.0                                           # burst on E only
    p[5, 0] = 50.0                                           # burst on Z only
    p[7, 2] = np.nan
    keep = H.reject_transients(p, 3.0)
    assert list(np.flatnonzero(~keep)) == [2, 5, 7]


@pytest.mark.parametrize("ratio", [1.0, 10.0, 30.0])
def test_reject_transients_daily_cycle(ratio):
    """A day/night power cycle is not a transient: the former k × day-median
    rule dropped 34 % of daytime windows at a ×10 cycle and none at night."""
    rng = np.random.default_rng(int(ratio))
    h = (np.arange(48) + 0.5) / 2
    day = (h >= 8) & (h < 20)
    times = pd.date_range("2016-01-04", periods=48, freq="30min")
    cov = np.full((3, 3), 0.8) + 0.2 * np.eye(3)
    dd, dn, hit = [], [], 0
    for _ in range(200):
        g = (np.log(ratio) / 2 * np.cos(2 * np.pi * (h - 14) / 24)[:, None]
             + 0.3 * rng.multivariate_normal(np.zeros(3), cov, 48))
        k = H.reject_transients(np.exp(g), 3.0, times=times)
        dd.append(1 - k[day].mean())
        dn.append(1 - k[~day].mean())
        i = rng.integers(48)
        g[i] += np.log(10)
        hit += not H.reject_transients(np.exp(g), 3.0, times=times)[i]
    assert np.mean(dd) <= 0.05 and np.mean(dn) <= 0.05
    assert abs(np.mean(dd) - np.mean(dn)) <= 0.03
    assert hit / 200 >= 0.9


# --- MSNoiseResult.get_hvsr on fake outputs --------------------------------

STA = "XX.AAA.--"
DAYS = ["2016-01-04", "2016-01-05"]
AMP_H = 2.0                                                  # horizontals ×2 → H/V = 2√2


def _params():
    return SimpleNamespace(cc=SimpleNamespace(cc_sampling_rate=FS, maxlag=MAXLAG),
                           filter=SimpleNamespace(freqmin=0.5, freqmax=8.0))


@pytest.fixture(scope="module")
def project(tmp_path_factory):
    root = str(tmp_path_factory.mktemp("hvsr"))
    rng = np.random.default_rng(1)
    m = int(MAXLAG * FS)
    taxis = np.arange(-m, m + 1) / FS
    for day in DAYS:
        times = pd.date_range(day, periods=144, freq="10min")
        for comp, a in (("ZZ", 1.0), ("EE", AMP_H), ("NN", AMP_H)):
            acs = np.array([_ac(a * rng.standard_normal(int(WIN * FS)), m) for _ in times])
            if comp == "EE" and day == DAYS[0]:
                acs[30] *= 1e4                               # a burst on E only
            xr_save_ccf_all(root, ["preprocess_1", "cc_1"], "filter_1", STA, STA, comp,
                            day, times, taxis, acs)
        periods = 1 / np.geomspace(0.2, 9, 60)
        for c, db in (("Z", -100.0), ("E", -94.0), ("N", -94.0)):
            psd = np.full((len(times), periods.size), db)
            ds = xr.Dataset({"PSD": (("times", "periods"), psd)},
                            coords={"times": times, "periods": periods})
            xr_save_psd(root, [], "psd_1", f"XX.AAA..HH{c}", day, ds)
    return root


def _res(root, names):
    return MSNoiseResult._from_folder(names, root, lambda n: _params())


def test_get_hvsr_ac_windows(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    hv = r.get_hvsr(STA, method="ac", estimator="median")
    assert hv.dims == ("times", "frequency") and hv.sizes["times"] == 2
    band = hv.sel(frequency=slice(1, 7))
    assert np.isclose(float(band.median()), AMP_H * np.sqrt(2), rtol=0.05)
    assert list(hv.n_windows.values) == [144, 144]
    # the E burst inflates the mean of day 1 unless rejected
    m = r.get_hvsr(STA, method="ac", estimator="mean").sel(frequency=slice(1, 7))
    assert float(m.isel(times=0).median()) > 10
    mr = r.get_hvsr(STA, method="ac", estimator="mean", reject=3).sel(frequency=slice(1, 7))
    assert np.isclose(float(mr.isel(times=0).median()), AMP_H * np.sqrt(2), rtol=0.05)
    assert int(mr.n_windows[0]) == 143


def test_get_hvsr_ac_selection(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    hv = r.get_hvsr(STA, method="ac", time_of_weekday=[(-1, 0, 4), (-1, 22, 24)],
                    time_zone="America/Costa_Rica")
    # 04:00–10:00 UTC inclusive of window starts: 37 windows per day
    assert list(hv.n_windows.values) == [37, 37]
    hv = r.get_hvsr(STA, method="ac", freq="6h")
    assert hv.sizes["times"] == 8 and (hv.n_windows.values == 36).all()


def test_get_hvsr_psd(project):
    r = _res(project, ["psd_1"])
    hv = r.get_hvsr(STA, method="psd", estimator="geometric")
    expected = np.sqrt(2 * 10 ** 0.6)
    assert np.allclose(hv.values, expected)
    assert hv.attrs["seed_ids"] == "XX.AAA..HHZ,XX.AAA..HHE,XX.AAA..HHN"


def test_get_hvsr_errors(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    with pytest.raises(ValueError, match="freq"):
        r.get_hvsr(STA, freq="2D")
    with pytest.raises(ValueError, match="method"):
        r.get_hvsr(STA, method="fft")


def test_get_hvsr_parallel_equals_serial(project):
    r = _res(project, ["preprocess_1", "cc_1", "filter_1"])
    a = r.get_hvsr(STA, method="ac", estimator="median")
    b = r.get_hvsr(STA, method="ac", estimator="median", n_jobs=2)
    xr.testing.assert_allclose(a, b)


def test_get_hvsr_stack_blocks_and_float32(tmp_path, monkeypatch):
    """Stacks are transformed in blocks: same result for any block size;
    H/V stored in float32."""
    import msnoise.results as R
    from msnoise.core.io import xr_save_ccf
    root = str(tmp_path)
    rng = np.random.default_rng(3)
    m = int(MAXLAG * FS)
    taxis = np.arange(-m, m + 1) / FS
    times = pd.date_range("2016-01-04", periods=7, freq="2h")
    lineage = ["preprocess_1", "cc_1", "filter_1"]
    for comp, a in (("ZZ", 1.0), ("EE", AMP_H), ("NN", AMP_H)):
        acs = np.array([_ac(a * rng.standard_normal(int(WIN * FS)), m) for _ in times])
        da = xr.DataArray(acs, dims=("times", "taxis"), name="CCF",
                          coords={"times": times, "taxis": taxis})
        xr_save_ccf(root, lineage, "stack_1", STA, STA, comp, ("2h", "2h"), taxis, da.to_dataset())
    r = _res(root, lineage + ["stack_1"])
    full = r.get_hvsr(STA, method="ac", mov_stack=("2h", "2h"))
    monkeypatch.setattr(R, "_HV_BLOCK", 3)                    # 7 stacks: blocks 3, 3, 1
    blocks = r.get_hvsr(STA, method="ac", mov_stack=("2h", "2h"))
    assert full.dtype == np.float32 and full.shape[0] == 7
    np.testing.assert_allclose(blocks.values, full.values, rtol=1e-6)
    mid = full.sel(frequency=slice(1, 7)).median()
    assert float(mid) == pytest.approx(AMP_H * np.sqrt(2), rel=0.1)
