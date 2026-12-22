"""Rolling reference: real steps kept, bad measurements left out, errors."""
import numpy as np
import pytest
import scipy.sparse as sp

from msnoise.core.dvv_reconstruct import (
    _noise_product, moving_stack_operator, n_rows_without_ref, reconstruct, rolling_ref_operator)

N = 120
DAY = np.arange(N)
T = np.datetime64("2020-01-01", "ns") + DAY * np.timedelta64(1, "D")


def measure(x, b, e):
    """Relative measurements as written by the dv/v steps (first rows dropped)."""
    H, _ = rolling_ref_operator(N, b, e)
    lead = n_rows_without_ref(e)
    return T[lead:], (H @ x)[lead:], lead


def rms(a, b):
    return np.sqrt(np.mean((a - a.mean() - (b - b.mean())) ** 2))


@pytest.mark.parametrize("b,e", [(-1, -1), (-3, -1), (-10, -6), (-30, -6)])
@pytest.mark.parametrize("ratio", [20, 300])
def test_real_step_is_kept_on_its_day(b, e, ratio):
    """An earthquake step far above the errors (300 sigma: -1 % at 2-8 Hz) was
    rejected as outliers: 0 % left with -1/-1, 30 % the day before with -10/-6."""
    truth = np.where(DAY >= 60, -1.0, 0.0)
    noise = np.random.default_rng(1).normal(0, 1 / ratio, N)
    t, m, lead = measure(truth + noise, b, e)
    x, err = reconstruct(t, m, np.full(len(m), 1.4 / ratio), b, e, mov_stack=("1D", "1D"))
    x = x - x[DAY[lead:] < 55].mean()
    tol = 4 / ratio
    assert x[60 - lead:].mean() == pytest.approx(-1, abs=tol)
    assert x[59 - lead] == pytest.approx(0, abs=tol) and x[60 - lead] == pytest.approx(-1, abs=tol)


@pytest.mark.parametrize("apart", [1, 2, 3])
def test_step_and_two_bad_measurements_together(apart):
    truth = np.where(DAY >= 60, -0.3, 0.0)
    t, m, lead = measure(truth + np.random.default_rng(2).normal(0, 0.003, N), -10, -6)
    m = m.copy()
    m[[85, 85 + apart]] += 2.0
    x, _ = reconstruct(t, m, np.full(len(m), 0.0033), -10, -6)
    assert rms(x, truth[lead:]) < 0.01


@pytest.mark.parametrize("b,e", [(-1, -1), (-5, -1), (-10, -6)])
@pytest.mark.parametrize("W", [1, 5])
def test_errors_do_not_grow_with_the_series(b, e, W):
    """The noise of a stack is in its measurement and in later references:
    taken as independent, the errors were 5 times too large after 90 days."""
    H, _ = rolling_ref_operator(N, b, e)
    K = moving_stack_operator(T, T, f"{W}D")
    lead = n_rows_without_ref(e)
    sig = 0.01 * np.sqrt(np.sum((H @ K) ** 2, axis=1))[lead:]
    rng, xs = np.random.default_rng(4), []
    for _ in range(60):
        t, m, _ = measure(K @ rng.normal(0, 0.01, N), b, e)
        x, err = reconstruct(t, m, sig, b, e, mov_stack=(f"{W}D", "1D"))
        xs.append(x)
    ratio = np.sqrt(np.mean(err[10:] ** 2)) / np.sqrt(np.mean(np.array(xs)[:, 10:] ** 2))
    assert 0.85 < ratio < 1.25
    assert err[-1] < 2 * np.median(err)


def test_deconvolve_keeps_a_real_step(caplog):
    m_true = np.where(DAY >= 60, -0.3, 0.0)
    t, m, lead = measure(moving_stack_operator(T, T, "5D") @ m_true, -10, -6)
    with caplog.at_level("WARNING", logger="msnoise.dvv_reconstruct"):
        x, _ = reconstruct(t, m, np.full(len(m), 1e-3), -10, -6, mov_stack=("5D", "1D"),
                           deconvolve=True)
    assert "left out" not in caplog.text
    assert rms(x, m_true[lead:]) < 0.02


@pytest.mark.parametrize("b,e", [(-1, -1), (-5, -1), (-10, -6), (-30, -6)])
@pytest.mark.parametrize("days,size", [(1, 0.5), (2, 1.0), (3, 1.0), (5, 1.0)])
def test_real_transient_is_kept(caplog, b, e, days, size):
    """A few days of real change were left out as bad measurements: the dv/v kept a
    false level afterwards, down to -1 %."""
    truth = size * ((DAY >= 70) & (DAY < 70 + days))
    t, m, lead = measure(truth + np.random.default_rng(3).normal(0, 0.01, N), b, e)
    with caplog.at_level("WARNING", logger="msnoise.dvv_reconstruct"):
        x, _ = reconstruct(t, m, np.full(len(m), 0.012), b, e, mov_stack=("1D", "1D"))
    assert "left out" not in caplog.text
    assert rms(x, truth[lead:]) < 0.015


@pytest.mark.parametrize("b,e", [(-5, -1), (-10, -6)])
def test_real_change_through_5_day_stacks_is_kept(caplog, b, e):
    """A step is a 5-day ramp in 5-day stacks, a bad day a 5-day box."""
    K = moving_stack_operator(T, T, "5D")
    truth = K @ (-1.0 * (DAY >= 50) + 1.0 * np.isin(DAY, [80, 97]))
    t, m, lead = measure(truth + K @ np.random.default_rng(3).normal(0, 0.01, N), b, e)
    with caplog.at_level("WARNING", logger="msnoise.dvv_reconstruct"):
        x, _ = reconstruct(t, m, np.full(len(m), 0.002), b, e, mov_stack=("5D", "1D"))
    assert "left out" not in caplog.text
    assert rms(x, truth[lead:]) < 0.01


@pytest.mark.parametrize("b,e", [(-3, -1), (-5, -1), (-10, -6), (-20, -10)])
def test_one_bad_measurement_is_left_out(b, e):
    t, m, lead = measure(np.random.default_rng(3).normal(0, 0.01, N), b, e)
    m = m.copy()
    m[60] += 1.5
    err = np.full(len(m), 0.012)
    x, _ = reconstruct(t, m, err, b, e, mov_stack=("1D", "1D"))
    plain, _ = reconstruct(t, m, err, b, e, mov_stack=("1D", "1D"), robust=False)
    assert np.std(x) < 0.015 < 0.06 < np.std(plain)


@pytest.mark.parametrize("a,r", [(1.0, 0.0), (0.5, 0.8)])
def test_noise_product_share(a, r):
    """Delay error of stack 1 + n1 and reference 1 + n2: part of the product n1 n2."""
    rng, n = np.random.default_rng(1), 2000
    w = 2j * np.pi * np.fft.rfftfreq(n)
    der = lambda x: np.fft.irfft(np.fft.rfft(x) * w, n)                 # noqa: E731
    s = rng.normal(size=n)
    lin, tot, X = [], [], []
    for _ in range(800):
        n1, n2 = np.sqrt(a) * rng.normal(size=(2, n))
        n2 = r * n1 + np.sqrt(1 - r ** 2) * n2
        lin.append(n1 @ der(s) + s @ der(n2))
        tot.append(lin[-1] + n1 @ der(n2))
        X.append(np.corrcoef(s + n1, s + n2)[0, 1])
    share, factor = _noise_product(np.array([np.mean(X)]), sp.csr_matrix([[1.0, 0.0]]),
                                   sp.csr_matrix([[r, np.sqrt(1 - r ** 2)]]))
    assert share[0] == pytest.approx(1 - np.var(lin) / np.var(tot), abs=0.05)
    assert factor == 1.0


def test_errors_of_noisy_stacks_add_up():
    """Reference = previous stack at Coeff 0.8: the error was 0.4 of the scatter."""
    rng, sig, coeff = np.random.default_rng(5), 0.01, 0.8
    share = (1 - coeff) / (1 + coeff)                     # of the variance, this case
    X, E, E0 = [], [], []
    for _ in range(40):
        t, m, _ = measure(rng.normal(0, sig, N), -1, -1)
        err = np.full(len(m), sig * np.sqrt(2 / (1 - share)))
        m = m + rng.normal(0, err[0] * np.sqrt(share), len(m))
        c = np.full(len(m), coeff)
        x, e1 = reconstruct(t, m, err, -1, -1, mov_stack=("1D", "1D"), coeff=c)
        _, e0 = reconstruct(t, m, err, -1, -1, mov_stack=("1D", "1D"))
        X.append(x), E.append(e1), E0.append(e0)
    scatter = np.sqrt(np.mean(np.square(X)))
    assert 0.8 < np.sqrt(np.mean(np.square(E))) / scatter < 1.25
    assert np.sqrt(np.mean(np.square(E0))) / scatter < 0.6


def test_aggregation_passes_the_coeff(monkeypatch):
    """Stretching: Coeff in the order of the times, and it enlarges the errors."""
    from types import SimpleNamespace as NS
    import xarray as xr
    import msnoise.core.io as io
    rng = np.random.default_rng(1)
    params = NS(refstack=NS(ref_begin="-1", ref_end="-1"), category_layer=NS(
        dvv_quality_min=0.0, dvv_weighted_mean="Y", dvv_trimmed_mean="N", dvv_trim_limit=3.0,
        dvv_output_percent="Y", dvv_percentiles="", dvv_reconstruct="Y",
        dvv_reconstruct_smooth=0.01, dvv_reconstruct_anchor=""))

    def err(coeff):
        v = np.stack([1 + rng.normal(0, 1e-4, N - 1), coeff * np.ones(N - 1),
                      np.full(N - 1, 1e-4)], axis=1)
        ds = xr.Dataset({"STR": (("times", "keys"), v[::-1])},
                        coords={"times": T[:0:-1], "keys": ["Delta", "Coeff", "Error"]})
        monkeypatch.setattr(io, "_xr_get_stretching", lambda *a, **k: ds)
        _, dp = io.aggregate_dvv_pairs("/x", ["a"], "a", "stretching", ("1D", "1D"), "ZZ", "CC",
                                       [("A.B.00", "C.D.00")], params)
        return dp["err"].values[0]
    good, bad = err(0.9999), err(0.7)
    assert np.nanmean(bad) > 1.8 * np.nanmean(good)
    half = err(np.where(np.arange(N - 1) < N // 2, 0.7, 0.9999))       # noisy first
    assert half[5] > 1.5 * half[-5]                 # zero on average over the series


def series(truth, b, e, seed=0, stack=1, err=1.0, noise=0.01, missing=(), robust=True):
    """``(x, truth, errors)`` of daily *truth* (%) seen through *stack*-day stacks."""
    n = len(truth)
    t = T[0] + np.arange(n) * np.timedelta64(1, "D")
    K, (H, _) = moving_stack_operator(t, t, f"{stack}D"), rolling_ref_operator(n, b, e)
    lead = n_rows_without_ref(e)
    sig = np.sqrt((H @ K) ** 2 @ (noise ** 2 * np.ones(n)))
    m = H @ K @ (truth + noise * np.random.default_rng(seed).normal(size=n))
    m[list(missing)] = np.nan
    x, xe = reconstruct(t[lead:], m[lead:], err * sig[lead:], b, e, mov_stack=(f"{stack}D", "1D"),
                        robust=robust)
    return x, (K @ truth)[lead:], xe


def test_several_bad_stacks_are_kept(caplog):
    """A bad stack is in its own measurement and in later references: real data."""
    with caplog.at_level("WARNING", logger="msnoise.dvv_reconstruct"):
        for seed in range(12):
            rng = np.random.default_rng(50 + seed)
            for b, e in ((-5, -1), (-20, -10), (-30, -6)):
                day = rng.choice(np.arange(20, 380), 4, replace=False)
                x, truth, _ = series(0.4 * np.isin(np.arange(400), day), b, e, seed)
                assert rms(x, truth) < 0.02
    assert "left out" not in caplog.text


@pytest.mark.parametrize("seed", [1, 3])
def test_deletions_are_checked_again(seed):
    """The first anomaly is read while the others still disturb it."""
    day = np.sort(np.random.default_rng(50 + seed).choice(np.arange(20, 380), 6, replace=False))
    x, truth, _ = series(1.0 * np.isin(np.arange(400), day), -30, -6, seed)
    assert rms(x, truth) < 0.015


def test_changes_through_the_stack_with_small_errors():
    """Errors 3 times too small, a two-week drop in 5-day stacks (ramps): rms 3.5 %."""
    day = np.arange(400)
    for seed in range(3):
        x, truth, _ = series(-0.5 * ((day > 150) & (day < 164)), -5, -1, seed, stack=5, err=1 / 3)
        assert rms(x, truth) < 0.01


@pytest.mark.parametrize("b,e", [(-3, -1), (-5, -1), (-10, -6)])
def test_a_rough_period_does_not_explode(b, e):
    """Anomalies on a third of the days: a level was left loose, up to 1800 %."""
    n, day = 200, np.arange(200)
    t = T[0] + day * np.timedelta64(1, "D")
    H, _ = rolling_ref_operator(n, b, e)
    lead = n_rows_without_ref(e)
    for seed in range(8):
        rng = np.random.default_rng(300 + seed)
        inside = (day >= 70) & (day < 130)
        # real daily scatter: kept
        x, truth, _ = series(np.where(inside, rng.normal(0, 0.5, n), 0.0), b, e, seed)
        assert rms(x, truth) < 0.05
        # cycle skips: never much worse than the plain least squares
        m = H @ rng.normal(0, 0.01, n) + 3.0 * rng.choice([-1, 1], n) * (inside & (rng.random(n) < 0.3))
        out = [np.std(reconstruct(t[lead:], m[lead:], np.full(n - lead, 0.012), b, e,
                                  mov_stack=("1D", "1D"), robust=r)[0]) for r in (True, False)]
        assert out[0] < 3 * max(out[1], 0.5)


def test_noisy_stacks_have_the_large_errors():
    noise = np.where((DAY >= 40) & (DAY < 60), 0.05, 0.01)
    _, _, err = series(np.zeros(N), -10, -6, noise=noise)
    assert err[42 - 6:58 - 6].mean() > 3 * err[70:].mean()


def test_noise_product_of_overlapping_stacks():
    """5-day stacks every day: the products of neighbours are correlated."""
    rng, n = np.random.default_rng(1), 300
    K = moving_stack_operator(np.arange(n).astype("datetime64[D]"),
                              np.arange(n).astype("datetime64[D]"), "5D") * np.sqrt(5)
    K = sp.csr_matrix(K)[5:]
    for lag in (1, 5):
        cur, ref = K[lag:], K[:-lag]
        _, factor = _noise_product(np.full(cur.shape[0], 0.8), cur, ref)
        total, single = [], []
        w = 2j * np.pi * np.fft.rfftfreq(64)
        for _ in range(1500):
            x = rng.normal(size=(n, 64))
            d = np.fft.irfft(np.fft.rfft(x, axis=1) * w, 64, axis=1)
            p = np.sum((cur @ x) * (ref @ d), axis=1)
            total.append(p.sum()), single.append(p @ p)
        assert factor == pytest.approx(np.var(total) / np.mean(single), rel=0.15)


def test_six_bad_measurements_are_left_out():
    """One bad measurement disturbs the reading of the next: 80 % of the series
    repaired, 40 % when the readings are tried in one order only."""
    n, good = 200, []
    t = T[0] + np.arange(n) * np.timedelta64(1, "D")
    for b, e in ((-10, -6), (-20, -10)):
        H, _ = rolling_ref_operator(n, b, e)
        for seed in range(24):
            rng = np.random.default_rng(900 + seed)
            m = H @ rng.normal(0, 0.01, n)
            m[rng.choice(np.arange(13, 178), 6, replace=False)] += 2.0 * rng.choice([-1, 1], 6)
            x, _ = reconstruct(t[-e:], m[-e:], np.full(n + e, 0.011), b, e, mov_stack=("1D", "1D"))
            good.append(np.std(x) < 0.02)
    assert np.mean(good) > 0.65


@pytest.mark.parametrize("b,e", [(-1, -1), (-3, -1)])
def test_reference_inside_the_stack_contradicts_nothing(caplog, b, e):
    """10-day stacks every day against the last ones: real changes were left out."""
    with caplog.at_level("WARNING", logger="msnoise.dvv_reconstruct"):
        for seed in range(12):
            rng = np.random.default_rng(seed)
            truth = np.isin(np.arange(250), rng.choice(np.arange(20, 240), 4, replace=False))
            series(1.0 * truth, b, e, seed, stack=10)
    assert "left out" not in caplog.text


@pytest.mark.parametrize("stack,b,e", [(5, -10, -6), (5, -5, -1), (10, -20, -10)])
def test_step_beside_a_gap_through_long_stacks(stack, b, e):
    """A step is a ramp in 5-day stacks: beside a gap it was read as a jump, up to 20
    times worse than the plain least squares (5-27 % of the series)."""
    day, worse = np.arange(160), []
    for off in range(-3, stack + 4, 2):
        for size in (0.3, 3.0):
            err = []
            for robust in (True, False):
                x, truth, _ = series(-size * (day >= 80), b, e, 1, stack=stack, robust=robust,
                                     missing=(80 + off, 81 + off))
                ok = np.isfinite(x)
                err.append(rms(x[ok], truth[ok]))
            worse.append(err[0] / err[1])
    assert max(worse) < 1.5
