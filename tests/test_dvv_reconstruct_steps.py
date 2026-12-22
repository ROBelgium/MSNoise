"""Rolling reference: real steps kept, bad measurements left out, errors."""
import numpy as np
import pytest

from msnoise.core.dvv_reconstruct import (
    moving_stack_operator, n_rows_without_ref, reconstruct, rolling_ref_operator)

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
