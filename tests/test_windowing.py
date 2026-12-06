"""Time and lag windows: labels, edges, grids.

Conventions checked here:

* a moving stack labelled ``L`` holds the data of ``[L - rolling, L)``
  (label = END of the window, on a fixed epoch grid);
* lag windows keep ``minlag <= |lag| <= maxlag2``, mirror-symmetric;
* the lag axis has ``2 * round(maxlag * fs) + 1`` samples, spacing ``1/fs``;
* preprocessed traces have their samples on the ``cc_sampling_rate`` grid.
"""
import logging
from types import SimpleNamespace as NS

import numpy as np
import pandas as pd
import pytest
import xarray as xr


# ── stack labels ─────────────────────────────────────────────────────────────

def _labels(mask, t):
    return [str(x)[5:16] for x in pd.DatetimeIndex(t)[mask]]


def test_labels_for_days_daily_noncontiguous():
    from msnoise.core.workflow import labels_for_days
    t = pd.date_range("2020-01-01", "2020-01-15", freq="1D")
    m = labels_for_days(t, ["2020-01-03", "2020-01-10"], ("1D", "1D"))
    assert _labels(m, t) == ["01-04 00:00", "01-11 00:00"]


def test_labels_for_days_rolling_longer_than_step():
    from msnoise.core.workflow import labels_for_days
    t = pd.date_range("2020-01-01", "2020-01-15", freq="1D")
    m = labels_for_days(t, ["2020-01-03"], ("2D", "1D"))
    assert _labels(m, t) == ["01-04 00:00", "01-05 00:00"]


def test_labels_for_days_subdaily():
    from msnoise.core.workflow import labels_for_days
    t = pd.date_range("2020-01-02", "2020-01-05", freq="6h")
    m = labels_for_days(t, ["2020-01-03"], ("12h", "6h"))
    assert _labels(m, t) == ["01-03 06:00", "01-03 12:00", "01-03 18:00",
                             "01-04 00:00", "01-04 06:00"]


def test_rolled_stack_grid_independent_of_batch_start():
    from msnoise.s04_stack_mov import sample_rolled_stack

    def labels(first):
        t = pd.date_range(first, "2020-01-31", freq="1D")
        xx = xr.Dataset({"CCF": (("times", "taxis"), np.ones((len(t), 3)))},
                        coords={"times": t, "taxis": [-1., 0., 1.]})
        return list(sample_rolled_stack(xx, "5D").times.values[:3])

    assert labels("2020-01-01") == labels("2020-01-03")


def test_rolled_stack_label_is_window_end():
    """A stack labelled L uses rows (windows) up to, not after, L."""
    from msnoise.s04_stack_mov import sample_rolled_stack
    t = pd.date_range("2020-01-01", periods=48, freq="1h")
    xx = xr.Dataset({"CCF": (("times", "taxis"),
                             np.arange(48.)[:, None] * np.ones((1, 3)))},
                    coords={"times": t, "taxis": [-1., 0., 1.]})
    out = sample_rolled_stack(xx, "6h")
    # rows are labelled by window END; label 06:00 -> last row of
    # (00:00, 06:00] = the row ending at 06:00
    assert float(out.CCF.sel(times="2020-01-01 06:00")[0]) == 6.0


# ── lag axis and lag windows ────────────────────────────────────────────────

@pytest.mark.parametrize("maxlag,fs", [(120, 20), (1.15, 20), (120.03, 20),
                                       (100, 12.5), (0.7, 30)])
def test_t_axis_matches_cc_lags(maxlag, fs):
    from msnoise.core.workflow import get_t_axis
    t = get_t_axis(NS(cc=NS(maxlag=maxlag, cc_sampling_rate=fs)))
    n = int(round(maxlag * fs))
    assert t.size == 2 * n + 1                 # myCorr2 output length
    assert abs(t[n]) < 1e-9
    assert np.allclose(np.diff(t), 1.0 / fs)


def test_coda_mask_symmetric_inclusive():
    from msnoise.s10_stretching import apply_coda_mask
    x = apply_coda_mask(np.ones(21), 10, 0.2, 0.4, 10)
    k = np.arange(21) - 10
    assert np.array_equal(x.astype(bool), (np.abs(k) >= 2) & (np.abs(k) <= 4))


def test_coda_mask_beyond_maxlag_keeps_coda():
    from msnoise.s10_stretching import apply_coda_mask
    x = apply_coda_mask(np.ones(21), 10, 0.2, 5.0, 10)
    assert x.sum() == 18                       # all but |k| < 2 (3 samples)


@pytest.mark.parametrize("sides,keep", [("left", lambda k: k < 0),
                                        ("right", lambda k: k > 0)])
def test_coda_mask_sides(sides, keep):
    from msnoise.s10_stretching import apply_coda_mask
    x = apply_coda_mask(np.ones((2, 21)), 10, 0.2, 0.4, 10, sides)
    k = np.arange(21) - 10
    assert np.array_equal(x[0].astype(bool),
                          (np.abs(k) >= 2) & (np.abs(k) <= 4) & keep(k))


def test_mwcs_window_centres_exact():
    from msnoise.core.compute import mwcs
    fs, n = 20.0, 2401
    t = (np.arange(n) - n // 2) / fs
    x = np.random.default_rng(0).standard_normal(n)
    out = mwcs(x, x, 0.5, 2.0, fs, t[0], 12.0, 2.0, 0)
    first = t[0] + (240 - 1) / 2 / fs          # centre of samples 0..239
    assert out[0, 0] == pytest.approx(first)
    assert np.allclose(np.diff(out[:, 0]), 2.0)


# ── sample grid after preprocessing ─────────────────────────────────────────

def _trace(x, off, sr, sta):
    from obspy import Trace, UTCDateTime
    tr = Trace(x[off:off + 360000].copy())
    tr.stats.sampling_rate = sr
    tr.stats.starttime = UTCDateTime("2020-01-01") + off / sr
    tr.stats.network, tr.stats.station, tr.stats.channel = "XX", sta, "HHZ"
    return tr


@pytest.mark.parametrize("method", ["Decimate", "Lanczos"])
def test_preprocessed_samples_on_cc_grid(method):
    from obspy import Stream
    from msnoise.core.preprocessing import apply_preprocessing_to_stream
    x = np.random.default_rng(0).standard_normal(360010).astype(np.float32)
    pp = NS(preprocess_highpass=0.01, preprocess_lowpass=8.0,
            cc_sampling_rate=20.0, preprocess_taper_length=20,
            preprocess_max_gap=10, resampling_method=method,
            remove_response=False, response_prefilt=None)
    st = apply_preprocessing_to_stream(
        Stream([_trace(x, 0, 100., "A"), _trace(x, 1, 100., "B")]),
        NS(preprocess=pp, global_=NS()), None, logger=logging.getLogger("t"))
    for tr in st:
        assert tr.stats.starttime.ns % 50_000_000 == 0   # 20 Hz grid
    a, b = st.select(station="A")[0], st.select(station="B")[0]
    i = int(round((b.stats.starttime - a.stats.starttime) * 20))
    m = min(a.stats.npts - i, b.stats.npts) - 4000
    assert np.corrcoef(a.data[i + 2000:i + m], b.data[2000:m])[0, 1] > 0.9999


def test_phase_shift_grid_not_dividing_a_second():
    """12.5 Hz (0.08 s): the grid is multiples of delta since the epoch."""
    from obspy import Trace, UTCDateTime
    from msnoise.core.signal import check_and_phase_shift
    tr = Trace(np.random.default_rng(1).standard_normal(5000))
    tr.stats.sampling_rate = 12.5
    tr.stats.starttime = UTCDateTime("2020-01-01T00:00:01.03")
    check_and_phase_shift(tr)
    assert tr.stats.starttime.ns % 80_000_000 == 0
