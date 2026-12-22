"""The moving-stack worker on CCF files: a rerun of some days gives the same
file as one run of all days, and stack_method applies to every window."""
import datetime

import numpy as np
import pandas as pd
import pytest

S1, S2 = "XX.AAA.00", "XX.BBB.00"
LIN = ["preprocess_1", "cc_1"]
DAYS = pd.date_range("2024-01-01", periods=70)
STACKS = "(('1D','1D'),('5D','1D'),('10D','5D'),('10D','10D'),('30D','7D'))"


def _setup(db, **stack):
    from msnoise.core.config import set_config_value
    from msnoise.results import MSNoiseResult
    for cat, key, val in (("cc", "maxlag", "10"), ("cc", "cc_sampling_rate", "10"),
                          ("cc", "components_to_compute", "ZZ"),
                          ("filter", "freqmin", "0.5"), ("filter", "freqmax", "2.0"),
                          *(("stack", k, v) for k, v in stack.items())):
        set_config_value(db, cat, 1, key, val)
    db.commit()
    return MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1)


def _write(r, days, per_day=4):
    """*per_day* windows of 30 min per day, a different CCF in each."""
    from msnoise.core.io import xr_save_ccf_all
    from msnoise.core.workflow import get_t_axis
    taxis = get_t_axis(r.params)
    for d in days:
        rng = np.random.default_rng(d.day_of_year)
        t = d + pd.to_timedelta(30 * np.arange(1, per_day + 1), unit="min")
        xr_save_ccf_all(r.output_folder, LIN, "filter_1", S1, S2, "ZZ",
                        d.strftime("%Y-%m-%d"), t, taxis,
                        rng.standard_normal((per_day, taxis.size)).astype("f4"))


def _run(db, days):
    from msnoise.core.workflow import _get_or_create_lineage_id
    from msnoise.msnoise_table_def import Job, WorkflowStep
    from msnoise.s04_stack_mov import main
    st = db.query(WorkflowStep).filter_by(step_name="stack_1").one()
    lid = _get_or_create_lineage_id(db, "preprocess_1/cc_1/filter_1/stack_1")
    db.query(Job).delete()
    for d in days:
        db.add(Job(day=d.strftime("%Y-%m-%d"), pair=f"{S1}:{S2}", jobtype="stack_1",
                   step_id=st.step_id, lineage_id=lid, flag="T", priority=0,
                   lastmod=datetime.datetime(2026, 1, 1)))
    db.commit()
    main("mov", loglevel="ERROR")
    db.expire_all()


def _read(r, w):
    return r.get_ccf(pair=f"{S1}:{S2}", components="ZZ", mov_stack=w).load()


WINDOWS = [("1D", "1D"), ("5D", "1D"), ("10D", "5D"), ("10D", "10D"), ("30D", "7D")]


@pytest.mark.parametrize("rerun", [
    [12], [3, 4, 5, 60, 61], list(range(20, 27)) + [69]],
    ids=["one day", "two groups", "week and last day"])
def test_rerun_of_some_days_changes_nothing(project, rerun):
    """Same data, some days run again (backfill, re-correlated day)."""
    r = _setup(project, mov_stack=STACKS)
    have = [d for i, d in enumerate(DAYS) if not 40 <= i < 48]     # a data gap
    _write(r, have)
    _run(project, have)
    before = {w: _read(r, w) for w in WINDOWS}
    _run(project, [DAYS[i] for i in rerun])
    for w, a in before.items():
        b = _read(r, w)
        assert list(a.times.values) == list(b.times.values), w
        np.testing.assert_allclose(b.values, a.values, atol=1e-6, err_msg=str(w))


def test_no_stack_ends_in_a_data_gap(project):
    """A gap longer than the longest window: no label inside it."""
    r = _setup(project, mov_stack="(('1D','1D'),('5D','1D'))")
    have = [d for i, d in enumerate(DAYS) if not 40 <= i < 48]
    _write(r, have)
    _run(project, have)
    for w in (("1D", "1D"), ("5D", "1D")):
        labels = pd.DatetimeIndex(_read(r, w).times.values)
        assert list(labels - pd.Timedelta("1D")) == have, w


@pytest.mark.parametrize("method", ["pws", "tfpws"])
@pytest.mark.parametrize("window", [("1D", "1D"), ("2D", "1D")])
def test_stack_method_and_scales_reach_every_window(project, method, window):
    from msnoise.core.io import xr_get_ccf_all
    from msnoise.core.signal import stack
    r = _setup(project, mov_stack=f"(('{window[0]}','{window[1]}'))",
               stack_method=method, tfpws_nscales="4", pws_timegate="1.0")
    days = list(DAYS[:4])
    _write(r, days)
    _run(project, days)
    got = _read(r, window).values[-1]
    n = int(window[0][0])
    rows = np.concatenate([xr_get_ccf_all(r.output_folder, LIN, "filter_1", S1, S2, "ZZ",
                                          d.strftime("%Y-%m-%d")).values for d in days[-n:]])
    kw = dict(pws_timegate=1.0, goal_sampling_rate=10.0, freqmin=0.5, freqmax=2.0,
              tfpws_nscales=4)
    np.testing.assert_allclose(got, stack(rows.copy(), method, **kw), atol=1e-6)
    assert np.abs(got - rows.mean(axis=0)).max() > 0.01
