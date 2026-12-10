"""Workflow wiring, job cascade, rolling-reference rows, moving stacks."""


def _set(db, key, value):
    from msnoise.core.config import parse_config_key, set_config_value
    cat, n, name = parse_config_key(key)
    set_config_value(db, cat, n, name, value)


def _links(db):
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep
    name = {s.step_id: s.step_name for s in db.query(WorkflowStep).all()}
    return {(name[l.from_step_id], name[l.to_step_id])
            for l in db.query(WorkflowLink).all()}


def test_wiring_does_not_restore_removed_links(project):
    from msnoise.core.config import create_config_set
    from msnoise.core.workflow import wire_new_config_sets
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep
    ids = {s.step_name: s.step_id for s in project.query(WorkflowStep).all()}
    project.query(WorkflowLink).filter_by(from_step_id=ids["mwcs_1"],
                                          to_step_id=ids["mwcs_dtt_1"]).delete()
    project.commit()
    create_config_set(project, "filter")
    n_steps, n_links = wire_new_config_sets(project)
    assert n_steps == 1 and n_links > 0
    links = _links(project)
    assert ("mwcs_1", "mwcs_dtt_1") not in links
    assert ("cc_1", "filter_2") in links and ("filter_2", "stack_1") in links
    # nothing new: no-op
    assert wire_new_config_sets(project) == (0, 0)


def test_cascade_delete_removes_downstream_jobs(project):
    from msnoise.core.config import create_config_set, delete_config_set
    from msnoise.core.workflow import (wire_new_config_sets,
                                       _get_or_create_lineage_id)
    from msnoise.msnoise_table_def import Job, WorkflowStep
    create_config_set(project, "filter")
    wire_new_config_sets(project)
    stack = project.query(WorkflowStep).filter_by(step_name="stack_1").one()
    for f in ("filter_1", "filter_2"):
        lid = _get_or_create_lineage_id(
            project, f"preprocess_1/cc_1/{f}/stack_1")
        project.add(Job(day="2020-01-01", pair="A:B", jobtype="stack_1",
                        step_id=stack.step_id, priority=0, flag="D",
                        lineage_id=lid))
    project.commit()
    delete_config_set(project, "filter", 2, cascade=True)
    left = project.query(Job).filter_by(step_id=stack.step_id).all()
    assert len(left) == 1


def test_drop_rows_without_rolling_ref():
    """The first windows of a series have no rolling reference: dropped, not NaN."""
    import numpy as np
    import pandas as pd
    import xarray as xr
    from msnoise.core.workflow import compute_rolling_ref, drop_rows_without_ref
    t = pd.date_range("2020-01-01", periods=6, freq="D")
    data = xr.DataArray(np.random.rand(6, 11), dims=("times", "taxis"),
                        coords={"times": t})
    ref = compute_rolling_ref(data, -5, -2)
    d2, r2 = drop_rows_without_ref(data, ref)
    assert d2.sizes["times"] == 4 and r2.shape[0] == 4
    assert np.isfinite(r2).all()


def test_single_pair_mov_stack_span(project):
    from msnoise.msnoise_table_def import Config, WorkflowStep
    from msnoise.s02_new_jobs import _mov_stack_days
    row = project.query(Config).filter_by(category="stack", name="mov_stack").first()
    row.value = "('10D','1D')"              # a single pair (accepted by config set)
    project.commit()
    step = project.query(WorkflowStep).filter_by(step_name="stack_1").one()
    assert _mov_stack_days(project, step) == 10   # was 1


def test_filter_allows_pair_types(project):
    """REF/stack jobs only for the pair types a filter computes."""
    from msnoise.s02_new_jobs import _filter_allows_pair
    _set(project, "filter.CC", "N")
    _set(project, "filter.AC", "Y")
    names = ["preprocess_1", "cc_1", "filter_1", "refstack_1"]
    assert not _filter_allows_pair(project, {}, names, is_auto=False)
    assert _filter_allows_pair(project, {}, names, is_auto=True)
    assert _filter_allows_pair(project, {}, ["preprocess_1", "cc_1"], is_auto=False)


def test_preprocess_propagation_survives_concurrent_insert(project, monkeypatch):
    """Another worker inserting the same CC job between our check and commit
    (unique key) must not fail the batch: the upserts are redone."""
    from sqlalchemy.exc import IntegrityError
    from msnoise.core import workflow as wf
    calls = {"n": 0}
    real_commit = project.commit

    def flaky_commit():
        calls["n"] += 1
        if calls["n"] == 1:
            raise IntegrityError("INSERT", {}, Exception("UNIQUE constraint failed"))
        return real_commit()
    monkeypatch.setattr(project, "commit", flaky_commit)
    monkeypatch.setattr(wf.time, "sleep", lambda s: None)
    import msnoise.s02_new_jobs as nj
    from msnoise.msnoise_table_def import WorkflowStep
    cc_id = project.query(WorkflowStep).filter_by(step_name="cc_1").first().step_id
    monkeypatch.setattr(nj, "create_cc_jobs_from_preprocess",
                        lambda session, days=None: (
                            [dict(day="2020-01-01", pair="AA.S1.--:AA.S2.--",
                                  jobtype="cc_1", flag="T", step_id=cc_id,
                                  lineage="preprocess_1/cc_1")], 1))
    wf.propagate_downstream(project, {"step": type("S", (), {"category": "preprocess"})(),
                                      "days": ["2020-01-01"]})
    assert calls["n"] >= 2


def test_cc_chunks_are_station_tiles(project):
    """chunk_size on CC claims the pairs of two station blocks, not
    consecutive pairs (which need most of the array)."""
    from msnoise.core import workflow as wf
    from msnoise.msnoise_table_def import Job, WorkflowStep
    step = project.query(WorkflowStep).filter_by(step_name="cc_1").first()
    lin = wf._get_or_create_lineage_id(project, "preprocess_1/cc_1")
    stas = [f"XX.S{i:02d}.--" for i in range(16)]
    pairs = [f"{a}:{b}" for k, a in enumerate(stas) for b in stas[k + 1:]]
    project.query(Job).delete()
    for p in pairs:
        project.add(Job(day="2020-01-01", pair=p, jobtype="cc_1", flag="T",
                        step_id=step.step_id, lineage_id=lin, priority=0))
    project.commit()
    seen = set()
    while True:
        jobs, _ = wf.get_next_job_for_step(project, step_category="cc",
                                           group_by="day_lineage", chunk_size=16)
        if not jobs:
            break
        used = {s for j in jobs for s in j.pair.split(":")}
        assert len(used) <= 8          # two blocks of 4 of the 16 stations
        seen |= {j.pair for j in jobs}
    assert seen == set(pairs)


def test_tile_layout_stack_claims_a_tile(project):
    """cc.output_layout = tile: a stack claim takes every pair of one tile
    (all their days) and claimed_batches yields them pair by pair."""
    from msnoise.core import workflow as wf
    from msnoise.core.config import update_config
    from msnoise.core.io import pair_tile
    from msnoise.msnoise_table_def import Job, WorkflowStep
    update_config(project, "output_layout", "tile", category="cc", set_number=1)
    update_config(project, "tile_blocks", "3", category="cc", set_number=1)
    wf._TILE_LAYOUT_CACHE.clear()
    step = project.query(WorkflowStep).filter_by(step_name="stack_1").first()
    lin = wf._get_or_create_lineage_id(project, "preprocess_1/cc_1/filter_1/stack_1")
    stas = [f"XX.S{i:02d}.--" for i in range(8)]
    pairs = [f"{a}:{b}" for k, a in enumerate(stas) for b in stas[k + 1:]]
    project.query(Job).delete()
    for p in pairs:
        for d in ("2020-01-01", "2020-01-02"):
            project.add(Job(day=d, pair=p, jobtype="stack_1", flag="T",
                            step_id=step.step_id, lineage_id=lin, priority=0))
    project.commit()
    jobs, _ = wf.get_next_job_for_step(project, step_category="stack",
                                       group_by="pair_lineage")
    tiles = {pair_tile(j.pair, 3) for j in jobs}
    want = [p for p in pairs if pair_tile(p, 3) in tiles]
    assert len(tiles) == 1 and {j.pair for j in jobs} == set(want)
    assert len(jobs) == 2 * len(want)
    update_config(project, "output_layout", "pair", category="cc", set_number=1)
    wf._TILE_LAYOUT_CACHE.clear()


def test_preprocess_chunk_size_limits_stations(project):
    from msnoise.core import workflow as wf
    from msnoise.msnoise_table_def import Job, WorkflowStep
    step = project.query(WorkflowStep).filter_by(step_name="preprocess_1").first()
    lin = wf._get_or_create_lineage_id(project, "preprocess_1")
    project.query(Job).delete()
    for i in range(7):
        project.add(Job(day="2020-01-01", pair=f"XX.S{i:02d}.--", jobtype="preprocess_1",
                        flag="T", step_id=step.step_id, lineage_id=lin, priority=0))
    project.commit()
    sizes = []
    while True:
        jobs, _ = wf.get_next_job_for_step(project, step_category="preprocess",
                                           group_by="day_lineage", chunk_size=3)
        if not jobs:
            break
        sizes.append(len(jobs))
    assert sizes == [3, 3, 1]
