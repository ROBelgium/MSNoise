"""A pair type switched off in the filter (CC/SC/AC = N): its jobs end Done,
not stuck In progress."""
import datetime

import pytest

LINEAGES = {
    "s05_compute_mwcs": ("mwcs", "preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1"),
    "s06_compute_mwcs_dtt": ("mwcs_dtt", "preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1/mwcs_dtt_1"),
    "s08_compute_wct": ("wavelet", "preprocess_1/cc_1/filter_1/stack_1/refstack_1/wavelet_1"),
    "s09_compute_wct_dtt": ("wavelet_dtt", "preprocess_1/cc_1/filter_1/stack_1/refstack_1/wavelet_1/wavelet_dtt_1"),
    "s10_stretching": ("stretching", "preprocess_1/cc_1/filter_1/stack_1/refstack_1/stretching_1"),
}


@pytest.mark.parametrize("module", sorted(LINEAGES))
def test_disabled_pair_type_jobs_done(project, module):
    import importlib
    from msnoise.core.config import set_config_value
    from msnoise.core.workflow import _get_or_create_lineage_id
    from msnoise.msnoise_table_def import Job, WorkflowStep
    worker = importlib.import_module(f"msnoise.{module}")
    category, lineage = LINEAGES[module]
    db = project
    step = db.query(WorkflowStep).filter_by(category=category).first()
    if step is None:
        pytest.skip(f"no {category} step in the test project")
    set_config_value(db, "filter", 1, "CC", "N")
    lid = _get_or_create_lineage_id(db, lineage)
    now = datetime.datetime.now()
    for d in ("2020-01-01", "2020-01-02"):
        db.add(Job(day=d, pair="XX.AAA.--:XX.BBB.--", jobtype=step.step_name,
                   flag="T", step_id=step.step_id, priority=0, lastmod=now,
                   lineage_id=lid))
    db.commit()
    worker.main()
    db.expire_all()
    flags = {f for (f,) in db.query(Job.flag).filter_by(step_id=step.step_id)}
    assert flags == {"D"}


def test_pair_components():
    from types import SimpleNamespace as NS
    from msnoise.core.rotation import pair_components

    def params(CC, SC, AC):
        return NS(filter=NS(CC=CC, SC=SC, AC=AC),
                  cc=NS(components_to_compute=["ZZ", "ZE"],
                        components_to_compute_single_station=["ZZ", "EE", "ZE"],
                        rotation_components="RR,TT"))
    assert pair_components(params(True, True, True), "A", "B") == ["ZZ", "ZE", "RR", "TT"]
    assert pair_components(params(False, True, True), "A", "B") == []
    assert pair_components(params(True, False, True), "A", "A") == ["ZZ", "EE", "RR", "TT"]
    assert pair_components(params(True, True, False), "A", "A") == ["ZE"]
    assert pair_components(params(True, False, False), "A", "A") == []
