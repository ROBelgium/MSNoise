"""Moving stacks: the stack worker on daily CCFs written by hand."""
import datetime
import glob

import numpy as np


def test_stack_every_component_of_a_pair(project):
    """Each component of a pair is stacked (the second one failed when the
    padded days were deleted inside the component loop)."""
    from types import SimpleNamespace as NS
    from msnoise.core.config import get_params, set_config_value
    from msnoise.core.io import xr_save_ccf_daily
    from msnoise.core.workflow import _get_or_create_lineage_id, get_t_axis
    from msnoise.msnoise_table_def import Job, WorkflowStep
    from msnoise.s04_stack_mov import main
    db = project
    set_config_value(db, "cc", 1, "components_to_compute", "ZZ,ZE")
    set_config_value(db, "cc", 1, "keep_all", "N")
    set_config_value(db, "stack", 1, "mov_stack", "(('2D','1D'))")
    root = get_params(db).global_.output_folder
    taxis = get_t_axis(NS(cc=NS(maxlag=120.0, cc_sampling_rate=20.0)))
    s1, s2 = "XX.AAA.--", "XX.BBB.--"
    rng = np.random.default_rng(0)
    for comp in ("ZZ", "ZE"):
        for d in ("2020-01-01", "2020-01-02", "2020-01-03"):
            xr_save_ccf_daily(root, ["preprocess_1", "cc_1"], "filter_1", s1, s2,
                              comp, d, taxis, rng.standard_normal(taxis.size))
    step = db.query(WorkflowStep).filter_by(step_name="stack_1").one()
    lid = _get_or_create_lineage_id(db, "preprocess_1/cc_1/filter_1/stack_1")
    for d in ("2020-01-02", "2020-01-03"):
        db.add(Job(day=d, pair=f"{s1}:{s2}", jobtype="stack_1", step_id=step.step_id,
                   lineage_id=lid, flag="T", priority=0,
                   lastmod=datetime.datetime.now()))
    db.commit()
    main("mov")
    db.expire_all()
    assert {j.flag for j in db.query(Job).filter_by(step_id=step.step_id)} == {"D"}
    for comp in ("ZZ", "ZE"):
        assert glob.glob(f"{root}/**/stack_1/_output/2D_1D/{comp}/{s1}_{s2}.nc",
                         recursive=True), comp
