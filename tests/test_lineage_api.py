"""Lineage helpers of msnoise.core.workflow on the default project database."""
import pytest

from msnoise.core.workflow import (get_done_lineages_for_category,
                                   lineage_str_to_steps, update_job)


def test_lineage_str_to_steps(project):
    steps = lineage_str_to_steps(project, "preprocess_1/cc_1/filter_1", strict=True)
    assert [s.step_name for s in steps] == ["preprocess_1", "cc_1", "filter_1"]
    with pytest.raises(Exception):
        lineage_str_to_steps(project, "preprocess_1/nonexistent_99", strict=True)
    # permissive: the steps that exist
    steps = lineage_str_to_steps(project, "preprocess_1/nonexistent_99", strict=False)
    assert [s.step_name for s in steps] == ["preprocess_1"]


def test_done_lineages_for_category(project):
    sid = lineage_str_to_steps(project, "cc_1", strict=True)[0].step_id
    pair = "XX.AAA.--:XX.BBB.--"
    for day in ("2020-01-01", "2020-01-02"):          # two Done jobs, one lineage
        update_job(project, day, pair, "cc_1", "D", step_id=sid, lineage="preprocess_1/cc_1")
    update_job(project, "2020-01-03", pair, "cc_1", "T", step_id=sid,
               lineage="preprocess_1/cc_1/other")      # not Done: not listed
    assert get_done_lineages_for_category(project, "cc") == [["preprocess_1", "cc_1"]]
    assert get_done_lineages_for_category(project, "stack") == []
