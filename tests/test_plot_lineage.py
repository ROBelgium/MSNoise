"""msnoise plot: one lineage is used, several give a menu (terminal) or an error."""
import types

import pytest


@pytest.fixture
def results(monkeypatch):
    from msnoise import results
    L = {"mwcs_dtt_dvv": [["preprocess_1", "cc_1", "filter_1", "stack_1", "refstack_1",
                           "mwcs_1", "mwcs_dtt_1", "mwcs_dtt_dvv_1"]],
         "stretching_dvv": [["preprocess_1", "cc_1", "filter_1", "stack_1", "refstack_1",
                             "stretching_1", "stretching_dvv_1"],
                            ["preprocess_1", "cc_1", "filter_2", "stack_1", "refstack_1",
                             "stretching_1", "stretching_dvv_1"]]}
    monkeypatch.setattr(results.MSNoiseResult, "list", classmethod(
        lambda cls, db, cat: [types.SimpleNamespace(lineage_names=n) for n in L.get(cat, [])]))
    import msnoise.plots as P
    monkeypatch.setattr(P, "lineage_label", lambda db, names: " ".join(names[2:]))
    return ["mwcs_dtt_dvv", "stretching_dvv"]


def test_by_names_number_and_path(results):
    from msnoise.plots import resolve_lineage
    r = resolve_lineage(None, results, "filter_2,stretching_1")
    assert r.lineage_names[2] == "filter_2"
    assert resolve_lineage(None, results, "1").lineage_names[-1] == "mwcs_dtt_dvv_1"
    path = "preprocess_1/cc_1/filter_1/stack_1/refstack_1/stretching_1/stretching_dvv_1"
    assert "/".join(resolve_lineage(None, results, path).lineage_names) == path


def test_several_without_terminal_lists_them(results):
    from msnoise.plots import NothingToPlot, resolve_lineage
    with pytest.raises(NothingToPlot, match="3 lineages match") as e:
        resolve_lineage(None, results, interactive=False)
    assert " 3  filter_2" in str(e.value)


def test_menu(results):
    from msnoise.plots import resolve_lineage
    answers = iter(["9", "3"])
    shown = []
    r = resolve_lineage(None, results, "stretching_1", interactive=True,
                        echo=shown.append, ask=lambda q: next(answers))
    assert r.lineage_names[2] == "filter_2"
    assert any("Type one of: 2, 3" in s for s in shown)
