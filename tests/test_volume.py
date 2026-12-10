"""Volume / database estimates and disk checks (msnoise.core.volume)."""
from msnoise.core import volume as vol


def _set(db, key, value):
    from msnoise.core.config import parse_config_key, set_config_value
    cat, n, name = parse_config_key(key)
    set_config_value(db, cat, n, name, value)


def test_estimate_scales_with_days_and_keep_all(project):
    _set(project, "global.startdate", "2020-01-01")
    _set(project, "global.enddate", "2020-01-10")
    a = vol.estimate(project)
    assert a["days"] == 10 and a["bytes"] > 0 and a["rows"] > 0
    cc = next(s for s in a["steps"] if s["category"] == "cc")
    _set(project, "cc.keep_all", "N")
    _set(project, "global.enddate", "2020-01-19")
    b = vol.estimate(project)
    cc2 = next(s for s in b["steps"] if s["category"] == "cc")
    assert b["days"] == 19 and cc2["rows"] == 19 * cc["rows"] // 10


def test_disk_warning_and_network_db(project, monkeypatch):
    from msnoise.core.checks import check_project
    _set(project, "global.startdate", "2020-01-01")
    _set(project, "global.enddate", "2020-12-31")
    real = vol.disk_status
    monkeypatch.setattr(vol, "disk_status", lambda p: dict(real(p), free=10**18, network=False))
    codes = {i.code for i in check_project(project, disk=True)}
    monkeypatch.setattr(vol, "disk_status", lambda p: dict(real(p), free=1000, fstype="nfs4", network=True))
    codes2 = {i.code for i in check_project(project, disk=True)}
    assert "global.disk" in codes2 and "global.disk" not in codes
    assert ("global.db_network" in codes2) == (vol.db_path(project) is not None)
    assert "global.disk" not in {i.code for i in check_project(project)}   # live checks: skipped


def test_human():
    assert vol.human(999) == "999 B" and vol.human(1.5e9) == "1.5 GB"


def test_wct_fused_writes_no_wct_file(project):
    _set(project, "global.startdate", "2020-01-01")
    _set(project, "global.enddate", "2020-01-10")
    wct = lambda e: sum(s["bytes"] for s in e["steps"] if s["category"] == "wavelet")  # noqa: E731
    assert wct(vol.estimate(project)) == 0              # fused (default)
    _set(project, "wavelet.wct_compute_dtt", "N")
    assert wct(vol.estimate(project)) > 0


from types import SimpleNamespace as NS  # noqa: E402


def test_cc_volume_counts_every_filter(project):
    """CC writes one set of files per filter, but its lineage paths
    (preprocess_1/cc_1) carry no filter: a second filter leaves the CC
    estimate unchanged (stack doubles)."""
    from msnoise.core.config import create_config_set
    from msnoise.core.workflow import (create_workflow_steps_from_config_sets,
                                       create_workflow_links_from_steps)
    _set(project, "global.startdate", "2020-01-01")
    _set(project, "global.enddate", "2020-01-10")
    a = vol.estimate(project)
    create_config_set(project, "filter")
    create_workflow_steps_from_config_sets(project)
    create_workflow_links_from_steps(project)
    b = vol.estimate(project)
    by = lambda e, c: sum(s["bytes"] for s in e["steps"] if s["category"] == c)  # noqa: E731
    assert by(b, "stack") > 1.9 * by(a, "stack")          # sanity: filter wired
    assert by(b, "cc") > 1.9 * by(a, "cc"), (by(a, "cc"), by(b, "cc"))


def test_n_pairs_utm_uses_hypot():
    """UTM coordinates are metres (as select_pairs): 1 km apart, max 5 km."""
    stas = [("XX.A.--", 600000.0, 5600000.0, "UTM"), ("XX.B.--", 601000.0, 5600000.0, "UTM")]
    cc = NS(max_distance=5.0, min_distance=0, virtual_sources="")
    assert vol._n_pairs(stas, cc) == 1


def test_n_pairs_matches_select_pairs_deg(project):
    """Sanity (DEG): estimate == jobs selection for the two default stations."""
    from msnoise.s02_new_jobs import select_pairs
    cc = NS(max_distance=50.0, min_distance=0, virtual_sources="")
    stas = vol._stations(project)
    pairs = [f"{stas[0][0]}:{stas[1][0]}"]
    assert vol._n_pairs(stas, cc) == len(select_pairs(project, pairs, cc))
