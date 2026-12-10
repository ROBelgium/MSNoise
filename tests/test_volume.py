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
