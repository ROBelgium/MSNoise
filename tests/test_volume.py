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


def test_cc_memory_per_job(project):
    def cc_mem(**kw):
        e = vol.estimate(project, **kw)
        return next(s for s in e["steps"] if s["category"] == "cc")["memory"]
    _set(project, "cc.keep_all", "N")
    small, big = cc_mem(n_stations=5), cc_mem(n_stations=200)
    assert vol._BASE_MEM < small < big
    # data ~ N, per-pair accumulators ~ N^2
    assert (big - vol._BASE_MEM) > 40 * (small - vol._BASE_MEM)
    _set(project, "cc.keep_all", "Y")
    assert cc_mem(n_stations=200) > big
    # top-level memory stays the dv/v aggregation (config check global.memory)
    e = vol.estimate(project, n_stations=200)
    assert e["memory"] == max(s["memory"] for s in e["steps"] if s["category"].endswith("_dvv"))


def test_preflight_memory_warning(project):
    from msnoise.core.hpc import _mem_bytes, preflight
    assert _mem_bytes("2gb") == 2 * 2 ** 30 and _mem_bytes("500MB") == 500 * 2 ** 20
    assert _mem_bytes("lots") is None
    w, _ = preflight(project, [], {"cc": 1}, 1, mem="1mb")
    assert any(s.startswith("cc: about") for s in w)
    w, _ = preflight(project, [], {"cc": 1}, 1, mem="1mb", mem_per={"cc": "500gb"})
    assert not any(s.startswith("cc: about") for s in w)


def test_days_counts_only_days_with_data(project):
    """Two short bursts far apart: days with data, not the whole span."""
    import datetime
    from msnoise.msnoise_table_def import declare_tables
    DA = declare_tables().DataAvailability
    _set(project, "global.startdate", "2020-01-01")
    _set(project, "global.enddate", "2021-12-31")
    for t0, n in ((datetime.datetime(2020, 3, 1), 5), (datetime.datetime(2021, 6, 1), 3)):
        for i in range(n):
            s = t0 + datetime.timedelta(days=i)
            project.add(DA(net="XX", sta="A", loc="", chan="HHZ", path="p", file=f"f{s:%j%Y}",
                           starttime=s, endtime=s + datetime.timedelta(hours=23, minutes=59),
                           data_duration=86340.0, gaps_duration=0.0, samplerate=100.0, flag="N"))
    # one multi-day file, partly outside the period
    project.add(DA(net="XX", sta="B", loc="", chan="HHZ", path="p", file="long",
                   starttime=datetime.datetime(2021, 12, 30), endtime=datetime.datetime(2022, 1, 3),
                   data_duration=1.0, gaps_duration=0.0, samplerate=100.0, flag="N"))
    project.commit()
    assert vol.estimate(project)["days"] == 5 + 3 + 2
