"""MSNoiseProject: constructors, database access, stations and distances."""
import pytest
import yaml

from msnoise.project import MSNoiseProject

STATIONS = [
    {"net": "XX", "sta": "AAA", "X": 5.0, "Y": 50.0, "altitude": 0.0,
     "coordinates": "DEG"},
    {"net": "XX", "sta": "BBB", "X": 5.0, "Y": 51.0, "altitude": 0.0,
     "coordinates": "DEG"},
]


@pytest.fixture
def yaml_project(tmp_path):
    (tmp_path / "project.yaml").write_text(yaml.safe_dump({"stations": STATIONS}))
    return MSNoiseProject.from_project_dir(tmp_path)


def test_run_cli_command_forms(monkeypatch, tmp_path):
    """run_cli accepts one string or varargs; wrappers map to the right CLI."""
    import msnoise.project as proj_mod

    calls = []

    class R:
        returncode = 0
        stdout = "ok"
        stderr = ""

    def fake_run(cmd, **kw):
        calls.append(cmd)
        return R()

    monkeypatch.setattr(proj_mod.subprocess, "run", fake_run)
    bin_ = proj_mod._bin()

    proj_mod.run_cli(tmp_path, "utils run-workflow --until cc")
    assert calls[-1] == [bin_, "utils", "run-workflow", "--until", "cc"]
    proj_mod.run_cli(tmp_path, "info", "-j")
    assert calls[-1] == [bin_, "info", "-j"]

    p = MSNoiseProject(tmp_path)
    p.run("cc compute-cc")
    assert calls[-1] == [bin_, "cc", "compute-cc"]
    p.run_workflow("--until", "cc")
    assert calls[-1] == [bin_, "utils", "run-workflow", "--until", "cc"]
    p.run_workflow()
    assert calls[-1] == [bin_, "utils", "run-workflow"]
    p.info()
    assert calls[-1] == [bin_, "info", "-j"]
    p.info(jobs=False)
    assert calls[-1] == [bin_, "info"]
    p.config_set("cc.keep_all", "Y")
    assert calls[-1] == [bin_, "config", "set", "cc.keep_all", "Y"]
    p.config_check()
    assert calls[-1] == [bin_, "config", "check"]
    p.scan_archive(init=True)
    assert calls[-1] == [bin_, "scan-archive", "--init"]
    p.new_jobs(init=True, force=True)
    assert calls[-1] == [bin_, "new-jobs", "--init", "--force"]
    p.reset("cc", "-a")
    assert calls[-1] == [bin_, "reset", "cc", "-a"]


def test_create_init_flag_controls_scan_and_jobs(monkeypatch, tmp_path):
    """create(init=True) scans + creates jobs; init=False stops at config."""
    import msnoise.project as proj_mod

    calls = []

    class R:
        returncode = 0
        stdout = "ok"
        stderr = ""

    monkeypatch.setattr(proj_mod.subprocess, "run",
                        lambda cmd, **kw: calls.append(cmd) or R())
    # no real db.ini (subprocess faked): skip the live connection
    monkeypatch.setattr(MSNoiseProject, "from_current", classmethod(lambda c, f: c(f)))

    MSNoiseProject.create(tmp_path / "a", tmp_path, init=True, force=True)
    cmds = [c[1:] for c in calls]
    assert ["scan-archive", "--init"] in cmds
    assert ["new-jobs", "--init", "--force"] in cmds

    calls.clear()
    MSNoiseProject.create(tmp_path / "b", tmp_path, init=False)
    cmds = [c[1:] for c in calls]
    assert ["db", "init", "--tech", "1", "-y"] in cmds
    assert ["datasource", "set"] in [c[:2] for c in cmds]
    assert not any(c[:1] == ["scan-archive"] or c[:1] == ["new-jobs"] for c in cmds)

    calls.clear()
    MSNoiseProject.create(tmp_path / "c", tmp_path, init=True, force=False)
    assert ["new-jobs", "--init"] in [c[1:] for c in calls]


def test_create_refuses_existing_folder_by_default(monkeypatch, tmp_path):
    """An existing non-empty folder raises unless overwrite=True."""
    import msnoise.project as proj_mod

    class R:
        returncode = 0
        stdout = "ok"
        stderr = ""

    monkeypatch.setattr(proj_mod.subprocess, "run", lambda cmd, **kw: R())
    monkeypatch.setattr(MSNoiseProject, "from_current", classmethod(lambda c, f: c(f)))
    target = tmp_path / "p"
    MSNoiseProject.create(target, tmp_path / "sds")  # fresh: ok
    (target / "db.ini").write_text("{}")              # (subprocess is faked)
    (target / "keepme.txt").write_text("data")
    with pytest.raises(FileExistsError, match="overwrite=True"):
        MSNoiseProject.create(target, tmp_path / "sds")      # exists: refuse
    assert (target / "keepme.txt").exists()           # nothing deleted
    MSNoiseProject.create(target, tmp_path / "sds", overwrite=True)   # explicit: wipe
    assert not (target / "keepme.txt").exists()


def test_create_overwrite_guards(monkeypatch, tmp_path):
    """overwrite=True never deletes a non-project folder, the data or the cwd."""
    import msnoise.project as proj_mod

    class R:
        returncode = 0
        stdout = "ok"
        stderr = ""

    monkeypatch.setattr(proj_mod.subprocess, "run", lambda cmd, **kw: R())
    monkeypatch.setattr(MSNoiseProject, "from_current", classmethod(lambda c, f: c(f)))
    other = tmp_path / "mydata"
    other.mkdir()
    (other / "x.mseed").write_text("x")
    with pytest.raises(ValueError, match="not an MSNoise project"):
        MSNoiseProject.create(other, tmp_path / "sds", overwrite=True)
    proj = tmp_path / "proj"
    (proj / "SDS").mkdir(parents=True)
    (proj / "db.ini").write_text("{}")
    with pytest.raises(ValueError, match="data archive"):
        MSNoiseProject.create(proj, proj / "SDS", overwrite=True)
    monkeypatch.chdir(proj)
    with pytest.raises(ValueError, match="current folder"):
        MSNoiseProject.create(proj, tmp_path / "sds", overwrite=True)
    assert (other / "x.mseed").exists() and (proj / "SDS").exists()


def test_run_cli_check_raises(monkeypatch, tmp_path):
    import msnoise.project as proj_mod

    class R:
        returncode = 1
        stdout = ""
        stderr = "boom"

    monkeypatch.setattr(proj_mod.subprocess, "run", lambda cmd, **kw: R())
    with pytest.raises(RuntimeError, match="boom"):
        proj_mod.run_cli(tmp_path, "info")
    assert proj_mod.run_cli(tmp_path, "info", check=False) == "boom"


def test_constructors_need_their_files(tmp_path):
    with pytest.raises(FileNotFoundError, match="db.ini"):
        MSNoiseProject.from_current(tmp_path)
    with pytest.raises(FileNotFoundError, match="project.yaml"):
        MSNoiseProject.from_project_dir(tmp_path)
    proj = MSNoiseProject(tmp_path)
    with pytest.raises(RuntimeError, match="init_db"):
        proj.db
    with pytest.raises(FileNotFoundError):
        proj.init_db()
    with pytest.raises(FileNotFoundError):
        proj.get_stations()


def test_stations_and_distance_from_yaml(yaml_project):
    assert [s.sta for s in yaml_project.get_stations()] == ["AAA", "BBB"]
    d = yaml_project.get_distance("XX.AAA.00:XX.BBB.00")
    assert d == pytest.approx(111.2, abs=0.5)        # 1° of latitude
    with pytest.raises(KeyError, match="XX.CCC"):
        yaml_project.get_distance("XX.AAA.00:XX.CCC.00")


def test_from_current_reads_the_database(project, tmp_path):
    proj = MSNoiseProject.from_current(tmp_path)
    assert proj.db is not None
    assert {s.sta for s in proj.get_stations()} == {"AAA", "BBB"}
    assert proj.get_distance("XX.AAA.--:XX.BBB.--") > 0
    assert proj.list("mwcs") == []                  # nothing computed yet
