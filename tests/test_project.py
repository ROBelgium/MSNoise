"""MSNoiseProject: constructors, database access, stations and distances."""
from pathlib import Path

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
    assert calls[-1] == [*bin_, "utils", "run-workflow", "--until", "cc"]
    proj_mod.run_cli(tmp_path, "info", "-j")
    assert calls[-1] == [*bin_, "info", "-j"]

    p = MSNoiseProject(tmp_path)
    p.run("cc compute-cc")
    assert calls[-1] == [*bin_, "cc", "compute-cc"]
    p.run_workflow("--until", "cc")
    assert calls[-1] == [*bin_, "utils", "run-workflow", "--until", "cc"]
    p.run_workflow()
    assert calls[-1] == [*bin_, "utils", "run-workflow"]
    p.info()
    assert calls[-1] == [*bin_, "info", "-j"]
    p.info(jobs=False)
    assert calls[-1] == [*bin_, "info"]
    p.config_set("cc.keep_all", "Y")
    assert calls[-1] == [*bin_, "config", "set", "cc.keep_all", "Y"]
    p.config_check()
    assert calls[-1] == [*bin_, "config", "check"]
    p.scan_archive(init=True)
    assert calls[-1] == [*bin_, "scan-archive", "--init"]
    p.new_jobs(init=True, force=True)
    assert calls[-1] == [*bin_, "new-jobs", "--init", "--force"]
    p.reset("cc", "-a")
    assert calls[-1] == [*bin_, "reset", "cc", "-a"]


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
    monkeypatch.setattr(MSNoiseProject, "_source_kinds", lambda self: (True, False))

    MSNoiseProject.create(tmp_path / "a", tmp_path, init=True, force=True)
    cmds = [c[3:] for c in calls]
    assert ["scan-archive", "--init"] in cmds
    assert ["new-jobs", "--init", "--force"] in cmds

    calls.clear()
    MSNoiseProject.create(tmp_path / "b", tmp_path, init=False)
    cmds = [c[3:] for c in calls]
    assert ["db", "init", "--tech", "1", "-y"] in cmds
    assert ["datasource", "set"] in [c[:2] for c in cmds]
    assert not any(c[:1] == ["scan-archive"] or c[:1] == ["new-jobs"] for c in cmds)

    calls.clear()
    MSNoiseProject.create(tmp_path / "c", tmp_path, init=True, force=False)
    assert ["new-jobs", "--init"] in [c[3:] for c in calls]


def _real_project(folder, data):
    """A real (empty) SQLite project, created without a workflow run."""
    return MSNoiseProject.create(folder, data, init=False)


def test_create_overwrite_deletes_only_msnoise_files(tmp_path):
    data = tmp_path / "sds"
    data.mkdir()
    target = tmp_path / "p"
    target.mkdir()
    (target / "notes.txt").write_text("mine")         # a folder with the user's files
    _real_project(target, data).close()
    (target / "OUTPUT" / "x").mkdir(parents=True)
    (target / "logs").mkdir()
    (target / "logs" / "a.log").write_text("log")
    with pytest.raises(FileExistsError, match="overwrite=True"):
        _real_project(target, data)
    assert (target / "OUTPUT" / "x").exists()
    MSNoiseProject.create(target, data, init=False, overwrite=True).close()
    assert (target / "notes.txt").read_text() == "mine"  # never touched
    assert not (target / "OUTPUT").exists() and not (target / "logs").exists()
    assert (target / "db.ini").exists()


def test_create_overwrite_refusals(tmp_path):
    from msnoise.core.db import create_database_inifile
    from msnoise.project import _clear_project
    data = tmp_path / "sds"
    data.mkdir()
    a = tmp_path / "a"                      # output folder = the project folder
    pa = _real_project(a, data)
    pa.config_set("global.output_folder", ".")
    pa.close()
    with pytest.raises(ValueError, match="outside"):
        _clear_project(a.resolve(), data)
    b = tmp_path / "b"                      # output folder holding the data
    (b / "OUTPUT" / "sds").mkdir(parents=True)
    _real_project(b, b / "OUTPUT" / "sds").close()
    with pytest.raises(ValueError, match="contains"):
        MSNoiseProject.create(b, b / "OUTPUT" / "sds", init=False, overwrite=True)
    assert (b / "OUTPUT" / "sds").exists() and (b / "db.ini").exists()
    c = tmp_path / "c"                      # database server
    c.mkdir()
    create_database_inifile(3, "h:5099", "x", "u", "pw", "", path=str(c / "db.ini"))
    with pytest.raises(ValueError, match="server"):
        _clear_project(c.resolve(), data)
    assert (c / "db.ini").exists()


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


def test_create_from_yaml_wiring(monkeypatch, tmp_path):
    """from_yaml: db init --from-yaml (absolute), data optional, data -> source 1."""
    import msnoise.project as proj_mod
    calls = []

    class R:
        returncode = 0
        stdout = "ok"
        stderr = ""

    monkeypatch.setattr(proj_mod.subprocess, "run", lambda cmd, **kw: calls.append(cmd) or R())
    monkeypatch.setattr(MSNoiseProject, "from_current", classmethod(lambda c, f: c(f)))
    monkeypatch.setattr(MSNoiseProject, "_source_kinds", lambda self: (False, True))
    monkeypatch.setattr(MSNoiseProject, "_period", lambda self: ("2020-01-01", "2020-01-03"))
    monkeypatch.chdir(tmp_path)
    (tmp_path / "p.yaml").write_text("msnoise_project_version: 1\n")
    MSNoiseProject.create(tmp_path / "a", from_yaml="p.yaml")
    cmds = [c[3:] for c in calls]
    assert ["db", "init", "--tech", "1", "-y", "--from-yaml", str(tmp_path / "p.yaml")] in cmds
    assert not any(c[:1] == ["datasource"] for c in cmds)
    assert ["utils", "create-jobs", "preprocess", "--date-range",
            "2020-01-01", "2020-01-03"] in cmds                      # remote source
    assert not any(c[:1] == ["scan-archive"] for c in cmds)
    calls.clear()
    MSNoiseProject.create(tmp_path / "b", "sds", from_yaml="p.yaml")
    assert ["datasource", "set", "1", "--uri", str(tmp_path / "sds"),
            "--structure", "SDS"] in [c[3:] for c in calls]
    with pytest.raises(ValueError, match="from_yaml"):
        MSNoiseProject.create(tmp_path / "c")


@pytest.mark.slow
def test_create_from_yaml_real(tmp_path):
    """A project YAML with its data source and stations: create + workflow."""
    import sys
    sys.path.insert(0, str(Path(__file__).parent))
    from test_cc_short_window import _sds
    _sds(tmp_path / "sds")
    (tmp_path / "p.yaml").write_text(f"""msnoise_project_version: 1
global_1:
  startdate: "2025-01-01"
  enddate: "2025-01-01"
preprocess_1:
  after: global_1
cc_1:
  after: preprocess_1
  components_to_compute: ZZ
filter_1:
  after: cc_1
  AC: "N"
data_sources:
  - {{name: local, uri: "{(tmp_path / 'sds').as_posix()}", data_structure: SDS}}
stations:
""" + "".join(f"  - {{net: SY, sta: S{i}, X: {6 + 0.01 * i}, Y: 50.5}}\n" for i in range(3)))
    p = MSNoiseProject.create(tmp_path / "proj", from_yaml=tmp_path / "p.yaml")
    assert "preprocess" in p.info()
    p.run_workflow("--until", "cc")
    assert "Failed: 0" in p.info()
