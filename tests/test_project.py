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
