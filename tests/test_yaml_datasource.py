"""Project YAML export -> import keeps each station's data source."""
import yaml

from test_core_units import _make_project_db

SRC = """\
msnoise_project_version: 1
global_1:
  startdate: "2020-01-01"
  enddate: "2020-01-10"
data_sources:
  - {name: local, uri: "/data/sds", data_structure: SDS}
  - {name: remote, uri: "fdsn://http://example.org", data_structure: SDS}
stations:
  - {net: XX, sta: A, X: 1.0, Y: 2.0, data_source_id: 0}
  - {net: XX, sta: B, X: 1.5, Y: 2.5, data_source_id: 1}
"""


def _ds_of(db):
    from msnoise.msnoise_table_def import DataSource, Station
    names = {d.ref: d.name for d in db.query(DataSource)}
    return {s.sta: names[s.data_source_id] for s in db.query(Station)}


def test_roundtrip(tmp_path):
    from msnoise.core.config import create_project_from_yaml, export_project_to_yaml
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    db, tmp = _make_project_db(tmp_path / "a")
    (tmp / "p.yaml").write_text(SRC)
    create_project_from_yaml(db, str(tmp / "p.yaml"))
    assert _ds_of(db) == {"A": "local", "B": "remote"}
    export_project_to_yaml(db, str(tmp / "out.yaml"))
    doc = yaml.safe_load((tmp / "out.yaml").read_text())
    assert [s["data_source_id"] for s in doc["stations"]] == [0, 1]
    db2, tmp2 = _make_project_db(tmp_path / "b")
    create_project_from_yaml(db2, str(tmp / "out.yaml"))
    assert _ds_of(db2) == {"A": "local", "B": "remote"}
