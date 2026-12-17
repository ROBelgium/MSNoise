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


def test_station_file_next_to_the_project_file(tmp_path, monkeypatch):
    # station_endpoint: a relative StationXML path is read next to the YAML,
    # not in the project folder (MRP entries ship corrected metadata)
    from obspy import UTCDateTime
    from obspy.core.inventory import Channel, Inventory, Network, Station
    from msnoise.core.config import create_project_from_yaml
    from msnoise.msnoise_table_def import Station as DbStation
    (tmp_path / "proj").mkdir()
    paper = tmp_path / "paper"
    paper.mkdir()
    t0 = UTCDateTime(2020, 1, 1)
    ch = Channel("HHN", "10", -37.5, 177.2, 0, 0, azimuth=23.5, dip=0, start_date=t0)
    Inventory([Network("NZ", stations=[Station("WIZ", -37.5, 177.2, 0, channels=[ch],
                                                start_date=t0)])],
              source="test").write(str(paper / "wiz.xml"), format="STATIONXML")
    (paper / "p.yaml").write_text('msnoise_project_version: 1\nglobal_1:\n'
                                  '  startdate: "2020-01-01"\n  enddate: "2020-01-10"\n'
                                  'stations:\n  station_endpoint: wiz.xml\n')
    db, _ = _make_project_db(tmp_path / "proj")
    monkeypatch.chdir(tmp_path / "proj")    # the responses are saved here
    create_project_from_yaml(db, str(paper / "p.yaml"))
    assert [(s.net, s.sta) for s in db.query(DbStation)] == [("NZ", "WIZ")]
