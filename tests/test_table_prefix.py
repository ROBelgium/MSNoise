"""Table prefix: several projects in one database (db.ini prefix)."""
import os

import pytest
from sqlalchemy import inspect


@pytest.fixture
def reset_prefix():
    yield
    from msnoise.msnoise_table_def import set_table_prefix
    set_table_prefix("")


def _project(root, name, shared_db):
    from msnoise.s00_installer import main
    d = root / name
    d.mkdir()
    os.chdir(d)
    assert main(tech=1, filename=str(shared_db), prefix=name) == 0
    return d


def test_two_prefixed_projects_share_one_database(tmp_path, monkeypatch,
                                                  reset_prefix):
    from msnoise.core.db import connect
    from msnoise.core.stations import get_stations, update_station
    monkeypatch.chdir(tmp_path)
    shared = tmp_path / "shared.sqlite"
    a = _project(tmp_path, "aa", shared)
    b = _project(tmp_path, "bb", shared)

    names = set(inspect(connect().get_bind()).get_table_names())
    assert {"aa_jobs", "bb_jobs", "aa_stations", "bb_config"} <= names
    assert not names & {"jobs", "stations", "config"}

    os.chdir(a)
    db = connect()
    update_station(db, "XX", "AAA", 5.0, 50.0, 0.0)
    assert [s.sta for s in get_stations(db)] == ["AAA"]
    db.close()

    os.chdir(b)
    db = connect()
    assert list(get_stations(db)) == []          # other project, other tables
    db.close()


def test_connect_without_prefix_uses_plain_names(project):
    from msnoise.msnoise_table_def import Job
    assert Job.__table__.name == "jobs"
