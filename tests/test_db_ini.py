"""db.ini: JSON format, legacy pickle read without code execution."""
import os
import pickle
import sys

import pytest

from msnoise.core.db import create_database_inifile, read_db_inifile


def test_json_roundtrip(tmp_path):
    p = tmp_path / "db.ini"
    create_database_inifile(2, "h:3306", "db", "u", "p@ss:w/rd", "pre", path=str(p))
    assert p.read_bytes().lstrip().startswith(b"{")
    if sys.platform != "win32":
        assert (os.stat(p).st_mode & 0o077) == 0
    ini = read_db_inifile(str(p))
    assert tuple(ini) == (2, "h:3306", "db", "u", "p@ss:w/rd", "pre")


@pytest.mark.parametrize("vals", [
    [1, "msnoise.sqlite", None, None, None, "x"],
    [1, "msnoise.sqlite", None, None, None],          # 1.x, no prefix
])
def test_legacy_pickle(tmp_path, vals):
    p = tmp_path / "db.ini"
    p.write_bytes(pickle.dumps(vals, protocol=2))
    ini = read_db_inifile(str(p))
    assert ini.tech == 1 and ini.hostname == "msnoise.sqlite"
    assert ini.prefix == (vals[5] if len(vals) == 6 else "")


class _Evil:
    def __reduce__(self):
        return (os.system, ("echo pwned",))


def test_legacy_pickle_refuses_code(tmp_path):
    p = tmp_path / "db.ini"
    p.write_bytes(pickle.dumps([_Evil(), "a", "b", "c", "d", "e"], protocol=2))
    with pytest.raises(ValueError, match="refused"):
        read_db_inifile(str(p))


def test_password_from_environment(tmp_path, monkeypatch):
    p = tmp_path / "db.ini"
    create_database_inifile(3, "h:5099", "db", "u", "", "", path=str(p))
    monkeypatch.delenv("MSNOISE_DB_PASSWORD", raising=False)
    assert read_db_inifile(str(p)).password is None
    monkeypatch.setenv("MSNOISE_DB_PASSWORD", "s3cret")
    assert read_db_inifile(str(p)).password == "s3cret"
    create_database_inifile(3, "h:5099", "db", "u", "file", "", path=str(p))
    assert read_db_inifile(str(p)).password == "file"     # the file wins
