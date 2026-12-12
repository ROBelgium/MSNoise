"""Database URL from db.ini: special characters in the password stay in it."""
import collections

import pytest


def test_password_with_at_sign(monkeypatch):
    pytest.importorskip("pymysql")
    from msnoise.core import db
    Ini = collections.namedtuple("Ini", "tech hostname database username password prefix")
    monkeypatch.setattr(db, "read_db_inifile",
                        lambda inifile=None: Ini(2, "dbhost:3307", "msn", "u", "p@ss:w/d", ""))
    url = db.get_engine().url
    assert (url.host, url.port, url.password, url.database) == ("dbhost", 3307, "p@ss:w/d", "msn")
