"""Database connection and logging.

``db.ini`` (written by ``msnoise db init``) holds the database technology
(SQLite, MySQL/MariaDB, PostgreSQL), the connection details and the table
prefix. :func:`connect` returns a SQLAlchemy session; workers open their own
session per process. :func:`get_logger` returns the ``msnoise`` logger used by
every command.

SQLite is fine for one worker; use MySQL/MariaDB or PostgreSQL (MSNoiseDB)
for ``-t N`` parallel processing.
"""

__all__ = [
    "connect",
    "create_database_inifile",
    "engine_from",
    "get_engine",
    "get_logger",
    "read_db_inifile",
]

import collections
import io
import json
import os
import pickle

import logging

from .. import DBConfigNotFoundError

def get_logger(name, loglevel=None, with_pid=False):
    """Return the logger *name* (standard :mod:`logging`, under ``msnoise``).

    The handler and the level are set once per process
    (:func:`msnoise.core.log.setup`). *loglevel* configures the process only
    if nothing did before, or when *with_pid* is set: *with_pid* marks the
    entry point of a command (``name == "msnoise"``, tag ``main``) or of a
    worker (tag ``<step> <pid>``), which own the level of their process.
    Helpers pass no level and never change it.
    """
    from .log import is_configured, set_tag, setup
    if not name.startswith("msnoise"):
        name = "msnoise." + name
    if loglevel is not None and (with_pid or not is_configured()):
        setup(loglevel)
    elif not is_configured():
        setup("INFO")
    if with_pid:
        if name == "msnoise":
            set_tag("main")
        else:
            set_tag(f"{name.split('.')[-1]} {os.getpid()}")
    return logging.getLogger(name)


def get_engine(inifile=None):
    """Returns the a SQLAlchemy Engine.

    :param inifile: The path to the db.ini file to use. Defaults to os.cwd() +
        db.ini

    :returns: An :class:`~sqlalchemy.engine.Engine` Object
    """
    dbini = read_db_inifile(inifile)
    base = os.path.dirname(os.path.abspath(inifile)) if inifile else None
    return engine_from(dbini.tech, dbini.hostname, dbini.database,
                       dbini.username, dbini.password, base_dir=base)


def engine_from(tech, hostname, database, username, password, base_dir=None,
                server_pool=True):
    """SQLAlchemy Engine from the ``db.ini`` fields.

    *hostname* is the SQLite file for ``tech=1`` (relative to *base_dir* if
    given), ``host[:port]`` otherwise; the URL is built with
    :meth:`sqlalchemy.engine.URL.create`, so special characters in the
    password are safe.
    """
    from sqlalchemy import create_engine
    from sqlalchemy.pool import NullPool
    tech = int(tech)
    if tech == 1:
        path = hostname
        if base_dir and not os.path.isabs(path):
            # relative to the project folder (db.ini), not the cwd
            path = os.path.join(base_dir, path)
        return create_engine('sqlite:///%s' % path, echo=False,
                             connect_args={'check_same_thread': False})
    if tech in (2, 3):
        from sqlalchemy.engine import URL
        host, _, port = str(hostname).partition(":")
        url = URL.create("mysql+pymysql" if tech == 2 else "postgresql+psycopg2",
                         username=username, password=password,
                         host=host, port=int(port) if port else None,
                         database=database)
        kw = {"poolclass": NullPool, "connect_args": {'connect_timeout': 15}} \
            if server_pool else {}
        return create_engine(url, echo=False, **kw)
    raise ValueError("tech value must be 1, 2 or 3")



def connect(inifile=None):
    """Establishes a connection to the database and returns a Session object.

    :param inifile: The path to the db.ini file to use. Defaults to os.cwd() +
        db.ini

    :returns: :class:`~sqlalchemy.orm.session.Session` object, needed for
        many of the other API methods.
    """
    from sqlalchemy.orm import sessionmaker
    if not inifile:
        inifile = os.path.join(os.getcwd(), 'db.ini')

    from ..msnoise_table_def import set_table_prefix
    set_table_prefix(read_db_inifile(inifile).prefix)
    engine = get_engine(inifile)
    session = sessionmaker(bind=engine)
    return session()



_INI_KEYS = ("tech", "hostname", "database", "username", "password", "prefix")


def create_database_inifile(tech, hostname, database, username, password,
                            prefix="", path=None):
    """Write ``db.ini`` (JSON, owner read/write only).

    :param tech: 1=sqlite, 2=mysql, 3=postgresql
    :param hostname: the server ``host[:port]`` (tech 2, 3) or the SQLite file
    :param database: database name
    :param username: user name
    :param password: password of *username*
    :param prefix: prefix of all tables
    :param path: file to write; default ``db.ini`` in the current folder
    """
    path = path or os.path.join(os.getcwd(), 'db.ini')
    values = dict(zip(_INI_KEYS, (int(tech), hostname, database, username,
                                  password, prefix or "")))
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_TRUNC, 0o600)
    with os.fdopen(fd, "w", encoding="utf-8") as f:
        json.dump(values, f, indent=1)


class _PlainUnpickler(pickle.Unpickler):
    """Unpickler of the legacy ``db.ini`` (a list of str/int/None).

    Any class or function reference is refused: a crafted file cannot run code.
    """

    def find_class(self, module, name):
        raise pickle.UnpicklingError(
            f"db.ini: {module}.{name} refused (legacy db.ini holds plain values only)")


def read_db_inifile(inifile=None):
    """Read ``db.ini``.

    JSON since MSNoise 2.0. A legacy (1.x) pickled file is still read, with a
    restricted unpickler that loads plain values only; ``msnoise db init``
    writes the JSON form. An empty password is taken from the environment
    variable ``MSNOISE_DB_PASSWORD`` (not stored in the file).

    :param inifile: path of ``db.ini``; default ``db.ini`` in the current folder
    :returns: ``IniFile(tech, hostname, database, username, password, prefix)``
    """
    IniFile = collections.namedtuple('IniFile', _INI_KEYS)
    if not inifile:
        inifile = os.path.join(os.getcwd(), 'db.ini')
    try:
        with open(inifile, 'rb') as f:
            raw = f.read()
    except IOError:
        raise DBConfigNotFoundError(
                "No db.ini file in this directory, please run "
                "'msnoise db init' in this folder to initialize it as "
                "an MSNoise project folder.")
    if raw.lstrip()[:1] == b"{":
        d = json.loads(raw.decode("utf-8"))
        return IniFile(int(d["tech"]), d.get("hostname"), d.get("database"),
                       d.get("username"), d.get("password") or _env_password(),
                       d.get("prefix") or "")
    try:
        vals = _PlainUnpickler(io.BytesIO(raw)).load()
    except Exception as e:  # noqa: BLE001 (re-raised)
        raise ValueError(f"{inifile}: not a valid db.ini ({e})") from e
    if not isinstance(vals, (list, tuple)) or len(vals) not in (5, 6):
        raise ValueError(f"{inifile}: not a valid db.ini")
    vals = list(vals) + [""] * (6 - len(vals))      # 1.x without prefix
    vals[4] = vals[4] or _env_password()
    return IniFile(*vals)


def _env_password():
    """``MSNOISE_DB_PASSWORD`` or None."""
    return os.environ.get("MSNOISE_DB_PASSWORD") or None
