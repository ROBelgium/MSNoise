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
    "get_engine",
    "get_logger",
    "read_db_inifile",
]

import collections
import os
import pickle
import sys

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
    """Returns the a SQLAlchemy Engine

    :type inifile: str
    :param inifile: The path to the db.ini file to use. Defaults to os.cwd() +
        db.ini

    :rtype: :class:`sqlalchemy.engine.Engine`
    :returns: An :class:`~sqlalchemy.engine.Engine` Object
    """
    from sqlalchemy import create_engine
    from sqlalchemy.pool import NullPool
    dbini = read_db_inifile(inifile)
    if dbini.tech == 1:
        path = dbini.hostname
        if inifile and not os.path.isabs(path):
            # relative to the project folder (db.ini), not the cwd
            path = os.path.join(os.path.dirname(os.path.abspath(inifile)), path)
        engine = create_engine('sqlite:///%s' % path, echo=False,
                               connect_args={'check_same_thread': False})
    elif dbini.tech == 2:
        engine = create_engine('mysql+pymysql://%s:%s@%s/%s'
                               % (dbini.username, dbini.password,
                                  dbini.hostname, dbini.database),
                               echo=False, poolclass=NullPool,
                               connect_args={'connect_timeout': 15})
    elif dbini.tech == 3:
        engine = create_engine('postgresql+psycopg2://%s:%s@%s/%s'
                               % (dbini.username, dbini.password,
                                  dbini.hostname, dbini.database),
                               echo=False, poolclass=NullPool,
                               connect_args={'connect_timeout': 15})
    else:
        raise ValueError("tech value must be 1, 2 or 3")
    return engine



def connect(inifile=None):
    """Establishes a connection to the database and returns a Session object.

    :type inifile: string
    :param inifile: The path to the db.ini file to use. Defaults to os.cwd() +
        db.ini

    :rtype: :class:`sqlalchemy.orm.session.Session`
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



def create_database_inifile(tech, hostname, database, username, password,
                            prefix=""):
    """Creates the db.ini file based on supplied parameters.

    :type tech: int
    :param tech: The database technology used: 1=sqlite 2=mysql
    :type hostname: string
    :param hostname: The hostname of the server (if tech=2) or the name of the
        sqlite file if tech=1)
    :type database: string
    :param database: The database name
    :type username: string
    :param username: The user name
    :type password: string
    :param prefix: The prefix to use for all tables
    :type prefix: string
    :param password: The password of `user`

    :return: None
    """
    f = open(os.path.join(os.getcwd(), 'db.ini'), 'wb')
    pickle.dump([tech, hostname, database, username, password, prefix], f,
                 protocol=2)
    f.close()



def read_db_inifile(inifile=None):
    """Reads the parameters from the db.ini file.

    :type inifile: string
    :param inifile: The path to the db.ini file to use. Defaults to os.cwd() +
        db.ini

    :rtype: collections.namedtuple
    :returns: tech, hostname, database, username, password
    """
    IniFile = collections.namedtuple('IniFile', ['tech', 'hostname',
        'database', 'username', 'password', 'prefix'])
    if not inifile:
        inifile = os.path.join(os.getcwd(), 'db.ini')

    try:
        f = open(inifile, 'rb')
    #except FileNotFoundError:  # This is better but only for python3
    except IOError:
        raise DBConfigNotFoundError(
                "No db.ini file in this directory, please run "
                "'msnoise db init' in this folder to initialize it as "
                "an MSNoise project folder.")
    try:
        # New ini file with prefix support
        tech, hostname, database, username, password, prefix = pickle.load(f)
    except Exception:
        # Old ini file without prefix
        f.seek(0)
        tech, hostname, database, username, password = pickle.load(f)
        prefix = ""
    f.close()
    return IniFile(tech, hostname, database, username, password, prefix)
