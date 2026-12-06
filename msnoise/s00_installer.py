r""".. _step_installer:

Initialise a project
====================

Creates a project in the current folder: the ``db.ini`` connection file, the
tables, the default parameters and the default workflow. Every later
``msnoise`` command runs from this folder (it reads ``db.ini``).

The database server comes first: :ref:`installation` (MSNoiseDB, the
recommended server, or SQLite, MySQL / MariaDB, PostgreSQL).

Run
---

.. code-block:: sh

    msnoisedb create-db msnoise_myproject      # MSNoiseDB: once per project
    mkdir ~/my_msnoise_project && cd ~/my_msnoise_project
    msnoise db init

The questions, for MSNoiseDB:

.. code-block:: text

    What database technology do you want to use?
     [1] sqlite
     [2] mysql
     [3] postgresql
    Choice: 3
    Hostname [localhost:5099]: localhost:5099
    Database name [msnoise]: msnoise_myproject
    Username [msnoise]: msnoise
    Password: msnoise

Options: ``--tech``, ``-y`` (accept the defaults), ``--auto-workflow`` (create
the default config sets, steps and links without asking), ``--from-yaml``
(config sets and links from a project YAML, :ref:`workflow_project_yaml`).

.. warning::

   The credentials are saved in plain text in ``db.ini``. Keep it private if
   the server is reachable from the network.

.. warning::

   SQLite allows one writer at a time: ``msnoise -t 2 …`` gives database lock
   errors. Use a server for real processing (:ref:`aboutdbandperformances`).

Outputs
-------

1. ``db.ini`` with the connection.
2. The MSNoise tables (``Config``, ``Station``, ``Job``, ``WorkflowStep``,
   ``WorkflowLink``, …).
3. The default parameters, from the config CSV files (:ref:`config_reference`).
4. The default workflow steps and links.
5. A default data source (local SDS archive, ref 1).

``msnoise db init`` refuses to run in a folder that is already a project.

Check
-----

- ``msnoise info``: connection, folders, parameters.
- ``msnoise admin``: the web interface (http://localhost:5000), to set dates,
  archive, filters, moving stacks (:ref:`webadmin`).
"""

import logging
import os
import sys
from getpass import getpass
from sqlalchemy import create_engine, text
from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import sessionmaker
import pickle

from .msnoise_table_def import declare_tables


if sys.version_info[0] >= 3:
    raw_input = input


DEFAULT_INPUTS = {
        'sqlite_filename': 'msnoise.sqlite',
        'table_prefix': '',
        'mysql_host': 'localhost',
        'pg_host': 'localhost:5099',   # MSNoiseDB default
        'mysql_db': 'msnoise',
        'mysql_user': 'msnoise',
        }



def create_database_inifile(tech, hostname, database, username, password,
                            prefix=""):
    """Creates the db.ini file based on supplied parameters.

    :type tech: int
    :param tech: The database technology used: 1=sqlite 2=mysql 3=postgresql
    :type hostname: string
    :param hostname: The hostname of the server (if tech>=2) or the name of the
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


def create_indices(session, prefix):
    """
    Create indices in the database, using the provided sqlalchemy session.
    """
    if prefix:
        prefix += '_'
    try:
        session.execute(text("CREATE UNIQUE INDEX job_index ON %sjobs (day, pair, "
                             "jobtype)" % prefix))
        session.commit()
    except Exception:
        logging.info("It looks like the v1.5 'job_index' is already in the DB")
        session.rollback()

    try:
        session.execute(text("CREATE INDEX job_index2 ON %sjobs (jobtype, flag)"
                             % prefix))
        session.commit()
    except Exception:
        logging.info("It looks like the v1.6 'job_index2' is already in the DB")
        session.rollback()

    try:
        session.execute(text("CREATE UNIQUE INDEX da_index ON %sdata_availability ("
                             "path, file, net, sta, comp)" % prefix))
        session.commit()
    except Exception:
        logging.info("It looks like the v1.5 'da_index' is already in the DB")
        session.rollback()


def main(tech=None, hostname=None, username=None, password=None,
         database="msnoise", filename=None, prefix=None):
    """
    Create the db.ini file and create database.

    Interactively ask database type and connection information to the user,
    write them to the db.ini file and create the database tables.
    Information input by the user must also be allowed to be passed as function
    argument for the automatic tests.
    """
    if tech is None:
        database = None
        print("Welcome to MSNoise")
        print()
        print("What database technology do you want to use?")
        while not tech:
            if tech == 0:
                print('Sorry, your choice is invalid. Please enter 1 or 2.')
            print(" [1] sqlite")
            print(" [2] mysql")
            print(" [3] postgresql")
            try:
                tech = int(raw_input('Choice: '))
            except ValueError:
                tech = 0
            else:
                if tech not in (1, 2, 3):
                    tech = 0

        def ask(prompt, default, input_func=raw_input):
            return input_func(prompt.format(default)) or default

        if tech == 1:
            if filename is None:
                filename = ask('Filename: [{}]: ',
                               DEFAULT_INPUTS['sqlite_filename'])
            if prefix is None:
                prefix = ask('Table prefix: []: ', '')
            database = None
            username = None
            password = None
        elif tech == 2:
            if hostname is None:
                hostname = ask('Hostname [{}]: ', DEFAULT_INPUTS['mysql_host'])
            if database is None:
                database = ask('Database name [{}]: ', DEFAULT_INPUTS['mysql_db'])
            if username is None:
                username = ask('Username [{}]: ', DEFAULT_INPUTS['mysql_user'])
            if password is None:
                password = ''
                while not password:
                    password = ask('Password: ', '', getpass)
                    if not password:
                        print('Sorry, you must define a password.')
            if prefix is None:
                prefix = ask('Table prefix [{}]: ',
                             DEFAULT_INPUTS['table_prefix'])
        else:
            if hostname is None:
                hostname = ask('Hostname [{}] (hostname or hostname:port, e.g. localhost:5099 for MSNoiseDB): ',
                               DEFAULT_INPUTS['pg_host'])
            if database is None:
                database = ask('Database name [{}]: ', DEFAULT_INPUTS['mysql_db'])
            if username is None:
                username = ask('Username [{}]: ', DEFAULT_INPUTS['mysql_user'])
            if password is None:
                password = ''
                while not password:
                    password = ask('Password: ', '', getpass)
                    if not password:
                        print('Sorry, you must define a password.')
            if prefix is None:
                prefix = ask('Table prefix [{}]: ',
                             DEFAULT_INPUTS['table_prefix'])
    else:
        tech = int(tech)
        prefix = ""

    if tech == 1:
        if not filename:
            filename = "db.sqlite"
        engine = create_engine('sqlite:///%s' % filename, echo=False)
        database = None
        username = None
        password = None
        hostname = filename
    elif tech == 2:
        engine = create_engine('mysql+pymysql://%s:%s@%s/%s'
                               % (username, password, hostname, database),
                               echo=False)
    elif tech == 3:
        engine = create_engine('postgresql+psycopg2://%s:%s@%s/%s'
                               % (username, password, hostname, database),
                               echo=False)



    if tech != 1:
        # Only needed for server-based DBs; imported lazily so that a broken
        # or SQLAlchemy-2-incompatible sqlalchemy_utils install does not break
        # sqlite-only setups (it used to be imported at module level).
        from sqlalchemy_utils import database_exists, create_database
        if not database_exists(engine.url):
            logging.info("Database does not exist. Creating it right away!")
            create_database(engine.url)

    create_database_inifile(tech, hostname, database, username, password,
                            prefix)

    schema = declare_tables(prefix)
    schema.Base.metadata.create_all(engine)

    Session = sessionmaker(bind=engine)
    session = Session()

    # Add default configuration values to the database
    from .core.config import create_config_set


    try:
        create_config_set(session, "global")
    except IntegrityError:
        session.rollback()
        logging.error("The database seems to already exist and is not empty, "
                      "cannot continue")
        return 1

    # Create the default DataSource (id=1, local SDS archive)
    DataSource = schema.DataSource
    default_source = DataSource(
        name="local",
        uri="",
        data_structure="SDS",
        auth_env="MSNOISE",
    )
    session.add(default_source)
    session.commit()
    logging.info("Created default DataSource 'local' (id=1)")

    create_indices(session, prefix)

    session.close()
    print("Project created. Next: set the data source and dates, e.g.\n"
          "  msnoise datasource set local --uri /path/to/SDS\n"
          "  msnoise config set global.startdate 2020-01-01\n"
          "(see 'Getting started' in the documentation, or run 'msnoise admin').")
    return 0
