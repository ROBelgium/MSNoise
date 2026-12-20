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
    Password: (the password chosen at "msnoisedb setup")

Options: ``--tech``, ``-y`` (accept the defaults), ``--auto-workflow`` (create
the default config sets, steps and links without asking), ``--from-yaml``
(config sets and links from a project YAML, :ref:`workflow_project_yaml`).

.. warning::

   The credentials are saved in plain text in ``db.ini``. Keep the project
   folder private (Linux/macOS: ``chmod 700``): the ``msnoise`` password
   gives access to every database of the server.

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
from getpass import getpass
from sqlalchemy.exc import IntegrityError
from sqlalchemy.orm import sessionmaker

from .core.db import create_database_inifile, engine_from



DEFAULT_INPUTS = {
        'sqlite_filename': 'msnoise.sqlite',
        'table_prefix': '',
        'mysql_host': 'localhost',
        'pg_host': 'localhost:5099',   # MSNoiseDB default
        'mysql_db': 'msnoise',
        'mysql_user': 'msnoise',
        }



def main(tech=None, hostname=None, username=None, password=None,
         database="msnoise", filename=None, prefix=None):
    """
    Create the db.ini file and create database.

    Interactively ask database type and connection information to the user,
    write them to the db.ini file and create the database tables.
    Information input by the user must also be allowed to be passed as function
    argument for the automatic tests.
    """
    if os.path.isfile("db.ini"):
        # (the CLI checks too) never overwrite the db.ini of a project
        logging.error("This folder is already an MSNoise project (db.ini exists).")
        return 1
    # MSNOISE_DB_PASSWORD: used to connect, not written to db.ini
    env_pw = os.environ.get("MSNOISE_DB_PASSWORD")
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
                tech = int(input('Choice: '))
            except ValueError:
                tech = 0
            else:
                if tech not in (1, 2, 3):
                    tech = 0

        def ask(prompt, default, input_func=input):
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
            if password is None and env_pw:
                password = env_pw       # MSNOISE_DB_PASSWORD: not prompted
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
            if password is None and env_pw:
                password = env_pw       # MSNOISE_DB_PASSWORD: not prompted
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
        prefix = prefix or ""
        if not password and env_pw:
            password = env_pw
        if tech in (2, 3):
            # non-interactive server init (scripts, HPC): defaults as asked
            if hostname is None:
                hostname = DEFAULT_INPUTS['mysql_host' if tech == 2 else 'pg_host']
            database = database or DEFAULT_INPUTS['mysql_db']
            username = username or DEFAULT_INPUTS['mysql_user']
            if not password:
                logging.error("No database password: set MSNOISE_DB_PASSWORD "
                              "(not written to db.ini) or run 'msnoise db "
                              "init' without --tech to be asked.")
                return 1

    if tech == 1:
        if not filename:
            filename = "db.sqlite"
        database = None
        username = None
        password = None
        hostname = filename
    # URL.create: special characters in the password are safe
    engine = engine_from(tech, hostname, database, username, password,
                         server_pool=False)

    if tech != 1:
        # Only needed for server-based DBs; imported lazily so that a broken
        # or SQLAlchemy-2-incompatible sqlalchemy_utils install does not break
        # sqlite-only setups.
        from sqlalchemy_utils import database_exists, create_database
        if not database_exists(engine.url):
            logging.info("Database does not exist. Creating it right away!")
            create_database(engine.url)

    create_database_inifile(tech, hostname, database, username,
                            "" if (env_pw and password == env_pw) else password,
                            prefix)

    from .msnoise_table_def import Base, DataSource, set_table_prefix
    set_table_prefix(prefix)
    Base.metadata.create_all(engine)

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
    default_source = DataSource(
        name="local",
        uri="",
        data_structure="SDS",
        auth_env="MSNOISE",
    )
    session.add(default_source)
    session.commit()
    logging.info("Created default DataSource 'local' (id=1)")

    session.close()
    print("Project created. Next: set the data source and dates, e.g.\n"
          "  msnoise datasource set local --uri /path/to/SDS\n"
          "  msnoise config set global.startdate 2020-01-01\n"
          "(see 'Getting started' in the documentation, or run 'msnoise admin').")
    return 0
