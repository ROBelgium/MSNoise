"""Shared fixtures."""
import os
import sys

import pytest


def pytest_collection_modifyitems(config, items):
    """``slow`` tests (Monte Carlo calibration) run on Linux CI or with ``-m slow``."""
    if config.getoption("markexpr") or (
            os.environ.get("CI") and sys.platform.startswith("linux")):
        return
    skip = pytest.mark.skip(reason="slow: Linux with CI=1, or -m slow")
    for item in items:
        if "slow" in item.keywords:
            item.add_marker(skip)


def _build_chk_project(path):
    """Default project database (all categories, two stations) in *path*."""
    from msnoise.core.db import create_database_inifile, connect
    from msnoise.core.config import create_config_set
    from msnoise.core.workflow import (create_workflow_steps_from_config_sets,
                                       create_workflow_links_from_steps)
    from msnoise.core.stations import update_station
    from msnoise.msnoise_table_def import declare_tables, DataSource

    os.chdir(path)
    create_database_inifile(tech=1, hostname="chk.sqlite", database="",
                            username="", password="", prefix="")
    db = connect()
    declare_tables().Base.metadata.create_all(db.get_bind())
    db.add(DataSource(name="local", uri="SDS", data_structure="SDS",
                      auth_env="MSNOISE", network_code="*", channels="*"))
    db.commit()
    for cat in ["global", "preprocess", "cc", "filter", "stack", "refstack",
                "mwcs", "mwcs_dtt", "mwcs_dtt_dvv", "stretching",
                "stretching_dvv", "wavelet", "wavelet_dtt", "wavelet_dtt_dvv",
                "psd", "psd_rms"]:
        create_config_set(db, cat)
    create_workflow_steps_from_config_sets(db)
    create_workflow_links_from_steps(db)
    update_station(db, "XX", "AAA", 5.0, 50.0, 0.0, coordinates="DEG", used=1)
    update_station(db, "XX", "BBB", 5.5, 50.5, 0.0, coordinates="DEG", used=1)
    db.close()
    db.get_bind().dispose()


@pytest.fixture(scope="session")
def _chk_template(tmp_path_factory):
    path = tmp_path_factory.mktemp("chk_template")
    cwd = os.getcwd()
    try:
        _build_chk_project(path)
    finally:
        os.chdir(cwd)
    return path


@pytest.fixture
def chk_project(tmp_path, monkeypatch, _chk_template):
    """Copy of the default project database, in *tmp_path* (cwd)."""
    import shutil
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import DataSource

    monkeypatch.chdir(tmp_path)
    (tmp_path / "SDS").mkdir()
    for f in ("chk.sqlite", "db.ini"):
        shutil.copy(_chk_template / f, tmp_path / f)
    db = connect()
    db.query(DataSource).update({DataSource.uri: str(tmp_path / "SDS")})
    db.commit()
    yield db
    db.close()


@pytest.fixture
def project(chk_project):
    return chk_project
