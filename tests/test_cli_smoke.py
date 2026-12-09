"""CLI smoke tests: every command answers --help cleanly, and error paths
return a non-zero exit code."""
import warnings

import click
import pytest
from click.testing import CliRunner

from msnoise.scripts.msnoise import cli


def _walk(group, path=()):
    for name in group.list_commands(None):
        cmd = group.get_command(None, name)
        if cmd is None or getattr(cmd, "hidden", False):
            continue
        yield path + (name,), cmd
        if isinstance(cmd, click.Group):
            yield from _walk(cmd, path + (name,))


ALL = list(_walk(cli))


@pytest.mark.parametrize("path", [p for p, _ in ALL], ids=lambda p: " ".join(p))
def test_help(path):
    runner = CliRunner()
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # e.g. duplicate option names
        res = runner.invoke(cli, list(path) + ["--help"], obj={})
    assert res.exit_code == 0, res.output
    assert "Usage:" in res.output


def test_kebab_names_only():
    runner = CliRunner()
    assert runner.invoke(cli, ["config", "create-set", "--help"], obj={}).exit_code == 0
    res = runner.invoke(cli, ["scan_archive"], obj={})
    assert res.exit_code != 0 and "Did you mean: scan-archive?" in res.output


def test_no_project_exits_nonzero(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    res = CliRunner().invoke(cli, ["config", "list"], obj={})
    assert res.exit_code != 0


def test_db_init_missing_yaml_creates_nothing(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    res = CliRunner().invoke(cli, ["db", "init", "--tech", "1", "--from-yaml",
                                   "nope.yaml"], obj={})
    assert res.exit_code != 0
    assert not (tmp_path / "db.ini").exists()


def test_mov_stack_validation():
    from msnoise.core.config import _check_mov_stack
    _check_mov_stack("(('5D','1D'),)")
    _check_mov_stack("(('1D','1D'))")
    for bad in ("5", "1,2", "(('x','1D'),)", "('1D',)"):
        with pytest.raises(ValueError):
            _check_mov_stack(bad)


def test_help_keeps_example_lines():
    out = CliRunner().invoke(cli, ["utils", "download", "--help"], obj={}).output
    assert "\n      msnoise utils download --sds-path /data/SDS\n" in out
