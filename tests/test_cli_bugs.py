"""CLI regressions: populate --fromDA, removed commands, utils test exit code."""
import datetime

from click.testing import CliRunner

from msnoise.scripts.msnoise import cli


def test_populate_from_da_keeps_coordinates(project):
    """Stations found in DataAvailability keep their known coordinates (#463)."""
    from msnoise.msnoise_table_def import declare_tables
    T = declare_tables()
    db = project
    day = datetime.datetime(2019, 6, 20)
    for sta in ("AAA", "CCC"):
        db.add(T.DataAvailability(
            net="XX", sta=sta, loc="--", chan="HHZ", path="p", file=f"f{sta}",
            data_source_id=1, starttime=day, endtime=day, data_duration=1.0,
            gaps_duration=0.0, samplerate=20.0, flag="A"))
    db.commit()
    res = CliRunner().invoke(cli, ["populate", "--fromDA"], obj={})
    assert res.exit_code == 0, res.output
    db.expire_all()
    st = {s.sta: s for s in db.query(T.Station).filter(T.Station.net == "XX")}
    assert (st["AAA"].X, st["AAA"].Y) == (5.0, 50.0)       # kept
    assert (st["CCC"].X, st["CCC"].Y) == (0.0, 0.0)        # new, no coordinates


def test_removed_commands():
    runner = CliRunner()
    assert runner.invoke(cli, ["db", "clean_duplicates"], obj={}).exit_code != 0
    res = runner.invoke(cli, ["cc", "dtt", "dvv", "plot", "mwcs-dvv", "--help"], obj={})
    assert res.exit_code == 0 and "--dttname" not in res.output


def test_utils_test_exit_code(monkeypatch):
    import pytest
    monkeypatch.setattr(pytest, "main", lambda args: 1)
    res = CliRunner().invoke(cli, ["utils", "test", "--fast"], obj={})
    assert res.exit_code == 1 and "Tests failed." in res.output


def test_bugreport_lists_requirements_and_hides_secrets(monkeypatch):
    from msnoise.bugreport import main
    monkeypatch.setenv("MY_TOKEN", "abc123")
    out = main(all=True, show=False)
    assert any(line.startswith("[X] numpy") for line in out)
    i = out.index("MY_TOKEN")
    assert out[i + 1] == "  (hidden)" and "abc123" not in "\n".join(out)
