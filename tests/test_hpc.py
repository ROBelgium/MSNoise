"""PBS job files (msnoise utils hpc): content, guard, and a run with a fake qsub."""
import datetime
import os
import subprocess

import pytest
from click.testing import CliRunner

from msnoise.scripts.msnoise import cli

FAKE = os.path.join(os.path.dirname(__file__), "data", "fake_pbs")


def run(*args, ok=True):
    res = CliRunner().invoke(cli, list(args), obj={}, catch_exceptions=False)
    if ok is True:
        assert res.exit_code == 0, (args, res.output)
    elif ok is False:
        assert res.exit_code != 0, (args, res.output)
    return res


@pytest.fixture
def proj(tmp_path, monkeypatch):
    monkeypatch.chdir(tmp_path)
    run("db", "init", "--tech", "1", "-y")
    return tmp_path


def test_parse_per_step():
    from msnoise.core.hpc import parse_per_step
    assert parse_per_step(["3gb", "cc=4gb"], "2gb") == ("3gb", {"cc": "4gb"})
    assert parse_per_step([], "2gb") == ("2gb", {})


def test_sqlite_refused(proj):
    res = run("utils", "hpc", "script", ok=False)
    assert "SQLite" in res.output
    run("utils", "hpc", "script", "--max-tasks", "1")      # one job per step: fine


def test_job_files(proj):
    run("utils", "hpc", "script", "--force", "--max-tasks", "50",
        "--tasks", "stack=8", "--mem", "cc=4gb", "--walltime", "01:00:00",
        "-q", "short", "-A", "proj1", "--directive", "-m n")
    h = proj / "hpc"
    files = sorted(os.listdir(h))
    assert "submit.sh" in files and "cancel.sh" in files and "env.sh" in files
    cc = (h / [f for f in files if f.endswith("_cc.pbs")][0]).read_text()
    assert "#PBS -J 1-50" in cc and "mem=4gb" in cc and "walltime=01:00:00" in cc
    assert "#PBS -q short" in cc and "#PBS -A proj1" in cc and "#PBS -m n" in cc
    assert "cc compute-cc" in cc and "PBS_ARRAY_INDEX" in cc
    st = (h / [f for f in files if f.endswith("_stack.pbs")][0]).read_text()
    assert "#PBS -J 1-8" in st
    nx = (h / [f for f in files if f.endswith("_cc_next.pbs")][0]).read_text()
    assert "reset cc --in-progress" in nx and "new-jobs --after cc" in nx
    assert "#PBS -J" not in nx
    env = (h / "env.sh").read_text()
    assert "MSNOISE_HPC=Y" in env and "MPLBACKEND=Agg" in env
    sub = (h / "submit.sh").read_text()
    assert "depend=afterany:$PREV" in sub and "new-jobs" in sub


def test_one_task_is_plain_job(proj):
    run("utils", "hpc", "script", "--max-tasks", "1")
    for f in os.listdir(proj / "hpc"):
        if f.endswith(".pbs"):
            assert "#PBS -J" not in (proj / "hpc" / f).read_text()


def test_chain_with_fake_qsub(proj, monkeypatch):
    """submit.sh with a fake qsub: every job in order, killed-worker jobs reset."""
    from msnoise.core.db import connect
    from msnoise.msnoise_table_def import Job, WorkflowStep
    db = connect()
    st = db.query(WorkflowStep).filter(WorkflowStep.category == "stack").first()
    db.add(Job(day="2020-01-01", pair="XX.A.--:XX.B.--", jobtype=st.step_name,
               step_id=st.step_id, flag="I", priority=0,
               lastmod=datetime.datetime(2020, 1, 1)))
    db.commit()
    sid = st.step_id
    db.close()
    run("utils", "hpc", "script", "--force", "--max-tasks", "2", "--until", "stack")
    env = dict(os.environ, PATH=FAKE + os.pathsep + os.environ["PATH"],
               FAKE_PBS_DIR=str(proj))
    out = subprocess.run(["bash", "hpc/submit.sh"], env=env, cwd=proj,
                         capture_output=True, text=True, timeout=600)
    assert out.returncode == 0, out.stdout + out.stderr
    calls = (proj / "calls.txt").read_text().splitlines()
    jobs = (proj / "hpc" / "jobs.txt").read_text().splitlines()
    pbs = sorted(f for f in os.listdir(proj / "hpc") if f.endswith(".pbs"))
    assert len(calls) == len(jobs) == len(pbs)
    assert "depend" not in calls[0]
    for prev, call in zip(jobs, calls[1:]):
        assert f"depend=afterany:{prev.split()[0]}" in call
    logs = os.listdir(proj / "hpc" / "logs")
    assert any(f.endswith("_stack_next.log") for f in logs)
    assert any("_cc_2.log" in f for f in logs)          # array task 2 ran
    db = connect()
    flags = [j.flag for j in db.query(Job).filter(Job.step_id == sid)]
    db.close()
    assert flags and "I" not in flags                   # reset, then processed
    res = run("utils", "hpc", "status")
    assert "stack_1" in res.output
