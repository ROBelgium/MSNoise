"""msnoise reset --rule: raw SQL condition (TextClause) on the jobs UPDATE."""
import datetime
from msnoise.core.workflow import reset_jobs
from msnoise.msnoise_table_def import Job, WorkflowStep

def test_reset_rule(chk_project):
    db = chk_project
    st = db.query(WorkflowStep).filter_by(category="cc").first()
    for d in ("2019-01-01", "2019-02-01"):
        db.add(Job(day=d, pair="A.B.00:A.C.00", jobtype=st.step_name, step_id=st.step_id,
                   flag="D", priority=0, lastmod=datetime.datetime(2020, 1, 1)))
    db.commit()
    db.query(Job).all()          # rows loaded in the session (identity map)
    reset_jobs(db, st.step_name, alljobs=True, rule="day >= '2019-01-15'")
    db.commit(); db.expire_all()
    assert sorted(f for (f,) in db.query(Job.flag)) == ["D", "T"]


def test_reset_rule_cli(chk_project):
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    db = chk_project
    st = db.query(WorkflowStep).filter_by(category="cc").first()
    for d in ("2019-01-01", "2019-02-01"):
        db.add(Job(day=d, pair="A.B.00:A.C.00", jobtype=st.step_name, step_id=st.step_id,
                   flag="D", priority=0, lastmod=datetime.datetime(2020, 1, 1)))
    db.commit()
    for args in (["reset", st.step_name, "-a", "--rule", "day>='2019-01-15'"],
                 ["reset", st.step_name, "-a", "-d", "--rule", "day>='2019-01-15'"],
                 ["reset", st.step_name, "--rule", "day>='2019-01-15'"]):
        r = CliRunner().invoke(cli, args, obj={})
        assert r.exit_code == 0, (args, r.output, r.exception)
