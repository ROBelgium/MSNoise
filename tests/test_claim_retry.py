"""A locked database or a deadlock during a claim is retried, not fatal."""
import pytest


def test_claim_retried(monkeypatch):
    from sqlalchemy.exc import OperationalError
    from msnoise.core import workflow
    calls = []

    def flaky(session, *a, **k):
        calls.append(1)
        if len(calls) < 3:
            raise OperationalError("UPDATE jobs", {}, Exception("database is locked"))
        return ["job"], "step"

    class S:
        def rollback(self):
            pass
    monkeypatch.setattr(workflow, "_claim_batch", flaky)
    monkeypatch.setattr(workflow.time, "sleep", lambda s: None)
    assert workflow.get_next_job_for_step(S(), "stack") == (["job"], "step")
    assert len(calls) == 3


def test_claim_gives_up(monkeypatch):
    from sqlalchemy.exc import OperationalError
    from msnoise.core import workflow

    def locked(session, *a, **k):
        raise OperationalError("UPDATE jobs", {}, Exception("deadlock"))

    class S:
        def rollback(self):
            pass
    monkeypatch.setattr(workflow, "_claim_batch", locked)
    monkeypatch.setattr(workflow.time, "sleep", lambda s: None)
    with pytest.raises(RuntimeError, match="Could not claim"):
        workflow.get_next_job_for_step(S(), "stack")
