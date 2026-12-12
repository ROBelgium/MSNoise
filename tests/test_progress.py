"""Progress view (msnoise.core.progress): counts, filtering, fallbacks."""
import io
import multiprocessing
import sys

import pytest

pytest.importorskip("rich")
from rich.console import Console  # noqa: E402

from msnoise.core import progress  # noqa: E402


def _console():
    return Console(file=io.StringIO(), width=100, force_terminal=False)


def _snap(T=0, I=0, D=0, F=0):
    return {"T": T, "I": I, "D": D, "F": F}


class _TTY(io.StringIO):
    def isatty(self):
        return True


def test_wanted(monkeypatch):
    monkeypatch.delenv("MSNOISE_PROGRESS", raising=False)
    assert progress.wanted({}, _TTY())
    assert not progress.wanted({}, io.StringIO())                 # pipe / file
    assert not progress.wanted({"MSNOISE_progress": False}, _TTY())
    assert not progress.wanted({"MSNOISE_verbosity": "DEBUG"}, _TTY())
    monkeypatch.setenv("MSNOISE_PROGRESS", "0")
    assert not progress.wanted({}, _TTY())


def test_view_counts_since_baseline():
    view = progress.ProgressView(["cc", "stack"], console=_console(),
                                 baseline={"cc": {"D": 5, "F": 1}})
    view.begin("cc")
    view.update({"cc": _snap(T=4, I=1, D=8, F=2), "stack": _snap(T=3)})
    t = view.progress.tasks[view.tasks["cc"]]
    assert (t.completed, t.total) == (4, 9)        # 3 done + 1 failed since start
    assert t.fields["count"] == "4/9 jobs"
    assert "1 failed" in t.fields["info"]
    s = view.progress.tasks[view.tasks["stack"]]
    assert "waiting" in s.fields["info"] and s.completed == 0
    view.finish("cc")
    view.update({"cc": _snap(D=12, F=2)})
    assert "done" in view.progress.tasks[view.tasks["cc"]].fields["info"]


def test_rate_and_eta():
    view = progress.ProgressView(["cc"], console=_console())
    view.begin("cc")
    view.update({"cc": _snap(T=10)}, now=100.0)
    view.update({"cc": _snap(T=6, D=4)}, now=102.0)
    info = view.progress.tasks[view.tasks["cc"]].fields["info"]
    assert "2.0/s" in info and "ETA 0:03" in info


def test_logtail_filters_and_caps(tmp_path):
    p = tmp_path / "x.log"
    tail = progress.LogTail(str(p))
    assert tail.new_lines() == []                  # no file yet
    lines = ["2026-01-01 00:00:00 INFO    [cc 1] job cc: day"]
    lines += [f"2026-01-01 00:00:00 WARNING [cc 1] w{i}" for i in range(8)]
    lines += ["2026-01-01 00:00:00 ERROR   [cc 1] boom"]
    p.write_text("\n".join(lines) + "\n")
    out = tail.new_lines()
    assert len(out) == tail.MAX_SHOWN + 1          # the error only
    assert out[-1].endswith("boom")
    assert tail.reset() == 8                       # warnings counted
    p.write_text(p.read_text() + "2026-01-01 00:00:00 WARNING [cc 1] next\n")
    assert tail.new_lines() == []
    assert tail.reset() == 1                       # new step: counted again
    assert tail.tail[-1].endswith("next")


def _ok(**kw):
    print("2026-01-01 00:00:00 WARNING [x 1] careful")


def _fail(**kw):
    raise RuntimeError("worker crashed")


@pytest.mark.skipif(sys.platform != "linux", reason="fork start method")
@pytest.mark.parametrize("func, ok", [(_ok, True), (_fail, False)])
def test_run_step(tmp_path, monkeypatch, func, ok):
    monkeypatch.chdir(tmp_path)
    old = multiprocessing.get_start_method(allow_none=True)
    multiprocessing.set_start_method("fork", force=True)
    try:
        _run_step_case(tmp_path, monkeypatch, func, ok)
    finally:
        multiprocessing.set_start_method(old, force=True)


def _run_step_case(tmp_path, monkeypatch, func, ok):

    class _DB:
        def close(self):
            pass
    import msnoise.core.db as db
    monkeypatch.setattr(db, "connect", lambda *a, **k: _DB())
    monkeypatch.setattr(progress, "snapshot", lambda d: {"cc": _snap(D=1)})
    con = _console()
    codes = progress.run_step(func, "cc", 1, 0, (), {"loglevel": "INFO"},
                              console=con)
    out = con.file.getvalue()
    logs = list((tmp_path / "logs").glob("cc_*.log"))
    assert len(logs) == 1 and "log: logs" in out
    if ok:
        assert codes == [0] and "1 warning(s) in logs" in out
    else:
        assert codes[0] != 0
        assert "worker crashed" in logs[0].read_text()
        assert "last lines of the log" in out and "worker crashed" in out
