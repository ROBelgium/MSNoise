"""One logging setup per process (msnoise.core.log)."""
import io
import logging


def _fresh(level, tag=None):
    from msnoise.core import log
    buf = io.StringIO()
    log.setup(level, tag=tag, stream=buf)
    return log, buf


def test_format_and_tag():
    log, buf = _fresh("INFO", tag="cc 123")
    logging.getLogger("msnoise.cc").info("hello")
    line = buf.getvalue().strip()
    assert line.endswith("INFO    [cc 123] hello")
    assert len(line.split()[0]) == 10 and len(line.split()[1]) == 8   # date, hh:mm:ss


def test_helpers_do_not_override_the_level():
    log, buf = _fresh("WARNING", tag="main")
    from msnoise.core.db import get_logger
    lg = get_logger("msnoise.some_helper", "INFO")        # a helper passing INFO
    lg.info("not shown")
    lg.warning("shown")
    out = buf.getvalue()
    assert "not shown" not in out and "shown" in out


def test_core_module_loggers_use_the_same_handler():
    log, buf = _fresh("DEBUG")
    logging.getLogger("msnoise.core.compute").debug("from a core module")
    assert "from a core module" in buf.getvalue()


def test_worker_and_main_tags():
    import os
    log, buf = _fresh("INFO")
    from msnoise.core.db import get_logger
    get_logger("msnoise", "INFO", with_pid=True).info("a")
    assert "[main] a" in buf.getvalue()
    log.setup("INFO", stream=buf)
    get_logger("msnoise.mwcs", "INFO", with_pid=True).info("b")
    assert f"[mwcs {os.getpid()}] b" in buf.getvalue()


def test_trace_below_debug():
    log, buf = _fresh("DEBUG")
    logging.getLogger("msnoise.cc").log(log.TRACE, "per window")
    assert "per window" not in buf.getvalue()
    log.setup(log.TRACE, stream=buf)
    logging.getLogger("msnoise.cc").log(log.TRACE, "per window")
    assert "TRACE   [" in buf.getvalue()


def test_start_end_count():
    log, buf = _fresh("INFO", tag="stack 1")
    lg = logging.getLogger("msnoise.stack")
    log.start(lg, "stack")
    log.count_jobs(3)
    log.count_jobs(2)
    log.end(lg, "stack")
    out = buf.getvalue()
    assert "start stack" in out and "end stack: 5 jobs in" in out
