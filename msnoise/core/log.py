"""Logging of the commands and workers."""
import logging
import os
import sys
import time

__all__ = ["TRACE", "setup", "set_tag", "is_configured", "start", "end",
           "count_jobs", "count_failed"]

TRACE = 5
logging.addLevelName(TRACE, "TRACE")

FORMAT = "%(asctime)s %(levelname)-7s [%(tag)s] %(message)s"
DATEFMT = "%Y-%m-%d %H:%M:%S"

_state = {"tag": "main", "handler": None, "pid": None,
          "t0": None, "jobs": 0, "batches": 0, "failed": 0}


class _TagFilter(logging.Filter):
    def filter(self, record):
        record.tag = _state["tag"]
        return True


def _level(level):
    if level is None:
        return logging.INFO
    if isinstance(level, int):
        return level
    lv = logging.getLevelName(str(level).upper())
    return lv if isinstance(lv, int) else logging.INFO


def is_configured():
    """True once :func:`setup` ran in this process (not inherited by fork)."""
    return _state["handler"] is not None and _state["pid"] == os.getpid()


def setup(level="INFO", tag=None, stream=None):
    """Configure the ``msnoise`` logger of this process (idempotent).

    :param level: ``"DEBUG"``, ``"INFO"``, ``"WARNING"``… or an int.
    :param tag: shown in brackets on every line (default: keep the current
        one, ``main`` at first).
    :param stream: default: the current one, else ``sys.stdout``.
    """
    root = logging.getLogger("msnoise")
    if _state["handler"] is not None:
        old = _state["handler"].stream
        if stream is None and not getattr(old, "closed", False):
            stream = old                # a new level keeps the same output
        root.removeHandler(_state["handler"])
    h = logging.StreamHandler(stream or sys.stdout)
    h.addFilter(_TagFilter())
    h.setFormatter(logging.Formatter(FORMAT, DATEFMT))
    root.addHandler(h)
    root.setLevel(_level(level))
    root.propagate = False
    _state.update(handler=h, pid=os.getpid())
    if tag is not None:
        _state["tag"] = tag
    # warnings of other libraries (ObsPy, NumPy…) on the same handler, on
    # one line: "UserWarning: message (file.py:123)"
    import warnings
    warnings.formatwarning = lambda message, category, filename, lineno, line=None: (
        f"{category.__name__}: {' '.join(str(message).split())} "
        f"({os.path.basename(filename)}:{lineno})")
    logging.captureWarnings(True)
    pw = logging.getLogger("py.warnings")
    if h not in pw.handlers:
        pw.handlers = [h]
        pw.propagate = False
    return root


def set_tag(tag):
    """Change the tag shown on every line of this process."""
    _state["tag"] = tag


def count_jobs(n):
    """Count *n* jobs handed to this worker (called per batch)."""
    _state["jobs"] += n
    _state["batches"] += 1


def count_failed(n):
    """Count *n* jobs marked Failed by this process."""
    _state["failed"] += n


def start(logger, step, detail=""):
    """Log ``start <step>`` and reset the job counters."""
    _state.update(t0=time.time(), jobs=0, batches=0, failed=0)
    logger.info(f"start {step}" + (f": {detail}" if detail else ""))


def end(logger, step, detail=""):
    """Log ``end <step>: N jobs in T s``.

    ``end <step> in T s`` when no job was counted, e.g. scan-archive.
    """
    dt = time.time() - (_state["t0"] or time.time())
    n = _state["jobs"]
    msg = (f"end {step}: {n} job{'s' if n != 1 else ''} in {dt:.1f} s" if n
           else f"end {step} in {dt:.1f} s")
    if _state["failed"]:
        msg += f", {_state['failed']} failed"
    peak = peak_memory_mb()
    if peak:
        # read by 'msnoise utils hpc report' to size HPC jobs
        msg += f", peak {peak:.0f} MB"
    logger.info(msg + (f", {detail}" if detail else ""))


def peak_memory_mb():
    """Peak resident memory of this process and its finished children (MB), 0 if unknown."""
    try:
        import resource
        import sys
        unit = 1 if sys.platform == "darwin" else 1024   # bytes on macOS, KB else
        r = max(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
        return r * unit / 1e6
    except (ImportError, OSError, ValueError, AttributeError):
        return 0.0
