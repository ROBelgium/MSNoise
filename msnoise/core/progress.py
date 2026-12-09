"""Progress of a run, read from the job table.

The workers never draw anything: every job is a row of the ``jobs`` table
with a flag (``T`` to do, ``I`` in progress, ``D`` done, ``F`` failed), so
the progress of any step, of any number of workers on any number of
machines, is a count of these flags. :func:`snapshot` makes that count;
:class:`ProgressView` draws one bar per step with :mod:`rich`:

.. code-block:: text

    preprocess  ━━━━━━━━━━━━━━━━━━━━━━━━  1825/1825 jobs  done      4:12
    cc          ━━━━━━━━━━━╸━━━━━━━━━━━━   912/1825 jobs  3.1/s  ETA 4:55  2 failed
    stack       ━━━━━━━━━━━━━━━━━━━━━━━━     0/45   jobs  waiting

Shown, when the output is a terminal, by ``msnoise utils run-workflow`` and
by every step command (``msnoise cc compute-cc``…): the log lines then go to
``logs/<step>_<time>.log`` in the project folder, the warnings and errors
are printed above the bars. ``msnoise utils watch`` follows the workers of a
project from another terminal. ``--no-progress``, ``-v`` or
``MSNOISE_PROGRESS=0`` print the log lines as before.
"""
import time

__all__ = ["snapshot", "ProgressView", "follow", "run_step", "wanted",
           "LogTail", "log_path"]


def snapshot(db):
    """Job counts per step category: ``{category: {"T": n, "I": n, "D": n, "F": n}}``.

    One ``GROUP BY`` on the jobs table (index ``job_index2`` on flag and
    step), whatever the number of jobs.
    """
    from sqlalchemy import func
    from ..msnoise_table_def import Job, WorkflowStep
    rows = (db.query(WorkflowStep.category, Job.flag, func.count(Job.ref))
            .join(WorkflowStep, Job.step_id == WorkflowStep.step_id)
            .group_by(WorkflowStep.category, Job.flag).all())
    out = {}
    for cat, flag, n in rows:
        out.setdefault(cat, {"T": 0, "I": 0, "D": 0, "F": 0})[flag] = n
    return out


class _Rate:
    """Jobs per second over the last *window* seconds."""

    def __init__(self, window=30.0):
        self.window = window
        self.points = []

    def add(self, t, n):
        self.points.append((t, n))
        while len(self.points) > 2 and self.points[0][0] < t - self.window:
            self.points.pop(0)

    def value(self):
        if len(self.points) < 2:
            return None
        (t0, n0), (t1, n1) = self.points[0], self.points[-1]
        return (n1 - n0) / (t1 - t0) if t1 > t0 and n1 > n0 else None


def _fmt_time(s):
    s = int(round(s))
    h, s = divmod(s, 3600)
    m, s = divmod(s, 60)
    return f"{h}:{m:02d}:{s:02d}" if h else f"{m}:{s:02d}"


class ProgressView:
    """One bar per step category, updated from :func:`snapshot`.

    The bar of a step counts the jobs finished (done or failed) since the
    view started, out of those plus the jobs still to do or in progress:
    jobs done by an earlier run are not counted, jobs created while it runs
    (by an upstream step) extend the bar.

    :param categories: the steps to show, in order.
    :param console: a :class:`rich.console.Console` (default: stdout).
    """

    def __init__(self, categories, console=None, baseline=None):
        from rich.console import Console
        from rich.progress import BarColumn, Progress, TextColumn
        self.console = console or Console()
        self.categories = list(categories)
        self.baseline = baseline or {}
        self.state = {c: "waiting" for c in self.categories}
        self.t_start = {}
        self.t_end = {}
        self.rates = {c: _Rate() for c in self.categories}
        width = max(len(c) for c in self.categories) if self.categories else 8
        self.progress = Progress(
            TextColumn(f"{{task.fields[name]:<{width}}}"),
            BarColumn(bar_width=40),
            TextColumn("{task.fields[count]}", justify="right"),
            TextColumn("{task.fields[info]}"),
            console=self.console, auto_refresh=False, expand=False)
        self.tasks = {c: self.progress.add_task(
            "", total=1, completed=0, name=c, count="", info="[dim]waiting[/]")
            for c in self.categories}

    # -- life cycle of a step --------------------------------------------
    def begin(self, category):
        self.state[category] = "running"
        self.t_start[category] = time.time()

    def finish(self, category, ok=True):
        self.state[category] = "done" if ok else "failed"
        self.t_end[category] = time.time()

    # -- drawing ----------------------------------------------------------
    def update(self, snap, now=None):
        now = now or time.time()
        for c in self.categories:
            n = snap.get(c, {"T": 0, "I": 0, "D": 0, "F": 0})
            b = self.baseline.get(c, {"D": 0, "F": 0})
            finished = max(0, n["D"] - b.get("D", 0)) + max(0, n["F"] - b.get("F", 0))
            failed = max(0, n["F"] - b.get("F", 0))
            total = finished + n["T"] + n["I"]
            self.rates[c].add(now, finished)
            state = self.state[c]
            if state == "waiting":
                info = "[dim]waiting[/]"
            elif state == "running":
                r = self.rates[c].value()
                left = n["T"] + n["I"]
                eta = f"  ETA {_fmt_time(left / r)}" if r and left else ""
                rate = f"{r:.1f}/s" if r else "…"
                info = f"[cyan]{rate}{eta}[/]"
            else:
                dt = self.t_end[c] - self.t_start.get(c, self.t_end[c])
                info = ("[green]done[/]" if state == "done" else "[red]failed[/]") \
                    + f" {_fmt_time(dt)}"
            if failed:
                info += f"  [red]{failed} failed[/]"
            self.progress.update(
                self.tasks[c], total=max(total, 1),
                completed=finished if total else (1 if state == "done" else 0),
                count=f"{finished}/{total} jobs" if total else "",
                info=info)
        self.progress.refresh()

    def __enter__(self):
        self.progress.start()
        return self

    def __exit__(self, *exc):
        self.progress.refresh()
        self.progress.stop()


def follow(db_factory, categories=None, interval=2.0, console=None,
           until_idle=True):
    """Draw the progress of a project until no job is to do or in progress.

    For ``msnoise utils watch``: works for any workers, started by
    ``run-workflow``, by hand or on other machines.

    :param db_factory: returns a new database session (e.g.
        :func:`msnoise.core.db.connect`).
    :param categories: steps to show (default: those with jobs).
    :param interval: seconds between two counts.
    """
    db = db_factory()
    try:
        snap = snapshot(db)
    finally:
        db.close()
    cats = categories or list(snap)
    base = {c: {"D": snap.get(c, {}).get("D", 0), "F": snap.get(c, {}).get("F", 0)}
            for c in cats}
    view = ProgressView(cats, console=console, baseline=base)
    with view:
        while True:
            db = db_factory()
            try:
                snap = snapshot(db)
            finally:
                db.close()
            for c in cats:
                n = snap.get(c, {})
                busy = n.get("T", 0) + n.get("I", 0)
                if busy and view.state[c] == "waiting":
                    view.begin(c)
                elif not busy and view.state[c] == "running":
                    view.finish(c, ok=True)
            view.update(snap)
            if until_idle and all(snap.get(c, {}).get("T", 0) + snap.get(c, {}).get("I", 0) == 0
                                  for c in cats):
                break
            time.sleep(interval)
    return snap


# ── running with a progress view ──────────────────────────────────────────

#: worker module → step category (``msnoise <step>`` commands)
MODULE_CATEGORY = {
    "s02_preprocessing": "preprocess", "s03_compute_no_rotation": "cc",
    "s04_stack_mov": "stack", "s04_stack_refstack": "refstack",
    "s05_compute_mwcs": "mwcs", "s06_compute_mwcs_dtt": "mwcs_dtt",
    "s08_compute_wct": "wavelet", "s09_compute_wct_dtt": "wavelet_dtt",
    "s10_stretching": "stretching", "s20_psd_compute": "psd",
    "s21_psd_compute_rms": "psd_rms",
}


def wanted(ctx_obj=None, stream=None):
    """True when a progress view should replace the log lines on screen:
    the output is a terminal, ``-v`` is not set, and neither
    ``--no-progress`` nor ``MSNOISE_PROGRESS=0`` asked otherwise."""
    import os
    import sys
    stream = stream or sys.stdout
    obj = ctx_obj or {}
    if obj.get("MSNOISE_progress") is False:
        return False
    if os.environ.get("MSNOISE_PROGRESS", "").strip() in ("0", "no", "false"):
        return False
    if obj.get("MSNOISE_verbosity") == "DEBUG":
        return False
    return bool(getattr(stream, "isatty", lambda: False)())


def log_path(name):
    """``logs/<name>_<YYYYmmdd-HHMMSS>.log`` in the project folder."""
    import datetime
    import os
    os.makedirs("logs", exist_ok=True)
    stamp = datetime.datetime.now().strftime("%Y%m%d-%H%M%S")
    return os.path.join("logs", f"{name}_{stamp}.log")


class LogTail:
    """New lines of a log file; the warnings and errors are shown above the
    bars, everything stays in the file."""

    KEYS = (" WARNING ", " ERROR ", " CRITICAL ", "Traceback", "Error:")
    MAX_SHOWN = 5          # warnings echoed per step; errors are always shown

    def __init__(self, path):
        self.path = path
        self.pos = 0
        self.tail = []
        self.shown = 0
        self.hidden = 0

    def reset(self):
        """Start a new step; return the number of warnings not echoed."""
        hidden, self.shown, self.hidden = self.hidden, 0, 0
        return hidden

    def new_lines(self):
        import os
        if not os.path.exists(self.path):
            return []
        with open(self.path, encoding="utf-8", errors="replace") as fh:
            fh.seek(self.pos)
            text = fh.read()
            self.pos = fh.tell()
        lines = text.splitlines()
        self.tail = (self.tail + lines)[-30:]
        out = []
        for ln in lines:
            if not any(k in ln for k in self.KEYS):
                continue
            if " WARNING " in ln and self.shown >= self.MAX_SHOWN:
                self.hidden += 1
                continue
            self.shown += " WARNING " in ln
            out.append(ln)
        return out


def _worker(main_func, logfile, args, kwargs):
    """Run *main_func* with stdout and stderr sent to *logfile*."""
    import os
    import sys
    from . import log
    fh = open(logfile, "a", buffering=1, encoding="utf-8")
    os.dup2(fh.fileno(), 1)
    os.dup2(fh.fileno(), 2)
    sys.stdout = os.fdopen(1, "w", buffering=1, encoding="utf-8", closefd=False)
    sys.stderr = os.fdopen(2, "w", buffering=1, encoding="utf-8", closefd=False)
    log.setup(kwargs.get("loglevel", "INFO"), stream=sys.stdout)
    main_func(*args, **kwargs)


def run_step(main_func, category, threads, delay, args, kwargs, console=None):
    """Run a worker function in *threads* processes, logs to a file, and
    draw the progress of *category* meanwhile. Returns the exit codes."""
    import multiprocessing
    from rich.console import Console
    from .db import connect
    console = console or Console()
    logfile = log_path(category.replace(" ", "_"))
    db = connect()
    try:
        base_snap = snapshot(db)
    finally:
        db.close()
    base = {category: base_snap.get(category, {})}
    tail = LogTail(logfile)
    procs = []
    view = ProgressView([category], console=console, baseline=base)
    with view:
        view.begin(category)
        for _ in range(threads):
            p = multiprocessing.Process(target=_worker,
                                        args=(main_func, logfile, args, kwargs))
            p.start()
            procs.append(p)
            time.sleep(delay if threads > 1 else 0)
        while any(p.is_alive() for p in procs):
            _refresh(view, tail)
            time.sleep(1.0)
        codes = [p.exitcode for p in procs]
        view.finish(category, ok=not any(codes))
        _refresh(view, tail)
        _flush_hidden(view, tail)
    console.print(f"[dim]log: {logfile}[/]")
    if any(codes):
        console.print("[red]last lines of the log:[/]")
        for ln in tail.tail[-15:]:
            console.print(ln, markup=False, highlight=False)
    return codes


def _flush_hidden(view, tail):
    """Say how many warnings were kept in the log only."""
    n = tail.reset()
    if n:
        view.console.print(f"… {n} more warning(s) in {tail.path}",
                           style="yellow", markup=False, highlight=False)


def _refresh(view, tail):
    from .db import connect
    for ln in tail.new_lines():
        style = "red" if (" ERROR " in ln or "Traceback" in ln) else "yellow"
        view.console.print(ln, style=style, markup=False, highlight=False)
    try:
        db = connect()
        try:
            view.update(snapshot(db))
        finally:
            db.close()
    except Exception:          # database busy: next time
        pass
