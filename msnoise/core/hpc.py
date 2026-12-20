"""PBS Pro / OpenPBS job files: the workflow as one job array per step.

Per step: ``NN_<step>.pbs``, an array of single-core workers (they claim jobs
until none is left), then ``NN_<step>_next.pbs`` (``afterany``) which puts
the jobs of killed tasks back to To do, finishes them and runs
``new-jobs --after <step>``. ``submit.sh`` submits the chain from the login
node (compute nodes need not run ``qsub``), ``cancel.sh`` deletes it.

Use PostgreSQL (MSNoiseDB) or MySQL with ``max_connections`` above the
largest array, not SQLite. CLI: ``msnoise utils hpc``.
"""
import contextlib
import os
import math
import re
import shlex

__all__ = ["parse_per_step", "array_sizes", "write_pbs_chain", "preflight",
           "parse_logs", "suggest"]


def parse_per_step(values, default):
    """``["2gb", "cc=4gb"]`` → ``("2gb", {"cc": "4gb"})``: default and per category."""
    per = {}
    for v in values or ():
        if "=" in v:
            k, _, x = v.partition("=")
            per[k.strip()] = x.strip()
        else:
            default = v.strip()
    return default, per


def _directives(name, *, ncpus, mem, walltime, queue, account, extra,
                array, logdir):
    lines = ["#!/bin/bash", f"#PBS -N {name[:15]}",
             f"#PBS -l select=1:ncpus={ncpus}:mem={mem}",
             f"#PBS -l walltime={walltime}", "#PBS -l place=shared",
             "#PBS -j oe", f"#PBS -o {logdir}/"]
    if array > 1:
        # PBS Pro refuses -J 1-1: one task is a plain job
        lines.append(f"#PBS -J 1-{array}")
    if queue:
        lines.append(f"#PBS -q {queue}")
    if account:
        lines.append(f"#PBS -A {account}")
    lines += [f"#PBS {d}" for d in extra or ()]
    return lines


def array_sizes(plan, max_tasks, tasks=None):
    """``{category: n}``: *tasks* or *max_tasks*; the first step at most its jobs To do."""
    tasks = tasks or {}
    out = {}
    for i, step in enumerate(plan, 1):
        n = int(tasks.get(step.category, max_tasks))
        if i == 1 and step.job_count and step.category not in tasks:
            n = min(n, int(step.job_count))
        out[step.category] = max(1, n)
    return out


def write_pbs_chain(plan, out_dir, project_dir, msnoise_exe, *,
                    max_tasks=100, tasks=None, mem="2gb", mem_per=None,
                    walltime="04:00:00", walltime_per=None, queue=None,
                    account=None, extra=None, setup=None, next_ncpus=1,
                    new_jobs_first=True):
    """Write the PBS chain of *plan* (:func:`~msnoise.core.workflow.run_workflow_plan`).

    :param tasks: ``{category: n}`` array size per step (else *max_tasks*;
        the first step at most its number of jobs To do).
    :param mem_per, walltime_per: ``{category: value}`` overrides.
    :param setup: file sourced by every job (conda, modules …).
    :returns: list of written file names (in submission order, then helpers).
    """
    tasks = tasks or {}
    mem_per = mem_per or {}
    walltime_per = walltime_per or {}
    out_dir = os.path.abspath(out_dir)
    project_dir = os.path.abspath(project_dir)
    logdir = os.path.join(out_dir, "logs")
    os.makedirs(logdir, exist_ok=True)
    exe = shlex.join(msnoise_exe)

    env = ["#!/bin/bash", "# sourced by every MSNoise PBS job",
           f"cd {shlex.quote(project_dir)}"]
    if setup:
        env.append(f"source {shlex.quote(os.path.abspath(setup))}")
    env += ["export MSNOISE_HPC=Y        # workers do not create the next jobs",
            "export MSNOISE_PROGRESS=0   # no progress bars in log files",
            "export MPLBACKEND=Agg       # compute nodes have no display"]
    _write(out_dir, "env.sh", env)

    sizes = array_sizes(plan, max_tasks, tasks)
    chain = []   # (file, kind)
    for i, step in enumerate(plan, 1):
        cat = step.category
        nn = f"{i:02d}_{cat}"
        n = sizes[cat]
        m = mem_per.get(cat, mem)
        w = walltime_per.get(cat, walltime)
        worker = f"{exe} {shlex.join(step.cmd_tokens)}"
        body = _directives(f"msn_{cat}", ncpus=1, mem=m, walltime=w,
                           queue=queue, account=account, extra=extra,
                           array=n, logdir=logdir)
        body += ["", f"source {shlex.quote(os.path.join(out_dir, 'env.sh'))}",
                 f'exec >> {shlex.quote(logdir)}/{nn}_${{PBS_ARRAY_INDEX:-1}}.log 2>&1',
                 f"echo \"[$(date -u +%FT%TZ)] {nn} task ${{PBS_ARRAY_INDEX:-1}} on $(hostname)\"",
                 worker]
        _write(out_dir, f"{nn}.pbs", body)
        chain.append((f"{nn}.pbs", "array"))

        t = f"-t {next_ncpus} " if next_ncpus > 1 else ""
        worker_t = f"{exe} {t}{shlex.join(step.cmd_tokens)}"
        nxt = _directives(f"msn_{cat}_nx", ncpus=next_ncpus, mem=m,
                          walltime=w, queue=queue, account=account,
                          extra=extra, array=1, logdir=logdir)
        nxt += ["",
                f"source {shlex.quote(os.path.join(out_dir, 'env.sh'))}",
                f"exec >> {shlex.quote(logdir)}/{nn}_next.log 2>&1",
                f"echo \"[$(date -u +%FT%TZ)] {nn} next on $(hostname)\"",
                "# the array is over: jobs still In progress belong to "
                "killed tasks (walltime, memory)",
                f"{exe} reset {cat} --in-progress",
                f"{worker_t}   # finishes them (exits at once if none)"]
        if step.hpc_after:
            nxt.append(f"{exe} new-jobs --after {cat}")
        nxt.append(f"{exe} info -j || true")
        _write(out_dir, f"{nn}_next.pbs", nxt)
        chain.append((f"{nn}_next.pbs", "next"))

    sub = ["#!/bin/bash",
           "# Submit the MSNoise chain (run on the login node).",
           "# The database password, if not in db.ini, goes to the jobs from",
           "# MSNOISE_DB_PASSWORD (qsub -v; visible to you in qstat -f).",
           "set -e", f"cd {shlex.quote(out_dir)}",
           'V=""; [ -n "$MSNOISE_DB_PASSWORD" ] && V="-v MSNOISE_DB_PASSWORD"']
    if new_jobs_first:
        sub += [f"(cd {shlex.quote(project_dir)} && {exe} new-jobs)"]
    sub += [": > jobs.txt", 'PREV=""']
    for f, _kind in chain:
        sub += ['DEP=""; [ -n "$PREV" ] && DEP="-W depend=afterany:$PREV"',
                f"PREV=$(qsub $V $DEP {f})",
                f'echo "$PREV {f}" | tee -a jobs.txt']
    sub.append('echo "Submitted. Status: msnoise utils hpc status"')
    _write(out_dir, "submit.sh", sub, exe=True)
    _write(out_dir, "cancel.sh",
           ["#!/bin/bash", f"cd {shlex.quote(out_dir)}",
            "# deletes every job of the chain (queued or running)",
            "[ -s jobs.txt ] && qdel $(cut -d' ' -f1 jobs.txt) || true"],
           exe=True)
    return [f for f, _ in chain] + ["env.sh", "submit.sh", "cancel.sh"]


def _write(d, name, lines, exe=False):
    p = os.path.join(d, name)
    with open(p, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    if exe or name.endswith(".pbs"):
        os.chmod(p, 0o755)


_LOG_RE = re.compile(r"^(\d\d)_(.+)_(\d+|next)\.log$")
_END_RE = re.compile(r"end \S+: (\d+) jobs? in ([\d.]+) s(?:, (\d+) failed)?"
                     r"(?:, peak (\d+) MB)?")
_LIMIT_RE = re.compile(r"(walltime|mem|vmem)\S*\s.*exceeded limit", re.I)


def parse_logs(logdir):
    """Per step, what the array tasks did (from ``hpc/logs``).

    :returns: ``{(nn, category): dict}`` with ``tasks`` (log files), ``ended``
        (tasks that logged their end), ``jobs``, ``failed``, ``seconds``
        (per task), ``per_job`` (seconds per job, per task), ``peak_mb``
        (per task) and ``limits`` (PBS 'exceeded limit' lines, any job).
    """
    out = {}
    limits = []
    for f in sorted(os.listdir(logdir)):
        p = os.path.join(logdir, f)
        m = _LOG_RE.match(f)
        if not m:
            # PBS's own output files (job killed: walltime/mem exceeded)
            with contextlib.suppress(OSError):
                limits += [ln.strip() for ln in open(p, errors="replace")
                           if _LIMIT_RE.search(ln)]
            continue
        if m.group(3) == "next":
            continue
        d = out.setdefault((m.group(1), m.group(2)), dict(
            tasks=0, ended=0, jobs=0, failed=0, seconds=[], per_job=[],
            peak_mb=[]))
        d["tasks"] += 1
        ends = [e for e in (_END_RE.search(ln) for ln in open(p, errors="replace"))
                if e]
        if not ends:
            continue
        d["ended"] += 1
        for e in ends:
            n, s = int(e.group(1)), float(e.group(2))
            d["jobs"] += n
            d["failed"] += int(e.group(3) or 0)
            d["seconds"].append(s)
            if n:
                d["per_job"].append(s / n)
            if e.group(4):
                d["peak_mb"].append(int(e.group(4)))
    for d in out.values():
        d["limits"] = limits
    return out


def suggest(d):
    """``(mem, walltime)`` for the next run from :func:`parse_logs` (``None`` if unknown).

    Memory: 1.5 × the largest peak, rounded up to 0.5 GB (at least 1 GB).
    Walltime: 1.5 × the longest task, at least 10 min.
    """
    import math
    mem = wt = None
    if d["peak_mb"]:
        gb = max(1.0, math.ceil(1.5 * max(d["peak_mb"]) / 512) / 2)
        mem = f"{gb:g}gb"
    if d["seconds"]:
        s = max(600, int(1.5 * max(d["seconds"])))
        wt = f"{s // 3600:02d}:{s % 3600 // 60:02d}:00"
    return mem, wt


def _mem_bytes(v):
    """``"2gb"``, ``"500mb"``, ``"1.5GB"`` → bytes (``None`` if not understood)."""
    m = re.fullmatch(r"\s*([\d.]+)\s*([kmgt]?)b?\s*", str(v or ""), re.I)
    if not m:
        return None
    return float(m.group(1)) * 1024 ** "bkmgt".index(m.group(2).lower() or "b")


def preflight(session, plan, sizes, tech, mem=None, mem_per=None):
    """Warnings before writing the job files, and the estimated jobs per step.

    :param sizes: ``{category: array size}``.
    :param mem, mem_per: memory per task (default and ``{category: value}``):
        a warning when a step's estimated peak per job
        (:func:`~msnoise.core.volume.estimate`) exceeds it.
    :returns: ``(warnings, est_jobs)``: list of strings, ``{category: n}``
        (job rows estimated by :func:`~msnoise.core.volume.estimate`).
    """
    warns, est = [], {}
    n_max = max(sizes.values(), default=1)
    peak = {}
    with contextlib.suppress(Exception):   # estimates never block the files
        from .volume import estimate
        for s in estimate(session)["steps"]:
            est[s["category"]] = est.get(s["category"], 0) + s["rows"]
            peak[s["category"]] = max(peak.get(s["category"], 0), s.get("memory", 0))
    mem_per = mem_per or {}
    for cat in sizes:
        lim = _mem_bytes(mem_per.get(cat, mem)) if (mem or cat in mem_per) else None
        if lim and peak.get(cat, 0) > lim:
            gb = math.ceil(1.3 * peak[cat] / 2 ** 29) / 2
            warns.append(f"{cat}: about {peak[cat] / 2 ** 30:.1f} GB per job (estimate), "
                         f"above the {mem_per.get(cat, mem)} per task: the tasks "
                         f"risk being killed (--mem {cat}={gb:g}gb"
                         + (", or fewer pairs per job: msnoise cc compute-cc --chunk-size"
                            if cat == "cc" else "")
                         + ").")
    for cat, n in sizes.items():
        if est.get(cat) and n > 2 * est[cat]:
            warns.append(f"{cat}: {n} tasks for about {est[cat]} jobs: most "
                         f"tasks will find nothing (--tasks {cat}={est[cat]}).")
    with contextlib.suppress(Exception):
        from .checks import check_project
        for i in check_project(session, disk=True):
            if i.code in ("global.disk", "global.files", "global.memory",
                          "global.db_network"):
                warns.append(f"{i.message} {i.fix}".strip())
    if tech in (2, 3):
        with contextlib.suppress(Exception):
            from sqlalchemy import text
            q = ("SHOW max_connections" if tech == 3
                 else "SELECT @@max_connections")
            mc = int(session.execute(text(q)).scalar())
            if mc < n_max + 20:
                warns.append(f"Database max_connections = {mc}: below the "
                             f"largest array ({n_max}) + 20. Raise it on the "
                             f"server, or use smaller arrays.")
    with contextlib.suppress(Exception):
        from .fdsn import is_remote_source
        from ..msnoise_table_def import DataSource
        remote = any(is_remote_source(d.uri or "")
                     for d in session.query(DataSource))
        n_pre = sizes.get("preprocess", 0)
        if remote and n_pre > 50:
            warns.append(f"preprocess downloads from FDSN with {n_pre} tasks "
                         f"at once: data centres throttle or refuse that "
                         f"(--tasks preprocess=50).")
    return warns, est
