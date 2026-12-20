"""PBS Pro / OpenPBS job files: the workflow as one job array per step.

Per step: ``NN_<step>.pbs``, an array of single-core workers (they claim jobs
until none is left), then ``NN_<step>_next.pbs`` (``afterany``) which puts
the jobs of killed tasks back to To do, finishes them and runs
``new-jobs --after <step>``. ``submit.sh`` submits the chain from the login
node (compute nodes need not run ``qsub``), ``cancel.sh`` deletes it.

Use PostgreSQL (MSNoiseDB) or MySQL with ``max_connections`` above the
largest array, not SQLite. CLI: ``msnoise utils hpc``.
"""
import os
import shlex

__all__ = ["parse_per_step", "write_pbs_chain"]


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

    chain = []   # (file, kind)
    for i, step in enumerate(plan, 1):
        cat = step.category
        nn = f"{i:02d}_{cat}"
        n = int(tasks.get(cat, max_tasks))
        if i == 1 and step.job_count and cat not in tasks:
            n = min(n, int(step.job_count))
        n = max(1, n)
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
