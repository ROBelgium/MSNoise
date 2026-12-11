"""Create and run small MSNoise projects from Python (notebooks, scripts).

These helpers run the ``msnoise`` command line, exactly as a user would, in
a project folder, and return its output:

>>> from msnoise.demo import project                    # doctest: +SKIP
>>> p = project.create("/tmp/demo", data="/path/to/SDS")  # doctest: +SKIP
>>> project.msnoise(p, "config", "set", "filter.freqmin", "0.5")  # doctest: +SKIP
>>> project.msnoise(p, "utils", "run-workflow")         # doctest: +SKIP
"""
import os
import pathlib
import shutil
import subprocess
import sys

__all__ = ["msnoise", "create"]


def _bin():
    b = pathlib.Path(sys.executable).parent / "msnoise"
    return str(b) if b.exists() else (shutil.which("msnoise") or "msnoise")


def msnoise(folder, *args, check=True, quiet=True):
    """Run ``msnoise <args>`` in *folder*; returns the output (str).

    :param check: raise ``RuntimeError`` (with the output) on failure.
    """
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    r = subprocess.run([_bin(), *map(str, args)], cwd=str(folder),
                       capture_output=True, text=True, encoding="utf-8",
                       errors="replace", env=env)
    out = r.stdout + r.stderr
    if check and r.returncode != 0:
        raise RuntimeError(f"msnoise {' '.join(map(str, args))} failed:\n{out}")
    if not quiet:
        print(out)
    return out


def create(folder, data, structure="SDS", stations=None, config=None,
           stationxml=None, startdate=None, enddate=None, overwrite=True):
    """Create a SQLite project in *folder* reading the archive *data*.

    :param stations: ``{"NET.STA": (x, y)}`` added by hand (coordinates in
        degrees, or UTM metres with ``config["…coordinates"]``), or None.
    :param stationxml: StationXML files to import instead (stations,
        coordinates, responses).
    :param config: ``{"category.name": value}`` set before scanning.
    :param startdate, enddate: processing period (YYYY-MM-DD).
    :returns: the project folder (:class:`pathlib.Path`).
    """
    folder = pathlib.Path(folder)
    if overwrite and folder.exists():
        shutil.rmtree(folder)
    folder.mkdir(parents=True, exist_ok=True)
    msnoise(folder, "db", "init", "--tech", "1", "-y")
    msnoise(folder, "datasource", "set", "local", "--uri", os.path.abspath(data),
            "--structure", structure)
    if stationxml:
        msnoise(folder, "utils", "import-stationxml", *stationxml)
    for code, xy in (stations or {}).items():
        args = ["station", "add", code]
        if xy is not None:
            args += ["--x", xy[0], "--y", xy[1]]
            if len(xy) > 2:
                args += ["--coordinates", xy[2]]
        msnoise(folder, *args)
    if startdate:
        msnoise(folder, "config", "set", "global.startdate", startdate)
    if enddate:
        msnoise(folder, "config", "set", "global.enddate", enddate)
    for k, v in (config or {}).items():
        msnoise(folder, "config", "set", k, v)
    msnoise(folder, "scan-archive", "--init")
    msnoise(folder, "db", "update-loc-chan")   # location codes / channels found
    # --force: a demo project is small or run partly; the disk check of
    # new-jobs --init (whole workflow, uncompressed) would leave it without jobs
    out = msnoise(folder, "new-jobs", "--init", "--force")
    if "[ERROR]" in out:
        raise RuntimeError(f"msnoise new-jobs:\n{out}")
    return folder
