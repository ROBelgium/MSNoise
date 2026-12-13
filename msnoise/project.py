"""MSNoise projects: creation, portable archives, result access.

``MSNoiseProject`` (guide: :ref:`msnoise_project`) is the unified entry
point: create a project from scratch with :meth:`MSNoiseProject.create`,
run CLI commands in it with :meth:`MSNoiseProject.run` (or the module-level
:func:`run_cli`), and read results with :meth:`MSNoiseProject.list`.
"""
from __future__ import annotations

import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

__all__ = ["MSNoiseProject", "run_cli"]


def _bin():
    """The ``msnoise`` command of this Python (no PATH or ``.exe`` lookup)."""
    return [sys.executable, "-c", "import sys; sys.argv[0] = 'msnoise'; "
            "from msnoise.scripts.msnoise import run; run()"]


def _clear_project(folder, data):
    """Delete what MSNoise created in the project *folder*, nothing else.

    ``db.ini``, its SQLite file, the output folder (``global.output_folder``)
    and the step logs (``logs/``), each only when inside *folder*. Refused for
    a server database, or an output folder holding *data* or the cwd.
    :returns: the paths deleted.
    """
    from .core.config import get_config
    from .core.db import connect, read_db_inifile
    ini = read_db_inifile(str(folder / "db.ini"))
    if int(ini.tech) != 1:
        raise ValueError(f"overwrite=True: {folder} uses a database server; "
                         "drop the database yourself, nothing deleted.")
    db = connect(str(folder / "db.ini"))
    try:
        out = folder / str(get_config(db, "output_folder") or "OUTPUT")
    finally:
        db.close()
        db.get_bind().dispose()      # Windows: an open connection locks the file
    # the SQLite file first: locked (a project still open), nothing is deleted
    targets = [folder / ini.hostname, folder / "db.ini", out, folder / "logs"]
    keep = [Path.cwd().resolve()] + ([Path(data).resolve()] if data else [])
    for t in targets:
        t = t.resolve()
        if folder not in t.parents:
            raise ValueError(f"overwrite=True: {t} is outside {folder}; nothing deleted.")
        for k in keep:
            if t.is_dir() and (k == t or t in k.parents):
                raise ValueError(f"overwrite=True: {t} contains {k}; nothing deleted.")
    try:
        if targets[0].exists():
            targets[0].unlink()
    except PermissionError as e:
        raise PermissionError(f"overwrite=True: {targets[0]} is in use (a project "
                              f"still open? p.close()); nothing deleted.") from e
    deleted = [targets[0]]
    for t in targets[1:]:
        if t.is_dir():
            shutil.rmtree(t)
        elif t.exists():
            t.unlink()
        else:
            continue
        deleted.append(t)
    return deleted


def run_cli(folder, command, *args, check=True, quiet=True):
    """Run ``msnoise <command>`` in *folder*; returns the output (str).

    *folder* may be a path or an :class:`MSNoiseProject`.  *command* is a
    single string (``"utils run-workflow --until cc"``, split like a shell
    line: give paths and values with spaces as separate arguments) or the
    first of several arguments (``"utils", "run-workflow"``).

    :param check: raise ``RuntimeError`` (with the output) on failure.
    """
    import shlex
    folder = getattr(folder, "project_dir", folder)
    # Windows: posix=False keeps the backslashes of paths (quotes stripped)
    parts = ([t.strip('"') for t in shlex.split(command, posix=False)]
             if os.name == "nt" else shlex.split(command)) \
        if isinstance(command, str) else [command]
    args = (*parts, *args)
    env = dict(os.environ, PYTHONIOENCODING="utf-8")
    r = subprocess.run([*_bin(), *map(str, args)], cwd=str(folder),
                       capture_output=True, text=True, encoding="utf-8",
                       errors="replace", env=env)
    out = r.stdout + r.stderr
    if check and r.returncode != 0:
        raise RuntimeError(f"msnoise {' '.join(map(str, args))} failed:\n{out}")
    if not quiet:
        print(out)
    return out


class MSNoiseProject:
    """Unified entry point for accessing MSNoise results.

    Attributes
    ----------
    project_dir : str
        Absolute path to the project root directory.  Contains
        ``project.yaml`` and (after :meth:`init_db`) ``db.ini``.
    """

    def __init__(
        self,
        project_dir: str | Path,
        _db=None,
        _tmpdir=None,
        _imported_levels: "list[str] | None" = None,
    ) -> None:
        self.project_dir: str = str(Path(project_dir).resolve())
        self._db = _db
        self._tmpdir = _tmpdir  # TemporaryDirectory kept alive if archive extracted to temp
        self._imported_levels = _imported_levels  # set when created via from_archive / import
        self._live = False  # from_current: list() reads the database

    # ------------------------------------------------------------------
    # Constructors
    # ------------------------------------------------------------------

    @classmethod
    def create(cls, folder, data=None, structure="SDS", stations=None,
               config=None, stationxml=None, startdate=None, enddate=None,
               from_yaml=None, overwrite=False, init=True,
               force=True) -> "MSNoiseProject":
        """Create a SQLite project in *folder* reading the archive *data*.

        The command line as a user would run it: ``db init`` (``--from-yaml``
        with *from_yaml*; *data* then optional), *data* as data source 1,
        *stations* ``{"NET.STA": (x, y[, "UTM"])}`` or *stationxml*, the
        period, *config* ``{"category.name": value}``; with *init* the
        initial jobs (``--force``: no disk-size check). Large archives:
        ``init=False``, then :meth:`scan_archive` and :meth:`new_jobs`.
        An existing project raises :exc:`FileExistsError`; *overwrite*
        deletes only its MSNoise files (:func:`_clear_project`).

        :returns: the live project (as :meth:`from_current`).
        """
        if data is None and from_yaml is None:
            raise ValueError("create(): give the archive *data*, or a project "
                             "YAML (from_yaml) with its data sources")
        folder = Path(folder).resolve()
        data = os.path.abspath(data) if data is not None else None
        from_yaml = os.path.abspath(from_yaml) if from_yaml else None
        if (folder / "db.ini").exists():
            if not overwrite:
                raise FileExistsError(
                    f"{folder} is already an MSNoise project. Open it with "
                    f"MSNoiseProject.from_current({str(folder)!r}), reset "
                    f"steps with p.reset(...), or pass overwrite=True to "
                    f"delete its database, outputs and logs (other files kept).")
            _clear_project(folder, data)
        folder.mkdir(parents=True, exist_ok=True)
        run_cli(folder, "db", "init", "--tech", "1", "-y",
                *(["--from-yaml", from_yaml] if from_yaml else []))
        if data is not None:
            # data source 1: "local" of db init, or the first of the YAML
            run_cli(folder, "datasource", "set", "1", "--uri", data,
                    "--structure", structure)
        if stationxml:
            # absolute: the commands run in *folder*
            run_cli(folder, "utils", "import-stationxml",
                    *(os.path.abspath(f) for f in stationxml))
        for code, xy in (stations or {}).items():
            args = ["station", "add", code]
            if xy is not None:
                args += ["--x", xy[0], "--y", xy[1]]
                if len(xy) > 2:
                    args += ["--coordinates", xy[2]]
            run_cli(folder, *args)
        if startdate:
            run_cli(folder, "config", "set", "global.startdate", startdate)
        if enddate:
            run_cli(folder, "config", "set", "global.enddate", enddate)
        for k, v in (config or {}).items():
            run_cli(folder, "config", "set", k, v)
        p = cls.from_current(folder)
        if init:
            p._initial_jobs(force)
        return p

    def _initial_jobs(self, force):
        """Initial jobs: scan + ``new-jobs --init``, or ``create-jobs`` (FDSN)."""
        local, remote = self._source_kinds()
        if local:
            self.run("scan-archive --init")
            self.run("db update-loc-chan")   # location codes / channels found
            out = self.run("new-jobs --init" + (" --force" if force else ""))
            if "[ERROR]" in out:
                raise RuntimeError(f"msnoise new-jobs:\n{out}")
        if remote:
            start, end = self._period()
            self.run("utils", "create-jobs", "preprocess", "--date-range", start, end)

    def _source_kinds(self):
        """``(local, remote)``: the project has local / FDSN-EIDA data sources."""
        from .core.fdsn import is_remote_source
        from .msnoise_table_def import DataSource
        uris = [d.uri or "" for d in self.db.query(DataSource)]
        remote = [is_remote_source(u) for u in uris]
        return (not all(remote)) if uris else True, any(remote)

    def _period(self):
        """``(startdate, enddate)`` of the project; ValueError when unset."""
        from .core.config import get_config
        start = str(get_config(self.db, "startdate"))[:10]
        end = str(get_config(self.db, "enddate"))[:10]
        if start.startswith("1970") or end.startswith("2100"):
            raise ValueError("FDSN/EIDA data source: set startdate and enddate "
                             "(arguments or YAML) to create the jobs")
        return start, end

    def run(self, command, *args, check=True, quiet=True) -> str:
        """Run ``msnoise <command>`` in this project; returns the output (str).

        Accepts a single string (``p.run("cc compute-cc")``) or separate
        arguments (``p.run("cc", "compute-cc")``).  For the common
        operations, prefer the named methods: :meth:`run_workflow`,
        :meth:`info`, :meth:`config_set`, :meth:`config_check`,
        :meth:`scan_archive`, :meth:`new_jobs`, :meth:`reset`.
        """
        return run_cli(self, command, *args, check=check, quiet=quiet)

    def close(self) -> None:
        """Close the database connection (releases the SQLite file)."""
        if self._db is not None:
            self._db.close()
            self._db.get_bind().dispose()
            self._db = None
            self._live = False

    # ------------------------------------------------------------------
    # Named wrappers for the common CLI commands
    # ------------------------------------------------------------------

    def run_workflow(self, *args, **kwargs) -> str:
        """``msnoise utils run-workflow`` — e.g. ``p.run_workflow("--until", "cc")``."""
        return self.run("utils run-workflow", *args, **kwargs)

    def info(self, jobs=True, **kwargs) -> str:
        """``msnoise info`` (with ``-j`` by default: job counts per step)."""
        return self.run("info -j" if jobs else "info", **kwargs)

    def config_set(self, key, value, **kwargs) -> str:
        """``msnoise config set <key> <value>`` — e.g. ``p.config_set("cc.keep_all", "Y")``."""
        return self.run("config", "set", key, value, **kwargs)

    def config_check(self, **kwargs) -> str:
        """``msnoise config check``."""
        return self.run("config check", **kwargs)

    def scan_archive(self, init=False, **kwargs) -> str:
        """``msnoise scan-archive`` (``init=True`` → ``--init``)."""
        return self.run("scan-archive --init" if init else "scan-archive", **kwargs)

    def new_jobs(self, init=False, force=False, **kwargs) -> str:
        """``msnoise new-jobs`` (``init=True`` → ``--init``)."""
        cmd = "new-jobs" + (" --init" if init else "") + (" --force" if force else "")
        return self.run(cmd, **kwargs)

    def reset(self, *steps, **kwargs) -> str:
        """``msnoise reset <steps...>`` — e.g. ``p.reset("cc", "-a")``."""
        return self.run("reset", *steps, **kwargs)

    @classmethod
    def from_current(cls, project_dir: str | Path = ".") -> "MSNoiseProject":
        """Load a live project from *project_dir* (default: current directory).

        Reads ``db.ini`` and connects to the existing database.  The returned
        object has ``_db`` populated and is ready for pipeline operations as
        well as result access.

        :param project_dir: Path containing ``db.ini``.  Defaults to ``"."``.
        :raises FileNotFoundError: if ``db.ini`` is absent from *project_dir*.
        """
        from .core.db import connect

        project_dir = Path(getattr(project_dir, "project_dir", project_dir)).resolve()
        inifile = project_dir / "db.ini"
        if not inifile.exists():
            raise FileNotFoundError(
                f"db.ini not found in {project_dir}. "
                "Is this an MSNoise project directory?"
            )
        db = connect(inifile=str(inifile))
        inst = cls(project_dir, _db=db)
        inst._live = True
        return inst

    @classmethod
    def from_archive(
        cls,
        path: "str | Path | list",
        project_dir: "str | Path | None" = None,
    ) -> "MSNoiseProject":
        """Load a project from one or more ``.tar.zst`` project archives.

        If *project_dir* is ``None`` the archive(s) are extracted into a
        temporary directory kept alive for the lifetime of the returned object.
        Pass an explicit *project_dir* for a persistent extraction.

        When a list of archives is supplied they are all extracted into the
        **same** *project_dir* — their ``_output/`` trees never overlap, so
        the result is a composite project equivalent to having run every
        bundled level locally.

        :param path:        Path **or list of paths** to ``.tar.zst`` archive(s).
        :param project_dir: Destination directory.  ``None`` → auto temp dir.
        :returns:           :class:`MSNoiseProject` with ``_db=None``.
        """
        from .core.project_io import extract_archive

        _tmpdir = None
        if project_dir is None:
            _tmpdir = tempfile.TemporaryDirectory(prefix="msnoise_project_")
            project_dir = _tmpdir.name

        paths = [path] if isinstance(path, (str, Path)) else list(path)
        root = None
        for p in paths:
            root = extract_archive(p, project_dir)

        return cls(root, _tmpdir=_tmpdir)

    @classmethod
    def from_project_dir(cls, project_dir: str | Path) -> "MSNoiseProject":
        """Point at an already-extracted project directory (no DB).

        Use when the archive has already been extracted manually or by a
        previous call to :meth:`from_archive` with a persistent *project_dir*.

        :param project_dir: Path containing ``project.yaml``.
        :raises FileNotFoundError: if ``project.yaml`` is absent.
        """
        project_dir = Path(project_dir).resolve()
        if not (project_dir / "project.yaml").exists():
            raise FileNotFoundError(
                f"project.yaml not found in {project_dir}. "
                "Is this an extracted MSNoise project archive?"
            )
        return cls(project_dir)

    # ------------------------------------------------------------------
    # DB access
    # ------------------------------------------------------------------

    @property
    def db(self):
        """SQLAlchemy session.  Raises :exc:`RuntimeError` if not initialised.

        Call :meth:`init_db` first, or use :meth:`from_current` which
        connects automatically.
        """
        if self._db is None:
            raise RuntimeError(
                "No database connection.  Call init_db() first, or load the "
                "project with from_current() which connects automatically."
            )
        return self._db

    # ------------------------------------------------------------------
    # DB initialisation
    # ------------------------------------------------------------------

    def init_db(self, with_jobs: bool = False) -> None:
        """Initialise the project database from ``project.yaml``.

        Runs ``msnoise db init --from-yaml project.yaml`` in
        :attr:`project_dir`, then connects to the created database.

        :param with_jobs: If ``True``, also reconstruct ``flag=D`` jobs from
                          the outputs of every imported level.  Only needed
                          to continue the pipeline after an import.
        """
        import subprocess
        from .core.db import connect

        yaml_path = os.path.join(self.project_dir, "project.yaml")
        if not os.path.isfile(yaml_path):
            raise FileNotFoundError(
                f"project.yaml not found in {self.project_dir}"
            )

        subprocess.run(
            ["msnoise", "db", "init", "-y", "--from-yaml", yaml_path],
            cwd=self.project_dir,
            check=True,
        )

        inifile = os.path.join(self.project_dir, "db.ini")
        self._db = connect(inifile=inifile)

        if with_jobs:
            from .core.project_io import (reconstruct_jobs_from_filesystem,
                                          imported_levels)
            from .msnoise_table_def import declare_tables
            levels = self._imported_levels or imported_levels(self.project_dir)
            total = sum(
                reconstruct_jobs_from_filesystem(
                    self._db, declare_tables(), level=lv, root=self.project_dir)
                for lv in levels)
            print(f"Reconstructed {total} flag=D jobs from filesystem "
                  f"(levels={levels}).")

    # ------------------------------------------------------------------
    # Result access
    # ------------------------------------------------------------------

    def list(self, category: str) -> list:
        """All computed :class:`~msnoise.results.MSNoiseResult` of *category*.

        Live project (:meth:`from_current`): the database lineages, as
        :meth:`MSNoiseResult.list <msnoise.results.MSNoiseResult.list>`.
        Otherwise filesystem-based, no database: scans the output folder
        (``global_1.output_folder`` of ``project.yaml``) for ``<category>_N``
        folders holding an ``_output/`` folder.  Parameters are built from
        ``project.yaml`` with the same types as the live path.  ``cc`` (or
        ``filter``) returns one result per CC frequency band (``filter_N``).

        :param category: Step category, e.g. ``"stack"``.
        :returns: :class:`~msnoise.results.MSNoiseResult` list (``_db=None``),
                  sorted by lineage.
        :raises FileNotFoundError: if ``project.yaml`` is absent.
        """
        from .core.project_io import (build_params_from_project_yaml,
                                      load_project_yaml, output_root,
                                      scan_lineages, yaml_scopes)
        from .results import MSNoiseResult

        if self._live:
            return MSNoiseResult.list(self._db, category)
        doc = load_project_yaml(self.project_dir)
        root = output_root(self.project_dir, doc)

        def factory(names):
            return build_params_from_project_yaml(doc, names, root)

        return [MSNoiseResult._from_folder(names, str(root), factory)
                for names, _ in scan_lineages(root, category,
                                              yaml_scopes(doc))]

    def get_stations(self) -> list:
        """Return station list as :class:`obspy.core.util.attribdict.AttribDict` objects.

        If a DB session is available (:meth:`from_current`), queries the
        ``Station`` table.  Otherwise parses ``project.yaml`` from
        :attr:`project_dir` — works in DB-free archive mode.

        Each item exposes ``net``, ``sta``, ``X``, ``Y``, ``altitude``,
        ``coordinates`` attributes, compatible with
        :func:`~msnoise.core.stations.get_interstation_distance`.
        """
        from obspy.core.util.attribdict import AttribDict

        if self._db is not None:
            from msnoise.api import get_stations as _get_stations
            return list(_get_stations(self._db))

        import yaml
        yaml_path = Path(self.project_dir) / "project.yaml"
        if not yaml_path.exists():
            raise FileNotFoundError(
                f"project.yaml not found in {self.project_dir}. "
                "Connect a DB via init_db() or ensure project.yaml exists."
            )
        with open(yaml_path, encoding="utf-8") as fh:
            doc = yaml.safe_load(fh)
        return [AttribDict(s) for s in doc.get("stations", [])]

    def get_distance(self, pair: str) -> float:
        """Return interstation distance in km for *pair*.

        :param pair: Station pair in ``"NET.STA.LOC:NET.STA.LOC"`` format.
        :returns: Distance in kilometres.
        :raises KeyError: if either station is not found.
        """
        from msnoise.core.stations import get_interstation_distance

        sta1_id, sta2_id = pair.split(":")
        n1, s1 = sta1_id.split(".")[:2]
        n2, s2 = sta2_id.split(".")[:2]

        stations = {f"{st.net}.{st.sta}": st for st in self.get_stations()}
        key1, key2 = f"{n1}.{s1}", f"{n2}.{s2}"
        if key1 not in stations:
            raise KeyError(f"Station {key1!r} not found in project")
        if key2 not in stations:
            raise KeyError(f"Station {key2!r} not found in project")

        st1, st2 = stations[key1], stations[key2]
        coords = getattr(st1, "coordinates", "DEG")
        return get_interstation_distance(st1, st2, coordinates=coords)

