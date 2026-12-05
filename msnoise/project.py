"""MSNoiseProject — unified entry point for accessing MSNoise results.

:class:`MSNoiseProject` is the single entry point for reading MSNoise results
— regardless of whether data lives in a local live project, a project archive
on disk, or a paper from the MSNoise Reproducible Papers registry.

All three paths converge on the same API::

    # A — live project (cwd contains db.ini)
    from msnoise.project import MSNoiseProject
    project = MSNoiseProject.from_current()

    # B — local project archive
    project = MSNoiseProject.from_archive("level_stack.tar.zst")

    # C — MSNoise Reproducible Papers (auto-download)
    from msnoise.papers import MRP
    project = MRP().get_paper("2016_DePlaen_PitonDeLaFournaise").get_project("stack")

    # identical from here — all three paths
    for result in project.list("stack"):
        ds = result.get_ccf()


Project archives vs result bundles
------------------------------------

Two distinct archive types exist in MSNoise 2.x:

* **Project archive** (``.tar.zst``) — full multi-lineage project at a given
  *entry level*, containing all filter / stack branches.  Produced by
  ``msnoise project export``, consumed by ``msnoise project import`` or
  :meth:`MSNoiseProject.from_archive`.

* **Result bundle** (directory or ``.zip``) — single-lineage portable export:
  ``params.yaml`` + ``_output/``.  Produced and consumed by
  :meth:`~msnoise.results.MSNoiseResult.export_bundle` /
  :meth:`~msnoise.results.MSNoiseResult.from_bundle`.

Entry levels
------------

A project archive is created at a specific *entry level* — the lowest
pipeline step whose outputs are included.

================  ===========================================  ===========================
Level             What is bundled                              Resume from …
================  ===========================================  ===========================
``preprocess``    Preprocessed waveforms                       ``cc`` onwards
``psd``           PSDs + PSD RMS                               PSD plots / notebooks
``cc``            Raw CCF NetCDFs                              ``stack`` + ``refstack``
``stack``         Stacked CCFs + reference stacks              ``mwcs``, ``stretching``, ``wavelet``
``mwcs``          MWCS + DTT outputs                           ``mwcs_dtt_dvv``
``stretching``    Stretching outputs                           ``stretching_dvv``
``wavelet``       WCT + WCT-DTT outputs                        ``wavelet_dtt_dvv``
``dvv``           Final dv/v aggregates + per-pair series      Notebooks only
================  ===========================================  ===========================

``stack`` and ``refstack`` outputs are always bundled together.

Exporting a project archive
----------------------------

Run from the project root after the pipeline has finished::

    msnoise project export --level stack --output /data/level_stack.tar.zst

The command prints the archive SHA-256 to paste into ``bundle_pointer.yaml``.
The archived ``project.yaml`` is exported from the project database at that
moment; the outputs are stored under ``OUTPUT/``.

Python equivalent::

    from msnoise.core.project_io import export_project
    sha = export_project("/path/to/project", "stack", "/data/level_stack.tar.zst")

Importing a project archive
----------------------------

Download, verify, extract, and initialise the database in one step::

    msnoise project import \\
        --from bundle_pointer.yaml \\
        --level stack \\
        --project-dir ./my_project \\
        --with-jobs

``--with-jobs`` reconstructs ``flag=D`` jobs from the ``_output/`` tree so
the pipeline can be resumed immediately afterwards::

    msnoise new_jobs --after refstack   # printed by the import

Reading results without a database
------------------------------------

:meth:`MSNoiseProject.list` is always filesystem-based — no database needed::

    project = MSNoiseProject.from_project_dir("/path/to/extracted")
    results = project.list("stack")

    for result in results:
        print(result.lineage_names)   # ['preprocess_1', ..., 'stack_1']
        ds = result.get_ccf(component="ZZ", mov_stack=("1D", "1D"))

    # Traverse to child steps (folder scan, no DB)
    for result in results:
        for branch in result.branches():
            print(branch.category, branch.lineage_names[-1])

Resuming the pipeline
----------------------

To continue running the pipeline after importing an archive::

    # via CLI (recommended)
    msnoise project import --from bundle_pointer.yaml --level stack \\
        --project-dir ./my_project --with-jobs

    # via Python
    project = MSNoiseProject.from_archive("level_stack.tar.zst",
                                          project_dir="./my_project")
    project.init_db(with_jobs=True)
    db = project.db   # SQLAlchemy session now available
"""
from __future__ import annotations

import os
import tempfile
from pathlib import Path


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

    # ------------------------------------------------------------------ #
    # Constructors                                                         #
    # ------------------------------------------------------------------ #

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

        project_dir = Path(project_dir).resolve()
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

    # ------------------------------------------------------------------ #
    # DB access                                                            #
    # ------------------------------------------------------------------ #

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

    # ------------------------------------------------------------------ #
    # DB initialisation                                                   #
    # ------------------------------------------------------------------ #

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

    # ------------------------------------------------------------------ #
    # Result access                                                       #
    # ------------------------------------------------------------------ #

    def list(self, category: str) -> list:
        """Return all computed :class:`~msnoise.results.MSNoiseResult` objects
        for *category*.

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

