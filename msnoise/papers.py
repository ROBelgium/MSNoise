"""Reproducible papers registry (guide: :ref:`msnoise_papers`)."""
from __future__ import annotations

import contextlib
from pathlib import Path
from typing import Optional

# Exceptions

class LevelNotAvailable(KeyError):
    """Raised when a requested bundle level is absent from ``bundle_pointer.yaml``."""


class AmbiguousProject(ValueError):
    """A paper has several project files and no ``project=`` was given.

    Raised by :meth:`MRPPaper.get_project`.
    """


# Registry URL

_REGISTRY_BASE = (
    "https://raw.githubusercontent.com/ROBelgium/"
    "MSNoise_Reproducible_Papers/main"
)
_REGISTRY_URL = f"{_REGISTRY_BASE}/registry.yaml"


# MRP

class MRP:
    """Client for the MSNoise Reproducible Papers registry.

    :param cache_dir:      Local directory used to cache downloaded files.
                           Defaults to the platform user-cache directory for
                           ``"msnoise-mrp"`` (e.g. ``~/.cache/msnoise-mrp``
                           on Linux).
    :param force_refresh:  If ``True``, re-download ``registry.yaml`` even if
                           a cached copy exists.  Downloaded paper archives are
                           *never* re-downloaded; use :meth:`clear_cache` to
                           force a fresh download.
    """

    def __init__(
        self,
        cache_dir: Optional[str | Path] = None,
        force_refresh: bool = False,
    ) -> None:
        import platformdirs

        if cache_dir is None:
            cache_dir = platformdirs.user_cache_dir("msnoise-mrp")
        self.cache_dir = Path(cache_dir)
        self.cache_dir.mkdir(parents=True, exist_ok=True)

        self._registry: dict = self._fetch_registry(force_refresh)

    # ------------------------------------------------------------------
    # Registry
    # ------------------------------------------------------------------

    def _fetch_registry(self, force_refresh: bool) -> dict:
        """Download (or load from cache) ``registry.yaml``."""
        import yaml

        registry_cache = self.cache_dir / "registry.yaml"
        if force_refresh or not registry_cache.exists():
            self._download(_REGISTRY_URL, registry_cache)
        with open(registry_cache, encoding="utf-8") as fh:
            return yaml.safe_load(fh)

    @staticmethod
    def _download(url: str, dest: Path) -> None:
        """Download *url* to *dest* using urllib (no extra deps).

        Supports ``http://``, ``https://``, and ``ftp://`` URLs (Python's
        urllib includes a native FTP handler).  A progress line is printed
        to stdout for files larger than 1 MB.
        """
        import urllib.request
        import sys
        from urllib.parse import urlsplit

        # file:// and other schemes would copy any local file into the cache
        if urlsplit(url).scheme not in ("https", "http", "ftp"):
            raise ValueError(f"{url!r}: only https, http and ftp URLs are downloaded")
        dest.parent.mkdir(parents=True, exist_ok=True)
        tmp = dest.with_suffix(".tmp")

        last = [-1]

        def _reporthook(block_num, block_size, total_size):
            # one line per 10 % (a notebook keeps every "\r" update)
            if total_size < 1e6:
                return
            pct = min(100, block_num * block_size * 100 // total_size)
            if pct // 10 > last[0]:
                last[0] = pct // 10
                sys.stdout.write(f"  {pct:3d}%  {min(block_num * block_size, total_size) / 1e6:.1f}"
                                 f" / {total_size / 1e6:.1f} MB\n")
                sys.stdout.flush()

        try:
            urllib.request.urlretrieve(url, str(tmp), reporthook=_reporthook)
            tmp.replace(dest)
        except Exception:
            tmp.unlink(missing_ok=True)
            raise

    def _papers(self) -> list[dict]:
        return self._registry.get("papers", [])

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def list_papers(self) -> None:
        """Pretty-print a table of available papers."""
        papers = self._papers()
        if not papers:
            print("No papers found in registry.")
            return

        header = f"{'ID':<50} {'Year':>4}  {'Net':<8}  {'Levels':<30}  {'✓'}"
        print(header)
        print("-" * len(header))
        for p in papers:
            levels = ", ".join(p.get("levels_available", []))
            validated = "✅" if p.get("validated") else "  "
            print(
                f"{p['id']:<50} {p.get('year', ''):>4}  "
                f"{p.get('network', ''):.<8}  {levels:<30}  {validated}"
            )

    def _examples(self) -> list[dict]:
        return self._registry.get("examples") or []

    def list_examples(self) -> None:
        """Pretty-print the examples (case studies, small tests, tutorial data)."""
        examples = self._examples()
        if not examples:
            print("No examples in registry.")
            return
        for e in examples:
            print(f"{e['id']:<40} {e.get('kind', ''):<11} {e.get('short_description', '')}")

    def get_paper(self, paper_id: str) -> "MRPPaper":
        """Fetch a paper's metadata and return an :class:`MRPPaper` object.

        Downloads its project files, ``meta.yaml`` and ``bundle_pointer.yaml``
        (if present) from the registry into the local cache.

        :param paper_id: Folder name in the registry, e.g.
                         ``"2016_DePlaen_PitonDeLaFournaise"``.
        :raises KeyError: if *paper_id* is not listed in the registry.
        """
        return self._get("papers", paper_id)

    def get_example(self, example_id: str) -> "MRPPaper":
        """As :meth:`get_paper`, for an entry of ``examples/``.

        A case study, small test or tutorial data, e.g. ``"2019_Ridgecrest"``.
        """
        return self._get("examples", example_id)

    def _get(self, kind: str, entry_id: str) -> "MRPPaper":
        entries = self._registry.get(kind) or []
        ids = [p["id"] for p in entries]
        if entry_id not in ids:
            # the cached registry may predate this entry: refresh once
            self._registry = self._fetch_registry(force_refresh=True)
            entries = self._registry.get(kind) or []
            ids = [p["id"] for p in entries]
        if entry_id not in ids:
            raise KeyError(f"{entry_id!r} not in registry {kind}.  Available: {ids}")
        entry = next(p for p in entries if p["id"] == entry_id)

        paper_cache = self.cache_dir / entry_id
        paper_cache.mkdir(parents=True, exist_ok=True)
        base = f"{_REGISTRY_BASE}/{kind}/{entry_id}"

        # Always refresh small metadata files
        for fname in ("meta.yaml", "bundle_pointer.yaml"):
            dest = paper_cache / fname
            # HTTP 404 etc.: bundle_pointer.yaml is optional
            with contextlib.suppress(OSError):
                self._download(f"{base}/{fname}", dest)

        # project files: the registry's projects list (older registries:
        # project_files, or project.yaml)
        runs = entry.get("projects") or []
        files = ([r["file"] for r in runs] or entry.get("project_files")
                 or ["project.yaml"])
        for pf in files:
            # a name from the remote registry: no folder, no "..", no escape
            if Path(pf).name != pf or pf in ("", ".", ".."):
                raise ValueError(f"{entry_id}: invalid project file name {pf!r} in the registry")
            dest = paper_cache / pf
            if not dest.exists():
                with contextlib.suppress(OSError):   # not in the registry
                    self._download(f"{base}/{pf}", dest)

        return MRPPaper(entry_id, paper_cache, self, runs=runs)

    def clear_cache(self, paper_id: Optional[str] = None) -> None:
        """Delete downloaded archives from the local cache.

        Registry cache (``registry.yaml``) and metadata files are *never*
        deleted: only ``.tar.zst`` archives.

        :param paper_id: Delete archives for this paper only.  ``None``
                         (default) deletes all paper archives.
        """
        total_freed = 0
        if paper_id is not None:
            dirs = [self.cache_dir / paper_id]
        else:
            dirs = [
                self.cache_dir / p["id"]
                for p in self._papers() + self._examples()
                if (self.cache_dir / p["id"]).is_dir()
            ]

        for paper_dir in dirs:
            for f in paper_dir.rglob("*.tar.zst"):
                size = f.stat().st_size
                f.unlink()
                total_freed += size
                print(f"  Deleted {f.relative_to(self.cache_dir)}")

        mb = total_freed / (1024 ** 2)
        print(f"Freed {mb:.1f} MB")


# MRPPaper

class MRPPaper:
    """Represents a single paper in the MRP registry.

    Not constructed directly: obtain via :meth:`MRP.get_paper`.
    """

    def __init__(self, paper_id: str, cache_dir: Path, mrp: MRP,
                 runs: Optional[list] = None) -> None:
        self.paper_id = paper_id
        self._cache_dir = cache_dir
        self._mrp = mrp
        self._runs = list(runs or [])
        self._meta: dict = self._load_yaml("meta.yaml") or {}
        self._pointer: dict = self._load_yaml("bundle_pointer.yaml") or {}

    def _load_yaml(self, fname: str) -> dict | None:
        import yaml
        path = self._cache_dir / fname
        if not path.exists():
            return None
        with open(path, encoding="utf-8") as fh:
            return yaml.safe_load(fh)

    # ------------------------------------------------------------------
    # Properties
    # ------------------------------------------------------------------

    @property
    def runs(self) -> list[dict]:
        """Project files in the cache: ``{"file", "variant", "site", "path"}``.

        ``variant`` is ``"paper"`` (the paper's processing 1:1) or
        ``"recommended"`` (same data, current MSNoise best practice);
        ``site`` names the dataset of a paper with several (else ``None``).
        """
        runs = self._runs
        if not runs:   # older registry: derive from the file names
            runs = []
            for f in sorted(self._cache_dir.glob("project*.yaml")):
                site = f.stem[len("project_"):] if f.stem != "project" else None
                runs.append({"file": f.name, "variant": "paper", "site": site})
        return [dict(r, path=str(self._cache_dir / r["file"])) for r in runs
                if (self._cache_dir / r["file"]).exists()]

    def project_file(self, site: Optional[str] = None, variant: str = "paper") -> str:
        """Path of one project file (see :attr:`runs`)."""
        for r in self.runs:
            if r["site"] == site and r["variant"] == variant:
                return r["path"]
        have = [(r["site"], r["variant"]) for r in self.runs]
        raise KeyError(f"No {variant!r} project for site {site!r} in "
                       f"{self.paper_id!r}. Available (site, variant): {have}")

    @property
    def project_yaml(self) -> dict:
        """The parsed project file of the default project (see :attr:`projects`)."""
        import yaml
        projs = self.projects
        path = projs.get("default") or (next(iter(projs.values())) if len(projs) == 1 else None)
        if path is None:
            raise FileNotFoundError(
                f"No single default project file in cache for {self.paper_id!r} "
                f"({list(projs) or 'none'}). Try mrp.get_paper() again to refresh, "
                "or use project_file(site=...).")
        with open(path, encoding="utf-8") as fh:
            return yaml.safe_load(fh)

    @property
    def projects(self) -> dict[str, str]:
        """Map of project name → path of its project file.

        The paper run of each site (the recommended run where there is no paper
        run, as for examples). A single-site entry has key ``"default"``;
        papers with several datasets have keys like ``"pdf"``, ``"ruapehu"``.
        """
        runs = self.runs
        main = [r for r in runs if r["variant"] == "paper"] or runs
        return {(r["site"] or "default"): r["path"] for r in main}

    # ------------------------------------------------------------------
    # Methods
    # ------------------------------------------------------------------

    def info(self) -> None:
        """Print metadata for this paper."""
        print(f"Paper:   {self.paper_id}")
        for k, v in self._meta.items():
            print(f"  {k}: {v}")
        levels = list(self._pointer.get("levels", {}).keys())
        print(f"  bundle_levels_available: {levels or '(none)'}")

    def get_project(
        self,
        level: "str | list[str]",
        project: str = "default",
    ) -> "MSNoiseProject":  # noqa: F821
        """Download archive(s) for *level* and return an :class:`~msnoise.project.MSNoiseProject`.

        Archives are downloaded once and cached permanently; subsequent calls
        return immediately (or skip already-extracted levels).  Use
        :meth:`MRP.clear_cache` to force a fresh download.

        :param level:   Entry level(s) to download.  Pass a single string
                        (e.g. ``"stack"``), a list (``["stack", "dvv"]``), or
                        ``"all"`` to download every level in ``bundle_pointer.yaml``.
                        All archives are extracted into the **same** directory.
        :param project: Project name for papers with multiple datasets.
                        Omit (or ``"default"``) for single-project papers.
        :raises LevelNotAvailable: if a requested level is absent.
        :raises AmbiguousProject:  if multiple projects exist and *project* was
                                   not specified.
        :raises FileNotFoundError: if no ``bundle_pointer.yaml`` exists.
        """
        from .project import MSNoiseProject

        # Resolve project yaml
        projs = self.projects
        if not projs:
            raise FileNotFoundError(
                f"No project*.yaml found in cache for {self.paper_id!r}."
            )
        if project == "default" and len(projs) > 1 and "default" not in projs:
            raise AmbiguousProject(
                f"Paper {self.paper_id!r} has multiple projects: "
                f"{list(projs)}.  Pass project=<name> explicitly."
            )
        if project not in projs:
            raise KeyError(
                f"Project {project!r} not found.  Available: {list(projs)}"
            )

        # Check level availability
        available_levels = self._pointer.get("levels", {})
        if not available_levels:
            raise FileNotFoundError(
                f"No bundle_pointer.yaml found for {self.paper_id!r}."
            )

        # Resolve level list
        if level == "all":
            levels_to_get = list(available_levels)
        elif isinstance(level, str):
            levels_to_get = [level]
        else:
            levels_to_get = list(level)

        missing = [lv for lv in levels_to_get if lv not in available_levels]
        if missing:
            raise LevelNotAvailable(
                f"Level(s) {missing} not available for {self.paper_id!r}. "
                f"Available: {list(available_levels)}"
            )

        # Build a stable extract dir name from the level set.
        # Only use "all" when the caller literally passed level="all" —
        # not when a single-level paper happens to match all available levels.
        if level == "all":
            level_tag = "all"
        elif len(levels_to_get) == 1:
            level_tag = levels_to_get[0]
        else:
            level_tag = "+".join(sorted(levels_to_get))

        extract_dir = (
            self._mrp.cache_dir
            / self.paper_id
            / project
            / f"level_{level_tag}"
        )

        # Skip download entirely if already extracted
        if (extract_dir / "project.yaml").exists():
            proj = MSNoiseProject.from_project_dir(extract_dir)
            proj._imported_levels = levels_to_get
            return proj

        # Download + extract each level into the same extract_dir
        from .core.project_io import extract_archive, file_sha256

        for lv in levels_to_get:
            entry = available_levels[lv]
            url = entry["url"]
            expected_sha = entry.get("sha256", "")
            if not expected_sha:
                raise ValueError(f"{self.paper_id!r} level={lv!r}: no sha256 in "
                                 f"bundle_pointer.yaml, the archive cannot be verified")

            archive_path = self._cache_dir / f"level_{lv}_{expected_sha[:12]}.tar.zst"
            if not archive_path.exists():
                print(f"Downloading level={lv!r}: {url} …")
                self._mrp._download(url, archive_path)
            # checked before every extraction, cached copies too
            actual = file_sha256(archive_path)
            if actual != expected_sha:
                archive_path.unlink(missing_ok=True)
                raise ValueError(
                    f"SHA-256 mismatch for {self.paper_id!r} level={lv!r}: "
                    f"expected {expected_sha!r}, got {actual!r} (file deleted)"
                )

            extract_archive(archive_path, extract_dir)

        proj = MSNoiseProject.from_project_dir(extract_dir)
        proj._imported_levels = levels_to_get
        return proj
