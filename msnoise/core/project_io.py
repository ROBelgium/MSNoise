"""Low-level I/O helpers for MSNoise project archives.

A *project archive* is a ``.tar.zst`` file containing a full MSNoise project
at a given pipeline level (preprocess / cc / stack / dvv …).  It is distinct
from an :class:`~msnoise.results.MSNoiseResult` *result bundle* (single
lineage, ``params.yaml`` + ``_output/``).

This module handles filesystem operations (extract, export, checksum, job
reconstruction).  Higher-level logic lives in :mod:`msnoise.project`.

Archive format
--------------

Every ``.tar.zst`` archive has this internal layout::

    meta.yaml              ← {entry_level, msnoise_version, created_at, project_name}
    MANIFEST.json          ← {path: {sha256, size_bytes}} for every file
    project.yaml           ← full config, exported from the database
                             (global_1.output_folder: OUTPUT)
    OUTPUT/<lineage>/_output/...   ← outputs of the level's steps

Extracting several levels into the same folder gives one project: their
``_output/`` folders never overlap.

``bundle_pointer.yaml`` format
-------------------------------

::

    msnoise_version_min: "2.0.1"
    created_at: "2026-04-01"
    levels:
      stack:
        description: "Stacked CCFs + refstacks for all filter sets"
        url: "https://ftp.seismology.be/msnoise/study/level_stack.tar.zst"
        sha256: "a1b2c3d4…"
        size_gb: 6.8
      dvv:
        description: "Final DVV aggregates and per-pair series"
        url: "https://zenodo.org/record/XXXXXXX/files/level_dvv.tar.zst"
        sha256: "d4e5f6…"
        size_gb: 0.3

``url`` must be a plain HTTPS URL; ``sha256`` is the hash of the
``.tar.zst`` file itself (printed by :func:`export_project` on completion).

Typical workflow
----------------

Export::

    from msnoise.core.project_io import export_project
    sha = export_project("/path/to/project", "stack", "/data/level_stack.tar.zst")
    # prints sha256 — paste into bundle_pointer.yaml

Import (Python)::

    from msnoise.core.project_io import import_project_archive
    root = import_project_archive("bundle_pointer.yaml", "stack", "./my_project")

Import (CLI)::

    msnoise project import --from bundle_pointer.yaml --level stack \\
        --project-dir ./my_project --with-jobs
"""
from __future__ import annotations

import hashlib
import os
import re
import tarfile
from pathlib import Path



def _safe_extractall(tf, dest):
    """Extract a tar archive refusing members that escape *dest*.

    Uses the PEP 706 ``filter="data"`` (absolute paths, ``..``, links
    outside *dest*, device files are rejected) when available, and a manual
    path check on older Python patch releases that lack it.
    """
    import tarfile
    if hasattr(tarfile, "data_filter"):
        tf.extractall(dest, filter="data")
        return
    root = Path(dest).resolve()
    for member in tf:
        target = (root / member.name).resolve()
        if root != target and root not in target.parents:
            raise ValueError(f"Unsafe path in archive: {member.name!r}")
        if member.issym() or member.islnk() or member.isdev():
            raise ValueError(f"Refusing link/device in archive: {member.name!r}")
        tf.extract(member, dest)

def extract_archive(src: str | Path, dest: str | Path) -> Path:
    """Extract a ``.tar.zst`` project archive into *dest*.

    The archive may contain files at the root or inside a single top-level
    directory — both layouts are handled transparently.  The extracted tree
    is always rooted at *dest* (no extra nesting introduced).

    :param src:  Path to the ``.tar.zst`` file.
    :param dest: Destination directory (created if absent).
    :returns:    Absolute :class:`~pathlib.Path` to the extracted project root
                 (i.e. the directory that contains ``project.yaml``).
    :raises FileNotFoundError: if *src* does not exist.
    :raises ValueError:        if *src* is not a recognised archive format.
    """
    import zstandard as zstd

    src = Path(src).resolve()
    dest = Path(dest).resolve()

    if not src.exists():
        raise FileNotFoundError(f"Project archive not found: {src}")
    if not src.suffix == ".zst":
        raise ValueError(
            f"Expected a .tar.zst file, got: {src.name!r}. "
            "Use MSNoiseProject.from_project_dir() for an already-extracted project."
        )

    dest.mkdir(parents=True, exist_ok=True)

    with open(src, "rb") as fh:
        dctx = zstd.ZstdDecompressor()
        with dctx.stream_reader(fh) as reader:
            with tarfile.open(fileobj=reader, mode="r|") as tf:
                _safe_extractall(tf, dest)

    # Detect single top-level directory layout (common when archiving a folder)
    entries = [e for e in dest.iterdir() if not e.name.startswith(".")]
    if len(entries) == 1 and entries[0].is_dir() and (entries[0] / "project.yaml").exists():
        return entries[0]

    # Otherwise project.yaml should be at dest root
    return dest


def file_sha256(path: str | Path) -> str:
    """Return the hex SHA-256 digest of a file (streaming, memory-efficient)."""
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


# ---------------------------------------------------------------------------
# Output tree helpers
# ---------------------------------------------------------------------------

#: Folder name of the outputs inside an archive (``global.output_folder`` of
#: the archived ``project.yaml``).
ARCHIVE_OUTPUT = "OUTPUT"

#: Categories bundled in each entry level.
LEVEL_CATEGORIES: dict[str, list[str]] = {
    "preprocess": ["preprocess"],
    "psd":        ["psd", "psd_rms"],
    "cc":         ["cc"],
    "stack":      ["stack", "refstack"],
    "mwcs":       ["mwcs", "mwcs_dtt"],
    "stretching": ["stretching"],
    "wavelet":    ["wavelet", "wavelet_dtt"],
    "dvv":        ["mwcs_dtt_dvv", "stretching_dvv", "wavelet_dtt_dvv"],
}

_STEP_RE = re.compile(r"^[a-z][a-z0-9_]*_\d+$")

# Keys in project.yaml step dicts that are workflow metadata, not config values.
_STEP_META_KEYS = frozenset({"after", "next_steps", "via"})


def _category(step_name: str) -> str:
    return step_name.rsplit("_", 1)[0]


def load_project_yaml(project_dir: str | Path) -> dict:
    """Return the parsed ``project.yaml`` of *project_dir*."""
    import yaml
    path = Path(project_dir) / "project.yaml"
    if not path.exists():
        raise FileNotFoundError(f"project.yaml not found in {project_dir}")
    with open(path, encoding="utf-8") as fh:
        return yaml.safe_load(fh) or {}


def output_root(project_dir: str | Path, doc: dict | None = None) -> Path:
    """Folder holding the step tree: ``global_1.output_folder`` of
    ``project.yaml`` (default ``OUTPUT``), relative to *project_dir*."""
    if doc is None:
        doc = load_project_yaml(project_dir)
    folder = (doc.get("global_1") or {}).get("output_folder") or "OUTPUT"
    return (Path(project_dir) / folder).resolve()


def yaml_scopes(doc: dict) -> dict:
    """Link scopes of a ``project.yaml`` (its ``via:`` keys), in the
    :func:`~msnoise.core.workflow.get_link_scopes` format:
    ``{(parent, child): {scope steps}}``."""
    scopes = {}
    for child, body in doc.items():
        via = body.get("via") if isinstance(body, dict) else None
        for parent, steps in (via or {}).items():
            scopes[(parent, child)] = set(
                [steps] if isinstance(steps, str) else steps)
    return scopes


def scan_lineages(
    root: str | Path,
    category: str,
    scopes: dict | None = None,
) -> list[tuple[list[str], Path]]:
    """Locate the computed lineages of *category* under the output *root*.

    A step folder counts when it holds an ``_output`` folder.  The lineage is
    the folder path relative to *root* (every part a step name ``<cat>_N``).
    ``cc`` (and ``filter``) return the ``filter_N`` folders under ``cc_N``:
    the CC outputs are stored per frequency band.

    :param root: Output folder (``global.output_folder``).
    :param category: Step category, e.g. ``"stack"`` (exact match:
        ``mwcs`` does not match ``mwcs_dtt``).
    :param scopes: Link scopes (:func:`yaml_scopes`): folders of lineages
        they exclude (left over from before a scope) are skipped.
    :returns: Sorted ``(lineage_names, step_dir)`` tuples, e.g.
        ``(["preprocess_1", "cc_1", "filter_1", "stack_1"], Path(...))``.
    """
    root = Path(root).resolve()
    results: list[tuple[list[str], Path]] = []
    if not root.is_dir():
        return results
    for dirpath, dirnames, _ in os.walk(root):
        here = Path(dirpath)
        parts = here.relative_to(root).parts
        if parts and not _STEP_RE.match(parts[-1]):
            dirnames[:] = []
            continue
        has_output = "_output" in dirnames
        dirnames[:] = sorted(d for d in dirnames if _STEP_RE.match(d))
        if not parts or not has_output:
            continue
        cat = _category(parts[-1])
        if category in ("cc", "filter"):
            ok = (cat == "filter" and len(parts) >= 2
                  and _category(parts[-2]) == "cc")
        else:
            ok = cat == category
        if ok and scopes:
            from .workflow import lineage_allowed
            ok = lineage_allowed(list(parts), scopes)
        if ok:
            results.append((list(parts), here))
    results.sort(key=lambda t: t[0])
    return results


def _csv_rows(category: str) -> dict:
    """``{name: (default, type)}`` from ``config_<category>.csv``."""
    import csv
    path = Path(__file__).parent.parent / "config" / f"config_{category}.csv"
    if not path.exists():
        return {}
    with open(path, newline="", encoding="utf-8") as fh:
        return {r["name"]: (r["default"], r.get("type") or "str")
                for r in csv.DictReader(fh)}


def _typed_layer(category: str, values: dict):
    """CSV defaults overridden by *values*, cast like the DB config."""
    from obspy.core.util.attribdict import AttribDict
    from .config import cast_config_value
    rows = _csv_rows(category)
    layer = AttribDict()
    for name, (default, ptype) in rows.items():
        raw = values.get(name, default)
        try:
            layer[name] = cast_config_value(raw, ptype)
        except (ValueError, SyntaxError):
            layer[name] = raw
    for name, raw in values.items():          # keys unknown to the CSV
        if name not in rows and name not in _STEP_META_KEYS:
            layer[name] = raw
    return layer


def build_params_from_project_yaml(
    doc: "dict | str | Path",
    lineage_names: list[str],
    output_folder: "str | Path | None" = None,
):
    """Build a typed :class:`~msnoise.params.MSNoiseParams` from a
    ``project.yaml``, without a database.

    Same layers and types as the live (DB) path: a ``global`` layer from
    ``global_1``, then one layer per step of *lineage_names*; values missing
    from the YAML take their CSV default.

    :param doc: Parsed ``project.yaml`` dict, or its path.
    :param lineage_names: Step names, e.g. ``["preprocess_1", "cc_1",
        "filter_1", "stack_1"]`` (``global_*`` is ignored).
    :param output_folder: Overrides ``global.output_folder`` (the folder
        the outputs were found in).
    """
    from types import SimpleNamespace
    import yaml
    from ..params import _build_msnoise_params

    if not isinstance(doc, dict):
        with open(doc, encoding="utf-8") as fh:
            doc = yaml.safe_load(fh) or {}
    names = [n for n in lineage_names if not n.startswith("global_")]
    glob = _typed_layer("global", doc.get("global_1") or {})
    if output_folder is not None:
        glob["output_folder"] = str(output_folder)
    steps = [SimpleNamespace(category=_category(n)) for n in names]
    cfgs = [_typed_layer(_category(n), doc.get(n) or {}) for n in names]
    return _build_msnoise_params(glob, steps, names, cfgs)


# ---------------------------------------------------------------------------
# Project archive export
# ---------------------------------------------------------------------------

def _live_project_doc(project_dir: Path):
    """``(doc, output_root)`` of a project: fresh ``project.yaml`` content
    from its database (``db.ini``), else its ``project.yaml`` file."""
    import tempfile
    import yaml
    if (project_dir / "db.ini").exists():
        from .db import connect
        from .config import export_project_to_yaml
        cwd = os.getcwd()
        os.chdir(project_dir)
        try:
            db = connect()
            with tempfile.TemporaryDirectory() as tmp:
                path = os.path.join(tmp, "project.yaml")
                export_project_to_yaml(db, path, only_non_defaults=True)
                with open(path, encoding="utf-8") as fh:
                    doc = yaml.safe_load(fh)
            db.close()
        finally:
            os.chdir(cwd)
    elif (project_dir / "project.yaml").exists():
        doc = load_project_yaml(project_dir)
    else:
        raise FileNotFoundError(
            f"Neither db.ini nor project.yaml in {project_dir}")
    return doc, output_root(project_dir, doc)


def _level_steps(root: Path, level: str,
                 scopes: dict | None = None) -> list[tuple[list[str], Path]]:
    out = []
    for cat in LEVEL_CATEGORIES[level]:
        out.extend(scan_lineages(root, cat, scopes))
    return out


def _level_has_content(root: Path, level: str,
                       scopes: dict | None = None) -> bool:
    """True if *level* has at least one non-empty ``_output/`` folder."""
    return any(any(f.is_file() for f in (d / "_output").rglob("*"))
               for _, d in _level_steps(root, level, scopes))


def export_project(
    project_dir: str | Path,
    level: str,
    output_path: str | Path,
) -> str:
    """Export a project archive (``.tar.zst``) for the entry *level*.

    The archive holds the ``_output/`` folders of the level's steps (see
    :data:`LEVEL_CATEGORIES`) under ``OUTPUT/``, a ``project.yaml`` freshly
    exported from the project database (``output_folder: OUTPUT``),
    ``meta.yaml`` and ``MANIFEST.json``.  Nothing is written into the
    project.

    :param project_dir: MSNoise project root (``db.ini``, or a
        ``project.yaml`` when no database).
    :param level: Entry level, a key of :data:`LEVEL_CATEGORIES`.
    :param output_path: Destination ``.tar.zst`` (overwritten).
    :returns: Hex SHA-256 of the archive (for ``bundle_pointer.yaml``).
    """
    import datetime
    import io
    import json
    import zstandard as zstd
    import yaml

    if level not in LEVEL_CATEGORIES:
        raise ValueError(
            f"Unknown level {level!r}. Choose from: {list(LEVEL_CATEGORIES)}")

    project_dir = Path(project_dir).resolve()
    doc, root = _live_project_doc(project_dir)
    doc = dict(doc)
    doc["global_1"] = dict(doc.get("global_1") or {})
    doc["global_1"]["output_folder"] = ARCHIVE_OUTPUT

    files: list[tuple[Path, str]] = []           # (source, arcname)
    for _, step_dir in _level_steps(root, level, yaml_scopes(doc)):
        for f in sorted((step_dir / "_output").rglob("*")):
            if f.is_file():
                rel = f.relative_to(root).as_posix()
                files.append((f, f"{ARCHIVE_OUTPUT}/{rel}"))
    if not files:
        raise FileNotFoundError(
            f"No {level!r} outputs under {root}")

    yaml_bytes = yaml.dump(doc, default_flow_style=False, sort_keys=False,
                           allow_unicode=True).encode()

    from .._version import version as msnoise_version  # type: ignore
    manifest = {"project.yaml": {
        "sha256": hashlib.sha256(yaml_bytes).hexdigest(),
        "size_bytes": len(yaml_bytes)}}
    for f, arc in files:
        manifest[arc] = {"sha256": file_sha256(f),
                         "size_bytes": f.stat().st_size}
    meta = {
        "entry_level": level,
        "msnoise_version": msnoise_version,
        "created_at": datetime.datetime.now(datetime.timezone.utc).strftime(
            "%Y-%m-%dT%H:%M:%SZ"),
        "project_name": project_dir.name,
    }

    output_path = Path(output_path).resolve()
    output_path.parent.mkdir(parents=True, exist_ok=True)
    with open(output_path, "wb") as out_fh:
        cctx = zstd.ZstdCompressor(level=9)
        with cctx.stream_writer(out_fh, closefd=False) as compressor:
            with tarfile.open(fileobj=compressor, mode="w|") as tf:
                def _add_bytes(name: str, data: bytes) -> None:
                    ti = tarfile.TarInfo(name=name)
                    ti.size = len(data)
                    tf.addfile(ti, io.BytesIO(data))
                _add_bytes("meta.yaml", yaml.dump(meta).encode())
                _add_bytes("MANIFEST.json",
                           json.dumps(manifest, indent=2).encode())
                _add_bytes("project.yaml", yaml_bytes)
                for f, arc in files:
                    tf.add(str(f), arcname=arc)
    return file_sha256(output_path)


# ---------------------------------------------------------------------------
# Job reconstruction
# ---------------------------------------------------------------------------

def _pair_from_stem(stem: str) -> str:
    """``NET.STA.LOC_NET.STA.LOC`` → ``NET.STA.LOC:NET.STA.LOC``."""
    return stem.replace("_", ":", 1)


def _station_from_seed(seed: str) -> str:
    """``NET.STA.LOC.CHA`` → ``NET.STA.LOC`` (the job pair of PSD steps)."""
    return seed.rsplit(".", 1)[0]


def _nc_times(path: Path):
    import xarray as xr
    with xr.open_dataset(str(path)) as ds:
        return ds["times"].values


def _job_days(times, step=None, start=None, end=None) -> set[str]:
    """Job days of output *times*; *step* (the mov_stack step) is
    subtracted first: stacks are labelled at the end of their window."""
    import pandas as pd
    t = pd.DatetimeIndex(times)
    if step is not None:
        t = t - pd.Timedelta(step)
    days = {d.strftime("%Y-%m-%d") for d in t}
    return {d for d in days
            if (start is None or d >= start) and (end is None or d <= end)}


def _jobs_for_step(category, step_dir, start, end):
    """``{(pair, day)}`` of a step folder, after the real job conventions."""
    out = step_dir / "_output"
    jobs: set[tuple[str, str]] = set()
    if category == "preprocess":             # <day>/<NET.STA.LOC>.mseed
        for f in out.glob("*/*"):
            if f.is_file():
                jobs.add((f.name.split(".mseed")[0], f.parent.name))
    elif category == "cc":                   # daily/<comp>/<A_B>/<day>.nc
        for f in out.glob("daily/*/*/*.nc"):
            jobs.add((_pair_from_stem(f.parent.name), f.stem))
    elif category == "psd":                  # daily/<seed>/<day>.nc
        for f in out.glob("daily/*/*.nc"):
            jobs.add((_station_from_seed(f.parent.name), f.stem))
    elif category == "psd_rms":              # <seed>/RMS.nc
        for f in out.glob("*/*.nc"):
            sta = _station_from_seed(f.parent.name)
            for d in _job_days(_nc_times(f), None, start, end):
                jobs.add((sta, d))
    elif category == "refstack":             # REF/<comp>/<A_B>.nc
        for f in out.glob("REF/*/*.nc"):
            jobs.add((_pair_from_stem(f.stem), "REF"))
    elif category.endswith("_dvv"):          # one job for all pairs
        if any(out.rglob("*.nc")):
            jobs.add(("ALL", "DVV"))
    else:                                    # <ms>/<comp>/<A_B>.nc
        for f in out.glob("*/*/*.nc"):
            step = f.parent.parent.name.split("_", 1)[-1]
            try:
                days = _job_days(_nc_times(f), step, start, end)
            except Exception:
                continue
            pair = _pair_from_stem(f.stem)
            jobs.update((pair, d) for d in days)
    return jobs


def reconstruct_jobs_from_filesystem(session, schema, level: str,
                                     root: str | Path) -> int:
    """Insert ``flag=D`` jobs from the outputs of an imported *level*.

    Follows the job conventions of each step: station jobs for
    ``preprocess``/``psd``/``psd_rms``, pair-day jobs for CC-derived steps,
    ``REF`` for ``refstack``, one ``ALL``/``DVV`` job per dv/v lineage.
    ``msnoise new_jobs --after <step>`` (see :data:`LEVEL_NEXT`) then
    creates the next jobs.

    :param session: Database session (initialised from ``project.yaml``).
    :param schema: :func:`~msnoise.msnoise_table_def.declare_tables` result.
    :param level: Entry level (key of :data:`LEVEL_CATEGORIES`).
    :param root: Project folder (holds ``project.yaml``).
    :returns: Number of jobs inserted.
    """
    import datetime
    import logging
    from ..msnoise_table_def import WorkflowStep
    from .workflow import _get_or_create_lineage_id

    if level not in LEVEL_CATEGORIES:
        raise ValueError(f"Unknown level {level!r}")
    doc = load_project_yaml(root)
    out_root = output_root(root, doc)
    g = _typed_layer("global", doc.get("global_1") or {})
    start, end = str(g.get("startdate", "")), str(g.get("enddate", ""))
    start = start if len(start) == 10 else None
    end = end if len(end) == 10 else None

    steps = {s.step_name: s for s in session.query(WorkflowStep).all()}
    Job = schema.Job
    now = datetime.datetime.now(datetime.timezone.utc)
    total = 0
    for category in LEVEL_CATEGORIES[level]:
        for names, step_dir in scan_lineages(out_root, category,
                                             yaml_scopes(doc)):
            # cc outputs are found in the filter folder: the job is the cc's
            lineage = names[:-1] if category == "cc" else names
            step = steps.get(lineage[-1])
            if step is None:
                logging.getLogger("msnoise.project_io").warning(
                    f"Workflow step {lineage[-1]!r} not in the database, "
                    f"skipped")
                continue
            lineage_id = _get_or_create_lineage_id(session, "/".join(lineage))
            session.flush()
            existing = {(j.pair, j.day) for j in session.query(Job).filter(
                Job.step_id == step.step_id, Job.lineage_id == lineage_id)}
            jobs = _jobs_for_step(category, step_dir, start, end) - existing
            session.bulk_insert_mappings(Job, [
                {"day": day, "pair": pair, "flag": "D",
                 "jobtype": step.step_name, "step_id": step.step_id,
                 "lineage_id": lineage_id, "priority": 0, "lastmod": now}
                for pair, day in sorted(jobs)])
            total += len(jobs)
    session.commit()
    return total


#: ``msnoise new_jobs --after <category>`` to continue from each level.
LEVEL_NEXT: dict[str, "str | None"] = {
    "preprocess": "preprocess", "psd": None, "cc": "cc",
    "stack": "refstack", "mwcs": "mwcs_dtt", "stretching": "stretching",
    "wavelet": "wavelet_dtt", "dvv": None,
}


def imported_levels(project_dir: str | Path) -> list[str]:
    """Entry levels with outputs in the project folder."""
    doc = load_project_yaml(project_dir)
    root, scopes = output_root(project_dir, doc), yaml_scopes(doc)
    return [lv for lv in LEVEL_CATEGORIES
            if _level_has_content(root, lv, scopes)]


def export_project_levels(
    project_dir: str | Path,
    levels: "str | list[str]",
    output_dir: str | Path,
    url_base: str = "",
) -> dict:
    """Export one ``.tar.zst`` archive per entry level and write ``bundle_pointer.yaml``.

    Levels with no outputs are skipped.

    :param project_dir: MSNoise project root.
    :param levels: A level, a list, or ``"all"``.
    :param output_dir: Folder for the archives and ``bundle_pointer.yaml``.
    :param url_base: URL prefix for the ``url`` fields (placeholders if
        empty).
    :returns: ``{level: {"path": Path, "sha256": str}}``.
    """
    import datetime
    import yaml

    project_dir = Path(project_dir).resolve()
    out_dir = Path(output_dir).resolve()
    out_dir.mkdir(parents=True, exist_ok=True)

    if levels == "all":
        candidates = list(LEVEL_CATEGORIES)
    elif isinstance(levels, str):
        candidates = [levels]
    else:
        candidates = list(levels)
    unknown = [lv for lv in candidates if lv not in LEVEL_CATEGORIES]
    if unknown:
        raise ValueError(
            f"Unknown level(s): {unknown}. Choose from {list(LEVEL_CATEGORIES)}")

    doc, root = _live_project_doc(project_dir)
    scopes = yaml_scopes(doc)
    exported: dict[str, dict] = {}
    skipped: list[str] = []
    for level in candidates:
        if not _level_has_content(root, level, scopes):
            skipped.append(level)
            continue
        archive_path = out_dir / f"level_{level}.tar.zst"
        print(f"  Exporting level={level!r} → {archive_path.name} …", flush=True)
        sha = export_project(project_dir, level, archive_path)
        exported[level] = {"path": archive_path, "sha256": sha}
        print(f"    SHA-256: {sha}")
    if skipped:
        print(f"  Skipped (no content): {skipped}")

    from .._version import version as msnoise_version  # type: ignore
    pointer: dict = {
        "msnoise_version_min": msnoise_version.split("+")[0],
        "created_at": datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%d"),
        "levels": {},
    }
    for level, info in exported.items():
        fname = info["path"].name
        url = (url_base.rstrip("/") + "/" + fname if url_base
               else f"FIXME_UPLOAD_AND_SET_URL/{fname}")
        pointer["levels"][level] = {
            "description": f"FIXME: describe {level} outputs",
            "url": url,
            "sha256": info["sha256"],
            "size_gb": round(info["path"].stat().st_size / 1e9, 3),
        }
    pointer_path = out_dir / "bundle_pointer.yaml"
    with open(pointer_path, "w", encoding="utf-8") as fh:
        yaml.dump(pointer, fh, default_flow_style=False, sort_keys=False,
                  allow_unicode=True)
    print(f"\nWrote {pointer_path}")
    if not url_base:
        print("  ⚠  URLs are placeholders — set them after uploading the archives.")
    return exported


def import_project_archive(
    pointer_path: str | Path,
    level: "str | list[str]",
    project_dir: str | Path,
) -> Path:
    """Download and extract one or more project archives from a ``bundle_pointer.yaml``.

    :param pointer_path: Path to ``bundle_pointer.yaml``.
    :param level:        Entry level(s) to import.  Pass a single string
                         (e.g. ``"stack"``), a list (``["stack", "dvv"]``), or
                         ``"all"`` to download every level listed in the pointer.
    :param project_dir:  Destination directory (created if absent).  All
                         archives are extracted into the **same** directory —
                         their ``_output/`` trees never overlap.
    :returns:            Absolute path to the extracted project root.
    :raises KeyError:    if a requested level is absent from ``bundle_pointer.yaml``.
    :raises ValueError:  if a downloaded archive fails the SHA-256 check.
    """
    import tempfile
    import urllib.request
    import yaml

    pointer_path = Path(pointer_path).resolve()
    with open(pointer_path, encoding="utf-8") as fh:
        pointer = yaml.safe_load(fh)

    available = pointer.get("levels", {})

    # Resolve which levels to download
    if level == "all":
        levels_to_get = list(available)
    elif isinstance(level, str):
        levels_to_get = [level]
    else:
        levels_to_get = list(level)

    missing = [lv for lv in levels_to_get if lv not in available]
    if missing:
        raise KeyError(
            f"Level(s) {missing} not in bundle_pointer.yaml. "
            f"Available: {list(available)}"
        )

    def _report(block, block_size, total):
        if total > 0:
            pct = min(100, block * block_size * 100 // total)
            print(f"\r  {pct}%", end="", flush=True)

    root = None
    for lv in levels_to_get:
        entry = available[lv]
        url = entry["url"]
        expected_sha = entry.get("sha256", "")

        print(f"Downloading level={lv!r}: {url} …", flush=True)

        with tempfile.NamedTemporaryFile(suffix=".tar.zst", delete=False) as tmp:
            tmp_path = Path(tmp.name)

        urllib.request.urlretrieve(url, str(tmp_path), reporthook=_report)
        print()

        actual_sha = file_sha256(tmp_path)
        if expected_sha and actual_sha != expected_sha:
            tmp_path.unlink(missing_ok=True)
            raise ValueError(
                f"SHA-256 mismatch for level={lv!r}: "
                f"expected {expected_sha!r}, got {actual_sha!r}"
            )

        root = extract_archive(tmp_path, project_dir)
        tmp_path.unlink(missing_ok=True)

    return root
