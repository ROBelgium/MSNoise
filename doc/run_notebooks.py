"""Execute the documentation notebooks, reusing stored outputs when possible.

The notebooks (``doc/notebooks/nb_*.pct.py``) take most of the doc build. This
script executes them outside Sphinx, in parallel, and keeps the executed
``.ipynb`` in a store folder (the ``doc-outputs`` branch on CI). A notebook is
executed again only when its key changed: its source, the doc-data version
(:data:`msnoise.demo.data.DOC_DATA_VERSION`), the runner settings below and the
plot theme (``msnoise/plots/theme.py``); or with ``--force`` (nightly). The executed notebooks are then copied next to the
sources, and Sphinx renders them without executing (``MSNOISE_DOC_PREEXECUTED=1``,
see ``conf.py``).

Usage::

    python run_notebooks.py --store _outputs --jobs 4 [--force] [--only nb_x ...]

Each notebook runs in its own work folder (``MSNOISE_NB_WORK``), so they can
run side by side.
"""
from __future__ import annotations

import argparse
import concurrent.futures as cf
import datetime as dt
import hashlib
import json
import os
import shutil
import sys
import tempfile
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
NB_DIR = HERE / "notebooks"
#: change to force a re-execution of every notebook
RUNNER_VERSION = "1"
#: same kernel settings as ``nbsphinx_execute_arguments`` in conf.py: PNG
#: figures at 110 dpi, in the MSNoise plot theme
KERNEL_ARGS = ["--InlineBackend.figure_formats={'png'}",
               "--InlineBackend.rc={'figure.dpi': 110}",
               "--IPKernelApp.exec_lines=['from msnoise.plots import set_theme', "
               "\"set_theme('msnoise')\"]"]
#: the theme sets the look of every figure: a change re-executes every notebook
THEME_FILE = HERE.parent / "msnoise" / "plots" / "theme.py"
CELL_TIMEOUT = 900


def _data_version():
    try:
        from msnoise.demo.data import DOC_DATA_VERSION
    except ImportError:  # pragma: no cover
        DOC_DATA_VERSION = "none"
    return DOC_DATA_VERSION


def _prefetch():
    """Download the doc data once, before the parallel runs (no two notebooks
    fetching the same files)."""
    try:
        from msnoise.demo.data import prefetch_doc_data
    except ImportError:
        return
    prefetch_doc_data()


def key_of(src: Path) -> str:
    h = hashlib.sha256()
    h.update(src.read_bytes())
    h.update(f"|data={_data_version()}|runner={RUNNER_VERSION}|{KERNEL_ARGS}".encode())
    if THEME_FILE.exists():
        h.update(THEME_FILE.read_bytes())
    return h.hexdigest()


def stored_key(ipynb: Path):
    try:
        meta = json.loads(ipynb.read_text(encoding="utf-8")).get("metadata", {})
        return meta.get("msnoise_doc", {}).get("key")
    except (OSError, ValueError):
        return None


def execute(src: str, dest: str, key: str, work_root: str) -> tuple[str, float, int]:
    """Execute one notebook (in a separate process); returns (name, seconds, errors)."""
    import jupytext
    import nbformat
    from nbclient import NotebookClient
    name = Path(src).name.replace(".pct.py", "")
    work = os.path.join(work_root, name)
    os.makedirs(work, exist_ok=True)
    os.environ["MSNOISE_NB_WORK"] = work
    # one BLAS/OpenMP thread per kernel: the notebooks already run side by side
    for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
                "NUMEXPR_NUM_THREADS"):
        os.environ[var] = "1"
    os.environ.setdefault("MPLBACKEND", "module://matplotlib_inline.backend_inline")
    nb = jupytext.read(src, fmt="py:percent")
    t0 = time.time()
    client = NotebookClient(nb, timeout=CELL_TIMEOUT, kernel_name="python3",
                            allow_errors=True, extra_arguments=KERNEL_ARGS,
                            resources={"metadata": {"path": str(NB_DIR)}})
    client.execute()
    secs = time.time() - t0
    errors = sum(1 for c in nb.cells if c.cell_type == "code"
                 for o in c.get("outputs", []) if o.get("output_type") == "error")
    nb.metadata["msnoise_doc"] = {"key": key, "seconds": round(secs, 1), "errors": errors,
                                  "executed": dt.datetime.now(dt.timezone.utc).isoformat(
                                      timespec="seconds")}
    nbformat.write(nb, dest)
    return name, secs, errors


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--store", default=str(HERE / "_outputs"),
                    help="folder of the executed notebooks (kept between builds)")
    ap.add_argument("--jobs", type=int, default=os.cpu_count() or 2)
    ap.add_argument("--force", action="store_true", help="execute every notebook")
    ap.add_argument("--only", nargs="*", help="notebook names (nb_x) to consider")
    ap.add_argument("--no-copy", action="store_true",
                    help="do not copy the executed notebooks next to the sources")
    a = ap.parse_args(argv)
    store = Path(a.store)
    store.mkdir(parents=True, exist_ok=True)
    sources = sorted(NB_DIR.glob("nb_*.pct.py"))
    if a.only:
        sources = [s for s in sources if s.name.replace(".pct.py", "") in a.only]
    todo, reused = [], []
    for src in sources:
        name = src.name.replace(".pct.py", "")
        dest = store / f"{name}.ipynb"
        k = key_of(src)
        if not a.force and dest.exists() and stored_key(dest) == k:
            reused.append(name)
        else:
            todo.append((str(src), str(dest), k))
    # names in the store without a source any more
    for old in store.glob("nb_*.ipynb"):
        if not (NB_DIR / f"{old.stem}.pct.py").exists():
            old.unlink()
    print(f"notebooks: {len(sources)}; reused {len(reused)}, executing {len(todo)} "
          f"with {a.jobs} jobs", flush=True)
    # longest first (timings stored in the previous outputs): the pool ends together
    def _secs(t):
        try:
            meta = json.loads(Path(t[1]).read_text(encoding="utf-8"))["metadata"]
            return -meta["msnoise_doc"]["seconds"]
        except (OSError, ValueError, KeyError):
            return -1e9                                  # unknown: first
    todo.sort(key=_secs)
    # one Ridgecrest archive for every notebook (extracted once by the prefetch)
    os.environ.setdefault("MSNOISE_RC_SDS",
                          os.path.join(tempfile.gettempdir(), "msnoise_rc_sds"))
    if todo:
        _prefetch()
    work_root = tempfile.mkdtemp(prefix="msnoise_nb_")
    failed = 0
    t0 = time.time()
    with cf.ProcessPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        futs = {ex.submit(execute, s, d, k, work_root): s for s, d, k in todo}
        for f in cf.as_completed(futs):
            try:
                name, secs, err = f.result()
                print(f"  {name}: {secs:6.1f} s" + (f", {err} error(s)" if err else ""),
                      flush=True)
                failed += err > 0
            except Exception as e:  # noqa: BLE001 - report and go on
                failed += 1
                print(f"  {Path(futs[f]).name}: FAILED {e!r}", flush=True)
    print(f"executed in {time.time() - t0:.0f} s; notebooks with errors: {failed}", flush=True)
    shutil.rmtree(work_root, ignore_errors=True)
    if not a.no_copy:
        for nb in store.glob("nb_*.ipynb"):
            shutil.copy2(nb, NB_DIR / nb.name)
    return 0


if __name__ == "__main__":
    sys.exit(main())
