"""Run the benchmark notebooks (doc/notebooks/nb_unit_*.pct.py) as scripts.

Slow (minutes): only with ``MSNOISE_TEST_NOTEBOOKS=1``. The notebooks are
also executed by the documentation build.
"""
import glob
import os
import subprocess
import sys

import pytest

HERE = os.path.dirname(__file__)
NOTEBOOKS = sorted(glob.glob(os.path.join(HERE, "..", "doc", "notebooks",
                                          "nb_unit_*.pct.py")))


@pytest.mark.skipif(not os.environ.get("MSNOISE_TEST_NOTEBOOKS"),
                    reason="set MSNOISE_TEST_NOTEBOOKS=1 to run the notebooks")
@pytest.mark.parametrize("nb", NOTEBOOKS, ids=os.path.basename)
def test_notebook_runs(nb, tmp_path):
    env = dict(os.environ, MPLBACKEND="Agg")
    r = subprocess.run([sys.executable, "-W", "ignore", os.path.abspath(nb)],
                       cwd=tmp_path, env=env, capture_output=True, text=True,
                       timeout=1800)
    assert r.returncode == 0, r.stdout[-3000:] + r.stderr[-3000:]


def test_notebooks_found():
    assert len(NOTEBOOKS) >= 10
