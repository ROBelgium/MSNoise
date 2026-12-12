"""Virtual-source plots on a synthetic per-pair dv/v (no project needed)."""
import types

import matplotlib
import numpy as np
import pandas as pd
import pytest
import xarray as xr

matplotlib.use("Agg")

from msnoise.plots import NothingToPlot  # noqa: E402
from msnoise.plots.virtual_source import plot_virtual_source, plot_virtual_sources  # noqa: E402
from msnoise.results import select_pairs  # noqa: E402

STA = {"XX.A": (5.0, 50.0), "XX.B": (5.1, 50.0), "XX.C": (5.0, 50.2), "XX.D": (5.3, 50.1)}


class FakeResult:
    def __init__(self):
        ids = sorted(STA)
        pairs = [f"{a}.--:{b}.--" for i, a in enumerate(ids) for b in ids[i + 1:]]
        t = pd.date_range("2020-01-01", periods=60)
        rng = np.random.default_rng(0)
        dvv = rng.normal(0, 0.02, (len(pairs), len(t)))
        dvv[[i for i, p in enumerate(pairs) if "XX.D" in p], 30:] -= 0.1   # D sees a drop
        self.ds = xr.Dataset({"dvv": (("pair", "times"), dvv),
                              "err": (("pair", "times"), np.full_like(dvv, 0.01))},
                             coords={"pair": pairs, "times": t},
                             attrs={"dvv_unit": "percent"})
        self._db = None

    def get_dvv_pairs(self, pair_type, components, mov_stack, stations=None):
        return select_pairs(self.ds, stations=stations) if stations else self.ds

    def _station_map(self):
        return {k: types.SimpleNamespace(X=x, Y=y, coordinates="DEG") for k, (x, y) in STA.items()}

    def get_distance(self, pair):
        (x1, y1), (x2, y2) = (STA[s.rsplit(".", 1)[0]] for s in pair.split(":"))
        return float(np.hypot(x1 - x2, y1 - y2) * 111)


def test_virtual_source_map_and_series():
    r = FakeResult()
    fig = plot_virtual_source(r, "D", "ZZ", ("1D", "1D"), period=("2020-02-05", "2020-02-29"),
                              max_err=0.05, show=False)
    axm, axt = fig.axes[0], fig.axes[1]
    assert len(axt.lines) == 3 + 1                      # 3 pairs + median
    assert "D" in axm.get_title()


def test_virtual_sources_grid():
    fig = plot_virtual_sources(FakeResult(), "ZZ", ("1D", "1D"), show=False)
    titles = [a.get_title() for a in fig.axes if a.get_visible()]
    assert len(titles) == 4 and all("3 pairs" in t for t in titles)


def test_unknown_source():
    with pytest.raises(NothingToPlot):
        plot_virtual_source(FakeResult(), "ZZZ", show=False)
