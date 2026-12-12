"""cc.max_distance / min_distance / virtual_sources at CC job creation."""
import types

import pytest

import msnoise.core.stations as stations
from msnoise.s02_new_jobs import select_pairs, create_station_pairs


@pytest.fixture
def grid(monkeypatch):
    # 4 stations on a line, 1 km apart (UTM metres)
    sta = {f"S{i}": types.SimpleNamespace(X=1000.0 * i, Y=0.0, coordinates="UTM")
           for i in range(4)}
    monkeypatch.setattr(stations, "get_station", lambda session, net, s: sta.get(s))
    return create_station_pairs([f"XX.S{i}.--" for i in range(4)])


def cfg(**kw):
    base = dict(max_distance=0.0, min_distance=0.0, virtual_sources="")
    base.update(kw)
    return types.SimpleNamespace(**base)


def test_no_selection_keeps_all(grid):
    assert select_pairs(None, grid, cfg()) == grid


def test_distance_window(grid):
    kept = select_pairs(None, grid, cfg(max_distance=2.5, min_distance=1.5))
    assert kept == ["XX.S0.--:XX.S2.--", "XX.S1.--:XX.S3.--"]


def test_virtual_sources(grid):
    kept = select_pairs(None, grid, cfg(virtual_sources="XX.S1"))
    assert sorted(kept) == ["XX.S0.--:XX.S1.--", "XX.S1.--:XX.S2.--", "XX.S1.--:XX.S3.--"]
    kept = select_pairs(None, grid, cfg(virtual_sources="XX.S1.--", max_distance=1.5))
    assert sorted(kept) == ["XX.S0.--:XX.S1.--", "XX.S1.--:XX.S2.--"]


def test_mixed_coordinates_left_out(monkeypatch):
    """A station in degrees against one in metres: no distance, not kept by its order."""
    sta = {"S0": types.SimpleNamespace(X=4.0, Y=50.0, coordinates="DEG"),
           "S1": types.SimpleNamespace(X=1000.0, Y=0.0, coordinates="UTM")}
    monkeypatch.setattr(stations, "get_station", lambda session, net, s: sta.get(s))
    assert select_pairs(None, ["XX.S0.--:XX.S1.--"], cfg(max_distance=5000.0)) == []
