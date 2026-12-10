"""Tile output layout (cc.output_layout = tile): writers and readers."""
import glob
import os

import numpy as np
import pytest

from msnoise.core import io


TAXIS = np.linspace(-1, 1, 5)
LIN = ["preprocess_1", "cc_1"]


def _base(root):
    return os.path.join(root, *LIN, "filter_1", "_output")


def test_blocks_stable():
    assert io.station_block("XX.A.00", 7) == io.station_block("XX.A.00", 7)
    assert io.pair_tile("XX.A.00:XX.B.00", 7) == io.pair_tile("XX.B.00_XX.A.00", 7)
    t = io.pair_tile("XX.A.00:XX.B.00", 7)
    i, j = int(t[1:4]), int(t[5:8])
    assert i <= j < 7


def test_daily_roundtrip_newest_wins_and_prune(tmp_path):
    root = str(tmp_path)
    B = 1        # one tile: every pair in T000_000
    pairs = ["XX.A.00_XX.B.00", "XX.A.00_XX.C.00"]
    d1 = np.arange(10, dtype=np.float32).reshape(2, 5)
    io.xr_save_ccf_tile(root, LIN, "filter_1", "ZZ", "T000_000", "2025-01-01",
                        pairs, TAXIS, d1, blocks=B)
    got = io.xr_get_ccf_daily(root, LIN, "filter_1", "XX.A.00", "XX.C.00", "ZZ", "2025-01-01")
    np.testing.assert_array_equal(got.values, d1[1])
    assert got.dtype == np.float32
    # re-run of one pair: new part, the other pair still read from the old one
    io.xr_save_ccf_tile(root, LIN, "filter_1", "ZZ", "T000_000", "2025-01-01",
                        pairs[:1], TAXIS, d1[:1] + 100, blocks=B)
    d = os.path.join(_base(root), "tiles", "daily", "ZZ", "T000_000")
    assert len(glob.glob(os.path.join(d, "*.nc"))) == 2
    a = io.xr_get_ccf_daily(root, LIN, "filter_1", "XX.A.00", "XX.B.00", "ZZ", "2025-01-01")
    np.testing.assert_array_equal(a.values, d1[0] + 100)
    c = io.xr_get_ccf_daily(root, LIN, "filter_1", "XX.A.00", "XX.C.00", "ZZ", "2025-01-01")
    np.testing.assert_array_equal(c.values, d1[1])
    # full re-run: the older parts are removed
    io.xr_save_ccf_tile(root, LIN, "filter_1", "ZZ", "T000_000", "2025-01-01",
                        pairs, TAXIS, d1 - 1, blocks=B)
    assert len(glob.glob(os.path.join(d, "*.nc"))) == 1
    assert not glob.glob(os.path.join(d, "*.tmp-*"))
    c = io.xr_get_ccf_daily(root, LIN, "filter_1", "XX.A.00", "XX.C.00", "ZZ", "2025-01-01")
    np.testing.assert_array_equal(c.values, d1[1] - 1)
    with pytest.raises(FileNotFoundError):
        io.xr_get_ccf_daily(root, LIN, "filter_1", "XX.A.00", "XX.D.00", "ZZ", "2025-01-01")


def test_all_windows_valid_mask(tmp_path):
    root = str(tmp_path)
    pairs = ["XX.A.00_XX.B.00", "XX.A.00_XX.C.00"]
    times = ["2025-01-01T00:00", "2025-01-01T00:30", "2025-01-01T01:00"]
    data = np.random.rand(2, 3, 5).astype(np.float32)
    valid = np.array([[1, 1, 1], [1, 0, 1]], np.uint8)
    data[1, 1] = np.nan
    data[0, 2] = np.nan            # a stored NaN window stays a window
    io.xr_save_ccf_tile(root, LIN, "filter_1", "ZZ", "T000_000", "2025-01-01",
                        pairs, TAXIS, data, window_times=times, valid=valid, blocks=1)
    b = io.xr_get_ccf_all(root, LIN, "filter_1", "XX.A.00", "XX.B.00", "ZZ", "2025-01-01")
    assert b.sizes["times"] == 3 and np.isnan(b.values[2]).all()
    c = io.xr_get_ccf_all(root, LIN, "filter_1", "XX.A.00", "XX.C.00", "ZZ", "2025-01-01")
    assert c.sizes["times"] == 2
    np.testing.assert_array_equal(c.values, data[1, [0, 2]])
    t = io.ccf_common_times(root, LIN + ["filter_1", "stack_1"], "XX.A.00", "XX.C.00",
                            ["ZZ"], ["2025-01-01"])
    assert len(t) == 2
    ds = io.xr_load_ccf_for_stack(root, LIN + ["filter_1", "stack_1"], "XX.A.00", "XX.C.00",
                                  "ZZ", ["2025-01-01"])
    np.testing.assert_array_equal(ds.CCF.values, data[1, [0, 2]])


def test_layout_blocks_change_refused(tmp_path):
    base = _base(str(tmp_path))
    io.write_tile_layout(base, 4)
    io.write_tile_layout(base, 4)
    with pytest.raises(ValueError):
        io.write_tile_layout(base, 5)


def test_stale_tmp_removed(tmp_path):
    root = str(tmp_path)
    d = os.path.join(_base(root), "tiles", "daily", "ZZ", "T000_000")
    os.makedirs(d)
    old, new = os.path.join(d, "x.nc.tmp-1"), os.path.join(d, "y.nc.tmp-2")
    for f in (old, new):
        open(f, "w").close()
    os.utime(old, (0, 0))
    io.xr_save_ccf_tile(root, LIN, "filter_1", "ZZ", "T000_000", "2025-01-01",
                        ["XX.A.00_XX.B.00"], TAXIS, np.zeros((1, 5)), blocks=1)
    assert not os.path.exists(old) and os.path.exists(new)


def test_layout_switch_refused(tmp_path):
    """tile <-> pair on a folder that holds the other layout: refused (the
    readers follow layout.json and would serve stale data or hide files)."""
    root = str(tmp_path)
    io.xr_save_ccf_tile(root, LIN, "filter_1", "ZZ", "T000_000", "2025-01-01",
                        ["XX.A.00_XX.B.00"], TAXIS, np.zeros((1, 5)), blocks=1)
    with pytest.raises(ValueError):
        io.save_daily_ccf(root, LIN, "filter_1", "XX.A.00", "XX.B.00", "ZZ",
                          "2025-01-01", np.ones(5, np.float32), TAXIS)
    root2 = str(tmp_path / "p")
    io.save_daily_ccf(root2, LIN, "filter_1", "XX.A.00", "XX.C.00", "ZZ",
                      "2024-12-31", np.ones(5, np.float32), TAXIS)
    with pytest.raises(ValueError):
        io.xr_save_ccf_tile(root2, LIN, "filter_1", "ZZ", "T000_000", "2025-01-01",
                            ["XX.A.00_XX.B.00"], TAXIS, np.zeros((1, 5)), blocks=1)


def test_layout_cache_and_missing_tile(tmp_path):
    import shutil
    root = str(tmp_path)
    base = _base(root)
    io.write_tile_layout(base, 4)
    assert io.tile_blocks(base) == 4
    shutil.rmtree(os.path.join(base, "tiles"))
    assert io.tile_blocks(base) is None          # cache revalidated
    for comp in ("ZZ", "EE"):
        io.xr_save_ccf_tile(root, LIN, "filter_1", comp, "T000_000", "2025-01-01",
                            ["XX.A.00_XX.B.00"], TAXIS, np.zeros((1, 5)), blocks=1)
    os.rename(os.path.join(base, "tiles", "daily", "EE", "T000_000"),
              os.path.join(base, "tiles", "daily", "EE", "T999_999"))
    io._PARTS_CACHE.clear()
    out = io.tile_inventory(base, "daily", 1, pair="XX.A.00:XX.B.00", date="2025-01-01")
    assert out == [("ZZ", "XX.A.00:XX.B.00", "2025-01-01")]
