"""End-to-end test of ``msnoise cc rotate`` (s04_rotate.main) on synthetic data.

Builds a throw-away project (SQLite) with two stations, writes a synthetic
3x3 (Z, E, N) stack tensor and REF tensor for the pair, runs the rotation
step and checks that:

* every rotated component file is written for the stack and the REF;
* files keep the layout of the base files (CCF: times x taxis, REF: taxis);
* values equal ``rotate_ccf_tensor`` with the expected compass azimuths
  (R along the A->B great circle at both stations);
* the base ZZ file is not modified.

Rotation: the nine Z/E/N stacks must average the same windows."""
import os
import numpy as np
import pandas as pd
import pytest
import xarray as xr
from msnoise.core.io import ccf_common_times, xr_load_ccf_for_stack, xr_save_ccf_all
from msnoise.core.rotation import BASE_COMPS, rotation_base_comps


@pytest.fixture
def rot_project(tmp_path, monkeypatch):
    from msnoise.core.db import create_database_inifile, connect
    from msnoise.core.config import create_config_set, update_config
    from msnoise.core.workflow import (create_workflow_steps_from_config_sets,
                                       create_workflow_links_from_steps)
    from msnoise.core.stations import update_station
    from msnoise.msnoise_table_def import declare_tables, DataSource

    monkeypatch.chdir(tmp_path)
    create_database_inifile(tech=1, hostname="rot.sqlite", database="",
                            username="", password="", prefix="")
    db = connect()
    declare_tables().Base.metadata.create_all(db.get_bind())
    db.add(DataSource(name="local", uri=str(tmp_path / "data"),
                      data_structure="SDS", auth_env="MSNOISE",
                      network_code="*", channels="*"))
    db.commit()
    for cat in ["global", "preprocess", "cc", "filter", "stack", "refstack"]:
        create_config_set(db, cat)
    update_config(db, "maxlag", "5.0", category="cc", set_number=1)
    update_config(db, "cc_sampling_rate", "10.0", category="cc", set_number=1)
    update_config(db, "mov_stack", "(('1D','1D'),)", category="stack",
                  set_number=1)
    create_workflow_steps_from_config_sets(db)
    create_workflow_links_from_steps(db)
    # B is ~north-east of A
    update_station(db, "XX", "AAA", 5.0, 50.0, 0.0, coordinates="DEG", used=1)
    update_station(db, "XX", "BBB", 5.1, 50.1, 0.0, coordinates="DEG", used=1)
    yield db
    db.close()


def _write_tensor(db, seed=0):
    from msnoise.results import MSNoiseResult
    from msnoise.core.io import xr_save_ccf, xr_save_ref
    from msnoise.core.workflow import get_t_axis

    r = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1)
    params = r.params
    taxis = get_t_axis(params)
    root = params.global_.output_folder
    upstream = r._lineage_through("stack")[:-1]
    times = pd.date_range("2020-01-01", periods=3)
    rng = np.random.default_rng(seed)
    base, ref = {}, {}
    for a in "ZEN":
        for b in "ZEN":
            c = a + b
            data = rng.standard_normal((len(times), len(taxis))).astype("float32")
            da = xr.DataArray(data, dims=["times", "taxis"],
                              coords={"times": times, "taxis": taxis}, name="CCF")
            xr_save_ccf(root, upstream, "stack_1", "XX.AAA.00", "XX.BBB.00", c,
                        ("1D", "1D"), taxis, da.to_dataset(), overwrite=True)
            base[c] = da
            rv = xr.DataArray(rng.standard_normal(len(taxis)).astype("float32"),
                              dims=["taxis"], coords={"taxis": taxis}, name="REF")
            xr_save_ref(root, upstream, "refstack_1", "XX.AAA.00", "XX.BBB.00", c,
                        taxis, rv.to_dataset(), overwrite=True)
            ref[c] = rv
    return root, upstream, base, ref


def test_cc_rotate_end_to_end(rot_project):
    from msnoise.s04_rotate import main
    from msnoise.core.rotation import rotate_ccf_tensor
    from msnoise.core.stations import azimuth_from_coords

    db = rot_project
    root, upstream, base, ref = _write_tensor(db)
    zz_path = os.path.join(root, *upstream, "stack_1", "_output", "1D_1D", "ZZ",
                           "XX.AAA.00_XX.BBB.00.nc")
    zz_before = open(zz_path, "rb").read()

    main(preprocess=1, cc=1, filter=1, stack=1, force=True)

    az1 = azimuth_from_coords(5.0, 50.0, 5.1, 50.1)
    az2 = (azimuth_from_coords(5.1, 50.1, 5.0, 50.0) + 180.0) % 360.0
    assert 0 < az1 < 90
    exp = rotate_ccf_tensor(base, az1, az2)
    exp_ref = rotate_ccf_tensor(ref, az1, az2)

    for comp in ["ZR", "ZT", "RZ", "RR", "RT", "TZ", "TR", "TT"]:
        p = os.path.join(root, *upstream, "stack_1", "_output", "1D_1D", comp,
                         "XX.AAA.00_XX.BBB.00.nc")
        assert os.path.isfile(p), comp
        with xr.open_dataset(p) as ds:
            got = ds["CCF"].load()
        assert got.dims == ("times", "taxis")
        np.testing.assert_allclose(got.values, exp[comp].values, rtol=1e-4,
                                   atol=1e-5)

        pr = os.path.join(root, *upstream, "refstack_1", "_output", "REF", comp,
                          "XX.AAA.00_XX.BBB.00.nc")
        assert os.path.isfile(pr), "REF " + comp
        with xr.open_dataset(pr) as ds:
            gr = ds["REF"].load()
        assert gr.dims == ("taxis",)
        np.testing.assert_allclose(gr.values, exp_ref[comp].values, rtol=1e-4,
                                   atol=1e-5)

    # rotation never rewrites the base ZZ
    assert open(zz_path, "rb").read() == zz_before
    # nothing written into a doubled stack_1/stack_1 path
    assert not os.path.exists(os.path.join(root, *upstream, "stack_1", "stack_1"))


def test_cc_rotate_skips_incomplete_tensor(rot_project, caplog):
    from msnoise.s04_rotate import main
    db = rot_project
    root, upstream, _, _ = _write_tensor(db)
    os.remove(os.path.join(root, *upstream, "stack_1", "_output", "1D_1D", "EN",
                           "XX.AAA.00_XX.BBB.00.nc"))
    main(preprocess=1, cc=1, filter=1, stack=1, force=True)
    assert not os.path.exists(os.path.join(root, *upstream, "stack_1", "_output",
                                           "1D_1D", "RR"))


def test_cc_rotate_refuses_amplitude_destroying_config(rot_project):
    from msnoise.s04_rotate import main
    _write_tensor(rot_project)
    # default config: whitening A + brutal whitening
    assert main(preprocess=1, cc=1, filter=1, stack=1) is False


def _plane_wave_tensor(az, pol):
    """Tensor of a wave polarised along *pol* ('T', 'R' or 'Z') at both
    stations of a pair whose great circle has azimuth *az* (flat Earth)."""
    a = np.radians(az)
    vec = {"R": {"Z": 0.0, "E": np.sin(a), "N": np.cos(a)},
           "T": {"Z": 0.0, "E": np.cos(a), "N": -np.sin(a)},
           "Z": {"Z": 1.0, "E": 0.0, "N": 0.0}}[pol]
    c = xr.DataArray(np.sin(np.linspace(0, 20, 201)), dims=["taxis"])
    return {i + j: vec[i] * vec[j] * c for i in "ZEN" for j in "ZEN"}, c


@pytest.mark.parametrize("az", [17.0, 135.0, 250.0])
def test_rotation_physics_love_and_rayleigh(az):
    from msnoise.core.rotation import rotate_ccf_tensor
    t, c = _plane_wave_tensor(az, "T")
    out = rotate_ccf_tensor(t, az, az)
    np.testing.assert_allclose(np.abs(out["TT"].values), np.abs(c.values), atol=1e-6)
    for k in ("RR", "RT", "TR", "ZR", "RZ", "ZT", "TZ"):
        assert np.abs(out[k].values).max() < 1e-6, k
    r, c = _plane_wave_tensor(az, "R")
    out = rotate_ccf_tensor(r, az, az)
    np.testing.assert_allclose(np.abs(out["RR"].values), np.abs(c.values), atol=1e-6)
    for k in ("TT", "RT", "TR"):
        assert np.abs(out[k].values).max() < 1e-6, k


def test_rotation_guard_accepts_amplitude_preserving_config():
    from types import SimpleNamespace as NS
    from msnoise.core.rotation import rotation_config_issues
    ok = NS(cc=NS(keep_all=True, whitening="N", whitening_type="B", cc_normalisation="NO",
                  cc_type="CC", time_norm_before_whiten=0,
                  time_norm_after_whiten=0, stack_method="linear",
                  cc_type_single_station_AC="CC",
                  cc_type_single_station_SC="CC"),
            stack=NS(stack_method="linear", wienerfilt=False),
            refstack=NS(stack_method="linear", wienerfilt=False))
    assert rotation_config_issues(ok) == []
    ok.stack.wienerfilt = True
    ok.cc.time_norm_after_whiten = 3
    issues = rotation_config_issues(ok)
    assert any("wienerfilt" in i for i in issues)
    assert any("time_norm_after_whiten" in i for i in issues)


LIN = ["preprocess_1", "cc_1", "filter_1", "stack_1"]
COMPS = [a + b for a in BASE_COMPS for b in BASE_COMPS]


def test_common_windows(tmp_path):
    taxis = np.linspace(-1, 1, 5)
    day = "2020-01-01"
    t = pd.date_range(day, periods=4, freq="6h").values
    for c in COMPS:
        sel = t if c != "EE" else t[[0, 1, 3]]            # EE misses 12:00
        xr_save_ccf_all(str(tmp_path), LIN[:2], LIN[2], "A", "B", c, day, sel,
                        taxis, np.ones((len(sel), taxis.size)))
    common = ccf_common_times(str(tmp_path), LIN, "A", "B", COMPS, [day])
    assert len(common) == 3 and t[2] not in common
    ds = xr_load_ccf_for_stack(str(tmp_path), LIN, "A", "B", "NN", [day],
                               keep_times=common)
    assert ds.sizes["times"] == 3
    ds = xr_load_ccf_for_stack(str(tmp_path), LIN, "A", "B", "NN", [day])
    assert ds.sizes["times"] == 4


def test_rotation_base_comps():
    from obspy.core import AttribDict
    p = AttribDict(cc=AttribDict(rotation_components=""))
    assert rotation_base_comps(p, COMPS) == []
    p.cc.rotation_components = "RR,TT"
    assert rotation_base_comps(p, COMPS) == COMPS
    assert rotation_base_comps(p, ["ZZ", "EE", "NN"]) == []


def test_co_located_sensors_have_the_same_radial():
    """Two sensors at one place: R at both along the same direction (they
    came out opposite, RR = TT = -1 for identical records)."""
    from types import SimpleNamespace as NS
    from msnoise.s04_rotate import _pair_azimuths
    a = NS(X=5.0, Y=50.0, coordinates="DEG")
    b = NS(X=5.0, Y=50.0, coordinates="DEG")
    east = NS(X=5.1, Y=50.0, coordinates="DEG")
    assert _pair_azimuths(a, b, 30.0) == (30.0, 30.0)
    az1, az2 = _pair_azimuths(a, east, 30.0)
    assert az1 == pytest.approx(90, abs=0.1) and az2 == pytest.approx(90, abs=0.1)


def test_interferogram_rows_keep_their_date():
    from msnoise.plots.interferogram import regular_rows
    t = pd.DatetimeIndex(["2020-01-02", "2020-01-03", "2020-02-02", "2020-02-03"])
    da = xr.DataArray(np.arange(4.0)[:, None], dims=["times", "taxis"],
                      coords={"times": t, "taxis": [0.0]})
    out = regular_rows(da, "1D")
    assert out.sizes["times"] == 33 and int(out.notnull().sum()) == 4
    assert float(out.sel(times="2020-02-02").values[0]) == 2.0
