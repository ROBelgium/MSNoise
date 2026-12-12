"""Tests for msnoise.core.project_io and msnoise.project.

- scan_lineages: exact categories, lineage relative to the output folder
- build_params_from_project_yaml: typed layers, global layer, CSV defaults
- job reconstruction rules (_jobs_for_step)
- export_project → extract_archive → MSNoiseProject.list()
"""
import json
import tarfile
import tempfile

import numpy as np
import pandas as pd
import pytest
import xarray as xr
import yaml

from msnoise.core.project_io import (
    ARCHIVE_OUTPUT,
    LEVEL_CATEGORIES,
    LEVEL_NEXT,
    _jobs_for_step,
    _pair_from_stem,
    build_params_from_project_yaml,
    export_project,
    extract_archive,
    file_sha256,
    imported_levels,
    scan_lineages,
    yaml_scopes,
)
from msnoise.project import MSNoiseProject

PAIR = "BE.UCC.00_BE.MEM.00"


def _nc(path, times):
    path.parent.mkdir(parents=True, exist_ok=True)
    xr.Dataset({"v": ("times", np.zeros(len(times)))},
               coords={"times": pd.to_datetime(times)}).to_netcdf(path)


# ---------------------------------------------------------------------------
# Fixtures
# ---------------------------------------------------------------------------

@pytest.fixture
def simple_project(tmp_path):
    """project.yaml (no database) + outputs under OUT/ for two filters."""
    doc = {
        "msnoise_project_version": 1,
        "global_1": {"startdate": "2014-01-01", "enddate": "2014-01-03",
                     "output_folder": "OUT"},
        "preprocess_1": {"after": "global_1", "cc_sampling_rate": "50.0"},
        "cc_1": {"after": "preprocess_1", "maxlag": "60"},
        "filter_1": {"after": "cc_1", "freqmin": "0.1", "freqmax": "1.0"},
        "filter_2": {"after": "cc_1", "freqmin": "1.0", "freqmax": "5.0"},
        "stack_1": {"after": "filter_1", "mov_stack": "(('2D','1D'))"},
        "stack_2": {"after": "filter_2"},
        "refstack_1": {"after": "filter_1"},
        "refstack_2": {"after": "filter_2"},
        "mwcs_1": {"after": "refstack_1"},
        "mwcs_dtt_1": {"after": "mwcs_1"},
    }
    (tmp_path / "project.yaml").write_text(yaml.dump(doc))
    out = tmp_path / "OUT" / "preprocess_1" / "cc_1"
    days = ["2014-01-02", "2014-01-03", "2014-01-04"]   # window ends
    for n in ("1", "2"):
        f = out / f"filter_{n}"
        _nc(f / f"stack_{n}" / "_output" / "1D_1D" / "ZZ" / f"{PAIR}.nc", days)
        _nc(f / f"refstack_{n}" / "_output" / "REF" / "ZZ" / f"{PAIR}.nc",
            ["2014-01-01"])
        _nc(f / "_output" / "daily" / "ZZ" / PAIR / "2014-01-01.nc",
            ["2014-01-01"])
    m = out / "filter_1" / "stack_1" / "refstack_1" / "mwcs_1"
    _nc(m / "_output" / "1D_1D" / "ZZ" / f"{PAIR}.nc", days)
    _nc(m / "mwcs_dtt_1" / "_output" / "1D_1D" / "ZZ" / f"{PAIR}.nc", days)
    return tmp_path


# ---------------------------------------------------------------------------
# Unit tests
# ---------------------------------------------------------------------------

class TestPairFromStem:
    def test_simple(self):
        assert _pair_from_stem("BE.UCC.00_BE.MEM.00") == "BE.UCC.00:BE.MEM.00"

    def test_autocorrelation(self):
        assert _pair_from_stem("BE.UCC.00_BE.UCC.00") == "BE.UCC.00:BE.UCC.00"


class TestScanLineages:
    def test_lineage_relative_to_output_folder(self, simple_project):
        names = [r[0] for r in scan_lineages(simple_project / "OUT", "stack")]
        assert names == [["preprocess_1", "cc_1", "filter_1", "stack_1"],
                         ["preprocess_1", "cc_1", "filter_2", "stack_2"]]

    def test_exact_category(self, simple_project):
        root = simple_project / "OUT"
        assert [r[0][-1] for r in scan_lineages(root, "mwcs")] == ["mwcs_1"]
        assert [r[0][-1] for r in scan_lineages(root, "mwcs_dtt")] == ["mwcs_dtt_1"]

    def test_cc_is_filter_folders(self, simple_project):
        got = [r[0] for r in scan_lineages(simple_project / "OUT", "cc")]
        assert got == [["preprocess_1", "cc_1", "filter_1"],
                       ["preprocess_1", "cc_1", "filter_2"]]

    def test_missing_output_excluded(self, tmp_path):
        (tmp_path / "stack_1").mkdir()
        assert scan_lineages(tmp_path, "stack") == []

    def test_missing_root(self, tmp_path):
        assert scan_lineages(tmp_path / "nope", "stack") == []


class TestScopes:
    def test_yaml_scopes(self):
        doc = {"mwcs_dtt_1": {"after": "mwcs_1", "via": {"mwcs_1": "stack_1"}},
               "stack_1": {"after": "filter_1"}}
        assert yaml_scopes(doc) == {("mwcs_1", "mwcs_dtt_1"): {"stack_1"}}

    def test_excluded_lineage_skipped(self, simple_project):
        root = simple_project / "OUT"
        old = root / "preprocess_1/cc_1/filter_2/stack_2/refstack_2/mwcs_1"
        _nc(old / "_output" / "1D_1D" / "ZZ" / f"{PAIR}.nc", ["2014-01-02"])
        assert len(scan_lineages(root, "mwcs")) == 2
        scopes = {("refstack_2", "mwcs_1"): {"stack_1"}}
        got = scan_lineages(root, "mwcs", scopes)
        assert [r[0][3] for r in got] == ["stack_1"]


class TestBuildParams:
    LIN = ["preprocess_1", "cc_1", "filter_2", "stack_2"]

    def test_typed_layers(self, simple_project):
        p = build_params_from_project_yaml(simple_project / "project.yaml",
                                           self.LIN)
        assert p.lineage_names == self.LIN
        assert p.global_.startdate == "2014-01-01"
        assert p.preprocess.cc_sampling_rate == 50.0
        assert p.cc.maxlag == 60.0 and isinstance(p.cc.maxlag, float)
        assert p.filter.freqmin == 1.0
        assert p.stack.mov_stack == [("1D", "1D")]       # CSV default
        assert isinstance(p.global_.hpc, bool)

    def test_mov_stack_and_output_folder(self, simple_project):
        p = build_params_from_project_yaml(
            simple_project / "project.yaml",
            ["preprocess_1", "cc_1", "filter_1", "stack_1"], "/x")
        assert p.stack.mov_stack == [("2D", "1D")]
        assert p.global_.output_folder == "/x"

    def test_meta_keys_stripped(self, simple_project):
        p = build_params_from_project_yaml(simple_project / "project.yaml",
                                           self.LIN)
        for cat, layer in object.__getattribute__(p, "_layers").items():
            assert "after" not in layer, cat


class TestLevels:
    def test_constants(self):
        assert set(LEVEL_NEXT) == set(LEVEL_CATEGORIES)
        assert LEVEL_CATEGORIES["psd"] == ["psd", "psd_rms"]

    def test_imported_levels(self, simple_project):
        assert imported_levels(simple_project) == ["cc", "stack", "mwcs"]


class TestJobRules:
    def test_stack_days_shifted_and_clipped(self, simple_project):
        d = simple_project / "OUT/preprocess_1/cc_1/filter_1/stack_1"
        # window ends 01-02..01-04, 1D step → days 01-01..01-03
        assert _jobs_for_step("stack", d, "2014-01-01", "2014-01-03") == {
            ("BE.UCC.00:BE.MEM.00", f"2014-01-0{i}") for i in (1, 2, 3)}
        assert len(_jobs_for_step("stack", d, "2014-01-02", "2014-01-02")) == 1

    def test_cc_refstack(self, simple_project):
        f = simple_project / "OUT/preprocess_1/cc_1/filter_1"
        assert _jobs_for_step("cc", f, None, None) == {
            ("BE.UCC.00:BE.MEM.00", "2014-01-01")}
        assert _jobs_for_step("refstack", f / "refstack_1", None, None) == {
            ("BE.UCC.00:BE.MEM.00", "REF")}

    def test_preprocess_psd_dvv(self, tmp_path):
        pre = tmp_path / "preprocess_1"
        (pre / "_output" / "2014-01-01").mkdir(parents=True)
        (pre / "_output" / "2014-01-01" / "BE.UCC.00.mseed").write_bytes(b"")
        assert _jobs_for_step("preprocess", pre, None, None) == {
            ("BE.UCC.00", "2014-01-01")}
        psd = tmp_path / "psd_1"
        _nc(psd / "_output" / "daily" / "BE.UCC.00.HHZ" / "2014-01-01.nc",
            ["2014-01-01"])
        assert _jobs_for_step("psd", psd, None, None) == {
            ("BE.UCC.00", "2014-01-01")}
        dvv = tmp_path / "mwcs_dtt_dvv_1"
        _nc(dvv / "_output" / "1D_1D" / "dvv_CC_ZZ.nc", ["2014-01-01"])
        assert _jobs_for_step("mwcs_dtt_dvv", dvv, None, None) == {
            ("ALL", "DVV")}


# ---------------------------------------------------------------------------
# Integration — export → extract → MSNoiseProject.list()
# ---------------------------------------------------------------------------

def _members(path):
    import zstandard as zstd
    with open(path, "rb") as fh:
        with zstd.ZstdDecompressor().stream_reader(fh) as r:
            with tarfile.open(fileobj=r, mode="r|") as tf:
                return [m.name for m in tf]


class TestExportImportRoundtrip:
    def test_archive_layout(self, simple_project):
        out = simple_project / "level_stack.tar.zst"
        sha = export_project(simple_project, "stack", out)
        assert len(sha) == 64
        names = _members(out)
        assert {"meta.yaml", "MANIFEST.json", "project.yaml"} <= set(names)
        assert all(n.startswith(f"{ARCHIVE_OUTPUT}/preprocess_1/")
                   for n in names if n.endswith(".nc"))
        assert not any("params.yaml" in n for n in names)
        assert not any("/mwcs_1/" in n or "/_output/daily/" in n
                       for n in names)
        # nothing written into the project
        assert not list((simple_project / "OUT").rglob("params.yaml"))

    def test_manifest_and_meta(self, simple_project):
        out = simple_project / "level_stack.tar.zst"
        export_project(simple_project, "stack", out)
        with tempfile.TemporaryDirectory() as td:
            root = extract_archive(out, td)
            manifest = json.loads((root / "MANIFEST.json").read_text())
            for rel, info in manifest.items():
                assert file_sha256(root / rel) == info["sha256"], rel
            assert yaml.safe_load((root / "meta.yaml").read_text())[
                "entry_level"] == "stack"
            doc = yaml.safe_load((root / "project.yaml").read_text())
            assert doc["global_1"]["output_folder"] == ARCHIVE_OUTPUT

    def test_empty_level_raises(self, simple_project):
        with pytest.raises(FileNotFoundError):
            export_project(simple_project, "dvv", simple_project / "x.tar.zst")

    def test_extract_and_list(self, simple_project):
        out = simple_project / "level_stack.tar.zst"
        export_project(simple_project, "stack", out)
        with tempfile.TemporaryDirectory() as td:
            root = extract_archive(out, td)
            proj = MSNoiseProject.from_project_dir(root)
            res = proj.list("stack")
            assert [r.lineage_names[-1] for r in res] == ["stack_1", "stack_2"]
            r = res[0]
            assert r.output_folder == str(root / ARCHIVE_OUTPUT)
            assert r.params.global_.output_folder == r.output_folder
            assert r.params.stack.mov_stack == [("2D", "1D")]
            assert len(proj.list("refstack")) == 2
            assert proj.list("mwcs") == []

    def test_multi_level_and_branches(self, simple_project):
        with tempfile.TemporaryDirectory() as td:
            for lv in ("cc", "stack", "mwcs"):
                arc = simple_project / f"level_{lv}.tar.zst"
                export_project(simple_project, lv, arc)
                root = extract_archive(arc, td)
            proj = MSNoiseProject.from_project_dir(root)
            assert imported_levels(root) == ["cc", "stack", "mwcs"]
            assert len(proj.list("cc")) == 2
            (m,) = proj.list("mwcs")
            (b,) = m.branches()
            assert b.category == "mwcs_dtt"
            assert "mwcs_dtt" in object.__getattribute__(b.params, "_layers")

    def test_from_project_dir_raises_without_project_yaml(self, tmp_path):
        with pytest.raises(FileNotFoundError, match="project.yaml"):
            MSNoiseProject.from_project_dir(tmp_path)

    def test_db_property_raises_without_init(self, simple_project):
        proj = MSNoiseProject.from_project_dir(simple_project)
        with pytest.raises(RuntimeError, match="init_db"):
            _ = proj.db


class TestSafeExtract:
    """extract_archive must refuse members escaping the destination."""

    def _make_zst(self, tmp_path, name, data=b"x"):
        import io
        zstd = pytest.importorskip("zstandard")
        raw = io.BytesIO()
        with tarfile.open(fileobj=raw, mode="w") as tf:
            info = tarfile.TarInfo(name)
            info.size = len(data)
            tf.addfile(info, io.BytesIO(data))
        out = tmp_path / "evil.tar.zst"
        out.write_bytes(zstd.ZstdCompressor().compress(raw.getvalue()))
        return out

    def test_parent_traversal_rejected(self, tmp_path):
        arc = self._make_zst(tmp_path, "../escape.txt")
        dest = tmp_path / "dest"
        with pytest.raises(Exception):
            extract_archive(arc, dest)
        assert not (tmp_path / "escape.txt").exists()

    def test_normal_member_extracted(self, tmp_path):
        arc = self._make_zst(tmp_path, "sub/ok.txt", b"hello")
        dest = tmp_path / "dest"
        extract_archive(arc, dest)
        assert (dest / "sub" / "ok.txt").read_bytes() == b"hello"


@pytest.mark.parametrize("v, want", [("2.0.0a2.dev39+g84bada7d1.d20261212", "2.0.0"),
                                     ("2.0.1", "2.0.1"), ("2.1.0rc1", "2.1.0")])
def test_bundle_pointer_version_is_a_release(v, want):
    """bundle_pointer.yaml gets N.N.N (the MRP schema), not a dev version."""
    from msnoise.core.project_io import _release
    assert _release(v) == want
