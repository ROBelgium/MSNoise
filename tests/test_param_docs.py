"""The config CSVs carry the parameter documentation (units, levels)."""
import csv
import glob
import os

import msnoise
from msnoise.core.param_docs import LEVELS, params

CFG = os.path.join(os.path.dirname(msnoise.__file__), "config")
UNITS = {"", "Hz", "s", "km/s", "fraction", "0–1", "%", "σ", "°", "dB", "octaves",
         "days", "periods", "timedelta", "× RMS", "× 1/wlen", "cycles", "km", "nm/s"}


def _cats():
    return sorted(os.path.basename(f)[7:-4] for f in glob.glob(os.path.join(CFG, "config_*.csv")))


def test_every_row_has_unit_and_level():
    for cat in _cats():
        with open(os.path.join(CFG, f"config_{cat}.csv"), newline="", encoding="utf-8") as f:
            rows = list(csv.DictReader(f))
        assert rows and {"unit", "level"} <= set(rows[0]), cat
        for r in rows:
            assert r["level"] in LEVELS, (cat, r["name"], r["level"])
            assert r["unit"] in UNITS, (cat, r["name"], r["unit"])
        assert any(r["level"] == "essential" for r in rows), cat


def test_frequency_and_time_params_have_units():
    for cat in _cats():
        for name, d in params(cat).items():
            if d["type"] == "float" and (name.endswith(("freqmin", "freqmax"))
                                         or name.endswith(("_minlag", "_width"))):
                assert d["unit"], f"{cat}.{name} has no unit"


def test_plugin_csv_without_new_columns(tmp_path, monkeypatch):
    from msnoise.core import param_docs
    (tmp_path / "config_plug.csv").write_text(
        "name,default,definition,type,possible_values\nx,1,An x,int,\n")
    monkeypatch.setattr(param_docs, "_DIR", str(tmp_path))
    param_docs.params.cache_clear()
    try:
        assert param_docs.param_doc("plug", "x")["level"] == "advanced"
        assert param_docs.unit("plug", "x") == ""
    finally:
        param_docs.params.cache_clear()


# ── depends column ──────────────────────────────────────────────────────────

def test_depends_rules_are_valid():
    from msnoise.core.param_docs import parse_depends
    for cat in _cats():
        ps = params(cat)
        for name, d in ps.items():
            for neg, ctrl, op, vals in parse_depends(d["depends"]):
                where = f"{cat}.{name}: {d['depends']}"
                assert ctrl in ps and ctrl != name, where
                c = ps[ctrl]
                if op in ("<", ">"):
                    assert len(vals) == 1 and float(vals[0]) is not None, where
                elif c["type"] == "bool":
                    assert set(vals) <= {"Y", "N"}, where
                elif c["choices"]:
                    assert set(vals) <= set(c["choices"]) | {""}, where
                elif c["type"] in ("float", "int"):
                    for v in vals:
                        float(v)


def test_depends_has_no_cycle():
    from msnoise.core.param_docs import parse_depends
    for cat in _cats():
        ps = params(cat)
        graph = {n: {c[1] for c in parse_depends(d["depends"])} for n, d in ps.items()}

        def visit(n, path):
            assert n not in path, f"{cat}: cycle {' -> '.join(path + [n])}"
            for m in graph.get(n, ()):
                visit(m, path + [n])
        for n in graph:
            visit(n, [])


def test_depends_evaluation():
    from msnoise.core.param_docs import inactive_reason as why, unused_params
    # enum, OR, numbers written differently, booleans written differently
    assert why("stack", "pws_power", {"stack_method": "tfpws"}) is None
    assert why("stack", "pws_timegate", {"stack_method": "tfpws"}) == "stack_method is tfpws"
    assert why("cc", "ramn_eqfilt", {"time_norm_before_whiten": "-2.0"}) is None
    assert why("cc", "ramn_eqfilt", {"time_norm_before_whiten": 3}) == \
        "time_norm_before_whiten is 3"
    assert why("stack", "wiener_mode", {"wienerfilt": True}) is None
    assert why("stack", "wiener_mode", {"wienerfilt": "N"}) == "wienerfilt is N"
    # AND, empty value, negated numeric test
    assert why("cc", "whitening_psd_share", {"whitening": "A", "whitening_type": "PSD"}) is None
    assert why("cc", "whitening_psd_share", {"whitening": "N", "whitening_type": "PSD"}) == "whitening is N"
    assert why("cc", "rotation_azimuth_single_station", {}) == "rotation_components is empty"
    assert why("cc", "rotation_azimuth_single_station", {"rotation_components": "RR"}) is None
    assert why("refstack", "stack_method", {"ref_begin": "2014-01-01"}) is None
    assert why("refstack", "stack_method", {"ref_begin": "-5"}) == "ref_begin is -5"
    # transitive: refstack pws_power needs stack_method, unused in rolling mode
    assert why("refstack", "pws_power", {"ref_begin": "-5", "stack_method": "pws"}) \
        == "stack_method is unused (ref_begin is -5)"
    # defaults: a fresh set
    u = unused_params("mwcs_dtt", {})
    assert set(u) == set()               # dtt_lag=dynamic by default
    assert set(unused_params("mwcs_dtt", {"dtt_lag": "static"})) == {"dtt_v"}
    assert "dtt_minlag" not in unused_params("mwcs_dtt", {"dtt_lag": "dynamic"})  # margin


def test_depends_text():
    from msnoise.core.param_docs import depends_text
    assert depends_text("stack", "pws_power") == "Used when stack_method = pws or tfpws."
    assert depends_text("cc", "whitening_psd_share") == \
        "Used when whitening ≠ N and whitening_type = PSD."
    assert depends_text("refstack", "stack_method") == "Used when ref_begin is not negative."
    assert depends_text("cc", "rotation_azimuth_single_station") == \
        "Used when rotation_components is set."
    assert depends_text("cc", "maxlag") == ""


def test_plugin_csv_without_depends(tmp_path, monkeypatch):
    from msnoise.core import param_docs
    (tmp_path / "config_plug.csv").write_text(
        "name,default,definition,type,possible_values\nx,1,An x,int,\n")
    monkeypatch.setattr(param_docs, "_DIR", str(tmp_path))
    param_docs.params.cache_clear()
    try:
        assert param_docs.inactive_reason("plug", "x", {}) is None
        assert param_docs.unused_params("plug", {}) == {}
    finally:
        param_docs.params.cache_clear()
