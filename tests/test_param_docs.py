"""The config CSVs carry the parameter documentation (units, levels)."""
import csv
import glob
import os

import msnoise
from msnoise.core.param_docs import LEVELS, params

CFG = os.path.join(os.path.dirname(msnoise.__file__), "config")
UNITS = {"", "Hz", "s", "km/s", "fraction", "0–1", "%", "σ", "°", "dB", "octaves",
         "days", "periods", "timedelta", "× RMS"}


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
