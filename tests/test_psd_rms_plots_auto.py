"""psd_rms plots: resampling never finer than the data, file names."""
import numpy as np
import pandas as pd


def test_resample_not_finer_than_data():
    from msnoise.plots.psd_rms import localize_tz_and_reindex
    idx = pd.date_range("2024-01-01", periods=48, freq="1h")
    df = pd.DataFrame({"b": np.arange(48.0)}, index=idx)
    for freq in ("auto", "30min", "15min"):
        out = localize_tz_and_reindex(df, freq)
        assert len(out) == 48 and not out["b"].isna().any()
    out = localize_tz_and_reindex(df, "2h")              # coarser: honoured
    assert len(out) == 24
