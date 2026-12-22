"""psd.psd_response: PSDs with or without an instrument response."""
import numpy as np
import pytest
from obspy import Trace, UTCDateTime, read_inventory


def _trace(sigma=100.0, fs=20.0, hours=3, net="XX", sta="AAA", cha="HHZ"):
    rng = np.random.default_rng(1)
    tr = Trace(rng.normal(0, sigma, int(hours * 3600 * fs)),
               header={"network": net, "station": sta, "location": "",
                       "channel": cha, "sampling_rate": fs,
                       "starttime": UTCDateTime(2020, 1, 1)})
    return tr


KW = dict(ppsd_length=3600.0, overlap=0.0, period_smoothing_width_octaves=0.125,
          period_step_octaves=0.0125, period_limits=(0.2, 20.0), db_bins=(-200, -50, 1.0))


def test_counts_psd_level_and_rms():
    """White noise of sigma counts: one-sided PSD 2 sigma²/fs (here 30 dB)."""
    from msnoise.s20_psd_compute import make_ppsd
    from msnoise.core.io import psd_ppsd_to_dataset
    from msnoise.core.signal import psd_df_rms
    tr = _trace()
    ppsd, unit = make_ppsd(tr.stats, "counts", None, **KW)
    assert unit == "counts"
    ppsd.add(tr)
    ds = psd_ppsd_to_dataset(ppsd)
    ds.attrs["psd_unit"] = unit
    level = 10 * np.log10(2 * 100.0 ** 2 / 20.0)
    assert abs(np.median(ds.PSD.values) - level) < 1.0
    rms = psd_df_rms(ds, [(0.5, 4.5)], output="VEL")      # counts: no integration
    assert rms.attrs["rms_unit"] == "counts"
    np.testing.assert_allclose(rms.RMS.values, np.sqrt(2 * 100.0 ** 2 / 20.0 * 4.0), rtol=0.1)


def test_modes_without_response():
    from msnoise.s20_psd_compute import make_ppsd
    tr = _trace()
    assert make_ppsd(tr.stats, "remove", None, **KW) == (None, None)
    assert make_ppsd(tr.stats, "auto", None, **KW)[1] == "counts"
    with pytest.raises(ValueError):
        make_ppsd(tr.stats, "nope", None, **KW)


def test_auto_uses_the_response_when_usable():
    from msnoise.s20_psd_compute import make_ppsd, response_usable
    inv = read_inventory()                    # ObsPy example, full responses
    net, sta = inv[0].code, inv[0][0].code
    cha = inv[0][0][0]
    tr = _trace(net=net, sta=sta, cha=cha.code, fs=cha.sample_rate or 20.0)
    tr.stats.location = cha.location_code
    tr.stats.starttime = cha.start_date + 86400
    assert response_usable(inv, tr.stats)
    assert make_ppsd(tr.stats, "auto", inv, **KW)[1] == "acceleration"
    assert make_ppsd(tr.stats, "counts", inv, **KW)[1] == "counts"


def test_pressure_channel_is_not_ground_motion():
    """A hydrophone PSD was multiplied by (2 pi f)^2 and called acceleration."""
    from msnoise.s20_psd_compute import is_pressure, make_ppsd
    inv = read_inventory()
    cha = inv[0][0][0]
    tr = _trace(net=inv[0].code, sta=inv[0][0].code, cha=cha.code, fs=cha.sample_rate or 20.0)
    tr.stats.location = cha.location_code
    tr.stats.starttime = cha.start_date + 86400
    assert not is_pressure(inv, tr.stats)
    cha.response.instrument_sensitivity.input_units = "PA"
    assert is_pressure(inv, tr.stats)
    assert make_ppsd(tr.stats, "auto", inv, **KW)[1] == "counts"
    assert make_ppsd(tr.stats, "remove", inv, **KW) == (None, None)


def test_counts_hv_independent_of_a_common_response():
    """H/V of counts PSDs = H/V of response-removed PSDs when the three
    components share one response (the response cancels in the ratio)."""
    from msnoise.s20_psd_compute import make_ppsd
    from msnoise.core.io import psd_ppsd_to_dataset
    rng = np.random.default_rng(3)
    p = {}
    for c, s in zip("ZEN", (1.0, 1.7, 1.3)):
        tr = _trace(cha=f"HH{c}")
        tr.data = rng.normal(0, 100 * s, tr.stats.npts)
        pp, _ = make_ppsd(tr.stats, "counts", None, **KW)
        pp.add(tr)
        p[c] = 10 ** (psd_ppsd_to_dataset(pp).PSD.values / 10)
    hv = np.sqrt((p["E"] + p["N"]) / p["Z"])
    np.testing.assert_allclose(np.median(hv), np.sqrt(1.7 ** 2 + 1.3 ** 2), rtol=0.05)
