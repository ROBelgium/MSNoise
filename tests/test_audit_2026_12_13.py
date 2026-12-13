"""Fixes from the 2026-12-13 audit review (small API behaviours)."""
import numpy as np
import pytest


def test_nextpow2_zero():
    from msnoise.core.signal import nextpow2
    assert nextpow2(100) == 7.0
    with pytest.raises(ValueError):
        nextpow2(0)


def test_getcoherence_clip_on_magnitude():
    from msnoise.core.signal import getCoherence
    a = np.array([1.0, 2.0, 0.0])
    coh = getCoherence(np.array([0.5, 9.0, 1.0]) * (1 + 1j) / np.sqrt(2), a, a)
    assert np.all(np.abs(coh) <= 1 + 1e-12)
    assert abs(coh[0]) == pytest.approx(0.5) and coh[2] == 0


def test_update_config_null_equality(chk_project):
    from msnoise.core.config import get_config, update_config
    update_config(chk_project, "response_path", "NONULLISH", category="global",
                  set_number=1)
    assert get_config(chk_project, "response_path", category="global",
                      set_number=1) == "NONULLISH"
    update_config(chk_project, "response_path", " null ", category="global",
                  set_number=1)
    assert get_config(chk_project, "response_path", category="global",
                      set_number=1) in (None, "")
    with pytest.raises(ValueError):
        update_config(chk_project, "startdate", "not-a-date", category="global",
                      set_number=1)
