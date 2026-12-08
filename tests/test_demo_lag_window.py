"""Demo dv/v wrappers place the lag window as the steps do (distance 0: single-station start)."""
import numpy as np


def test_distance_zero_uses_ac_minlag(monkeypatch):
    from msnoise.core import compute
    from msnoise.demo import dvv, synth
    seen = []
    orig = compute.coda_lag_start

    def spy(*a, **k):
        out = orig(*a, **k)
        seen.append(out)
        return out

    monkeypatch.setattr(compute, "coda_lag_start", spy)
    taxis = synth.lag_axis()
    ref = synth.greens_function(taxis, distance=0.0, velocity=1.0, decay=30.0, seed=1)
    cur = synth.stretch(ref, taxis, 0.2)
    dvv.mwcs(ref, cur, taxis)
    dvv.stretching(ref, cur, taxis, distance=0.0)
    dvv.stretching(ref, cur, taxis, distance=20.0)
    assert seen[:2] == [5.0, 5.0]           # *_ac_minlag default
    assert np.isclose(seen[2], 20.0)        # 20 km / 1 km/s + 0
