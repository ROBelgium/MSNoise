"""MSNoise 2.0 against the 1.x (pre-alec) maths, where the method was kept.

``tests/data/legacy_1x.npz`` holds outputs of the 1.x code on the inputs of
:func:`inputs` (regenerate with ``tests/data/make_legacy_1x.py``). Each test
here is a place where 2.0 changed the code but not the maths: they must agree
to rounding. Deliberate changes (PCC estimator, PSD whitening, MWCS delays,
...) are not tested here; see the core review.
"""
import os

import numpy as np
import pytest
import scipy.fft as sf

DATA = os.path.join(os.path.dirname(__file__), "data", "legacy_1x.npz")
NFFT_EVEN = 512
NFFT_ODD = 513


def inputs():
    rng = np.random.default_rng(20261211)
    n = 500
    src = rng.standard_normal(n + 40)
    x = np.array([0.6 * src[20:20 + n] + rng.standard_normal(n),
                  0.6 * src[10:10 + n] + rng.standard_normal(n),
                  0.6 * src[30:30 + n] + rng.standard_normal(n)])
    x[0, 150:160] += 25.0                                       # a transient
    t = np.arange(-10, 10.05, 0.05)
    sig = np.sin(2 * np.pi * 1.5 * t) * np.exp(-np.abs(t) / 8)
    ccfs = sig[None, :] + 0.5 * rng.standard_normal((12, t.size))
    return {"x": x, "maxlag": 100, "ccfs": ccfs,
            "cwt_freqs": np.linspace(3.0, 1.0, 12)}


def band(nfft, dt=0.05, lo=1.0, hi=3.0, napod=20):
    fv = sf.fftfreq(nfft, d=dt)[:nfft // 2]
    sel = np.where((fv >= lo) & (fv <= hi))[0]
    return max(sel[0] - napod, 0), min(sel[-1] + napod, nfft // 2), sel[0], sel[-1]


@pytest.fixture(scope="module")
def ref():
    return np.load(DATA)


@pytest.mark.parametrize("norm", ["NO", "POW", "MAX", "ABSMAX"])
@pytest.mark.parametrize("half", [False, True])
def test_mycorr2(ref, norm, half):
    from msnoise.core.compute import myCorr2
    I = inputs()
    x = I["x"]
    F = sf.rfft(x, NFFT_EVEN, axis=1) if half else sf.fft(x, NFFT_EVEN, axis=1)
    energy = np.sqrt(np.mean(np.real(sf.ifft(sf.fft(x, NFFT_EVEN, axis=1), axis=1)) ** 2, axis=1))
    idx = [["p01", 0, 1], ["p02", 0, 2], ["p12", 1, 2]]
    c = myCorr2(F, I["maxlag"], energy, idx, nfft=NFFT_EVEN, normalized=norm)
    np.testing.assert_allclose(np.array([c[k[0]] for k in idx]), ref[f"mycorr2_{norm}"],
                               rtol=1e-10, atol=1e-13)


@pytest.mark.parametrize("wt", ["B", "HANN"])
@pytest.mark.parametrize("nfft", [NFFT_EVEN, NFFT_ODD])
def test_whiten2(ref, wt, nfft):
    from msnoise.core.compute import whiten2
    x = inputs()["x"]
    lo, hi, p1, p2 = band(nfft)
    G = sf.fft(x, nfft, axis=1)
    whiten2(G, nfft, lo, hi, p1, p2, np.zeros(1), wt)
    np.testing.assert_allclose(np.real(sf.ifft(G, axis=1)), ref[f"whiten2_{wt}_{nfft}"],
                               rtol=1e-10, atol=1e-13)


@pytest.mark.parametrize("k", [3, -1])
def test_winsorizing(ref, k):
    from msnoise.core.signal import winsorizing
    x = inputs()["x"]
    np.testing.assert_allclose(winsorizing(x.copy(), k), ref[f"wins_t_{k}"], rtol=1e-12, atol=1e-14)
    G = sf.fftn(x, [NFFT_EVEN], axes=[1])
    out = winsorizing(G.copy(), k, input="fft", nfft=NFFT_EVEN)
    got, exp = np.real(sf.ifft(out, axis=1)), ref[f"wins_f_{k}"]
    if k == -1:
        # one-bit of ifft(fft(x)): samples at round-off level (zero padding)
        # take a platform-dependent sign
        x0 = np.abs(np.real(sf.ifft(G, axis=1)))
        keep = x0 > 1e-9 * x0.max()
        got, exp = got[keep], exp[keep]
    np.testing.assert_allclose(got, exp, rtol=1e-10, atol=1e-13)


def test_stacks(ref):
    from msnoise.core.signal import stack
    ccfs = inputs()["ccfs"]
    np.testing.assert_allclose(stack(ccfs.copy(), "linear"), ref["stack_linear"], rtol=1e-12)
    pws = stack(ccfs.copy(), "pws", 2.0, 2, 20.0)
    gate = 40                                   # 1.x halved the coherence within a gate of the ends
    np.testing.assert_allclose(pws[gate:-gate], ref["stack_pws"][gate:-gate], rtol=1e-6, atol=1e-9)


def test_stretch_matrix(ref):
    from msnoise.s10_stretching import stretch_mat_creation
    m, v = stretch_mat_creation(inputs()["ccfs"][0].copy(), 0.01, 41)
    np.testing.assert_allclose(m, ref["stretch_mat"], rtol=1e-10, atol=1e-13)
    np.testing.assert_allclose(v, ref["stretch_vec"])


def test_cwt_as_pycwt(ref):
    from msnoise.core.signal import _cwt, _Morlet
    I = inputs()
    W, *_ = _cwt(I["ccfs"][0], 0.05, 1 / 12, 0.1, -1, _Morlet(6), freqs=I["cwt_freqs"])
    np.testing.assert_allclose(np.abs(W), ref["cwt_abs"], rtol=1e-10, atol=1e-13)


def test_dtt_ls_as_obspy():
    """dt/t least squares (fit="ls"), same windows: as ObsPy's linear_regression (1.x)."""
    from obspy.signal.regression import linear_regression
    from msnoise.core.compute import mwcs_dtt_fit
    rng = np.random.default_rng(7)
    t = np.arange(-40, 41, 1.0)
    M = 1e-3 * t[None, :] + rng.normal(0, 5e-3, (20, t.size))
    EM = np.abs(rng.normal(0.01, 0.003, (20, t.size))) + 1e-3
    C = rng.uniform(0.5, 1.0, (20, t.size))
    f = mwcs_dtt_fit(M, EM, C, t, start=5, width=30, wlen=0.0, maxerr=0.1, maxdtt=10, fit="ls")
    for i in range(20):
        sel = (np.abs(t) >= 5) & (np.abs(t) <= 35) & (C[i] >= 0.65) & (EM[i] <= 0.1)
        m0, _ = linear_regression(t[sel], M[i, sel], 1 / EM[i, sel])
        m, a, _, _ = linear_regression(t[sel], M[i, sel], 1 / EM[i, sel], intercept_origin=False)
        assert f["m0"][i] == pytest.approx(m0, rel=1e-6)
        assert f["m"][i] == pytest.approx(m, rel=1e-6)
        assert f["a"][i] == pytest.approx(a, rel=1e-5, abs=1e-9)


def test_linear_daily_stack_identity():
    """The frequency-domain daily stack equals the mean of the window CCFs."""
    from msnoise.core.compute import myCorr2, cross_spectra, ccf_from_cross
    rng = np.random.default_rng(3)
    idx = [["p01", 0, 1], ["p12", 1, 2]]
    ccfs, xs = [], None
    for _ in range(6):
        x = rng.standard_normal((3, 500))
        H = sf.rfft(x, NFFT_EVEN, axis=1)
        c = myCorr2(H, 60, None, idx, nfft=NFFT_EVEN)
        ccfs.append([c["p01"], c["p12"]])
        cs = cross_spectra(H, None, idx, NFFT_EVEN, 0, NFFT_EVEN // 2 + 1)
        xs = cs if xs is None else xs + cs
    np.testing.assert_allclose(ccf_from_cross(xs / 6, 0, NFFT_EVEN, 60), np.mean(ccfs, axis=0),
                               rtol=1e-10, atol=1e-14)


def test_rotation_as_rotated_traces():
    """Rotating the 9-component CCF tensor = correlating ObsPy-rotated traces."""
    from obspy.signal.rotate import rotate_ne_rt
    from msnoise.core.compute import myCorr2
    from msnoise.core.rotation import rotate_ccf_tensor
    rng = np.random.default_rng(55)
    n = 1000
    s1 = {c: rng.standard_normal(n) for c in "ZEN"}
    s2 = {c: rng.standard_normal(n) + 0.5 * s1[c] for c in "ZEN"}

    def cc(a, b):
        return myCorr2(sf.rfft(np.array([a, b]), NFFT_EVEN * 2, axis=1), 100, None,
                       [["x", 0, 1]], nfft=NFFT_EVEN * 2)["x"]

    az1, az2 = 35.0, 41.0
    rot = rotate_ccf_tensor({a + b: cc(s1[a], s2[b]) for a in "ZEN" for b in "ZEN"}, az1, az2)
    r1, t1 = rotate_ne_rt(s1["N"], s1["E"], (az1 + 180) % 360)
    r2, t2 = rotate_ne_rt(s2["N"], s2["E"], (az2 + 180) % 360)
    tr1, tr2 = {"Z": s1["Z"], "R": r1, "T": t1}, {"Z": s2["Z"], "R": r2, "T": t2}
    for k in ("RR", "RT", "TR", "TT", "ZR", "RZ"):
        np.testing.assert_allclose(rot[k], cc(tr1[k[0]], tr2[k[1]]), rtol=1e-9, atol=1e-12)
