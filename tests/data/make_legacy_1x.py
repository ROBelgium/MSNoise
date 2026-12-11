"""Regenerate ``legacy_1x.npz``: outputs of the MSNoise 1.x (pre-alec) maths.

Run from a folder holding a checkout of the ``pre-alec-version`` branch::

    python tests/data/make_legacy_1x.py /path/to/pre-alec-checkout

Needs ``pycwt`` (1.x WCT). The inputs are rebuilt from fixed seeds in
``tests/test_legacy_1x.py`` (:func:`inputs`), so only the outputs are stored.
"""
import ast
import importlib.util
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from test_legacy_1x import inputs, NFFT_EVEN, NFFT_ODD, band  # noqa: E402


def _module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    m = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m


def _func(path, name, ns):
    src = open(path).read()
    for node in ast.parse(src).body:
        if isinstance(node, ast.FunctionDef) and node.name == name:
            exec(ast.get_source_segment(src, node), ns)
            return ns[name]
    raise KeyError(name)


def main(old):
    import scipy.fft as sf
    import scipy.ndimage as nd
    m2o = _module(os.path.join(old, "msnoise", "move2obspy.py"), "m2o_1x")
    wins = _func(os.path.join(old, "msnoise", "s03compute_no_rotation.py"), "winsorizing",
                 {"np": np, "sf": sf})
    stack = _func(os.path.join(old, "msnoise", "api.py"), "stack", {"np": np, "logging": __import__("logging")})
    smc = _func(os.path.join(old, "msnoise", "stretch2.py"), "stretch_mat_creation",
                {"np": np, "map_coordinates": nd.map_coordinates})
    I = inputs()
    out = {}
    # cross-correlation
    F = sf.fft(I["x"], NFFT_EVEN, axis=1)
    energy = np.real(np.sqrt(np.mean(sf.ifft(F, n=NFFT_EVEN, axis=1) ** 2, axis=1)))
    idx = [["p01", 0, 1], ["p02", 0, 2], ["p12", 1, 2]]
    for norm in ["NO", "POW", "MAX", "ABSMAX"]:
        c = m2o.myCorr2(F.copy(), I["maxlag"], energy, idx, nfft=NFFT_EVEN, normalized=norm)
        out[f"mycorr2_{norm}"] = np.array([c[k[0]] for k in idx])
    # whitening
    for nfft in (NFFT_EVEN, NFFT_ODD):
        lo, hi, p1, p2 = band(nfft)
        for wt in ("B", "HANN"):
            G = sf.fft(I["x"], nfft, axis=1)
            m2o.whiten2(G, nfft, lo, hi, p1, p2, np.zeros(1), wt)
            out[f"whiten2_{wt}_{nfft}"] = np.real(sf.ifft(G, axis=1))
    # temporal normalisation
    P = type("p", (), {})
    for k in (3, -1):
        P.winsorizing = k
        out[f"wins_t_{k}"] = wins(I["x"].copy(), P)
        G = sf.fftn(I["x"], [NFFT_EVEN], axes=[1])
        out[f"wins_f_{k}"] = np.real(sf.ifft(wins(G.copy(), P, input="fft", nfft=NFFT_EVEN), axis=1))
    # stacks
    out["stack_linear"] = stack(I["ccfs"].copy(), "linear")
    out["stack_pws"] = stack(I["ccfs"].copy(), "pws", 2.0, 2, 20.0)
    # stretching
    out["stretch_mat"], out["stretch_vec"] = smc(I["ccfs"][0].copy(), 0.01, 41)
    # CWT (pycwt)
    import pycwt
    W, *_ = pycwt.cwt(I["ccfs"][0], 0.05, 1 / 12, 0.1, -1, pycwt.Morlet(6), freqs=I["cwt_freqs"])
    out["cwt_abs"] = np.abs(W)
    np.savez_compressed(os.path.join(HERE, "legacy_1x.npz"), **out)
    print({k: v.shape for k, v in out.items()})


if __name__ == "__main__":
    main(sys.argv[1])
