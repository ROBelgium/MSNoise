# -*- coding: utf-8 -*-
"""
Plot rotated CCFs and the ballistic-wave particle motion
=========================================================

Requires the full base tensor to be computed
(``cc.components_to_compute = ZZ,ZE,ZN,EZ,EE,EN,NZ,NE,NN``) and rotated
once with ``msnoise cc rotate``.

Shows, for one station pair and the first mov_stack:

1. the stacked CCFs ZZ, ZR, RR, TT around the ballistic arrival;
2. the Rayleigh particle motion in the Z-R plane: parametric curve
   (C_ZZ(t), C_ZR(t)) over the wavelet -> prograde/retrograde ellipse;
3. the horizontal particle motion in the R-T plane: (C_RR(t), C_RT(t)) —
   energy concentrated along R = Rayleigh-dominated, along T = Love.

"""

import os
if "SPHINX_DOC_BUILD" in os.environ:
    if "MSNOISE_DOC" in os.environ:
        os.chdir(os.environ["MSNOISE_DOC"])

import matplotlib
matplotlib.use("agg")

import matplotlib.pyplot as plt
import numpy as np

plt.style.use("ggplot")

from msnoise.core.db import connect
from msnoise.results import MSNoiseResult

db = connect()
result = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1)
params = result.params
mov_stack = params.stack.mov_stack[0]

pair = "PF.FJS.00:PF.FOR.00"   # any inter-station pair of the project
BASE = ["ZZ", "ZE", "ZN", "EZ", "EE", "EN", "NZ", "NE", "NN"]
ROT = ["ZZ", "ZR", "ZT", "RZ", "RR", "RT", "TZ", "TR", "TT"]  # full rotated 3x3
COMPS = list(dict.fromkeys(BASE + ROT))

ccfs = {}
for comp in COMPS:
    try:
        ccfs[comp] = result.get_ccf(pair=pair, components=comp,
                                    mov_stack=mov_stack)
    except (FileNotFoundError, ValueError):
        print(f"missing {comp}: run 'msnoise cc rotate' first "
              f"(needs the full Z/E/N tensor in cc.components_to_compute)")

taxis = ccfs["ZZ"].coords["taxis"].values if "ZZ" in ccfs else None
if taxis is None:
    raise SystemExit("no CCFs found for the pair")

# Display band for the particle motion: 0.1-1.0 Hz is much cleaner on real
# data than the raw filter band (the CCFs themselves are whatever filter
# band the project used).
import scipy.signal
disp_fmin, disp_fmax = 0.1, 1.0
fs_ccf = 1.0 / (taxis[1] - taxis[0])
sos = scipy.signal.butter(4, [disp_fmin, disp_fmax], btype="band", fs=fs_ccf,
                          output="sos")
# average over the mov_stack time steps -> one CCF per component
ccfs = {c: scipy.signal.sosfiltfilt(sos, v.mean("times").values, axis=-1)
        for c, v in ccfs.items()}
taxis = taxis - taxis[len(taxis) // 2]  # ensure zero lag at center

##############################################################
# 1. Full CCF tensor: 3x3 base matrix (Z,E,N) x (Z,E,N) + rotated

allc = {c: ccfs[c] for c in BASE + ROT if c in ccfs}

ROWLBL = ["Z", "R", "T"]
# full rotated tensor (Z,R,T) x (Z,R,T) — shows the near-empty
# off-diagonal terms (ZT, TZ, RT, ...)
fig2, axes2 = plt.subplots(3, 3, figsize=(11, 9), sharex=True, sharey=True)
for i, a in enumerate(ROWLBL):
    for j, b in enumerate(ROWLBL):
        ax = axes2[i, j]
        comp = a + b
        if comp in allc:
            ax.plot(taxis, allc[comp], lw=0.7, color="darkred")
        ax.set_title(comp + " (rotated)", fontsize=9, color="darkred")
        ax.set_xlim(-30, 30)
for ax in axes2[-1]:
    ax.set_xlabel("Lag (s)")
fig2.suptitle(f"Rotated CCF tensor {pair} (mov_stack {mov_stack}, az from station coords)")
plt.show()

# and the base tensor alone:
fig, axes = plt.subplots(3, 3, figsize=(11, 9), sharex=True, sharey=True)
for i, a in enumerate("ZEN"):
    for j, b in enumerate("ZEN"):
        ax = axes[i, j]
        if a + b in allc:
            ax.plot(taxis, allc[a + b], lw=0.7)
        ax.set_title(a + b, fontsize=9)
        ax.set_xlim(-30, 30)
for ax in axes[-1]:
    ax.set_xlabel("Lag (s)")
fig.suptitle(f"Base CCF tensor {pair} (mov_stack {mov_stack})")
plt.show()

##############################################################
# 2+3. Particle motion of the ballistic wave (causal wavelet, 2-10 s)

win = (taxis >= 2) & (taxis <= 10)
t = taxis[win]

# Rayleigh wave: motion in the Z-R plane
if {"ZZ", "ZR"} <= ccfs.keys():
    z = ccfs["ZZ"][win]
    zr = ccfs["ZR"][win]
    plt.subplots(figsize=(6, 6))
    plt.plot(z, zr, lw=1.2)
    plt.xlabel("C_ZZ (vertical)")
    plt.ylabel("C_ZR (radial)")
    plt.title("Ballistic particle motion, Z-R plane (Rayleigh)")
    plt.axis("equal")
    plt.grid()
    plt.show()

# horizontal motion in the R-T plane
if {"RR", "RT"} <= ccfs.keys():
    rr = ccfs["RR"][win]
    rt = ccfs["RT"][win]
    plt.subplots(figsize=(6, 6))
    plt.plot(rr, rt, lw=1.2)
    plt.xlabel("C_RR")
    plt.ylabel("C_RT")
    plt.title("Ballistic particle motion, R-T plane (horizontal)")
    plt.axis("equal")
    plt.grid()
    plt.show()

#EOF
