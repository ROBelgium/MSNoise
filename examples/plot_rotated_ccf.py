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
COMPS = ["ZZ", "ZR", "RR", "RT", "TT"]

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

##############################################################
# 1. CCF panel around the ballistic arrival (+- 30 s)

fig, axes = plt.subplots(len(ccfs), 1, figsize=(10, 8), sharex=True)
for ax, (comp, ccf) in zip(axes, ccfs.items()):
    ax.plot(taxis, ccf.values.squeeze(), lw=0.8)
    ax.set_ylabel(comp)
    ax.grid()
axes[-1].set_xlabel("Lag (s)")
axes[-1].set_xlim(-30, 30)
fig.suptitle(f"Rotated CCFs {pair} (mov_stack {mov_stack})")
plt.show()

##############################################################
# 2+3. Particle motion of the ballistic wave (causal side, 0-30 s)

win = (taxis >= 0) & (taxis <= 30)
t = taxis[win]

# Rayleigh wave: motion in the Z-R plane
if {"ZZ", "ZR"} <= ccfs.keys():
    z = ccfs["ZZ"].values.squeeze()[win]
    zr = ccfs["ZR"].values.squeeze()[win]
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
    rr = ccfs["RR"].values.squeeze()[win]
    rt = ccfs["RT"].values.squeeze()[win]
    plt.subplots(figsize=(6, 6))
    plt.plot(rr, rt, lw=1.2)
    plt.xlabel("C_RR")
    plt.ylabel("C_RT")
    plt.title("Ballistic particle motion, R-T plane (horizontal)")
    plt.axis("equal")
    plt.grid()
    plt.show()

#EOF
