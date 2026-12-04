"""Rotate stacked CCF tensors into R/T coordinates (post-stack).

For each station pair and each configured mov_stack, loads the 9 base
component CCFs (ZZ, ZE, ZN, EZ, EE, EN, NZ, NE, NN) from the stack step,
rotates the 3x3 tensor with :func:`msnoise.core.rotation.rotate_ccf_tensor`
and writes the rotated CCFs (ZR, ZT, RR, RT, TT) back into the same
stack output, so downstream steps select them by component name.

Inter-station pairs use the great-circle azimuth between the two stations
(radial at A points toward B, at B back toward A).  Single-station pairs
(A:A) use ``cc.rotation_azimuth_single_station`` on both sides.
"""

import numpy as np

from .core.db import connect, get_logger
from .core.stations import get_station, get_station_pairs, get_azimuth
from .core.rotation import BASE_COMPS, ROTATED_COMPS, rotate_ccf_tensor
from .core.io import xr_save_ccf
from .core.workflow import get_t_axis
from .results import MSNoiseResult

CATEGORY = "stack"


def main(preprocess=1, cc=1, filter=1, stack=1, loglevel="INFO"):
    logger = get_logger("msnoise.cc_rotate", loglevel, with_pid=True)
    db = connect()
    result = MSNoiseResult.from_ids(db, preprocess=preprocess, cc=cc,
                                    filter=filter, stack=stack)
    params = result.params
    root = result.output_folder
    lineage = result._lineage_through(CATEGORY)
    step_name = result._step_name_for(CATEGORY)
    taxis = get_t_axis(params)

    out_comps = [c.strip() for c in str(getattr(params.cc, "rotation_components", "") or "").split(",") if c.strip()]
    if not out_comps:
        out_comps = list(ROTATED_COMPS)
    single_az = float(getattr(params.cc, "rotation_azimuth_single_station", 0.0) or 0.0)

    mov_stacks = params.stack.mov_stack
    pairs = list(get_station_pairs(db, include_single_station=True))
    logger.info(f"Rotating CCF tensors for {len(pairs)} pairs x {len(mov_stacks)} mov_stacks")

    for pair in pairs:
        sta1, sta2 = pair.split(":")
        s1 = get_station(db, *sta1.split(".")[:2])
        s2 = get_station(db, *sta2.split(".")[:2])
        if sta1 == sta2:
            az1 = az2 = single_az
        else:
            # same azimuth on both sides (legacy MSNoise convention: R at
            # both stations points from station 1 toward station 2)
            az = get_azimuth(s1, s2, s1.coordinates)
            az1 = az2 = az
        for mov_stack in mov_stacks:
            ccfs = {}
            missing = []
            for a in BASE_COMPS:
                for b in BASE_COMPS:
                    comp = a + b
                    try:
                        ccfs[comp] = result.get_ccf(pair=pair, components=comp,
                                                    mov_stack=mov_stack).load()
                    except (FileNotFoundError, ValueError):
                        missing.append(comp)
            if missing:
                logger.warning(f"{pair} {mov_stack}: missing base CCFs {missing}; "
                               f"skipping rotation. Add them to cc.components_to_compute "
                               f"/ components_to_compute_single_station.")
                continue
            rotated = rotate_ccf_tensor(ccfs, az1, az2, out_comps=out_comps)
            for comp, arr in rotated.items():
                xr_save_ccf(root, lineage, step_name, sta1, sta2, comp,
                            mov_stack, taxis, arr, overwrite=True)
            logger.info(f"{pair} {mov_stack}: wrote rotated CCFs "
                        f"{sorted(rotated)} (az1={az1:.1f}, az2={az2:.1f})")
    logger.info("*** Finished: cc rotate ***")
