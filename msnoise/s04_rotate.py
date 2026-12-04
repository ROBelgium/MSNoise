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
from .core.rotation import BASE_COMPS, ROTATED_COMPS, rotate_ccf_tensor, _as_comp_list
from .core.io import xr_save_ccf, xr_get_ref, xr_save_ref
from .core.workflow import get_t_axis
from .results import MSNoiseResult

CATEGORY = "stack"


def _align_common_times(ccfs):
    """Restrict a {comp: DataArray} dict to the common ``times`` steps.

    Returns the aligned dict, or None when there is no common step.
    1-D (taxis,) inputs (e.g. fixed references) are returned unchanged.
    """
    first = next(iter(ccfs.values()))
    if "times" not in getattr(first, "dims", ()):
        return ccfs
    common = None
    for da in ccfs.values():
        t = da.times.values
        common = t if common is None else np.intersect1d(common, t)
    if common is None or len(common) == 0:
        return None
    return {k: v.sel(times=common) for k, v in ccfs.items()}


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

    out_comps = _as_comp_list(getattr(params.cc, "rotation_components", ""))
    if not out_comps:
        out_comps = list(ROTATED_COMPS)
    # ZZ is unchanged by rotation: never overwrite the base ZZ file
    out_comps = [c for c in out_comps if c != "ZZ"]
    single_az = float(getattr(params.cc, "rotation_azimuth_single_station", 0.0) or 0.0)

    mov_stacks = params.stack.mov_stack
    pairs = list(get_station_pairs(db, include_single_station=True))
    logger.info(f"Rotating CCF tensors for {len(pairs)} pairs x {len(mov_stacks)} mov_stacks")

    # fixed reference stack: rotate its tensor too (when present), so that
    # fixed-reference MWCS / stretching can use the rotated components
    try:
        ref_lineage = result._lineage_through("refstack")
        ref_step = result._step_name_for("refstack")
    except ValueError:
        ref_lineage = ref_step = None

    for pair in pairs:
        sta1, sta2 = pair.split(":")
        s1 = get_station(db, *sta1.split(".")[:2])
        s2 = get_station(db, *sta2.split(".")[:2])
        if sta1 == sta2:
            az1 = az2 = single_az
        else:
            # R at both stations along the A->B great circle
            az1 = get_azimuth(s1, s2, s1.coordinates)
            az2 = (get_azimuth(s2, s1, s1.coordinates) + 180.0) % 360.0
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
            # align on common time steps (base files may differ in length)
            ccfs = _align_common_times(ccfs)
            if ccfs is None:
                logger.warning(f"{pair} {mov_stack}: no common time steps; skipping")
                continue
            rotated = rotate_ccf_tensor(ccfs, az1, az2, out_comps=out_comps)
            for comp, arr in rotated.items():
                xr_save_ccf(root, lineage, step_name, sta1, sta2, comp,
                            mov_stack, taxis, arr, overwrite=True)
            logger.info(f"{pair} {mov_stack}: wrote rotated CCFs "
                        f"{sorted(rotated)} (az1={az1:.1f}, az2={az2:.1f})")

        # rotate the fixed reference tensor with the same azimuths
        if ref_lineage is not None:
            ref_ccfs = {}
            ref_missing = []
            for a in BASE_COMPS:
                for b in BASE_COMPS:
                    comp = a + b
                    try:
                        ref_ccfs[comp] = xr_get_ref(root, ref_lineage, sta1, sta2,
                                                    comp, taxis)
                    except (FileNotFoundError, ValueError):
                        ref_missing.append(comp)
            if ref_missing:
                logger.info(f"{pair}: REF tensor incomplete ({ref_missing}); "
                            f"rotated REF components not written")
            else:
                ref_ccfs = _align_common_times(ref_ccfs)
                if ref_ccfs is None:
                    logger.warning(f"{pair}: REF has no common time steps; skipping")
                else:
                    rotated_ref = rotate_ccf_tensor(ref_ccfs, az1, az2,
                                                    out_comps=out_comps)
                    for comp, arr in rotated_ref.items():
                        xr_save_ref(root, ref_lineage, ref_step, sta1, sta2, comp,
                                    taxis, arr, overwrite=True)
                    logger.info(f"{pair}: wrote rotated REF CCFs {sorted(rotated_ref)}")
    logger.info("*** Finished: cc rotate ***")
