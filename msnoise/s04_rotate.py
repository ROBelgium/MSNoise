r""".. _step_rotate:

Rotation to radial and transverse
=================================

Rotates the stacked 3×3 CCF tensor (ZZ, ZE, ZN, EZ, EE, EN, NZ, NE, NN) of
each pair into radial/transverse components (ZR, ZT, RR, RT, TT …), written
next to the others in the stack output: the dv/v steps select them by name
like any component. Optional; needs the nine Z/E/N components.

Run
---

.. code-block:: sh

    msnoise cc rotate                    # after msnoise cc stack

``msnoise cc rotate`` refuses configurations that do not keep the relative
amplitudes of Z, E and N (per-component whitening or normalisation,
non-linear stacking) unless ``--force`` is given
(:func:`~msnoise.core.rotation.rotation_config_issues`).

Parameters
----------

.. msnoise-params:: cc
   :only: rotation_components, rotation_azimuth_single_station

**Rerun after a change of these parameters:** ``msnoise reset stack -a -d`` (the rotation runs on the stacks), then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

Outputs
-------

The rotated components in the moving stack files (see
:ref:`step_stack`), e.g. ``<mov_stack>/TT/<sta1>_<sta2>.nc``.

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_ccf(pair="BE.UCC.00:BE.MEM.00", components="TT",
                   mov_stack=("7D", "1D"))

Check
-----

- ``msnoise cc plot interferogram STA1 STA2 -c TT``: Love waves on TT,
  Rayleigh waves on ZR/RR.

How it works
------------

**Tensor.** For a pair A:B the nine CCFs form, at each lag :math:`\tau`,
the tensor :math:`C_{kl}(\tau)` = correlation of component :math:`k` at A
with component :math:`l` at B, :math:`k, l \in \{Z, E, N\}`.

**Rotation.** At a station with azimuth :math:`\theta` (clockwise from
north), radial and transverse components are

.. math::

    u_R = \sin\theta\, u_E + \cos\theta\, u_N, \qquad
    u_T = \cos\theta\, u_E - \sin\theta\, u_N,

i.e. :math:`u' = M(\theta)\,u` with

.. math::

    M(\theta) = \begin{pmatrix} 1 & 0 & 0 \\
        0 & \sin\theta & \cos\theta \\
        0 & \cos\theta & -\sin\theta \end{pmatrix}
    \quad \text{over } (Z, E, N).

The correlation is bilinear in the two traces and the stack is linear, so the
rotated tensor is

.. math::

    C'(\tau) = M(\theta_A)\; C(\tau)\; M(\theta_B)^{\mathsf T}

(:func:`msnoise.core.rotation.rotate_ccf_tensor`). :math:`\theta_A` is the
azimuth from A to B; :math:`\theta_B` is the back-azimuth at B + 180°, so that
R points along the great circle from A to B at both stations (:footcite:t:`Lin2008`).
Single-station pairs (A:A) use :confval:`cc.rotation_azimuth_single_station`
on both sides.

**Validity.** Rotating after correlation equals rotating the traces before it
only if every step before is linear and the same on Z, E and N: response
removal and band-pass are fine; clipping, one-bit / RAMN, per-component
whitening, the Wiener filter and non-linear stacks (PWS) are not. E and N must
have the same gain and point east and north: a misoriented sensor is not
detected. With projected (UTM) station coordinates the azimuths are grid
azimuths, off true north by the meridian convergence (up to a few degrees).

**Same windows on all nine.** The stacks must average the same time windows
on the nine components: a gap on one of them (E down for a day, say) would
make the rotated tensor mix different time spans. With
:confval:`cc.rotation_components` set, the stack and reference steps keep
only the windows present on all nine Z/E/N pairs of a pair
(:func:`~msnoise.core.io.ccf_common_times`). Set it before stacking, with
:confval:`cc.keep_all` = ``Y``: the daily CCFs of ``keep_all = N`` already
average each component's own windows (``msnoise cc rotate`` refuses them).

**Reading.** On TT the Love waves; on ZZ, ZR, RZ, RR the Rayleigh waves; ZT,
TZ, RT, TR are near zero for a laterally homogeneous medium and an isotropic
noise field.

.. footbibliography::
"""

from .core import log as _log
import os

import numpy as np

from .core.db import connect, get_logger
from .core.stations import get_station_pairs, get_azimuth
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


def _pair_azimuths(s1, s2, single_az):
    """Azimuth of R at each station, both along the great circle s1 -> s2.

    Sensors at one place (location codes, co-located stations) have no such
    direction: *single_az* for both, not opposite radials.
    """
    if (s1.X, s1.Y) == (s2.X, s2.Y):
        return single_az, single_az
    return (get_azimuth(s1, s2, s1.coordinates),
            (get_azimuth(s2, s1, s1.coordinates) + 180.0) % 360.0)


def main(preprocess=1, cc=1, filter=1, stack=1, loglevel="INFO", force=False):
    """Rotate the ZEN moving stacks and REFs of one filter→stack branch
    into ``cc.rotation_components`` (``msnoise cc rotate``).

    Needs all 9 ZEN components for each pair. Stops when the CC settings
    break amplitudes (whitening, time-domain normalisation) unless *force*.
    """
    logger = get_logger("msnoise.cc_rotate", loglevel, with_pid=True)
    _log.start(logger, 'cc rotate')
    db = connect()
    result = MSNoiseResult.from_ids(db, preprocess=preprocess, cc=cc,
                                    filter=filter, stack=stack)
    params = result.params
    root = result.output_folder
    step_name = result._step_name_for(CATEGORY)
    # xr_save_* take the *upstream* lineage + step_name (as s04_stack_mov)
    lineage = result._lineage_through(CATEGORY)[:-1]
    taxis = get_t_axis(params)

    from .core.rotation import rotation_config_issues
    issues = rotation_config_issues(params)
    if issues:
        for msg in issues:
            logger.error(f"Rotation not valid with this configuration: {msg}")
        if not force:
            logger.error("Refusing to rotate (use --force to rotate anyway).")
            return False

    out_comps = _as_comp_list(params.cc.rotation_components)
    if not out_comps:
        out_comps = list(ROTATED_COMPS)
    # ZZ is unchanged by rotation: never overwrite the base ZZ file
    out_comps = [c for c in out_comps if c != "ZZ"]
    single_az = params.cc.rotation_azimuth_single_station

    mov_stacks = params.stack.mov_stack
    # (Station, Station) -> "NET.STA.LOC" names, one per location combo
    pairs = []
    single = bool(params.filter.SC or params.filter.AC)
    for st1, st2 in get_station_pairs(db, include_single_station=single):
        for loc1 in (st1.locs() or ["00"]):
            for loc2 in (st2.locs() or ["00"]):
                pairs.append((st1, st2, f"{st1.net}.{st1.sta}.{loc1}",
                              f"{st2.net}.{st2.sta}.{loc2}"))
    logger.info(f"Rotating CCF tensors for {len(pairs)} pairs x {len(mov_stacks)} mov_stacks")

    # fixed reference stacks are siblings of the stack step (same filter):
    # rotate every refstack_* tensor found next to it, so fixed-reference
    # MWCS / stretching can use the rotated components
    filter_dir = os.path.join(root, *lineage)
    ref_steps = sorted(d for d in os.listdir(filter_dir)
                       if d.startswith("refstack_")
                       and os.path.isdir(os.path.join(filter_dir, d, "_output", "REF"))) \
        if os.path.isdir(filter_dir) else []

    for s1, s2, sta1, sta2 in pairs:
        pair = f"{sta1}:{sta2}"
        az1, az2 = _pair_azimuths(s1, s2, single_az)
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
                            mov_stack, taxis, arr.rename("CCF").to_dataset(),
                            overwrite=True)
            logger.info(f"{pair} {mov_stack}: wrote rotated CCFs "
                        f"{sorted(rotated)} (az1={az1:.1f}, az2={az2:.1f})")

        # rotate the fixed reference tensor(s) with the same azimuths
        for ref_step in ref_steps:
            ref_lineage = lineage + [ref_step]
            ref_ccfs = {}
            ref_missing = []
            for a in BASE_COMPS:
                for b in BASE_COMPS:
                    comp = a + b
                    try:
                        ref_ccfs[comp] = xr_get_ref(root, ref_lineage, sta1, sta2,
                                                    comp, taxis).load()
                    except (FileNotFoundError, ValueError):
                        ref_missing.append(comp)
            if ref_missing:
                logger.info(f"{pair} {ref_step}: REF tensor incomplete ({ref_missing}); "
                            f"rotated REF components not written")
            else:
                ref_ccfs = _align_common_times(ref_ccfs)
                if ref_ccfs is None:
                    logger.warning(f"{pair} {ref_step}: REF has no common time steps; skipping")
                else:
                    rotated_ref = rotate_ccf_tensor(ref_ccfs, az1, az2,
                                                    out_comps=out_comps)
                    for comp, arr in rotated_ref.items():
                        xr_save_ref(root, lineage, ref_step, sta1, sta2, comp,
                                    taxis, arr.rename("REF").to_dataset(),
                                    overwrite=True)
                    logger.info(f"{pair} {ref_step}: wrote rotated REF CCFs {sorted(rotated_ref)}")
    _log.end(logger, 'cc rotate')
