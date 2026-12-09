"""Rotation of the 3x3 cross-correlation tensor into R/T coordinates.

Cross-correlation is bilinear in the two traces and stacking is linear, so
rotating the *stacked* CCF tensor is equivalent to rotating the traces
before correlating — provided preprocessing is linear and component-uniform
(response removal and bandpass are fine; clipping, one-bit/RAMN,
per-component whitening, the Wiener filter and non-linear stacks are not).
Rotation also assumes the same gain on E and N (response removed, or
identical sensors) and E/N channels oriented east/north.

Convention: for an inter-station pair A:B, R at both stations points
along the great circle from A toward B (azimuth A->B at A, back-azimuth
+ 180 deg at B; identical on a flat Earth).  For a single-station pair A:A both sides use the same
reference azimuth (config ``cc.rotation_azimuth_single_station``).
This is the convention used for the ambient-noise correlation tensor by
:footcite:t:`Lin2008` (Z, R, T with R along the inter-station great circle).

.. footbibliography::
"""

import numpy as np

__all__ = ["rotation_matrix", "rotate_ccf_tensor", "components_with_rotated",
           "BASE_COMPS", "rotation_config_issues", "rotation_base_comps"]

# component order used for the 3x3 tensor: Z, E, N
BASE_COMPS = ("Z", "E", "N")

# rotated component labels produced from the tensor
ROTATED_COMPS = ("ZZ", "ZR", "ZT", "RZ", "RR", "RT", "TZ", "TR", "TT")


def rotation_matrix(azimuth_deg):
    """3x3 rotation matrix over (Z, E, N): Z unchanged, (E, N) -> (R, T).

    ``azimuth_deg`` is a compass azimuth (clockwise from North), as returned
    by ``msnoise.core.stations.get_azimuth``.  T is R rotated 90 deg
    clockwise (same as :func:`obspy.signal.rotate.rotate_ne_rt` with
    ``ba = az + 180``)::

        u_R = sin(az) * u_E + cos(az) * u_N
        u_T = cos(az) * u_E - sin(az) * u_N
    """
    a = np.deg2rad(float(azimuth_deg))
    M = np.eye(3)
    M[1, 1] = np.sin(a)
    M[1, 2] = np.cos(a)
    M[2, 1] = np.cos(a)
    M[2, 2] = -np.sin(a)
    return M


def rotate_ccf_tensor(ccfs, az1, az2, out_comps=ROTATED_COMPS):
    """Rotate a tensor of CCFs into R/T coordinates.

    :param ccfs: dict mapping base component pair ("ZZ", "ZE", "EN", ...)
        to a 1-D (taxis,) or 2-D (times, taxis) array.  All 9 combos of
        BASE_COMPS must be present.
    :param az1: azimuth (deg) used for the first station of each pair.
    :param az2: azimuth (deg) used for the second station.
    :param out_comps: which rotated labels to return.
    :returns: dict mapping e.g. "ZR" -> array of the same shape.
    """
    missing = [a + b for a in BASE_COMPS for b in BASE_COMPS
               if a + b not in ccfs]
    if missing:
        raise KeyError(
            "rotate_ccf_tensor: missing base component CCFs: %s — add them "
            "to cc.components_to_compute / components_to_compute_single_station"
            % ", ".join(missing))
    shape = None
    for c in ccfs.values():
        shape = c.shape
        break
    # C[k, l] = CCF of component k (station 1) with component l (station 2)
    C = np.empty((3, 3) + shape, dtype=np.result_type(*[c.dtype for c in ccfs.values()]))
    for i, a in enumerate(BASE_COMPS):
        for j, b in enumerate(BASE_COMPS):
            C[i, j] = ccfs[a + b]
    M1 = rotation_matrix(az1)
    M2 = rotation_matrix(az2)
    # tensor law per lag: C' = M1 @ C @ M2^T
    C2 = np.einsum("ik,kl...,jl->ij...", M1, C, M2)
    template = next(iter(ccfs.values()))
    is_xr = hasattr(template, "dims")
    labels = {"ZZ": (0, 0), "ZR": (0, 1), "ZT": (0, 2),
              "RZ": (1, 0), "RR": (1, 1), "RT": (1, 2),
              "TZ": (2, 0), "TR": (2, 1), "TT": (2, 2)}
    out = {}
    for name, (i, j) in labels.items():
        if name in out_comps:
            # keep xarray coords (times, taxis) when inputs are DataArrays
            out[name] = template.copy(data=C2[i, j]) if is_xr else C2[i, j]
    return out


def _as_comp_list(value):
    """Normalise a component spec (list/tuple or comma string) to a list."""
    if value is None:
        return []
    if isinstance(value, (list, tuple)):
        items = value
    else:
        items = str(value).split(",")
    return [str(c).strip() for c in items if str(c).strip()]


def components_with_rotated(params, base):
    """Base component list plus the rotated components from
    ``cc.rotation_components`` (deduplicated, order preserved)."""
    base = _as_comp_list(base)
    extra = _as_comp_list(getattr(params.cc, "rotation_components", ""))
    return base + [c for c in extra if c not in base]


def pair_components(params, station1, station2):
    """Components to process for a pair, after ``filter.CC`` (between
    stations), ``filter.AC`` (ZZ, EE…) and ``filter.SC`` (ZE…); ``[]`` when
    its pair type is off."""
    if station1 != station2:
        return (components_with_rotated(params, params.cc.components_to_compute)
                if params.filter.CC else [])
    comps = components_with_rotated(
        params, params.cc.components_to_compute_single_station)
    return [c for c in comps
            if (params.filter.AC if c[0] == c[-1] else params.filter.SC)]


def rotation_base_comps(params, components_to_compute):
    """The nine Z/E/N component pairs when rotation is on
    (``cc.rotation_components`` set) and all nine are computed, else ``[]``.

    The stack and reference steps then average only the windows present on
    all nine, so the rotated tensor combines the same time spans."""
    if not _as_comp_list(getattr(params.cc, "rotation_components", "")):
        return []
    base = [a + b for a in BASE_COMPS for b in BASE_COMPS]
    have = set(_as_comp_list(components_to_compute))
    return base if set(base) <= have else []


def is_rotated_only(params, component):
    """True for a component that only exists after ``msnoise cc rotate``
    (listed in ``cc.rotation_components``, not computed by the CC step).

    Workers skip such a component with a warning when its files are missing
    (rotation not run yet, or the base Z/E/N tensor of that pair is
    incomplete) instead of failing the whole job.
    """
    base = set(_as_comp_list(params.cc.components_to_compute)) | set(
        _as_comp_list(params.cc.components_to_compute_single_station))
    return component in _as_comp_list(getattr(params.cc, "rotation_components", "")) \
        and component not in base


def rotation_config_issues(params):
    """Settings that break the relative amplitudes of the Z/E/N components.

    Rotating stacked CCFs is only equivalent to rotating the traces when
    every component keeps its relative amplitude through the processing.

    :returns: list of human-readable problems (empty when safe).
    """
    issues = []
    cc = params.cc
    if str(getattr(cc, "keep_all", "Y")).upper() in ("N", "FALSE", "0"):
        issues.append("cc.keep_all=N: the daily stacks of the CC step average each "
                      "component's own windows, so the nine Z/E/N components can "
                      "cover different time spans (use keep_all=Y: the stack step "
                      "then keeps the windows common to all nine)")
    w = str(getattr(cc, "whitening", "N")).upper()
    wt = str(getattr(cc, "whitening_type", "B")).upper()
    if w != "N" and wt != "PSD":
        issues.append(f"cc.whitening={w} with whitening_type={wt} normalises "
                      f"each component's spectrum (use whitening=N, or "
                      f"whitening_type=PSD with whitening_psd_share=ZEN)")
    if w != "N" and wt == "PSD":
        if str(getattr(cc, "whitening_psd_share", "ZEN")).upper() != "ZEN":
            issues.append("PSD whitening must share one PSD across Z, E and N "
                          "(cc.whitening_psd_share=ZEN)")
        else:
            issues.append("PSD whitening (share=ZEN) still clips each "
                          "component at its own RMS: a few % error after "
                          "rotation (use whitening=N, or --force to accept)")
    if str(getattr(cc, "cc_normalisation", "NO")).upper() not in ("NO", "N", ""):
        issues.append(f"cc.cc_normalisation={cc.cc_normalisation} scales each "
                      f"CCF separately (use NO)")
    if str(getattr(cc, "cc_type", "CC")).upper() != "CC":
        issues.append(f"cc.cc_type={cc.cc_type} discards amplitude (use CC)")
    try:
        wz = float(getattr(cc, "winsorizing", 0))
        if wz < 0:
            issues.append("cc.winsorizing < 0 (1-bit / RAMN) discards amplitude")
        elif wz > 0:
            issues.append(f"cc.winsorizing={wz:g} clips each component at its "
                          f"own RMS (use 0)")
    except (TypeError, ValueError):
        pass
    for key in ("cc_type_single_station_AC", "cc_type_single_station_SC"):
        v = str(getattr(cc, key, "CC")).upper()
        if v != "CC":
            issues.append(f"cc.{key}={v} discards amplitude (use CC)")
    csm = str(getattr(cc, "stack_method", "linear")).lower()
    if csm != "linear":
        issues.append(f"cc.stack_method={csm} is not linear")
    for cat in ("stack", "refstack"):
        layer = getattr(params, cat, None)
        if layer is None:
            continue
        sm = str(getattr(layer, "stack_method", "linear")).lower()
        if sm != "linear":
            issues.append(f"{cat}.stack_method={sm} is not linear")
        wf = getattr(layer, "wienerfilt", False)
        if wf is True or str(wf).upper() in ("Y", "TRUE"):
            issues.append(f"{cat}.wienerfilt is an adaptive filter applied "
                          f"to each component separately (use N)")
    return issues
