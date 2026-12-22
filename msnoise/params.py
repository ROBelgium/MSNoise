"""Layered parameters of a lineage (MSNoiseParams)."""

from __future__ import annotations

import datetime
import math
import os
from collections import OrderedDict
from obspy.core.util.attribdict import AttribDict


class MSNoiseParams:
    """Namespaced parameter container for an MSNoise lineage.

    Each step in the lineage contributes one layer keyed by its category
    (e.g. ``"global"``, ``"preprocess"``, ``"cc"``, ``"filter"`` …).
    Attributes on ``MSNoiseParams`` itself delegate to the appropriate layer;
    there is no flat merged view and no silent key collision.
    """

    # ------------------------------------------------------------------
    # Construction
    # ------------------------------------------------------------------

    def __init__(self) -> None:
        # Ordered from global (outermost) to current step (innermost).
        object.__setattr__(self, "_layers", OrderedDict())
        object.__setattr__(self, "_lineage_names", [])
        object.__setattr__(self, "_auto_bands", {})
        object.__setattr__(self, "_auto_seconds", {})

    def _add_layer(self, category: str, attrib_dict) -> None:
        """Add one step's config as a named layer.

        :param category: Config category name e.g. ``"mwcs_dtt"``.
        :param attrib_dict: ``AttribDict`` (or any mapping) of key→value for
            this category's config set.
        """
        if category == "global" and os.environ.get("MSNOISE_HPC"):
            # run-workflow sets it for its workers: the plan and the
            # workers must agree on who creates the next step's jobs
            attrib_dict["hpc"] = os.environ["MSNOISE_HPC"].upper() in ("Y", "1", "TRUE")
        self._layers[category] = attrib_dict

    def _set_lineage_names(self, names: list[str]) -> None:
        object.__setattr__(self, "_lineage_names", list(names))

    # ------------------------------------------------------------------
    # Category access
    # ------------------------------------------------------------------

    def __getattr__(self, name: str):
        """``params.<category>`` returns the AttribDict for that layer.

        ``params.global_`` maps to the ``"global"`` layer (avoids the Python
        keyword ``global``).

        No fallback search across layers: access must be explicit.
        Use ``params.global_.hpc``, ``params.cc.freqmin``, etc.
        """
        layers = object.__getattribute__(self, "_layers")
        lookup = "global" if name == "global_" else name
        if lookup in layers:
            return layers[lookup]
        raise AttributeError(
            f"MSNoiseParams has no category {name!r}. "
            f"Use params.global_.<key> for global config, or "
            f"params.<category>.<key> for step config. "
            f"Available categories: {list(layers)}"
        )

    def __setattr__(self, name: str, value) -> None:
        raise AttributeError(
            "MSNoiseParams is immutable. Use _add_layer() during construction."
        )

    def __getitem__(self, category: str):
        """``params["mwcs_dtt"]``: bracket-style category access."""
        layers = object.__getattribute__(self, "_layers")
        if category in layers:
            return layers[category]
        raise KeyError(
            f"MSNoiseParams has no category {category!r}. "
            f"Available: {list(layers)}"
        )

    # ------------------------------------------------------------------
    # Convenience properties
    # ------------------------------------------------------------------

    @property
    def lineage_names(self) -> list[str]:
        """Ordered step-name list e.g. ``['preprocess_1', 'cc_1', ...]``."""
        return object.__getattribute__(self, "_lineage_names")

    @property
    def category(self) -> str:
        """Category name of the innermost (current) step."""
        layers = object.__getattribute__(self, "_layers")
        if not layers:
            raise RuntimeError("MSNoiseParams has no layers.")
        return next(reversed(layers))

    @property
    def category_layer(self):
        """AttribDict for the innermost step (``params[params.category]``).

        Used in ``aggregate_dvv_pairs`` where the dvv category is determined
        at runtime.
        """
        layers = object.__getattribute__(self, "_layers")
        if not layers:
            raise RuntimeError("MSNoiseParams has no layers.")
        return layers[next(reversed(layers))]

    @property
    def step_name(self) -> str:
        """Step name of the innermost step e.g. ``'mwcs_dtt_1'``."""
        names = object.__getattribute__(self, "_lineage_names")
        return names[-1] if names else ""

    @property
    def categories(self) -> list[str]:
        """Ordered list of all category names in this params object."""
        return list(object.__getattribute__(self, "_layers"))

    # ------------------------------------------------------------------
    # Inspection / serialisation helpers
    # ------------------------------------------------------------------

    def to_yaml_string(self) -> str:
        """Serialise the full lineage config chain to a YAML string."""
        import yaml

        layers = object.__getattribute__(self, "_layers")
        names = object.__getattribute__(self, "_lineage_names")

        doc = {
            "msnoise_params_version": 1,
            "generated": datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds") + "Z",
            "lineage": "/".join(names),
        }
        for cat, layer in layers.items():
            doc[cat] = _attribdict_to_plain(layer)

        return yaml.dump(doc, default_flow_style=False, sort_keys=False,
                         allow_unicode=True)

    def to_yaml(self, path: str) -> None:
        """Write the full lineage config chain to a YAML file at *path*."""
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(self.to_yaml_string())

    @classmethod
    def _from_doc(cls, doc: dict) -> "MSNoiseParams":
        """Reconstruct a :class:`MSNoiseParams` from a parsed YAML document.

        Shared implementation used by :meth:`from_yaml` and
        :meth:`from_yaml_string`.

        :param doc: Dict as returned by ``yaml.safe_load``.
        :returns: Populated :class:`MSNoiseParams`.
        """
        p = cls()
        lineage = doc.get("lineage", "")
        p._set_lineage_names(lineage.split("/") if lineage else [])

        skip = {"msnoise_params_version", "generated", "lineage"}
        for key, value in doc.items():
            if key in skip:
                continue
            if isinstance(value, dict):
                p._add_layer(key, AttribDict(value))

        return p

    @classmethod
    def from_yaml(cls, path: str) -> "MSNoiseParams":
        """Reconstruct a :class:`MSNoiseParams` from a YAML file.

        Does *not* require a database connection: useful for offline
        reproducibility checks.

        :param path: Path to a YAML file written by :meth:`to_yaml`.
        :returns: Populated :class:`MSNoiseParams`.
        """
        import yaml
        with open(path, encoding="utf-8") as fh:
            doc = yaml.safe_load(fh)
        return cls._from_doc(doc)

    @classmethod
    def from_yaml_string(cls, s: str) -> "MSNoiseParams":
        """As :meth:`from_yaml`, from a string.

        E.g. the ``msnoise_params`` attribute of a dv/v file written by
        :meth:`~msnoise.results.MSNoiseResult.export_dvv`.
        """
        import yaml
        doc = yaml.safe_load(s)
        return cls._from_doc(doc)

    def __repr__(self) -> str:
        cats = list(object.__getattribute__(self, "_layers"))
        names = object.__getattribute__(self, "_lineage_names")
        return (
            f"MSNoiseParams("
            f"lineage={'/'.join(names)!r}, "
            f"categories={cats})"
        )


# ------------------------------------------------------------------
# Internal helpers
# ------------------------------------------------------------------

def _attribdict_to_plain(ad) -> dict:
    """Convert an AttribDict to a plain Python dict for YAML serialisation."""
    result = {}
    for k, v in ad.items():
        if isinstance(v, (list, tuple)):
            result[k] = [list(i) if isinstance(i, tuple) else i for i in v]
        elif hasattr(v, "items"):
            result[k] = _attribdict_to_plain(v)
        else:
            result[k] = v
    return result


# Band parameters that follow their parent's band when empty (or 0):
# (category, low, high, parent category, parent low, parent high), resolved in
# this order along the lineage (the wavelet chain inherits step by step).
AUTO_BANDS = (
    ("mwcs", "freqmin", "freqmax", "filter", "freqmin", "freqmax"),
    ("wavelet", "wct_freqmin", "wct_freqmax", "filter", "freqmin", "freqmax"),
    ("wavelet_dtt", "wct_dtt_freqmin", "wct_dtt_freqmax",
     "wavelet", "wct_freqmin", "wct_freqmax"),
    ("wavelet_dtt_dvv", "dvv_freqmin", "dvv_freqmax",
     "wavelet_dtt", "wct_dtt_freqmin", "wct_dtt_freqmax"),
)


def _is_auto(v):
    return v is None or v == "" or v == 0


def resolve_auto_bands(layers):
    """Fill empty (or 0) band limits from the parent step's band, in place.

    :param layers: ``{category: AttribDict}`` of one lineage.
    :returns: ``{"mwcs.freqmin": "filter.freqmin", …}``, what was inherited.
    """
    done = {}
    for cat, lo, hi, parent, plo, phi in AUTO_BANDS:
        if cat not in layers or parent not in layers:
            continue
        own, par = layers[cat], layers[parent]
        for k, pk in ((lo, plo), (hi, phi)):
            if _is_auto(own.get(k)) and not _is_auto(par.get(pk)):
                own[k] = par.get(pk)
                done[f"{cat}.{k}"] = f"{parent}.{pk}"
    return done


#: Starting values (s) at the lower band limit (Hz), from the benchmarks: the
#: windows shorten less than the periods, since at high frequency the coda
#: lasts many more of them (guide: recipe_band).
_WLEN = {0.1: 12.0, 0.5: 6.0, 1.0: 4.0, 2.0: 3.0}
_WIDTH = {0.1: 30.0, 0.5: 30.0, 1.0: 20.0, 2.0: 15.0}
_AC_START = {0.1: 5.0, 0.5: 4.0, 1.0: 2.0, 2.0: 1.0}
_PERIOD = {0.1: 5.0}

#: Parameters in seconds that follow the band when empty:
#: (category, name, values at lower band limits, band category, band name).
AUTO_SECONDS = (
    ("mwcs", "mwcs_wlen", _WLEN, "mwcs", "freqmin"),
    ("mwcs", "mwcs_step", {0.1: 2.0}, "mwcs", "freqmin"),
    ("mwcs", "mwcs_whiten_mute", _PERIOD, "mwcs", "freqmin"),
    ("mwcs_dtt", "dtt_width", _WIDTH, "mwcs", "freqmin"),
    ("mwcs_dtt", "dtt_ac_minlag", _AC_START, "mwcs", "freqmin"),
    ("stretching", "stretching_width", _WIDTH, "filter", "freqmin"),
    ("stretching", "stretching_ac_minlag", _AC_START, "filter", "freqmin"),
    ("wavelet_dtt", "wct_width", _WIDTH, "wavelet_dtt", "wct_dtt_freqmin"),
    ("wavelet_dtt", "wct_ac_minlag", _AC_START, "wavelet_dtt", "wct_dtt_freqmin"),
)


def _at_band(table, fmin):
    """Value of a table at *fmin*: straight line in log-log between the
    entries, the same number of periods outside them."""
    f = sorted(table)
    if fmin <= f[0]:
        return table[f[0]] * f[0] / fmin
    if fmin >= f[-1]:
        return table[f[-1]] * f[-1] / fmin
    k = next(i for i in range(1, len(f)) if fmin <= f[i])
    x = math.log(fmin / f[k - 1]) / math.log(f[k] / f[k - 1])
    return table[f[k - 1]] * (table[f[k]] / table[f[k - 1]]) ** x


def _round3(x):
    return float(f"{x:.3g}")


def resolve_auto_seconds(layers):
    """Fill empty parameters in seconds from the band, in place.

    Empty (not 0: 0 s is a valid mute or start) means the value of
    :data:`AUTO_SECONDS` at freqmin (after :func:`resolve_auto_bands`).
    Without that band, the 0.1 Hz value.
    Floors from ``msnoise config check``: ``mwcs_wlen`` ≥ 5 / (freqmax −
    freqmin), ``mwcs_step`` = ``mwcs_wlen`` / 6, ``dtt_width`` ≥ 2.5 ×
    ``mwcs_wlen`` (all equal to the defaults at 0.1–1 Hz).

    :param layers: ``{category: AttribDict}`` of one lineage.
    :returns: ``{"mwcs.mwcs_wlen": "mwcs.freqmin", …}``, what was scaled.
    """
    done = {}
    for cat, k, table, bcat, bk in AUTO_SECONDS:
        if cat not in layers:
            continue
        own = layers[cat]
        if k not in own or own.get(k) not in (None, ""):
            continue
        try:
            fmin = float(layers[bcat].get(bk)) if bcat in layers else 0.0
        except (TypeError, ValueError):
            fmin = 0.0
        v = _at_band(table, fmin) if fmin > 0 else table[0.1]
        m = layers.get("mwcs", {})
        if (cat, k) == ("mwcs", "mwcs_wlen"):
            # ≥ 5 independent frequencies in the band (check mwcs.bandwidth)
            try:
                bw = float(m.get("freqmax")) - float(m.get("freqmin"))
                v = max(v, 5.0 / bw) if bw > 0 else v
            except (TypeError, ValueError):
                pass
        elif (cat, k) == ("mwcs", "mwcs_step"):
            v = _f0(m.get("mwcs_wlen"), 12.0) / 6.0            # 12 s / 2 s
        elif (cat, k) == ("mwcs_dtt", "dtt_width"):
            v = max(v, 2.5 * _f0(m.get("mwcs_wlen"), 12.0))     # 30 s / 12 s
        own[k] = _round3(v)
        done[f"{cat}.{k}"] = f"{bcat}.{bk}" if fmin > 0 else "default"
    return done


def _f0(v, default):
    try:
        return float(v) if v not in (None, "") else default
    except (TypeError, ValueError):
        return default


def _build_msnoise_params(
    global_attrib,
    lineage_steps: list,
    lineage_names: list[str],
    step_configs: list,       # list of AttribDict, one per step in lineage_steps
) -> MSNoiseParams:
    """Build a :class:`MSNoiseParams` from a lineage.

    :param global_attrib: ``AttribDict`` from :func:`~msnoise.api.get_params`.
    :param lineage_steps: List of WorkflowStep ORM objects (upstream→downstream).
    :param lineage_names: Corresponding step-name strings.
    :param step_configs: Per-step ``AttribDict`` from
        :func:`~msnoise.api.get_config_set_details`, same order as
        *lineage_steps*.
    :returns: :class:`MSNoiseParams` with one layer per category.
    """
    p = MSNoiseParams()
    p._set_lineage_names(lineage_names)

    # Global layer first
    p._add_layer("global", global_attrib)

    # One layer per step in lineage order
    seen = {}
    for step, cfg in zip(lineage_steps, step_configs):
        cat = step.category
        if cat == "global":
            continue  # already added
        if cat in seen:
            # one layer per category: the second set would replace the first
            raise ValueError(f"Lineage {'/'.join(lineage_names)}: {seen[cat]} and "
                             f"{getattr(step, 'step_name', cat)} are both {cat!r} steps")
        seen[cat] = getattr(step, "step_name", cat)

        # Post-process cc layer: split comma-separated component strings
        # Split comma-separated list params into Python lists.
        # Any category may define list params — we check by key name so
        # plugin categories with the same params are handled automatically.
        _LIST_PARAMS = {
            "components_to_compute",
            "components_to_compute_single_station",
            "preprocess_components",
            "psd_components",
            "amp_components",
        }
        for key in _LIST_PARAMS:
            val = cfg.get(key, None)
            if val is not None and isinstance(val, str):
                cfg[key] = [v.strip() for v in val.split(",") if v.strip()]

        # Post-process stack layer: normalise mov_stack to list-of-tuples
        if cat == "stack" and hasattr(cfg, "mov_stack"):
            ms = cfg.mov_stack
            if ms is not None:
                if not isinstance(ms, (list, tuple)):
                    ms = [ms]
                if ms and not isinstance(ms[0], (list, tuple)):
                    ms = [ms]
                cfg["mov_stack"] = [tuple(m) for m in ms]

        p._add_layer(cat, cfg)

    object.__setattr__(p, "_auto_bands", resolve_auto_bands(p._layers))
    object.__setattr__(p, "_auto_seconds", resolve_auto_seconds(p._layers))
    return p
