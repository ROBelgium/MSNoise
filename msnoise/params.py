"""Parameters of a lineage: ``params.<category>.<name>``.

:class:`MSNoiseParams` holds the parameters of every step of a
:term:`lineage`, one namespace per category, so names shared by categories
(``freqmin`` in ``filter`` and in ``mwcs``) never collide. Workers receive one
per batch (``batch["params"]``); plugins and notebooks get one from
:func:`~msnoise.core.config.get_params` (global only),
:func:`~msnoise.core.config.get_merged_params_for_lineage`, or
``MSNoiseResult.params``.

.. code-block:: python

    params.cc.maxlag            # float
    params.filter.freqmin       # not params.mwcs.freqmin
    params.mwcs_dtt.dtt_minlag
    params["mwcs"]              # the layer of one category
    params.category             # innermost category, e.g. "mwcs_dtt_dvv"
    params.category_layer       # its layer

    params.to_yaml("run_params.yaml")          # what a run used
    p2 = MSNoiseParams.from_yaml("run_params.yaml")

Every name is a parameter of :ref:`config_reference`
(:confval:`mwcs_dtt.dtt_minlag` …).
"""

from __future__ import annotations

import datetime
from collections import OrderedDict
from obspy.core.util.attribdict import AttribDict


class MSNoiseParams:
    """Namespaced parameter container for an MSNoise lineage.

    Each step in the lineage contributes one layer keyed by its category
    (e.g. ``"global"``, ``"preprocess"``, ``"cc"``, ``"filter"`` …).
    Attributes on ``MSNoiseParams`` itself delegate to the appropriate layer;
    there is no flat merged view and no silent key collision.
    """

    # ------------------------------------------------------------------ #
    # Construction                                                         #
    # ------------------------------------------------------------------ #

    def __init__(self) -> None:
        # Ordered from global (outermost) to current step (innermost).
        object.__setattr__(self, "_layers", OrderedDict())
        object.__setattr__(self, "_lineage_names", [])

    def _add_layer(self, category: str, attrib_dict) -> None:
        """Add one step's config as a named layer.

        :param category: Config category name e.g. ``"mwcs_dtt"``.
        :param attrib_dict: ``AttribDict`` (or any mapping) of key→value for
            this category's config set.
        """
        self._layers[category] = attrib_dict

    def _set_lineage_names(self, names: list[str]) -> None:
        object.__setattr__(self, "_lineage_names", list(names))

    # ------------------------------------------------------------------ #
    # Category access                                                      #
    # ------------------------------------------------------------------ #

    def __getattr__(self, name: str):
        """``params.<category>`` returns the AttribDict for that layer.

        ``params.global_`` maps to the ``"global"`` layer (avoids the Python
        keyword ``global``).

        No fallback search across layers — access must be explicit.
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
        """``params["mwcs_dtt"]`` — bracket-style category access."""
        layers = object.__getattribute__(self, "_layers")
        if category in layers:
            return layers[category]
        raise KeyError(
            f"MSNoiseParams has no category {category!r}. "
            f"Available: {list(layers)}"
        )

    # ------------------------------------------------------------------ #
    # Convenience properties                                               #
    # ------------------------------------------------------------------ #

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

    # ------------------------------------------------------------------ #
    # Inspection / serialisation helpers                                   #
    # ------------------------------------------------------------------ #

    def as_flat_dict(self) -> dict:
        """Return a flat merged dict (innermost layer wins on collision).

        Use only for legacy compatibility or debugging.  Prefer explicit
        ``params.<category>.<key>`` access in all production code.
        """
        merged = {}
        for layer in object.__getattribute__(self, "_layers").values():
            merged.update(dict(layer))
        return merged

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

        Does *not* require a database connection — useful for offline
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
        """Reconstruct a :class:`MSNoiseParams` from a YAML string.

        Equivalent to :meth:`from_yaml` but reads from a string rather than
        a file.  Useful for loading params embedded in NetCDF ``attrs``, e.g.
        the ``msnoise_params`` attribute written by
        :meth:`~msnoise.results.MSNoiseResult.export_dvv`.

        :param s: YAML string as produced by :meth:`to_yaml_string`.
        :returns: Populated :class:`MSNoiseParams`.

        Example::

            import xarray as xr
            ds = xr.open_dataset("dvv_CC_ZZ__....nc")
            params = MSNoiseParams.from_yaml_string(ds.attrs["msnoise_params"])
            print(params.mwcs.mwcs_wlen)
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


# ------------------------------------------------------------------ #
# Internal helpers                                                     #
# ------------------------------------------------------------------ #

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
    for step, cfg in zip(lineage_steps, step_configs):
        cat = step.category
        if cat == "global":
            continue  # already added

        # Post-process cc layer: split comma-separated component strings
        # Split comma-separated list params into Python lists.
        # Any category may define list params — we check by key name so
        # plugin categories with the same params are handled automatically.
        _LIST_PARAMS = {
            "components_to_compute",
            "components_to_compute_single_station",
            "preprocess_components",
            "psd_components",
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

    return p
