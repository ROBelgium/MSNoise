"""Plot themes: Matplotlib settings for light screens, dark screens and print.

``set_theme(name)`` changes the Matplotlib settings (``rcParams``) of the
session, like ``seaborn.set_theme``; ``use_theme(name)`` does it for a ``with``
block only. The ``msnoise plot`` commands take the same names with
``msnoise --theme NAME`` (or the environment variable ``MSNOISE_THEME``).

* ``light``: white background, the MSNoise colour cycle.
* ``dark``: dark background, light text, lighter colours.
* ``paper``: white, small fonts, thin lines, 300 dpi, fonts kept as text in
  PDF/SVG (editable in Illustrator or Inkscape).
* ``matplotlib``: Matplotlib's own defaults (back to the start).

The plots draw their black or white details (zero lines, wiggles, marker
edges) with :func:`ink` and :func:`paper`, which follow the theme.
"""
from contextlib import contextmanager

# colour cycles: not Matplotlib's default one; distinct for colour-blind
# readers in their first four colours
_CYCLE_LIGHT = ["#0F5C7A", "#D08C0C", "#2A9D8F", "#B8326E",
                "#6A4C93", "#E07B24", "#4E9A47", "#5C677D"]
_CYCLE_DARK = ["#7CC4E0", "#F4C04E", "#5ED3C8", "#F06AA8",
               "#B39DDB", "#F59A45", "#8CCB7E", "#AAB4C3"]


def _common(fg, muted, grid, bg, cycle):
    from cycler import cycler
    return {
        "figure.facecolor": bg, "axes.facecolor": bg, "savefig.facecolor": bg,
        "text.color": fg, "axes.labelcolor": fg, "axes.titlecolor": fg,
        "axes.edgecolor": muted, "xtick.color": muted, "ytick.color": muted,
        "xtick.labelcolor": fg, "ytick.labelcolor": fg,
        "grid.color": grid, "grid.alpha": 1.0, "grid.linewidth": 0.6,
        "axes.prop_cycle": cycler(color=cycle),
        "axes.spines.top": False, "axes.spines.right": False,
        "legend.frameon": False, "legend.labelcolor": fg,
        "image.cmap": "viridis",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    }


def _themes():
    return {
        "light": _common("#1C2733", "#555E6D", "#E3E8EE", "#FFFFFF", _CYCLE_LIGHT),
        "dark": {**_common("#D3D9E0", "#9AA5B3", "#2C3846", "#131A22", _CYCLE_DARK),
                 "patch.edgecolor": "#D3D9E0"},
        "paper": {**_common("#000000", "#333333", "#E6E6E6", "#FFFFFF", _CYCLE_LIGHT),
                  "font.size": 8, "axes.titlesize": 9, "axes.labelsize": 8,
                  "xtick.labelsize": 7, "ytick.labelsize": 7, "legend.fontsize": 7,
                  "lines.linewidth": 1.0, "axes.linewidth": 0.6,
                  "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                  "figure.dpi": 150, "savefig.dpi": 300,
                  "savefig.bbox": "tight"},
    }


THEMES = ("light", "dark", "paper", "matplotlib")


def theme_rc(name):
    """The ``rcParams`` of theme *name* as a dict (``{}`` for ``matplotlib``)."""
    if name not in THEMES:
        raise ValueError(f"Unknown theme {name!r}: one of {', '.join(THEMES)}")
    return {} if name == "matplotlib" else _themes()[name]


def set_theme(name="light"):
    """Apply theme *name* (``light``, ``dark``, ``paper`` or ``matplotlib``)
    to every figure made afterwards in this session. The settings start from
    Matplotlib's defaults, so themes do not pile up."""
    import matplotlib as mpl
    rc = theme_rc(name)
    backend = mpl.get_backend()
    mpl.rcdefaults()
    mpl.rcParams["backend"] = backend     # rcdefaults would reset it
    mpl.rcParams.update(rc)


@contextmanager
def use_theme(name="light"):
    """``with use_theme("dark"):`` applies theme *name* inside the block only."""
    import matplotlib as mpl
    with mpl.rc_context():
        set_theme(name)
        yield


def ink():
    """Colour for details drawn in black on a light theme (zero lines,
    wiggles, marker edges): the text colour of the current theme."""
    import matplotlib as mpl
    return mpl.rcParams["text.color"]


def paper():
    """Colour for details drawn in white on a light theme (gaps, marker
    faces, grid over images): the background of the current theme."""
    import matplotlib as mpl
    c = mpl.rcParams["axes.facecolor"]
    return "white" if c in ("none", "auto") else c
