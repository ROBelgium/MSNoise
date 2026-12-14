"""Plot themes: Matplotlib settings for light screens, dark screens and print.

``set_theme(name)`` changes the Matplotlib settings (``rcParams``) of the
session, like ``seaborn.set_theme``; ``use_theme(name)`` does it for a ``with``
block only. The ``msnoise plot`` commands take the same names with
``msnoise --theme NAME`` (or the environment variable ``MSNOISE_THEME``).

* ``msnoise``: the look of the MSNoise diagrams: navy, teal and orange first,
  bold titles on the left (:func:`subtitle` adds the muted line under them),
  axis labels at the ends of the axes, no box, thin ticks, no grid; its own
  colour maps, ``msnoise`` (pale to navy) and ``msnoise_div`` (navy, grey,
  orange) for maps of dv/v or H/V against time.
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

# the "msnoise" theme: the colours of the documentation diagrams. Cycle checked
# with a colour-vision-deficiency validator (OKLCH lightness 0.43–0.78, chroma
# ≥ 0.10, adjacent pairs ΔE ≥ 12 for protan/deutan/tritan, ≥ 3:1 on white).
NAVY, TEAL, ORANGE = "#2D5394", "#059488", "#CC6C25"
_INK, _MUTED, _RULE, _PALE = "#1C2733", "#555E6D", "#DDE4ED", "#E8F0FA"
_CYCLE_MSNOISE = [NAVY, ORANGE, TEAL, "#B5820C", "#A53C75", "#3E8EC1", "#418E47",
                  "#6F4FA1"]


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


def _msnoise_light():
    from cycler import cycler
    return {
        "figure.facecolor": "#FFFFFF", "axes.facecolor": "#FFFFFF",
        "savefig.facecolor": "#FFFFFF",
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 10,
        # titles: bold, on the left, in ink; labels: muted, at the axis ends
        "text.color": _INK, "axes.titlecolor": _INK, "axes.titlesize": 12,
        "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 10,
        "axes.labelcolor": _MUTED, "axes.labelsize": 10,
        "xaxis.labellocation": "right", "yaxis.labellocation": "top",
        # axes: two thin muted lines, no box, short ticks, no grid
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": _MUTED, "axes.linewidth": 0.9, "axes.axisbelow": True,
        "axes.grid": False, "grid.color": _RULE, "grid.linewidth": 0.6, "grid.alpha": 1.0,
        "xtick.color": _MUTED, "ytick.color": _MUTED,
        "xtick.labelcolor": _MUTED, "ytick.labelcolor": _MUTED,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        # marks: 1.6-pt lines, filled markers without edges, no caps
        "axes.prop_cycle": cycler(color=_CYCLE_MSNOISE),
        "lines.linewidth": 1.6, "lines.markersize": 6, "lines.markeredgewidth": 0,
        "scatter.edgecolors": "none", "errorbar.capsize": 0,
        "patch.linewidth": 0, "patch.facecolor": _PALE,
        "legend.frameon": False, "legend.fontsize": 9, "legend.labelcolor": _MUTED,
        "legend.handlelength": 1.6, "legend.borderaxespad": 0.3,
        "image.cmap": "msnoise",
        "figure.titleweight": "bold", "figure.titlesize": 13,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    }


def _register_cmaps():
    """``msnoise`` (sequential: near white → navy → deep navy) and
    ``msnoise_div`` (diverging: navy, light grey, orange), once per session."""
    import matplotlib as mpl
    from matplotlib.colors import LinearSegmentedColormap
    maps = {
        "msnoise": ["#F4F7FD", "#C9D8EE", "#7FA0CF", NAVY, "#13284A"],
        "msnoise_div": ["#13284A", NAVY, "#9FB3D6", "#EFEFEF", "#E9B48A", ORANGE,
                        "#7A3A0E"],
    }
    for name, colours in maps.items():
        for n, c in ((name, colours), (name + "_r", colours[::-1])):
            if n not in mpl.colormaps:
                mpl.colormaps.register(LinearSegmentedColormap.from_list(n, c, N=256))


def subtitle(ax, text, title=None):
    """A muted line under the bold title of *ax*, as in the MSNoise diagrams::

        subtitle(ax, "the trial stretch that fits best", title="Stretching")

    *title*: the bold title (default: the current left title). The title is
    raised by the height of the subtitle, which sits between it and the axes.
    """
    import matplotlib as mpl
    size = mpl.rcParams["font.size"]
    title = ax.get_title("left") if title is None else title
    ax.annotate(text, xy=(0, 1), xycoords="axes fraction", xytext=(0, 6),
                textcoords="offset points", ha="left", va="bottom", fontsize=size,
                color=mpl.rcParams["axes.labelcolor"])
    ax.set_title(title, loc="left", pad=6 + 1.5 * size)
    return ax


def _themes():
    return {
        "msnoise": _msnoise_light(),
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


THEMES = ("msnoise", "light", "dark", "paper", "matplotlib")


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
    _register_cmaps()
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
