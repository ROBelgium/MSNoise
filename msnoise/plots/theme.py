"""Plot themes: Matplotlib settings for light screens, dark screens and print.

``set_theme(name)`` changes the Matplotlib settings (``rcParams``) of the
session, like ``seaborn.set_theme``; ``use_theme(name)`` does it for a ``with``
block only. The ``msnoise plot`` commands take the same names with
``msnoise --theme NAME`` (or the environment variable ``MSNOISE_THEME``).

* ``msnoise``: the look of the MSNoise diagrams: navy, orange and teal first,
  bold titles on the left (:func:`subtitle` adds the muted line under them),
  axis labels at the ends of the axes, no box, thin ticks, a light grid;
  colour maps ``msnoise`` (pale to navy) and ``msnoise_div`` (navy, grey,
  orange) for maps of dv/v or H/V against time.
* ``msnoise_bright``: the same, with the vivid colours of the documentation
  site (fuchsia, amber, sky, green, indigo, red, purple, teal).
* ``msnoise_dark``, ``msnoise_bright_dark``: both on a dark background, with
  colours lightened for it and the ``msnoise_dark`` / ``msnoise_div_dark``
  colour maps.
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

# the "msnoise" themes: the colours of the documentation diagrams (msnoise)
# and of the documentation site (msnoise_bright), each for white and dark
# backgrounds. Every cycle was checked with a colour-vision-deficiency
# validator: OKLCH lightness in the band of its background (0.43–0.78 on
# white, 0.48–0.70 on dark), chroma ≥ 0.10, ≥ 3:1 contrast, adjacent pairs
# ΔE ≥ 12 (msnoise), 14 (bright), 8.7 (msnoise dark), 13 (bright dark) for
# protan / deutan / tritan readers.
NAVY, TEAL, ORANGE = "#2D5394", "#059488", "#CC6C25"
_CYCLE_MSNOISE = [NAVY, ORANGE, TEAL, "#B5820C", "#A53C75", "#3E8EC1", "#418E47",
                  "#6F4FA1"]
_CYCLE_MSNOISE_DARK = ["#6892D9", "#E07E3B", "#3AB0A4", "#C59128", "#CD6199", "#4B9BCE",
                       "#63B067", "#9879CF"]
_CYCLE_BRIGHT = ["#DB007D", "#AE8D0C", "#0590CD", "#0BA149", "#514FDE", "#E23639",
                 "#9435EA", "#0A9485"]
_CYCLE_BRIGHT_DARK = ["#F83795", "#BB9707", "#13A7EB", "#00BA54", "#717AFE", "#F74D4B",
                      "#AD67FD", "#02B4A2"]
# surfaces and inks: (background, text, muted text and axes, grid, pale fill)
_SURF_LIGHT = ("#FFFFFF", "#1C2733", "#555E6D", "#E6EBF1", "#E8F0FA")
_SURF_DARK = ("#131A22", "#E5E9F0", "#9AA5B3", "#26313F", "#1E2A3A")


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


def _msnoise_rc(cycle, surface, cmap):
    """rcParams of the msnoise themes: one *cycle* on one *surface*."""
    from cycler import cycler
    bg, ink, muted, grid, pale = surface
    return {
        "figure.facecolor": bg, "axes.facecolor": bg, "savefig.facecolor": bg,
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "Liberation Sans", "DejaVu Sans"],
        "font.size": 10,
        # titles: bold, on the left, in ink; labels: muted, at the axis ends
        "text.color": ink, "axes.titlecolor": ink, "axes.titlesize": 12,
        "axes.titleweight": "bold", "axes.titlelocation": "left", "axes.titlepad": 10,
        "axes.labelcolor": muted, "axes.labelsize": 10,
        "xaxis.labellocation": "right", "yaxis.labellocation": "top",
        # axes: two thin muted lines, no box, short ticks; a thin solid grid
        # behind the data, in a tone just off the background
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": muted, "axes.linewidth": 0.9, "axes.axisbelow": True,
        "axes.grid": True, "axes.grid.which": "major",
        "grid.color": grid, "grid.linewidth": 0.7, "grid.linestyle": "-", "grid.alpha": 1.0,
        "xtick.color": muted, "ytick.color": muted,
        "xtick.labelcolor": muted, "ytick.labelcolor": muted,
        "xtick.labelsize": 9, "ytick.labelsize": 9,
        "xtick.major.size": 3, "ytick.major.size": 3,
        "xtick.major.width": 0.8, "ytick.major.width": 0.8,
        "xtick.minor.size": 1.5, "ytick.minor.size": 1.5,
        # marks: 1.6-pt lines, filled markers without edges, no caps
        "axes.prop_cycle": cycler(color=cycle),
        "lines.linewidth": 1.6, "lines.markersize": 6, "lines.markeredgewidth": 0,
        "scatter.edgecolors": "none", "errorbar.capsize": 0,
        "patch.linewidth": 0, "patch.facecolor": pale, "patch.edgecolor": bg,
        "legend.frameon": False, "legend.fontsize": 9, "legend.labelcolor": muted,
        "legend.handlelength": 1.6, "legend.borderaxespad": 0.3,
        "image.cmap": cmap,
        "figure.titleweight": "bold", "figure.titlesize": 13,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    }


def _register_cmaps():
    """``msnoise`` (sequential: near white → navy → deep navy),
    ``msnoise_div`` (diverging: navy, light grey, orange) and their versions
    for dark backgrounds (``msnoise_dark``, ``msnoise_div_dark``), once per
    session."""
    import matplotlib as mpl
    from matplotlib.colors import LinearSegmentedColormap
    maps = {
        "msnoise": ["#F4F7FD", "#C9D8EE", "#7FA0CF", NAVY, "#13284A"],
        "msnoise_div": ["#13284A", NAVY, "#9FB3D6", "#EFEFEF", "#E9B48A", ORANGE,
                        "#7A3A0E"],
        # dark backgrounds: low values dark, high values light; grey midpoint
        "msnoise_dark": ["#18212C", "#213A5E", "#3D6BAE", "#7FA6E0", "#DCE7F7"],
        "msnoise_div_dark": ["#B9CCF0", "#6892D9", "#2E4A75", "#383838", "#7A4420",
                             "#E07E3B", "#F6C9A4"],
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
        "msnoise": _msnoise_rc(_CYCLE_MSNOISE, _SURF_LIGHT, "msnoise"),
        "msnoise_bright": _msnoise_rc(_CYCLE_BRIGHT, _SURF_LIGHT, "msnoise"),
        "msnoise_dark": _msnoise_rc(_CYCLE_MSNOISE_DARK, _SURF_DARK, "msnoise_dark"),
        "msnoise_bright_dark": _msnoise_rc(_CYCLE_BRIGHT_DARK, _SURF_DARK, "msnoise_dark"),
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


THEMES = ("msnoise", "msnoise_bright", "msnoise_dark", "msnoise_bright_dark",
          "light", "dark", "paper", "matplotlib")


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
