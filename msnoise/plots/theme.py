"""Plot themes: Matplotlib settings for light screens, dark screens and print.

``set_theme(name)`` changes the Matplotlib settings (``rcParams``) of the
session, like ``seaborn.set_theme``; ``use_theme(name)`` does it for a ``with``
block only. The plot commands take the same names with
``msnoise --theme NAME`` (or the environment variable ``MSNOISE_THEME``) and
use ``msnoise`` by default. Guide: :ref:`plot_themes`.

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
# ΔE ≥ 12 (msnoise), 14 (bright), 8.7 (msnoise_dark), 13 (bright dark) for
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
    """rcParams of the MSNoise themes: one *cycle* on one *surface*."""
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


# ── colour maps, computed in OKLab (Ottosson 2020) ─────────────────────────
# Perceptual rules (Kovesi 2015, Crameri et al. 2020): lightness changes
# evenly along the map; a diverging map has two arms of the same lightness and
# chroma at the same distance from its centre, a neutral (grey) centre, and
# hues that stay apart for colour-blind readers (blue against orange or red,
# never red against green).

def _oklch_to_srgb(L, C, H):
    """sRGB (0–1, rows) of OKLCH colours; chroma reduced until in gamut."""
    import numpy as np
    m1 = np.array([[4.0767416621, -3.3077115913, 0.2309699292],
                   [-1.2684380046, 2.6097574011, -0.3413193965],
                   [-0.0041960863, -0.7034186147, 1.7076147010]])
    out = []
    for l_, c_, h_ in zip(np.atleast_1d(L), np.atleast_1d(C), np.atleast_1d(H)):
        for _ in range(80):
            a, b = c_ * np.cos(np.radians(h_)), c_ * np.sin(np.radians(h_))
            lms = np.array([l_ + 0.3963377774 * a + 0.2158037573 * b,
                            l_ - 0.1055613458 * a - 0.0638541728 * b,
                            l_ - 0.0894841775 * a - 1.2914855480 * b]) ** 3
            lin = m1 @ lms
            if lin.min() >= -1e-6 and lin.max() <= 1 + 1e-6:
                break
            c_ *= 0.97
        lin = np.clip(lin, 0, 1)
        out.append(np.where(lin <= 0.0031308, 12.92 * lin,
                            1.055 * lin ** (1 / 2.4) - 0.055))
    return np.clip(np.array(out), 0, 1)


def _sequential(l0, l1, c, h0, h1, n=256):
    """Lightness linear from *l0* to *l1*; chroma *c* tapering at the light end;
    hue turning from *h0* to *h1*."""
    import numpy as np
    s = np.linspace(0, 1, n)
    L = l0 + (l1 - l0) * s
    light = np.where(l1 < l0, 1 - s, s)                    # 1 at the light end
    C = c * (1 - 0.85 * light ** 3)
    return _oklch_to_srgb(L, C, h0 + (h1 - h0) * s)


def _diverging(h_neg, h_pos, l_end, l_mid, c, n=256):
    """Two arms from a neutral centre (lightness *l_mid*, chroma 0) to ends of
    lightness *l_end* and chroma *c*: symmetric, lightness linear in data."""
    import numpy as np
    s = np.linspace(-1, 1, n)
    d = np.abs(s)
    L = l_mid + (l_end - l_mid) * d
    C = c * np.minimum(1.0, d * 1.6)                       # grey only near 0
    H = np.where(s < 0, h_neg, h_pos)
    return _oklch_to_srgb(L, C, H)


_CMAPS = {
    # light backgrounds: low = light
    "msnoise": lambda: _sequential(0.97, 0.28, 0.13, 235, 265),
    # end lightness and chroma: the most both hues reach in sRGB (equal ends)
    "msnoise_div": lambda: _diverging(255, 55, 0.48, 0.96, 0.115),      # blue / orange
    "msnoise_rdbu": lambda: _diverging(255, 25, 0.42, 0.96, 0.135),     # blue / red
    "msnoise_bright_div": lambda: _diverging(237, 357, 0.60, 0.96, 0.135),  # sky / fuchsia
    # dark backgrounds: low = dark, the centre dark grey
    "msnoise_dark": lambda: _sequential(0.24, 0.95, 0.13, 265, 235),
    "msnoise_div_dark": lambda: _diverging(255, 55, 0.75, 0.30, 0.125),
    "msnoise_rdbu_dark": lambda: _diverging(255, 25, 0.75, 0.30, 0.125),
    "msnoise_bright_div_dark": lambda: _diverging(237, 357, 0.75, 0.30, 0.125),
}


def _register_cmaps():
    """Register the MSNoise colour maps (and their ``_r``) once per session:
    ``msnoise`` (sequential), ``msnoise_div`` (blue / orange), ``msnoise_rdbu``
    (blue / red), ``msnoise_bright_div`` (sky / fuchsia) and their ``_dark``
    versions."""
    import matplotlib as mpl
    from matplotlib.colors import ListedColormap
    for name, make in _CMAPS.items():
        if name in mpl.colormaps:
            continue
        rgb = make()
        mpl.colormaps.register(ListedColormap(rgb, name=name))
        mpl.colormaps.register(ListedColormap(rgb[::-1], name=name + "_r"))


def reversed_cmap(name):
    """Name of the reversed colour map *name* (``"x"`` ↔ ``"x_r"``)."""
    return name[:-2] if name.endswith("_r") else name + "_r"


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

# Style tokens: the roles the plot modules ask for (like CSS variables), per
# theme. ``tok(name)`` returns the value for the current theme; the plots use
# tokens (and "C0", "C1"… for series), never literal colours, so every MSNoise
# figure follows the theme.
#   ink    text, wiggles, the main line          muted  secondary lines, axes, zero lines
#   faint  background traces, quantile bands     rule   grid, thin separators
#   paper  background
#   fill   shaded spans (reference period…)       alert  flagged / downweighted values, breaks
#   day, night   shading of daytime / night-time hours
#   seq, div, cyclic   colour maps: magnitude, ±-around-0, angles / hours
_TOK_LIGHT = dict(ink="#1C2733", muted="#555E6D", faint="#B4BECA", rule="#E6EBF1",
                  paper="#FFFFFF",
                  fill="#E8F0FA", day="#FBF3D9", night="#E3ECF8", seq="msnoise",
                  div="msnoise_div", cyclic="twilight")
_TOK_DARK = dict(ink="#E5E9F0", muted="#9AA5B3", faint="#4C5868", rule="#26313F",
                 paper="#131A22",
                 fill="#1E2A3A", day="#2E2A1C", night="#1A2740", seq="msnoise_dark",
                 div="msnoise_div_dark", cyclic="twilight_shifted")
_TOKENS = {
    "msnoise": {**_TOK_LIGHT, "alert": "#C2185B"},
    "msnoise_bright": {**_TOK_LIGHT, "alert": "#E23639", "div": "msnoise_bright_div"},
    "msnoise_dark": {**_TOK_DARK, "alert": "#F06292"},
    "msnoise_bright_dark": {**_TOK_DARK, "alert": "#F74D4B", "div": "msnoise_bright_div_dark"},
    "light": {**_TOK_LIGHT, "alert": "#B8326E", "seq": "viridis", "div": "RdBu_r"},
    "dark": {**_TOK_DARK, "alert": "#F06AA8", "seq": "viridis", "div": "RdBu_r"},
    "paper": {**_TOK_LIGHT, "ink": "#000000", "muted": "#333333", "alert": "#B8326E",
              "seq": "viridis", "div": "RdBu_r"},
    "matplotlib": dict(ink="black", muted="0.45", faint="0.75", rule="#E0E0E0", paper="white",
                       fill="0.92", day="#FFFACD", night="#CCE5FF", alert="C3",
                       seq="viridis", div="RdBu_r", cyclic="twilight"),
}
_current = ["matplotlib"]


def tok(name):
    """Value of style token *name* (``ink``, ``muted``, ``faint``, ``rule``, ``paper``,
    ``fill``, ``alert``, ``day``, ``night``, ``seq``, ``div``, ``cyclic``)
    for the current theme. ``ink`` and ``paper`` follow the live rcParams, so
    a figure made in a ``with use_theme(...)`` block gets that theme."""
    import matplotlib as mpl
    if name == "ink":
        return mpl.rcParams["text.color"]
    if name == "paper":
        return paper()
    if name in ("seq", "div", "cyclic"):
        _register_cmaps()
    return _TOKENS[_current[0]][name]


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
    # saved figures keep their own background (a dark figure saved after its
    # theme block stays dark)
    mpl.rcParams["savefig.facecolor"] = "auto"
    _current[0] = name


@contextmanager
def use_theme(name="light"):
    """``with use_theme("dark"):`` applies theme *name* inside the block only."""
    import matplotlib as mpl
    previous = _current[0]
    with mpl.rc_context():
        set_theme(name)
        try:
            yield
        finally:
            _current[0] = previous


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
