.. _plot_themes:

Plot themes
===========

Every MSNoise figure — the ``msnoise … plot`` commands, the plots of
:mod:`msnoise.plots`, the figures of this documentation — takes its look from
a **theme**: fonts, colours, axes, grid and colour maps. The plots themselves
hold no colours of their own; they ask the theme for *tokens* (``ink``,
``muted``, ``alert``, the ``div`` colour map…), the way a web page takes its
colours from CSS variables. Change the theme and every figure follows, so
MSNoise figures look alike, and look like MSNoise.

.. contents::
   :local:
   :depth: 1

Switching themes
----------------

**Command line.** ``--theme`` goes right after ``msnoise``; the
``MSNOISE_THEME`` environment variable does the same for every command of a
shell. The plot commands use ``msnoise`` when neither is given.

.. code-block:: sh

    msnoise --theme msnoise_dark cc dtt dvv plot stretching-dvv -o ?.png
    msnoise --theme paper cc dtt dvv plot wavelet-dvv -o figure_3.pdf
    export MSNOISE_THEME=msnoise_bright      # every plot of this shell
    msnoise --theme matplotlib cc plot ccftime BE.UCC.00 BE.MEM.00   # Matplotlib's own look

**Python** (scripts, notebooks): :func:`~msnoise.plots.theme.set_theme` for
the session, :func:`~msnoise.plots.theme.use_theme` for one ``with`` block.
Importing :mod:`msnoise.plots` changes nothing by itself: your own Matplotlib
settings stay until you call one of them.

.. code-block:: python

    from msnoise.plots import set_theme, use_theme

    set_theme("msnoise")                 # all the next figures
    with use_theme("msnoise_dark"):      # only the figures made in this block
        fig, ax = plt.subplots()
        ...
    set_theme("matplotlib")              # back to Matplotlib's defaults

A figure keeps the theme it was made in, also when it is saved later: a dark
figure saved after its ``with`` block stays dark.

The themes
----------

.. list-table::
   :header-rows: 1
   :widths: 24 76

   * - name
     - look
   * - ``msnoise`` (default)
     - The colours of the MSNoise diagrams: navy, orange and teal first. Bold
       titles on the left, axis labels at the ends of the axes, thin muted
       axes on two sides, a light grid behind the data, edge-less markers.
   * - ``msnoise_bright``
     - The same with the vivid colours of this documentation: fuchsia, amber,
       sky, green, indigo, red, purple, teal; blue–red diverging maps.
   * - ``msnoise_dark``, ``msnoise_bright_dark``
     - Both on a dark background (slides, dark screens), with the colours
       lightened for it and dark-background colour maps.
   * - ``light``, ``dark``
     - The earlier MSNoise looks: Matplotlib's layout with the MSNoise
       colours.
   * - ``paper``
     - White, small fonts and thin lines for a journal column, saved at
       300 dpi, text kept as text in PDF and SVG (editable in Illustrator or
       Inkscape).
   * - ``matplotlib``
     - Matplotlib's defaults.

The same small figure in the four MSNoise themes:

.. plot::

    import matplotlib.pyplot as plt
    import numpy as np
    from msnoise.plots import use_theme
    from msnoise.plots.theme import subtitle, tok

    t = np.linspace(0, 120, 600)
    for name in ("msnoise", "msnoise_bright", "msnoise_dark", "msnoise_bright_dark"):
        with use_theme(name):
            fig, (a1, a2) = plt.subplots(1, 2, figsize=(9, 2.6), layout="constrained",
                                         width_ratios=[1.6, 1])
            for k in range(4):
                a1.plot(t, 0.08 * np.sin(t / (8 + 4 * k)) - 0.03 * k, label=f"pair {k + 1}")
            a1.axhline(0, color=tok("muted"), lw=0.8)
            a1.set(xlabel="days", ylabel="dv/v (%)")
            a1.legend(ncols=2, loc="lower left")
            subtitle(a1, "four pairs, synthetic", title=name)
            z = np.sin(t[None, ::6] / 15) * np.linspace(1, 0.2, 30)[:, None]
            m = a2.pcolormesh(t[::6], np.linspace(0.5, 4, 30), z, cmap=tok("div"),
                              vmin=-1, vmax=1)
            fig.colorbar(m, ax=a2, label="dv/v")
            a2.set(xlabel="days", ylabel="Hz")
            subtitle(a2, "diverging map around 0", title="per frequency")

Colours
-------

Each MSNoise theme has a cycle of eight colours for series (``"C0"`` …
``"C7"`` in Matplotlib). The cycles were checked with a colour-vision
validator against their own background: OKLCH lightness inside the band
that reads on that background (0.43–0.78 on white, 0.48–0.70 on dark),
chroma ≥ 0.10 (no colour reads as grey), contrast ≥ 3:1, and a colour
difference ΔE (OKLab ×100) between neighbours in the cycle of at least 12
(``msnoise``), 14 (``msnoise_bright``), 8.7 (``msnoise_dark``) and 13
(``msnoise_bright_dark``) for protan, deutan and tritan readers (target ≥ 8).
Red and green are never neighbours.

.. plot::

    import matplotlib.pyplot as plt
    from msnoise.plots.theme import (_CYCLE_BRIGHT, _CYCLE_BRIGHT_DARK, _CYCLE_MSNOISE,
                                     _CYCLE_MSNOISE_DARK, _SURF_DARK, _SURF_LIGHT)

    rows = [("msnoise", _CYCLE_MSNOISE, _SURF_LIGHT),
            ("msnoise_bright", _CYCLE_BRIGHT, _SURF_LIGHT),
            ("msnoise_dark", _CYCLE_MSNOISE_DARK, _SURF_DARK),
            ("msnoise_bright_dark", _CYCLE_BRIGHT_DARK, _SURF_DARK)]
    fig, ax = plt.subplots(figsize=(9, 2.8))
    for i, (name, cycle, surf) in enumerate(rows):
        y = len(rows) - 1 - i
        ax.add_patch(plt.Rectangle((-0.1, y - 0.45), 8.2, 0.9, color=surf[0]))
        for k, c in enumerate(cycle):
            ax.add_patch(plt.Rectangle((k + 0.05, y - 0.22), 0.9, 0.6, color=c))
            ax.text(k + 0.5, y - 0.27, c.lower(), ha="center", va="top", fontsize=6,
                    color=surf[2])
        ax.text(-0.25, y, name, ha="right", va="center", fontsize=9)
    ax.set_xlim(-2.6, 8.2)
    ax.set_ylim(-0.6, len(rows) - 0.4)
    ax.axis("off")

Colour maps
-----------

The MSNoise colour maps are computed in OKLab, a colour space where equal
distances look like equal differences, following :footcite:t:`Kovesi2015`
and :footcite:t:`Crameri2020`:

* **lightness changes evenly along the map**, so equal steps of the data look
  like equal steps of colour, with no false edges and no flat zones;
* a **diverging map** (dv/v, a change around 0) has two arms of the same
  lightness and chroma at the same distance from a neutral grey centre: a
  positive and a negative value of the same size stand out the same;
* the two hues stay apart for colour-blind readers: blue against orange
  (``msnoise_div``), against red (``msnoise_rdbu``, the convention of many
  papers) or sky against fuchsia (``msnoise_bright_div``), never red against
  green.

.. list-table::
   :header-rows: 1
   :widths: 30 70

   * - map
     - use
   * - ``msnoise``, ``msnoise_dark``
     - magnitudes (PSD, coherence, amplitude): pale to navy on white, dark to
       pale on dark backgrounds
   * - ``msnoise_div``, ``msnoise_div_dark``
     - values around 0, blue / orange (``msnoise`` themes)
   * - ``msnoise_rdbu``, ``msnoise_rdbu_dark``
     - values around 0, blue / red (not a theme default: ``cmap="msnoise_rdbu"``)
   * - ``msnoise_bright_div``, ``msnoise_bright_div_dark``
     - values around 0, sky / fuchsia, the colours of the documentation
       (``msnoise_bright`` themes)

All have a reversed version (``_r``). The lower panel shows the OKLab
lightness along each map: straight lines on each arm, the two arms
symmetric.

.. plot::

    import matplotlib as mpl
    import matplotlib.pyplot as plt
    import numpy as np
    from msnoise.plots.theme import _register_cmaps

    _register_cmaps()

    def oklab_L(rgb):
        lin = np.where(rgb <= 0.04045, rgb / 12.92, ((rgb + 0.055) / 1.055) ** 2.4)
        m = np.array([[0.4122214708, 0.5363325363, 0.0514459929],
                      [0.2119034982, 0.6806995451, 0.1073969566],
                      [0.0883024619, 0.2817188376, 0.6299787005]])
        lms = np.cbrt(lin @ m.T)
        return lms @ np.array([0.2104542553, 0.7936177850, -0.0040720468])

    names = ["msnoise", "msnoise_div", "msnoise_rdbu", "msnoise_bright_div",
             "msnoise_dark", "msnoise_div_dark", "msnoise_rdbu_dark",
             "msnoise_bright_div_dark"]
    x = np.linspace(0, 1, 256)
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(9, 5.8), height_ratios=[1.6, 1],
                                      layout="constrained")
    for i, n in enumerate(names):
        top.imshow(x[None, :], cmap=n, aspect="auto", extent=(0, 1, i, i + 0.8))
        top.text(-0.01, i + 0.4, n, ha="right", va="center", fontsize=8)
        bottom.plot(x, oklab_L(mpl.colormaps[n](x)[:, :3]), label=n)
    top.set_xlim(0, 1)
    top.set_ylim(len(names), -0.2)
    top.axis("off")
    bottom.set(xlabel="position along the map", ylabel="OKLab lightness", ylim=(0, 1))
    bottom.legend(ncols=4, fontsize=7, loc="lower center")

Tokens: colours for your own figures
------------------------------------

:func:`~msnoise.plots.theme.tok` returns the value of a token for the current
theme. Use tokens instead of literal colours and your figures follow every
theme, like the MSNoise ones.

.. list-table::
   :header-rows: 1
   :widths: 14 56 15 15

   * - token
     - role
     - ``msnoise``
     - ``msnoise_dark``
   * - ``ink``
     - text, wiggles, the main line
     - ``#1C2733``
     - ``#E5E9F0``
   * - ``muted``
     - secondary lines, zero lines, axes
     - ``#555E6D``
     - ``#9AA5B3``
   * - ``faint``
     - background traces, quantile bands
     - ``#B4BECA``
     - ``#4C5868``
   * - ``rule``
     - grid, separators
     - ``#E6EBF1``
     - ``#26313F``
   * - ``fill``
     - shaded spans (reference period, lag window)
     - ``#E8F0FA``
     - ``#1E2A3A``
   * - ``paper``
     - background
     - ``#FFFFFF``
     - ``#131A22``
   * - ``alert``
     - flagged or downweighted values, breaks, thresholds
     - ``#C2185B``
     - ``#F06292``
   * - ``day``, ``night``
     - shading of daytime and night-time hours
     - pale amber, pale blue
     - dim amber, dim blue
   * - ``seq``, ``div``, ``cyclic``
     - colour maps: magnitude, around 0, angles and hours
     - ``msnoise``, ``msnoise_div``, ``twilight``
     - ``msnoise_dark``, ``msnoise_div_dark``, ``twilight_shifted``

.. code-block:: python

    from msnoise.plots.theme import reversed_cmap, subtitle, tok

    ax.plot(t, dvv, color="C0")                       # a series: the cycle
    ax.axhline(0, color=tok("muted"), lw=0.8)
    ax.axvspan(ref_start, ref_end, color=tok("fill"))
    ax.plot(t[bad], dvv[bad], ".", color=tok("alert"))
    ax.pcolormesh(t, f, z, cmap=tok("div"))           # reversed: reversed_cmap(tok("div"))
    subtitle(ax, "10-day stacks, ZZ", title="dv/v")   # bold title, muted line under it

.. footbibliography::
