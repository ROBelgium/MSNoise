# Documentation module: the text below is the page "Plots" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _plotting:

Plots
=====

MSNoise has one plot command per kind of output, from the data availability
to the dv/v curves. Each command reads the results of one lineage, draws them
with Matplotlib and shows the figure or saves it. This page lists the
commands and the options they share. The page of each plot, linked in the
table, shows an example and all its options. The examples come from one
project: Ridgecrest 2019 (5 CI stations, 0.5–2 Hz, June to October 2019,
1-day and 5-day stacks, reference in October).

The plot commands
-----------------

.. list-table::
   :header-rows: 1
   :widths: 40 40 20

   * - Command
     - What it shows
     - Page
   * - ``msnoise plot data-availability``
     - The days with data, per station and channel.
     - :doc:`workflow_000/003b_plot_data_availability`
   * - ``msnoise plot station-map``
     - The stations on a map (PyGMT) and an HTML map.
     - :doc:`workflow_000/002b_plot_station_map`
   * - ``msnoise cc plot ccftime STA1 STA2``
     - The moving stacks of one pair against time, as wiggles.
     - :doc:`workflow_ccf/005b_plot_ccftime`
   * - ``msnoise cc plot interferogram STA1 STA2``
     - The same stacks as an image (date against lag).
     - :doc:`workflow_ccf/005b_plot_ccftime`
   * - ``msnoise cc plot spectime STA1 STA2``
     - The spectrum of the stacks against time.
     - :doc:`workflow_ccf/005b_plot_ccftime`
   * - ``msnoise cc plot distance``
     - The REF of every pair against the distance between the stations.
     - :doc:`workflow_ccf/006b_plot_distance`
   * - ``msnoise cc dtt plot mwcs STA1 STA2``
     - The MWCS delays and coherence of one pair (lag against time).
     - :doc:`workflow_dvv/007b_plot_mwcs`
   * - ``msnoise cc dtt plot mwcs-dtt-day STA1 STA2 DAY``
     - The delays against lag on one day, with the fitted dt/t line.
     - :doc:`workflow_dvv/008b_plot_mwcs_dtt_timing`
   * - ``msnoise cc dtt plot mwcs-dtt-timing``
     - The network mean dt/t against time, with some pairs highlighted.
     - :doc:`workflow_dvv/008b_plot_mwcs_dtt_timing`
   * - ``msnoise cc dtt dvv plot mwcs-dvv``
     - The network dv/v from MWCS.
     - :doc:`workflow_dvv/009b_plot_dvv`
   * - ``msnoise cc dtt dvv plot stretching-dvv``
     - The network dv/v from stretching.
     - :doc:`workflow_dvv/011b_plot_stretching`
   * - ``msnoise cc dtt dvv plot wavelet-dvv``
     - The network dv/v from the wavelet method, or dv/v against frequency
       and time per pair (``-v heatmap``).
     - :doc:`workflow_dvv/010c_plot_wct`
   * - ``msnoise stats plot-psd SEED_ID``
     - The PSD percentiles of one channel against the noise models, and its
       spectrogram.
     - :doc:`workflow_psd/010_plot_psd`
   * - ``msnoise stats plot-psd-rms``
     - The noise level in frequency bands: time series, clock plots, hour
       maps, grid maps, daily plots.
     - :doc:`workflow_psd/010b_plot_psd_rms`
   * - ``msnoise stats plot-amplitude SEED_ID``
     - Envelopes (RSAM per band), noise classes per window and their daily
       fractions.
     - :doc:`workflow_psd/020b_plot_amplitude`
   * - ``msnoise stats plot-sara SEED_A SEED_B --band 5-15``
     - The amplitude ratio of one band at two channels (SARA).
     - :doc:`workflow_psd/020b_plot_amplitude`

Stations are written ``NET.STA.LOC`` (e.g. ``BE.UCC.00``), a pair
``NET.STA.LOC:NET.STA.LOC`` and a channel ``NET.STA.LOC.CHAN``
(e.g. ``BE.UCC..HHZ``). ``DAY`` is ``YYYY-MM-DD``.

Saving or showing a figure
--------------------------

By default the figure opens in a window. ``-o FILE`` saves it; the format
follows the extension (any Matplotlib format: ``png``, ``pdf``, ``svg``…).
A name that starts with ``?`` is completed by MSNoise: ``-o ?.png`` gives a
name built from the plot, the lineage, the pair, the components and the
moving stack. The data availability and the station map use the date and
time instead.

.. code-block:: sh

    msnoise cc dtt dvv plot mwcs-dvv -o ?.png       # automatic name, PNG
    msnoise cc dtt dvv plot mwcs-dvv -o ?.pdf       # automatic name, PDF
    msnoise cc dtt dvv plot mwcs-dvv -o mydvv.jpg   # explicit name

To save without opening a window (on a server or in a script), add
``--no-show``. For ``stats plot-psd-rms``, ``-o`` is a base
name: the plot type is added to it, one file per type.

Choosing what to plot
---------------------

A plot reads one lineage. The options give the config set number of each
step in it; all default to 1, so a project with one branch needs none:

.. list-table::
   :header-rows: 1
   :widths: 20 80

   * - Option
     - Config set of
   * - ``-p``
     - preprocess
   * - ``-cc``
     - cc
   * - ``-f``
     - filter
   * - ``-m``, ``-mi``
     - stack, and the moving stack within it (1-based index in
       :confval:`stack.mov_stack`)
   * - ``-rs``
     - refstack
   * - ``-w``
     - MWCS (``-w`` is the WCT set for ``wavelet-dvv``)
   * - ``-d``, ``-wi``
     - the dt/t step (MWCS or WCT)
   * - ``-S``
     - stretching (in ``stretching-dvv``)
   * - ``-D``
     - the dv/v aggregate step

In ``mwcs-dtt-timing``, ``stretching-dvv`` and ``wavelet-dvv``, ``-m`` is
the moving stack instead (1-based index, 0 for all). Other shared options:

- ``-c``: the components, ``ZZ`` by default (``ZE``, ``RR``, …).
- ``-P``: the pair type of the dv/v plots, ``CC`` (default), ``SC`` or
  ``AC``.
- ``-r fmin:fmax``: band-pass the CCFs before plotting, e.g. ``-r 4:8``
  (``ccftime``, ``interferogram``, ``spectime``, ``distance``).

``msnoise <command> --help`` lists all the options of a command, and so does
:ref:`cli_cc`, :ref:`cli_cc_dtt`, :ref:`cli_plot` and :ref:`cli_stats`.

Examples
--------

.. code-block:: sh

    # CCFs of one pair, second filter, second moving stack, saved as PNG
    msnoise cc plot ccftime BE.UCC.00 BE.MEM.00 -f 2 -mi 2 -o ?.png

    # same pair as an image, band-passed between 1 and 2 Hz
    msnoise cc plot interferogram BE.UCC.00 BE.MEM.00 -r 1:2

    # REFs against distance, only the pairs with BE.UCC
    msnoise cc plot distance --virtual-source BE.UCC

    # dt/t fit of one pair on one day
    msnoise cc dtt plot mwcs-dtt-day BE.UCC.00 BE.MEM.00 2023-06-15

    # dv/v from the wavelet method, per frequency band of one pair
    msnoise cc dtt dvv plot wavelet-dvv -v heatmap

    # noise level per hour of the day, local time
    msnoise stats plot-psd-rms BE.UCC..HHZ -t clockplot -z Europe/Brussels

The CCF plots also take ``xlim=`` or ``ylim=`` as a last argument to set an
axis range, e.g. ``msnoise cc plot ccftime BE.UCC.00 BE.MEM.00 xlim=[-50,50]``
(``xlim``: ``ccftime``, ``spectime``, ``distance``; ``ylim``:
``interferogram``).

Themes: light, dark, paper
--------------------------

``--theme`` sets the look of every plot of a command; it goes right after
``msnoise``. ``MSNOISE_THEME`` in the environment does the same for every
command.

.. code-block:: sh

    msnoise --theme dark cc dvv plot dvv -o ?.png
    msnoise --theme paper cc dvv plot dvv -o figure_3.pdf
    export MSNOISE_THEME=dark          # every plot of this shell

* ``msnoise``: the look of the MSNoise diagrams: navy, orange and teal
  first (8 colours checked for colour-blind readers), bold titles on the
  left, axis labels at the ends of the axes, thin muted axes, no box, a light
  grid behind the data; colour maps ``msnoise`` (sequential) and
  ``msnoise_div`` (diverging, for dv/v around 0).
  :func:`~msnoise.plots.theme.subtitle` adds the muted line under a title.
* ``msnoise_bright``: the same with the vivid colours of this documentation
  (fuchsia, amber, sky, green, indigo, red, purple, teal).
* ``msnoise_dark``, ``msnoise_bright_dark``: both on a dark background, colours
  lightened for it (and checked again), colour maps ``msnoise_dark`` and
  ``msnoise_div_dark``.
* ``light``: white background, the MSNoise colours.
* ``dark``: dark background, light text and lighter colours, for dark screens
  and slides.
* ``paper``: white, small fonts and thin lines for a journal column, saved at
  300 dpi, text kept as text in PDF/SVG (editable in Illustrator or Inkscape).
* ``matplotlib``: Matplotlib's defaults (what you get without ``--theme``).

From Python, :func:`~msnoise.plots.theme.set_theme` sets a theme for the session and
:func:`~msnoise.plots.theme.use_theme` for one ``with`` block:

.. code-block:: python

    from msnoise.plots import set_theme, use_theme
    set_theme("dark")                  # all the next figures
    with use_theme("paper"):           # only this one
        ...

The same figure in six themes:

.. plot::

    import matplotlib.pyplot as plt
    import numpy as np
    from msnoise.plots import use_theme
    from msnoise.plots.theme import ink
    t = np.linspace(0, 60, 600)
    figs = []
    for name in ("msnoise", "msnoise_bright", "msnoise_dark", "msnoise_bright_dark",
                 "dark", "paper"):
        with use_theme(name):
            fig, ax = plt.subplots(figsize=(3.2, 2.2))
            for k in range(4):
                ax.plot(t, 0.08 * np.sin(t / (6 + 3 * k)) + 0.02 * k, label=f"{k + 1} d")
            ax.axhline(0, c=ink(), lw=0.6)
            ax.set_title(name)
            ax.set_xlabel("days")
            ax.set_ylabel("dv/v (%)")
            ax.legend(ncols=2)
            fig.tight_layout()

The plots draw their black or white details (zero lines, wiggles, marker
edges) with :func:`msnoise.plots.theme.ink` and
:func:`msnoise.plots.theme.paper`, which follow the theme: use them in your
own figures so they read in all of them.

From Python
-----------

Each command calls the ``main`` function of a module of
``msnoise.plots`` (e.g. ``msnoise.plots.ccftime.main``), with the
same arguments. To build your own figure, read the results with
:class:`~msnoise.results.MSNoiseResult` (:ref:`msnoise_result`): it returns
xarray objects, which you plot as you like.
'''
