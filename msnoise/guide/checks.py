# Documentation module: the text below is the page "Project checks" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _project_checks:

Project checks
==============

.. currentmodule:: msnoise.core.checks

Parameters can be valid one by one and wrong together: a filter band above the
Nyquist frequency, a coda window longer than ``maxlag``, a rolling reference
without reconstruction… :func:`check_project` walks the workflow graph, builds
the parameters of every lineage and runs the rules below. It is used by
``msnoise config check``, by ``msnoise utils run-workflow`` before running, and
by the web interface (live, while you edit).

.. code-block:: sh

    msnoise config check            # errors and warnings; exit code 1 on errors
    msnoise config check --all      # also the remarks (info)
    msnoise config check --json     # for scripts

Levels: ``error`` — the run would fail or give wrong results; ``warning`` —
probably not what you want; ``info`` — a remark. Each issue has a stable
``code`` (below), the steps and parameters involved, and a fix.

Background
----------

``cc.normalisation_band``, ``cc.normalisation_single``
    One-bit, RAMN and clipping act on the time series: the strongest band of
    the record (usually the secondary microseism, 0.1–0.3 Hz) sets them.
    Applied to the pre-processed trace (``time_norm_before_whiten``), they
    lower the signal-to-noise ratio of a filter band above it, and copy the
    strong band into it as odd harmonics (3f₀, 5f₀, …) that keep its lags
    (arcsine law, Van Vleck & Middleton 1966). Whitening, filtering and
    stacking afterwards are linear and cannot remove them. On Ridgecrest,
    0.5–2 Hz: the daily CCFs with one-bit before the band-pass correlate 0.5
    with the classical ones, 0.92 with one-bit after it. Same-station pairs
    are the worst case: the microseism correlation is close to 1 at short
    lags; at JRC2 (lags 5–10 s) the harmonics are 4–5 times the true
    autocorrelation, and autocorrelations are never whitened.

``cc.pcc_band``
    PCC keeps the phase of the band-passed trace only. Without whitening, in
    a band holding the microseism and frequencies well above it, the
    microseism sets the phase almost everywhere: the effect of one-bit, with
    weaker harmonics.

Catalogue
---------

Generated from the code of :mod:`msnoise.core.checks`; ``…`` stands for values filled in
at run time.

.. msnoise-checks::
'''
