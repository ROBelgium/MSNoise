r""".. _step_dvv:

dv/v aggregate: one curve from all pairs
========================================

Combines the per-pair :term:`dv/v` of one method (``mwcs_dtt``, ``stretching``,
``wavelet_dtt`` or ``spectro``) into network statistics at each time: mean, standard
deviation, weighted and trimmed means, percentiles, number of pairs. Last step
of each dv/v chain; one worker serves the four methods.

Run
---

.. code-block:: sh

    msnoise cc dtt dvv compute-mwcs-dtt-dvv      # after MWCS dt/t
    msnoise cc dtt dvv compute-stretching-dvv    # after stretching
    msnoise cc dtt dvv compute-wavelet-dtt-dvv   # after wavelet dt/t

Parameters
----------

The categories have the same parameters; the wavelet one adds the
frequency band.

.. msnoise-params:: mwcs_dtt_dvv

Wavelet only:

.. msnoise-params:: wavelet_dtt_dvv
   :only: dvv_freqmin, dvv_freqmax, dvv_freq_agg

**Rerun after a change of these parameters:** ``msnoise reset mwcs_dtt_dvv -a -d`` (``stretching_dvv``, ``wavelet_dtt_dvv``, ``spectro_dvv`` for the other methods), then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

Outputs
-------

One NetCDF per moving stack, pair type and component::

    <output_folder>/<lineage>/<dvv_step>/_output/<mov_stack>/dvv_<pair_type>_<comp>.nc

``pair_type`` is ``CC`` (inter-station), ``SC`` (single station, cross
components), ``AC`` (autocorrelation) or ``ALL``; ``comp`` is e.g. ``ZZ`` or
``ALL`` (see the split parameters). Variables along ``times``: ``mean``,
``mean_err``, ``std``, ``median``, ``n_pairs``, and if enabled
``weighted_mean``, ``weighted_mean_err``, ``weighted_std``,
``trimmed_mean``, ``trimmed_std``, percentiles. Units: percent if
:confval:`mwcs_dtt_dvv.dvv_output_percent` is ``Y``. The attribute
``dvv_reference`` says how the reference was handled (fixed, rolling
reconstructed or not). The per-pair series that entered the aggregate are kept
next to it (:meth:`~msnoise.results.MSNoiseResult.get_dvv_pairs`).

Wavelet, band of two octaves or more: the per-pair file also holds the dv/v of
each octave of the band (``dvv_oct``, ``err_oct``, dim ``fband`` = centre
frequency, edges ``fband_min``/``fband_max``; 1/ERR² mean within the
octave, reconstructed like ``dvv``), and per octave, from the series as
measured (before reconstruction): ``oct_gain``, the amplitude of its dv/v
variation over that of the other octaves (1: the same at all frequencies;
2 octaves: ``g_lo = 1/g_hi``), ``oct_gain_lnerr`` (error of ln g, block
bootstrap), ``oct_coherence`` (1: a scaled copy) and ``oct_common_signal``.
The (co)variances are taken at a lag of one moving-stack window, where the
stacks share no day: the noise drops out without using the errors.
Without a common signal (covariance with the other octaves below 3σ,
e.g. late coda, noise only) the gain is NaN: no common signal, not
frequency dependence. The network gains (1/σ² mean of ln g over the
pairs) are attributes of the aggregate (``oct_gain``,
``oct_frequency_dependent``); a gain beyond 3σ and beyond 1.25 (or below
1/1.25) is logged as a warning.

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_dvv(pair_type="CC", components="ZZ", mov_stack=("1D", "1D"))
    dp = r.get_dvv_pairs("CC", "ZZ", ("1D", "1D"))   # per pair: dvv, err
    dp["dvv_oct"].mean("pair").plot.line(x="times")   # wavelet: per octave

Check
-----

- ``msnoise cc dtt dvv plot mwcs-dvv`` (or ``stretching-dvv``,
  ``wavelet-dvv``): dv/v against time with its spread
  (:mod:`msnoise.plots.mwcs_dtt_dvv`).
- Benchmark: :doc:`/notebooks/nb_unit_08_dvv_methods` (three methods on one
  synthetic change), :doc:`/notebooks/nb_unit_09_rolling_reference`.

.. figure:: /.static/benchmarks/unit_99_end_to_end.png
   :width: 100%
   :alt: Four panels of network dv/v from MWCS, stretching and WCT against the
         expected curve: fixed (top) and rolling (bottom) reference, 1-day
         (left) and 5-day (right) stacks.

   What the benchmark shows (Benchmark 99): network dv/v computed from a raw
   synthetic archive (3 stations, 20 days, a drop of 0.3 % recovering over 4
   days), with a fixed (top) and a rolling ``-10``, ``-6`` reference (bottom),
   for 1-day and 5-day stacks. With the fixed reference and 5-day stacks the
   slopes are 0.871 (MWCS), 0.985 (stretching) and 1.048 (WCT). With the
   rolling reference the first 6 days have no measurement.

How it works
------------

.. msnoise-flow:: msnoise.s07_compute_dvv.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:ref:`flow_charts`).

**Per-pair values.** MWCS: ``-m`` or ``-m0`` per pair type
(:confval:`mwcs_dtt_dvv.dvv_cc_value` …); stretching: ``Delta − 1``; wavelet:
weighted median (default), weighted mean, median, mean or octave mean
(:confval:`wavelet_dtt_dvv.dvv_freq_agg`) of the dv/v between
:confval:`wavelet_dtt_dvv.dvv_freqmin` and
:confval:`wavelet_dtt_dvv.dvv_freqmax` (empty by default: the band of the
WCT dt/t step). Values with quality below
:confval:`mwcs_dtt_dvv.dvv_quality_min` (coherence or correlation coefficient)
are left out.

**Errors.** :math:`\sigma_i` is, per method: the standard error of the
dt/t fit (MWCS, ``em``/``em0``, :mod:`msnoise.s06_compute_mwcs_dtt`); the
standard error of the stretch (stretching ``Error``,
:mod:`msnoise.s10_stretching`); the per-frequency WCT error corrected for
correlated samples, over :math:`\sqrt{N_f}` independent frequencies
(:mod:`msnoise.s09_compute_wct_dtt`). All three are standard deviations of
dv/v calibrated on synthetic Monte Carlo tests (reported / actual scatter
0.8–1.4), so weights and error bars are comparable within a method.

**Statistics.** At each time, over the :math:`n` pairs with a value
:math:`x_i` (dv/v) and an error :math:`\sigma_i`:

- ``mean``, ``std`` (sample, :math:`n-1`), ``median``, percentiles
  ``qNN`` (:confval:`mwcs_dtt_dvv.dvv_percentiles`), ``n_pairs`` (series:
  with components pooled, each component of a pair counts);
- ``mean_err`` = ``std`` / :math:`\sqrt{n}`, the error of the mean;
- ``weighted_mean`` and ``weighted_std``, inverse-variance weights:

  .. math::

      \bar{x}_w = \frac{\sum_i w_i x_i}{\sum_i w_i}, \qquad
      s_w = \sqrt{\frac{\sum_i w_i (x_i - \bar{x}_w)^2}{\sum_i w_i}}, \qquad
      w_i = \frac{1}{\sigma_i^2}.

  :math:`s_w` is the weighted spread of the pairs, not an error.
  ``weighted_mean_err`` is the error of :math:`\bar{x}_w`,
  :math:`(\sum_i w_i)^{-1/2}` multiplied by the Birge ratio
  :math:`\max(1, \sqrt{\chi^2/(n-1)})` when the pairs scatter more than
  their errors say.

  When pairs differ in reality, the pair with the smallest error decides
  almost alone and this error is still too small: 0.5–0.7 of the scatter
  with 6–15 pairs. :confval:`mwcs_dtt_dvv.dvv_weights` = ``random`` uses
  :math:`w_i = 1/(\sigma_i^2 + \tau^2)`, :math:`\tau^2` the variance of the
  pairs beyond their errors at that time (random effects,
  :footcite:t:`DerSimonianLaird1986`): the mean scatters up to 2 times less
  and its error is 0.96–1.2 of the scatter. When the errors explain the
  scatter, ``error`` (default) is slightly better.

  Both errors of the mean assume independent pairs. Pairs that share a
  station share its noise, clock and instrument, and the components of one
  pair share everything: the true error is larger. Read them as lower
  bounds.
- ``trimmed_mean`` and ``trimmed_std``: mean and standard deviation of the
  pairs with :math:`|x_i - \tilde{x}| \le k\,\hat\sigma`, :math:`k` =
  :confval:`mwcs_dtt_dvv.dvv_trim_limit`, :math:`\tilde{x}` the median and

  .. math::

      \hat\sigma = b_n \cdot 1.4826 \cdot \operatorname{median}_i |x_i - \tilde{x}|,

  the median absolute deviation scaled to a standard deviation for Gaussian
  data (:footcite:t:`RousseeuwCroux1993`), :math:`b_n` its small-sample
  correction (:footcite:t:`CrouxRousseeuw1992`). With fewer than 5 pairs
  nothing is rejected. A mean ± k·std clip could never reject a pair in a
  small network (:math:`n \le k^2 + 1`); the median-based one can.

**Grouping.** Pairs are split by type with
:confval:`mwcs_dtt_dvv.dvv_split_pair_type` and by component with
:confval:`mwcs_dtt_dvv.dvv_split_components`; ``N`` pools them in ``ALL``.
Pooled components are the Z/E/N ones only: rotated components (R/T) are
combinations of the same data.

**Stations that start later.** The dv/v of a pair is zero on average over the
stacks of its reference. A station installed after a change has its zero
after it, which makes a false step in the network mean on the day it starts
(+0.044 % for a change of −0.2 %, 3 of 6 pairs late). With
:confval:`mwcs_dtt_dvv.dvv_align_pairs` (default) the pairs with less than
90 % of the values of the best covered pair, in the reference period, are
shifted by their median difference with the other pairs over the times they
share. The shift is in the per-pair file (``zero_shift``) and in the log;
pairs with fewer than 10 common times keep their zero, with a warning. The
error of the shift is not in the errors, and pairs that each miss a different
part of the period, all by the same amount, are not shifted.

**Rolling reference.** With :confval:`refstack.ref_begin` < 0 each per-pair
value is a change relative to the mean of previous stacks, not dv/v(t): a
constant is invisible and a step shows as a pulse. With
:confval:`mwcs_dtt_dvv.dvv_reconstruct` ``Y`` (default) each pair's series is
first inverted into a dv/v series (what a fixed reference would give, up to a
constant fixed by :confval:`mwcs_dtt_dvv.dvv_reconstruct_anchor`), then
aggregated; ``deconvolve`` also removes the moving-stack smoothing. The
relative series is kept as ``dvv_relative`` in the per-pair file. Without an
anchor period, all pairs are anchored on the period they all measured, so
the network mean does not add a different constant per pair; a pair without
data there is anchored on its own series (warning). See
:ref:`rolling_reference`.

.. footbibliography::
"""
from .core import log as _log
import warnings

from .core.db import connect, get_logger
from .core.stations import get_station_pairs
from .core.workflow import (resilient_worker, massive_update_job, claimed_batches)
from .core.io import NoDvvData, aggregate_dvv_pairs, xr_save_dvv_agg, xr_save_dvv_pairs
from .core.rotation import components_with_rotated

# Maps DVV step category → parent DTT step category
PARENT_CATEGORY = {
    "mwcs_dtt_dvv":   "mwcs_dtt",
    "stretching_dvv": "stretching",
    "wavelet_dtt_dvv":    "wavelet_dtt",
    "spectro_dvv":    "spectro",
}


@resilient_worker
def main(step_category: str = "mwcs_dtt_dvv", loglevel: str = "INFO"):
    """Aggregate per-pair dv/v into network-level statistics.

    :param step_category: One of ``"mwcs_dtt_dvv"``, ``"stretching_dvv"``,
        ``"wavelet_dtt_dvv"``.
    :param loglevel: Logging level string.
    """
    if step_category not in PARENT_CATEGORY:
        raise ValueError(
            f"Unknown DVV step category {step_category!r}. "
            f"Expected one of: {list(PARENT_CATEGORY)}"
        )
    parent_category = PARENT_CATEGORY[step_category]

    logger = get_logger(f"msnoise.{step_category}", loglevel, with_pid=True)
    _log.start(logger, step_category)

    db = connect()

    # flow: ? next job To do (one per moving stack set)
    for batch in claimed_batches(db, step_category,
                                 group_by="pair_lineage", loglevel=loglevel):
        # flow: Claim the job
        jobs        = batch["jobs"]
        failed      = False   # a dv/v file could not be written: mark Failed
        params      = batch["params"]
        step        = batch["step"]
        lineage_str = batch["lineage_str"]

        # dvv_lineage = lineage up to but not including the dvv step itself.
        # The parent DTT step is the last entry in that list.
        dvv_lineage   = batch["lineage_names_upstream"]
        root          = params.global_.output_folder
        dvv_step_name = step.step_name

        if not dvv_lineage:
            logger.error(f"Empty lineage for {step_category} job — skipping")
            massive_update_job(db, jobs, "F")
            continue

        # Parent step name is the last element of the upstream lineage
        parent_step_name = dvv_lineage[-1]
        # Parent lineage for reading DTT files = dvv_lineage (same path)
        parent_lineage = dvv_lineage

        logger.debug(f"New DVV Job: lineage={lineage_str}")

        # Build (sta1, sta2) pairs as NET.STA.LOC strings,
        # enumerating all configured location code combinations.
        include_single_station = (
            len(params.cc.components_to_compute_single_station) >= 1
            and (params.filter.SC or params.filter.AC)
        )
        all_pairs = []
        # flow: List the station pairs and components
        for s1, s2 in get_station_pairs(db, include_single_station=include_single_station):
            for loc1 in (s1.locs() or ["00"]):
                for loc2 in (s2.locs() or ["00"]):
                    all_pairs.append((
                        f"{s1.net}.{s1.sta}.{loc1}",
                        f"{s2.net}.{s2.sta}.{loc2}",
                    ))

        # Only include components that were actually computed per filter flags
        cc_comps = components_with_rotated(params, params.cc.components_to_compute)                    if params.filter.CC else []
        ss_comps = components_with_rotated(params, params.cc.components_to_compute_single_station)                    if (params.filter.SC or params.filter.AC) else []
        all_components = list(dict.fromkeys(cc_comps + ss_comps))

        split_pair_type  = params.category_layer.dvv_split_pair_type
        split_components = params.category_layer.dvv_split_components

        # split=Y → one file per individual type/component
        # split=N → one combined ALL file
        # flow: Group by pair type (dvv_split_pair_type) and component (dvv_split_components)
        if split_pair_type:
            pair_types = []
            if params.filter.CC:
                pair_types.append("CC")
            if params.filter.SC:
                pair_types.append("SC")
            if params.filter.AC:
                pair_types.append("AC")
            if not pair_types:
                pair_types = ["ALL"]  # safety: if all disabled, aggregate everything
        else:
            pair_types = ["ALL"]
        comp_groups = list(all_components) if split_components else ["ALL"]

        mov_stacks = params.stack.mov_stack

        # flow: ? each moving stack, pair type, component group
        for mov_stack in mov_stacks:
            for pt in pair_types:
                for comp in comp_groups:
                    try:
                        # time steps with no (or one) pair give NaN statistics:
                        # expected, not worth a RuntimeWarning per step
                        with warnings.catch_warnings():
                            warnings.simplefilter("ignore", RuntimeWarning)
                            # flow: > msnoise.core.io.aggregate_dvv_pairs
                            ds_out, ds_pairs = aggregate_dvv_pairs(
                                root=root,
                                parent_lineage=parent_lineage,
                                parent_step_name=parent_step_name,
                                parent_category=parent_category,
                                mov_stack=mov_stack,
                                component=comp,
                                pair_type=pt,
                                pairs=all_pairs,
                                components=all_components,
                                params=params,
                            )
                    except NoDvvData:
                        logger.debug(
                            f"No data for mov_stack={mov_stack} "
                            f"comp={comp} pair_type={pt} — skipping"
                        )
                        continue

                    try:
                        # flow: Write the statistics and the per-pair series
                        xr_save_dvv_agg(
                            root, dvv_lineage, dvv_step_name,
                            mov_stack, pt, comp, ds_out,
                        )
                        xr_save_dvv_pairs(
                            root, dvv_lineage, dvv_step_name,
                            mov_stack, pt, comp, ds_pairs,
                        )
                        npair = ds_pairs.sizes['pair']
                        logger.info(
                            f"dv/v written: {pt} {comp} {mov_stack[0]}/{mov_stack[1]}, "
                            f"{ds_out.sizes['times']} times, {npair} "
                            f"pair{'s' if npair != 1 else ''}"
                        )
                    except Exception as e:  # noqa: BLE001 (logged)
                        logger.error(
                            f"Failed saving dvv_{pt}_{comp} "
                            f"mov_stack={mov_stack}: {e}"
                        )
                        failed = True

        # flow: Mark Done (Failed if a file could not be written)
        if failed:
            massive_update_job(db, jobs, "F")
            continue
        massive_update_job(db, jobs, "D")

    _log.end(logger, step_category)


if __name__ == "__main__":
    main()
