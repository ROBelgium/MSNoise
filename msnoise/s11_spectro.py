r""".. _step_spectro:

Spectroscopy: df/f from the spectral fluctuations
=================================================

Finds, for each moving stack, the relative frequency shift df/f of the
fluctuations of its amplitude spectrum against the reference: ambient noise
spectroscopy (:footcite:t:`SensSchoenfelder2026`). A uniform velocity change
moves the spectral fluctuations made by scattering by df/f = dv/v. No lag
window: the whole CCF (or ±:confval:`spectro.spectro_maxlag`) gives the
spectrum.

What it is
----------

A record of a scattering medium contains many echoes. In the frequency
domain, echoes arriving with delays around :math:`\tau` make the amplitude
spectrum oscillate, with peaks every :math:`1/\tau` Hz: the longer the coda,
the finer the wiggles. These wiggles belong to the medium, not to the source:
moving or changing the source changes which echoes are strong, but not where
the wiggles sit. When the velocity increases by dv/v, all delays shrink by
dv/v and every wiggle moves up in frequency by df/f = dv/v
(:footcite:t:`SensSchoenfelder2026`, eqs 1, 10–11). It is the stretching
method, done on the spectrum instead of the coda.

The source spectrum is smooth (it varies over hertz, the medium over
fractions of a hertz). A high-pass filter **along the frequency axis** keeps
the fast wiggles and removes the source shape. The paper describes it as
oscillations per hertz (1–5 Hz⁻¹ at Kilauea, 1–12 Hz⁻¹ at Atacama and
Nepal); MSNoise calls this axis *quefrency*, in seconds (the term of
cepstral analysis): a fluctuation with quefrency :math:`q` comes from echoes
at about :math:`q` s.

What the paper claims
---------------------

- Velocity changes can be read **directly from the noise spectra**,
  without computing correlation functions (single records, no
  interferometry; eqs 14–15 relate the stretched spectra of single records
  to the stretched interferometric spectra).
- The estimate is **not biased by changes of the source spectrum**, because
  the fluctuations are normalised by the geometric mean of the smooth parts
  of the current and reference spectra (eqs 12–13).
- The fluctuations are **stable when the source moves**: a new source
  position shifts the echoes in time (and decorrelates time-domain
  signals) but leaves the spacing of the spectral fluctuations, ~ 1/τ,
  unchanged. Monitoring may therefore depend less on the source
  distribution than time-domain correlations.
- Cheaper storage and computation (spectra only), suited to edge computing
  and fibre-optic data.
- Examples: Kilauea (WRM) > 1 % compression in January 2025 between
  eruptions, a ~1 % drop after a M\ :sub:`L` 2.8, a sharp drop and
  recovery within hours after the 2013 M\ :sub:`w` 8.3 Okhotsk earthquake;
  Atacama (PATCX) 0.4 % coseismic drop for a M\ :sub:`w` 6.2 at 150 km;
  Nepal (NEP10) seasonal changes of several percent, as found before with
  correlations.

Limitations stated in the paper
-------------------------------

- **Separation of source and medium** needs a source shorter than the Green's
  function: "narrow-band resonant sources or unstructured, homogeneous
  propagation media impede the clear separation". Tremor with spectral
  lines, or a weakly scattering medium, breaks it.
- **Outside volcanoes** the method meets the same difficulties as
  interferometry: weak scattering and low frequencies need longer averaging,
  hence lower time resolution.
- **Spatially varying changes** are harder; then the source-averaged
  cross-spectrum should be used.
- The fluctuating part is not exactly the amplitude spectrum of the Green's
  function (it can be negative); the paper argues this does not matter for
  measuring changes.
- Open: spatial sensitivity (only discussed by analogy with coda waves),
  temporal resolution, dependence on source location, and an exact
  comparison with time-domain results. The conclusion calls them "initial
  thoughts".
- The paper gives no error estimate and no bias figure.

In MSNoise: differences from the paper
--------------------------------------

- MSNoise applies the method to the amplitude spectrum of the **stacked
  correlations** (autocorrelations and cross-component correlations of one
  station, or cross-correlations), not to the spectra of single noise
  records. For an autocorrelation this is the power spectrum of the record,
  averaged over the stack: the paper's case. For cross-correlations it is
  the extension allowed by its eqs 14–15. It needs the CCF steps, but
  reuses the stacks and the dv/v aggregation.
- The method reads **amplitude spectra**: processing that reshapes them
  matters. Whitening (``cc.whitening`` A or C: inter-station and
  cross-component CCFs) and PCC autocorrelations (the default
  ``cc.cc_type_single_station_AC``) set every window's spectrum to unit
  amplitude, so the stacked amplitude spectrum measures how coherent the
  phases are, not power. Fluctuations may survive, but this case is not
  covered by the paper and not validated here (``msnoise config check``
  says so). Closest to the paper: autocorrelations with ``CC``, no
  whitening, no temporal normalisation.
- The error estimate (below) is ours, adapted from the time-delay case.

Checked here
------------

- **Synthetic media** (point scatterers, noise-free autocorrelations, band
  at the filter corners): with an unchanged source df/f is exact (±2 %).
  With a changed source (spectral tilt f^±1, peak shift −20…+30 %) the
  average over pairs stays within ±5 %, but single pairs scatter by ±35 %
  with q 1–5 s and ±5 % with q 2–15 s (``tests/test_spectro.py``). Plain
  stretching of the whole spectrum is biased by 20–100 % there.
- **Error**: on synthetic finite stacks the reported error is 0.75–1.6 ×
  the actual scatter (depending on the medium) for about 13 independent
  spectral values, 0.95–1.15 × for N ≳ 80. Not validated on overlapping
  moving stacks.
- **History**: before December 2026 the fluctuations of the current and of
  the reference spectrum had different weights (not eqs 12–13): with a
  changed source and a band reaching the filter roll-off, df/f could be NaN
  or −1.2…+2.6 × the truth, with a high Coeff. Recompute older results.
- **Not checked yet**: the error on real stacks (noise correlated along
  frequency, and consecutive moving stacks sharing data).
- **Poás (CRPO, 0.7–3 Hz, 10-day stacks, whitened cross-component
  CCFs)**: df/f follows the timing of the coda dv/v (wavelet method), but
  with a slope of about 2–2.7 (df/f vs dv/v, quefrency bands from 2 to
  15 s). This factor is not explained: whitening, a non-uniform velocity
  change sampled differently by the two methods, or a bias of one of them
  are possible. Compare both before interpreting amplitudes.

Opt-in (``msnoise config create-set spectro`` and ``spectro_dvv``), next to
:mod:`stretching <msnoise.s10_stretching>`; same outputs, so the
:ref:`aggregate step <step_dvv>`, ``get_dvv`` and the dv/v plots work as for
stretching.

Run
---

.. code-block:: sh

    msnoise cc dtt compute-spectro           # msnoise -t 4 ...: 4 workers
    msnoise cc dtt dvv compute-spectro-dvv

Parameters
----------

.. msnoise-params:: spectro

Also used: :confval:`stack.mov_stack`, :confval:`refstack.ref_begin`,
:confval:`refstack.ref_end`, :confval:`cc.maxlag`, :confval:`filter.freqmin`,
:confval:`filter.freqmax`.

**Rerun after a change of these parameters:** ``msnoise reset spectro -a -d``, then ``msnoise utils run-workflow`` (:ref:`reprocess_data`).

Outputs
-------

One NetCDF per pair, component and moving stack::

    <output_folder>/<lineage>/spectro_N/_output/<mov_stack>/<comp>/<sta1>_<sta2>.nc

Variable ``STR`` (as stretching) with dimensions ``(times, keys)``, keys
``Delta`` (1 + df/f), ``Coeff`` (correlation at the best df/f) and ``Error``
(df/f units).

In Python, with ``r`` an :ref:`MSNoiseResult <msnoise_result>`:

.. code-block:: python

    ds = r.get_spectro(pair="BE.UCC.00:BE.UCC.00", components="EN",
                       mov_stack=("10D", "1D"))
    dvv = r_dvv.get_dvv(pair_type="SC", components="EN", mov_stack=("10D", "1D"))

How it works
------------

.. msnoise-flow:: msnoise.s11_spectro.main
   :caption: The worker, drawn from the ``# flow:`` comments in the code
      (:ref:`flow_charts`).

The amplitude spectrum :math:`A(f) = |\mathrm{FFT}(\mathrm{CCF})|` (Hann
taper) is filtered along frequency in *quefrency* :math:`q` (s): the smooth
part :math:`\bar A` (:math:`q <` :confval:`spectro.spectro_qmin`) is the
source spectrum, the fluctuations :math:`\tilde A`
(:confval:`spectro.spectro_qmin` ≤ :math:`q` ≤ :confval:`spectro.spectro_qmax`)
come from scattering at lags of about :math:`q`. The fluctuations normalised
by their own smooth part and weighted by the geometric mean of the two
smooth parts (eqs 12–13),

.. math::

    F(f) = \frac{\tilde A(f)}{\bar A(f)}\,w(f), \qquad
    F_\text{ref}(f) = \frac{\tilde A_\text{ref}(f)}{\bar A_\text{ref}(f)}\,w(f),
    \qquad w = \sqrt{\bar A\,\bar A_\text{ref}},

do not depend on the source spectrum; the common weight keeps the
correlation peak at the true stretch and tapers the band where a smooth
part vanishes. :math:`F_\text{ref}(f/(1+\varepsilon))`
is correlated with :math:`F(f)` over :confval:`spectro.spectro_freqmin` –
:confval:`spectro.spectro_freqmax` for :confval:`spectro.spectro_nsteps`
values of :math:`\varepsilon` in ± :confval:`spectro.spectro_max`; the peak
(refined by a parabola) is df/f, stored as ``Delta`` = 1 + df/f
(:func:`~msnoise.core.spectro.spectro_measure`).

**Error.** From the correlation :math:`X` at the peak and its curvature
:math:`c''` (as for a time delay):

.. math::

    \sigma = \sqrt{\frac{1 - X^2}{N\,X\,|c''|}}, \qquad
    N = 2\,(q_\text{max} - q_\text{min})\,(f_2 - f_1),

:math:`N` the independent values of the fluctuations in the band
(``msnoise config check`` warns below 20). On synthetic finite stacks the
reported error is 0.75–1.6 × the scatter for N ≈ 13, 0.95–1.15 × for
N ≳ 80. The paper gives no error estimate.

**Why not stretch the whole spectrum.** A change of the source spectrum
(tremor, microseism, season) changes the smooth part, and stretching the
whole spectrum reads it as a frequency shift: on synthetic spectra a strong
source change biased it by 20–100 %; the normalised fluctuations keep the
average within ±5 % (single pairs: ±35 % with q 1–5 s, ±5 % with q 2–15 s;
``tests/test_spectro.py``).

**Band.** By default (0) the band is the filter band inset by 1.2 at both
ends: at the filter corners the smooth part of the spectrum vanishes
(``msnoise config check``: ``spectro.band_edge``).

**Choice of** :math:`q`. Too low (< 1 s for 0.7–3 Hz) and the fluctuations
are the source shape; :math:`q_\text{max}` above :confval:`cc.maxlag` has no
data (no echoes there). The paper used 1–5 s (Kilauea) and 1–12 s
(Atacama, Nepal). Wider bands give more independent values (smaller error)
but mix early and late coda, which do not sample the same depths.

.. footbibliography::
"""
from .core import log as _log
from .core.db import connect, get_logger
from .core.workflow import (resilient_worker, read_fixed_ref, read_batch_stacks,
                            MissingReference, get_t_axis, massive_update_job,
                            refstack_is_rolling, claimed_batches, finish_batch)
from .core.io import xr_save_stretching
from .core.rotation import pair_components
from .core.spectro import amp_spectrum, default_band, spectro_measure

import numpy as np
import xarray as xr


def _settings(params):
    """Band, quefrency band, max lag, search range and steps of this lineage."""
    s = params.spectro
    band = default_band((float(s.spectro_freqmin), float(s.spectro_freqmax)),
                        (float(params.filter.freqmin), float(params.filter.freqmax)))
    maxlag = float(s.spectro_maxlag) or None
    return band, (float(s.spectro_qmin), float(s.spectro_qmax)), maxlag, \
        float(s.spectro_max), int(s.spectro_nsteps)


@resilient_worker
def main(loglevel="INFO"):
    """Worker of ``msnoise cc dtt compute-spectro``: df/f of each moving stack against the reference from the fluctuations of their amplitude spectra; writes Delta (1 + df/f), Coeff and Error.

    Runs until no job of the category is To do. Wrapped by
    :func:`~msnoise.core.workflow.resilient_worker`: a batch that raises is
    marked Failed and the worker continues.
    """
    logger = get_logger('msnoise.spectro', loglevel, with_pid=True)
    _log.start(logger, 'spectro')
    db = connect()
    # flow: ? next batch To do (one pair, a set of days)
    for batch in claimed_batches(db, "spectro", group_by="pair_lineage", loglevel=loglevel):
        # flow: Claim the batch, mark it In progress
        jobs, pair, days = batch["jobs"], batch["pair"], batch["days"]
        params, step = batch["params"], batch["step"]
        root = params.global_.output_folder
        taxis = get_t_axis(params)
        fs = float(params.cc.cc_sampling_rate)
        band, q_band, maxlag, str_range, nstr = _settings(params)
        station1, station2 = pair.split(":")
        missing_ref = False
        components_to_compute = pair_components(params, station1, station2)
        if not components_to_compute:
            massive_update_job(db, jobs, "D")
            continue
        rolling = refstack_is_rolling(params)
        # flow: ? each component
        for components in components_to_compute:
            ref_spec = None
            if not rolling:
                # flow: Read the REF, its amplitude spectrum
                try:
                    ref = read_fixed_ref(root, batch["lineage_names_ref"], station1, station2,
                                         components, taxis, params, "spectro", logger)
                except MissingReference:
                    missing_ref = True
                    continue
                if ref is None:
                    continue
                f, ref_spec = amp_spectrum(ref, fs, maxlag=maxlag, taxis=taxis)
            # flow: ? each moving stack
            for mov_stack in params.stack.mov_stack:
                # flow: Read the batch's stacks, their amplitude spectra
                got = read_batch_stacks(root, batch["lineage_names_mov"], station1, station2,
                                        components, mov_stack, taxis, days, params,
                                        rolling, logger)
                if got is None:
                    continue
                data, ref_rolling = got
                f, spec = amp_spectrum(data.values, fs, maxlag=maxlag, taxis=taxis)
                # flow: Stretch the reference fluctuations in frequency, correlate (spectro_measure)
                if rolling:
                    _, refs = amp_spectrum(ref_rolling, fs, maxlag=maxlag, taxis=taxis)
                    out = [spectro_measure(spec[i:i + 1], refs[i], f, band, q_band,
                                           str_range, nstr) for i in range(len(spec))]
                    delta, coeff, err = (np.concatenate([o[k] for o in out]) for k in range(3))
                else:
                    delta, coeff, err = spectro_measure(spec, ref_spec, f, band, q_band,
                                                        str_range, nstr)
                n_bad = int(np.sum(np.isnan(coeff)))
                if n_bad > 0.1 * len(delta):
                    logger.warning(
                        f"{pair} {components} {mov_stack[0]}_{mov_stack[1]}: {n_bad} of "
                        f"{len(delta)} spectra have no usable weight in {band[0]:g}–"
                        f"{band[1]:g} Hz (smooth part ≈ 0, NaN): narrow spectro_freqmin/max.")
                n_edge = int(np.sum(np.isnan(delta) & np.isfinite(coeff)))
                if n_edge > 0.1 * len(delta):
                    logger.warning(
                        f"{pair} {components} {mov_stack[0]}_{mov_stack[1]}: {n_edge} of "
                        f"{len(delta)} df/f at the edge of ±{str_range:.1%} (NaN): raise "
                        f"spectro_max, or the spectra decorrelate.")
                ds_out = xr.Dataset({"STR": xr.DataArray(
                    np.column_stack([delta, coeff, err]), dims=["times", "keys"],
                    coords={"times": data.coords["times"].values,
                            "keys": ["Delta", "Coeff", "Error"]})})
                # flow: Write Delta, Coeff, Error
                xr_save_stretching(root, batch["lineage_names_upstream"], step.step_name,
                                   station1, station2, components, mov_stack, ds_out)
        # flow: ? fixed REF missing?
        if missing_ref:
            # flow: Mark the batch Failed
            massive_update_job(db, jobs, "F")
            continue
        # flow: Mark Done, create the dv/v aggregate jobs
        finish_batch(db, batch)
    _log.end(logger, 'spectro')
