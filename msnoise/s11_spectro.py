r""".. _step_spectro:

Spectroscopy: df/f from the spectral fluctuations
=================================================

Finds, for each moving stack, the relative frequency shift df/f of the
fluctuations of its amplitude spectrum against the reference: ambient noise
spectroscopy (:footcite:t:`SensSchoenfelder2026`). A uniform velocity change
moves the spectral fluctuations made by scattering by df/f = dv/v. No lag
window: the whole CCF (or ±:confval:`spectro.spectro_maxlag`) gives the
spectrum.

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
by the smooth parts,

.. math::

    F(f) = \frac{\tilde A(f)}{\sqrt{\bar A(f)\,\bar A_\text{ref}(f)}}, \qquad
    F_\text{ref}(f) = \frac{\tilde A_\text{ref}(f)}{\bar A_\text{ref}(f)},

do not depend on the source spectrum. :math:`F_\text{ref}(f/(1+\varepsilon))`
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

:math:`N` the independent values of the fluctuations in the band. On
synthetic spectra with multiplicative noise the reported error is 0.6–1.0
times the scatter.

**Why not stretch the whole spectrum.** A change of the source spectrum
(tremor, microseism, season) changes the smooth part, and stretching the
whole spectrum reads it as a frequency shift: on synthetic spectra a strong
source change biased it by 20–100 %; the normalised fluctuations kept the
bias to 2–10 % (``tests/test_spectro.py``).

**Choice of** :math:`q`. Too low (< 1 s for 0.7–3 Hz) and the fluctuations
are the source shape; :math:`q_\text{max}` above :confval:`cc.maxlag` has no
data. At Poás (CRPO, 0.7–3 Hz), 1–12 s and 5–15 s gave the best agreement
with the coda dv/v.

.. footbibliography::
"""
from .core import log as _log
from .core.db import connect, get_logger
from .core.workflow import (resilient_worker, read_fixed_ref, read_batch_stacks,
                            MissingReference, get_t_axis, massive_update_job,
                            refstack_is_rolling, claimed_batches, finish_batch)
from .core.io import xr_save_stretching
from .core.rotation import pair_components
from .core.spectro import amp_spectrum, spectro_measure

import numpy as np
import xarray as xr


def _settings(params):
    """Band, quefrency band, max lag, search range and steps of this lineage."""
    s = params.spectro
    band = (float(s.spectro_freqmin) or float(params.filter.freqmin),
            float(s.spectro_freqmax) or float(params.filter.freqmax))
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
