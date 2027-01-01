Ocean-bottom stations
=====================

.. warning::

   **Experimental.** These tools are new in MSNoise 2 and have been checked
   on synthetics and on one experiment (RHUM-RUM, La Réunion, 2012–2013,
   against Hable et al. 2018 and Scholz et al. 2017). Their defaults and
   outputs may change. Cross-check results with the dedicated tools listed
   below before publishing clock corrections or orientations, and please
   report discrepancies.

Readers: :meth:`msnoise.results.MSNoiseResult.get_clock`,
:meth:`msnoise.results.MSNoiseResult.get_clock_jumps`,
:meth:`msnoise.results.MSNoiseResult.get_clock_mwcs` and
:meth:`msnoise.results.MSNoiseResult.get_orientation`; preprocessing option
:confval:`preprocess.obs_clean`. Worked example: notebook
:doc:`/notebooks/nb_case_obs_clock` (OBS drift, an OBS clock jump and a land
station losing its GPS timing).

Free-fall ocean-bottom seismometers (OBS), lake-bottom and other autonomous
stations share three problems that land networks rarely have: a free-running
clock, unknown horizontal orientation and long-period noise from currents
(tilt) and infragravity waves (compliance). Most also record pressure
(hydrophone ``BDH`` or differential pressure gauge), which MSNoise treats as a
component (``H``, ``G`` or ``F``) like ``Z``, ``1`` or ``2``.

Dedicated tools
---------------

MSNoise does not replace the specialised OBS software; it re-implements the
published methods so that they can run directly on the correlations and
preprocessed data MSNoise already produces. The reference implementations,
maintained by their authors, are:

- **OCloC** (Naranjo et al. 2024) — OBS clock corrections from noise
  correlations, with the full network inversion and its diagnostics.
- **ATaCR** (Janiszewski et al. 2019) and its Python port in **OBStools**
  (Audet and co-authors), and **tiskitpy** (Crawford) — tilt and compliance
  noise removal, transfer functions, data cleaning; tiskitpy can be used from
  MSNoise directly (``clean_vertical(..., backend="tiskitpy")``).
- **DLOPy** (Doran & Laske 2017) and **OrientPy** (Audet and co-authors) —
  sensor orientation from teleseismic P and Rayleigh waves, independent of
  noise and the natural cross-check of
  :meth:`~msnoise.results.MSNoiseResult.get_orientation`.

Where results differ, the dedicated tools, which have been used on many more
deployments, should be considered the reference until the cause is understood.

Components
----------

Channels named 1, 2 (unknown orientation) and the pressure channel are used as
they are: list them in :confval:`preprocess.preprocess_components`
(``Z,1,2,H``) and in :confval:`cc.components_to_compute` (``ZZ,1Z,2Z,Z1,Z2,
ZH,HZ,HH``…). The PSD whitening shares one spectrum between Z, 1 and 2 (as
between Z, E and N) so their relative amplitudes, needed for the orientation,
are kept; pressure is never shared (other units).

Clock errors
------------

Recommended sequence (validated on RHUM-RUM against Hable et al. 2018):

1. Check every pressure channel with
   :func:`msnoise.core.obs_clean.pressure_coherence` before using it: dead
   hydrophones are common, and even working ones change phase near their
   low-frequency corner. :meth:`~msnoise.results.MSNoiseResult.get_clock`
   leaves pressure components out unless they are given explicitly.
2. Give several GPS-timed land stations as ``reference``; the reference QC
   compares them pairwise and drops those that disagree with the majority.
   A land station's timing fails more often than expected: GPS losses and
   drifts were found by noise correlations at Merapi (Sens-Schönfelder
   2008), in Southern California (Stehly et al. 2007), at La Réunion (Hable
   et al. 2018), at Kirishima (Takano & Nishida 2024) and on temporary
   arrays (Abbas et al. 2023).
3. Locate jumps on the daily correlations with
   :meth:`~msnoise.results.MSNoiseResult.get_clock_jumps` (time-domain lag:
   exact for large steps), then pass them to ``get_clock(jumps=...)``.
   Stacks spanning a jump underestimate it and blur its date.
4. Fit the drift in ``mode="lapse"`` (any non-pressure component, iterated
   reference). ``mode="symmetry"`` (envelope arrival times) assumes the
   causal and acausal sides carry the same wave train. On RHUM-RUM this
   fails: both the phase and the envelope variants gave offsets of several
   seconds and drifts of tens of ms/day (water-coupled and solid modes,
   one-sided sources). Do not use it on OBS networks without a land
   reference; treat it as a consistency check on land.
   The fit is linear between jumps. OBS drift is often non-linear (oscillator
   ageing and temperature: deviations of 0.6–2 s in Cabieces et al. 2024 and
   Schmidt-Aursch et al. 2026); check the per-epoch series ``clk["delta"]``
   before applying a linear correction.
   With a dv/v run, :meth:`~msnoise.results.MSNoiseResult.get_clock_mwcs`
   gives the same from the intercept of the MWCS dt/t fit (a clock error is
   the same delay at every lag); on RHUM-RUM it gives RR06 1.11 ms/day, as
   the time-lapse mode, and flags MAID, but it underestimates second-long
   jumps (MWCS windows): locate those with ``get_clock_jumps``.
5. Apply the result: corrections are not applied automatically yet. Write
   them into the data (miniSEED time stamps or a time-correction table) and
   rerun the cross-station jobs.

.. automodule:: msnoise.core.clock
   :members:

Orientation
-----------

.. automodule:: msnoise.core.orientation
   :members:

The default band follows the water depth
(:func:`msnoise.core.orientation.default_band`): on the deep seafloor the
fundamental mode is **prograde** below a period of about 2.3 s per km of
water (water-coupled, group velocity 1.0–1.4 km/s) and retrograde above.
Prograde motion in the microseism band is therefore the norm on the deep
seafloor, not a sign of thick sediments; an orientation estimated there
needs ``prograde=True`` or :func:`~msnoise.core.orientation.resolve_180`
against the default band.

Once the azimuth of channel 1 is known, write it (and 2 = 1 + 90°) into the
StationXML and set :confval:`preprocess.rotate_to_zne` to get Z, N, E (and R,
T with :confval:`cc.rotation_components`).

Tilt and compliance
-------------------

``clean_vertical(..., return_info=True)`` reports the fitted constant tilt
(``tilt_deg``, ``tilt_azimuth``): a large, frequency-independent and real
transfer function is a badly levelled sensor rather than current-driven
tilt. Estimate the transfer functions on quiet days and apply them to days
with earthquakes (``tf=info``): surface waves are coherent between Z and the
horizontals and would otherwise be partly removed.

.. automodule:: msnoise.core.obs_clean
   :members:

References
----------

- Bell, S. W., Forsyth, D. W., Ruan, Y. (2015). Removing noise from the
  vertical component records of ocean-bottom seismometers. BSSA 105(1).
- Crawford, W. C., Webb, S. C. (2000). Identifying and removing tilt noise
  from low-frequency (<0.1 Hz) seafloor vertical seismic data. BSSA 90(4).
- Doran, A. K., Laske, G. (2017). Ocean-bottom seismometer instrument
  orientations via automated Rayleigh-wave arrival-angle measurements.
  BSSA 107(2).
- Gouédard, P., Seher, T., McGuire, J. J., Collins, J. A., van der Hilst,
  R. D. (2014). Correction of ocean-bottom seismometer instrumental clock
  errors using ambient seismic noise. BSSA 104(3).
- Hable, S., Sigloch, K., Barruol, G., Stähler, S. C., Hadziioannou, C.
  (2018). Clock errors in land and ocean bottom seismograms: high-accuracy
  estimates from multiple-component noise cross-correlations. GJI 214(3).
- Janiszewski, H. A., Gaherty, J. B., Abers, G. A., Gao, H., Eilon, Z. C.
  (2019). Amphibious surface-wave phase-velocity measurements of the Cascadia
  subduction zone. GJI 217(3) (ATaCR).
- Naranjo, D., Parisi, L., Jónsson, S., Jousset, P., Werthmüller, D.,
  Weemstra, C. (2024). Ocean bottom seismometer clock correction using
  ambient seismic noise. Seismica 3(1).
- Scholz, J.-R., Barruol, G., Fontaine, F. R., Sigloch, K., Crawford, W.,
  Deen, M. (2017). Orienting ocean-bottom seismometers from P-wave and
  Rayleigh wave polarizations. GJI 208(3).
- Zha, Y., Webb, S. C., Menke, W. (2013). Determining the orientations of
  ocean bottom seismometers using ambient noise correlation. GRL 40.
