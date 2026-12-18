Ocean-bottom stations
=====================

Readers: :meth:`msnoise.results.MSNoiseResult.get_clock` and
:meth:`msnoise.results.MSNoiseResult.get_orientation`; preprocessing option
:confval:`preprocess.obs_clean`.

Free-fall ocean-bottom seismometers (OBS), lake-bottom and other autonomous
stations share three problems that land networks rarely have: a free-running
clock, unknown horizontal orientation and long-period noise from currents
(tilt) and infragravity waves (compliance). Most also record pressure
(hydrophone ``BDH`` or differential pressure gauge), which MSNoise treats as a
component (``H``, ``G`` or ``F``) like ``Z``, ``1`` or ``2``.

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

.. automodule:: msnoise.core.clock
   :members:

Orientation
-----------

.. automodule:: msnoise.core.orientation
   :members:

Once the azimuth of channel 1 is known, write it (and 2 = 1 + 90°) into the
StationXML and set :confval:`preprocess.rotate_to_zne` to get Z, N, E (and R,
T with :confval:`cc.rotation_components`).

Tilt and compliance
-------------------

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
