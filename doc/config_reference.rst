.. _config_reference:

Configuration Parameter Reference
==================================

All MSNoise configuration parameters, auto-generated from
``msnoise/config/config_*.csv`` at documentation build time.
Grouped by workflow category in pipeline order.

.. contents::
   :local:
   :depth: 1


.. _global_params:

Global
------

Configuration set category: ``global``

.. _param-global-response_path:

.. confval:: global.response_path

   str · default ``inventory`` · essential

   Instrument correction file(s) location (path relative to db.ini), defaults to './inventory', i.e. a subfolder in the current project folder. All files in that folder will be parsed.

.. _param-global-startdate:

.. confval:: global.startdate

   str · default ``1970-01-01`` · essential

   Start Date to process: [1970-01-01]='since beginning of the archive'

.. _param-global-enddate:

.. confval:: global.enddate

   str · default ``2100-01-01`` · essential

   Last day to process (YYYY-MM-DD). 2100-01-01 = no end.

.. _param-global-crondays:

.. confval:: global.crondays

   days · str · default ``1``

   Number of days to monitor with scan_archive, typically used in cron (should be a float representing a number of days, or a string designating weeks, days, and/or hours using the format 'Xw Xd Xh')

.. _param-global-plugins:

.. confval:: global.plugins

   str

   Comma separated list of plugin names. Plugins names should be importable Python modules.

.. _param-global-hpc:

.. confval:: global.hpc

   bool · default ``N`` · one of ``Y/N``

   Y: workers do not create the jobs of the next step; run ``msnoise new_jobs --after <category>`` between steps (``run_workflow --hpc`` does it). For schedulers that run each step as a separate job.

.. _param-global-output_folder:

.. confval:: global.output_folder

   str · default ``OUTPUT`` · essential

   Folder in which all the results will be output (base of the folder structure)

.. _param-global-fdsn_retries:

.. confval:: global.fdsn_retries

   int · default ``3``

   Number of retry attempts for transient FDSN/EIDA network errors (timeout etc)

.. _param-global-fdsn_min_coverage:

.. confval:: global.fdsn_min_coverage

   fraction · float · default ``0.5``

   Minimum fraction of the requested time window that must be returned by FDSN/EIDA for the job to succeed (0.0-1.0)

.. _param-global-fdsn_keep_raw:

.. confval:: global.fdsn_keep_raw

   bool · default ``N`` · one of ``Y/N``

   Y: cache raw fetched waveforms to _output/raw/<date>/ for re-use by other preprocess configsets without re-fetching


.. _preprocess_params:

Preprocessing
-------------

Configuration set category: ``preprocess``

.. _param-preprocess-cc_sampling_rate:

.. confval:: preprocess.cc_sampling_rate

   Hz · float · default ``20.0`` · essential

   Sampling Rate for the CrossCorrelation (in Hz)

.. _param-preprocess-resampling_method:

.. confval:: preprocess.resampling_method

   str · default ``Decimate`` · one of ``Lanczos/Decimate`` · essential

   How the data are brought to ``cc_sampling_rate``: Decimate (integer factor, after the anti-alias low-pass) or Lanczos (any ratio).

.. _param-preprocess-preprocess_lowpass:

.. confval:: preprocess.preprocess_lowpass

   Hz · float · default ``8.0`` · essential

   Anti-alias low-pass before resampling (Hz); below ``cc_sampling_rate``/2.

.. _param-preprocess-preprocess_highpass:

.. confval:: preprocess.preprocess_highpass

   Hz · float · default ``0.01`` · essential

   High-pass applied in preprocessing (Hz); removes long-period drift before correlating.

.. _param-preprocess-preprocess_max_gap:

.. confval:: preprocess.preprocess_max_gap

   s · float · default ``10.0``

   Preprocessing maximum gap length that will be filled by interpolation (in seconds)

.. _param-preprocess-preprocess_taper_length:

.. confval:: preprocess.preprocess_taper_length

   s · float · default ``20.0``

   Duration of the taper applied at the beginning and end of trace during the preprocessing, to allow highpass filtering (in seconds)

.. _param-preprocess-remove_response:

.. confval:: preprocess.remove_response

   bool · default ``N`` · one of ``Y/N`` · essential

   Y: remove the instrument response (files in ``global.response_path``, or the stations' StationXML).

.. _param-preprocess-response_prefilt:

.. confval:: preprocess.response_prefilt

   Hz · eval · default ``(0.005, 0.006, 30.0, 35.0)``

   Remove instrument correction pre-filter (in Hz, see <a href='https://docs.obspy.org/packages/autogen/obspy.core.trace.Trace.remove_response.html' target="_blank">ObsPy Doc</a> for what it means.)

   *Used when remove_response = Y.*

.. _param-preprocess-preprocess_components:

.. confval:: preprocess.preprocess_components

   str · default ``E,N,Z`` · essential

   Components to preprocess: ``Z`` only is enough for ZZ Cross-Correlation (CC) jobs, while ``E,N,Z`` is needed if e.g. SC jobs are desired.


.. _cc_params:

Cross-Correlation
-----------------

Configuration set category: ``cc``

.. _param-cc-cc_sampling_rate:

.. confval:: cc.cc_sampling_rate

   Hz · float · default ``20.0``

   Sampling Rate for the CrossCorrelation (in Hz)

.. _param-cc-cc_normalisation:

.. confval:: cc.cc_normalisation

   str · default ``NO`` · one of ``NO/POW/MAX/ABSMAX`` · essential

   Normalisation method for individual `corr_duration`) CCFs, default is not normalized (NO), but can be normalized based on the power of the two traces (POW), or by the maximum (MAX) or absolute maximum (ABSMAX) of the CCF

.. _param-cc-maxlag:

.. confval:: cc.maxlag

   s · float · default ``120.0`` · essential

   Lags kept in the CCFs: −maxlag…+maxlag (s). Must cover the coda windows used by the dv/v steps.

.. _param-cc-corr_duration:

.. confval:: cc.corr_duration

   s · float · default ``1800.0`` · essential

   Length of the windows a day is cut into before correlating (s); 1800 gives 48 windows per day, stacked into the daily CCF.

.. _param-cc-overlap:

.. confval:: cc.overlap

   fraction · float · default ``0.0`` · essential

   Overlap between consecutive windows, as a fraction of ``corr_duration`` (0 = none, 0.5 = half).

.. _param-cc-winsorizing:

.. confval:: cc.winsorizing

   × RMS · float · default ``3.0`` · essential

   Winsorizing at N time RMS, 0 disables winsorizing, -1 enables 1-bit normalization, -2 enables running absolute mean normalization (RAMN, Bensen et al. 2007)

.. _param-cc-ramn_window:

.. confval:: cc.ramn_window

   s · float · default ``2.5``

   RAMN window half-length in seconds (used when winsorizing=-2): the window is 2·half+1 samples. Rule of thumb: a quarter of the longest period of interest, so the full window is about half of it (Bensen et al. 2007); 2.5 s for 0.1 Hz.

   *Used when winsorizing = -2.*

.. _param-cc-ramn_eqfilt:

.. confval:: cc.ramn_eqfilt

   Hz · str

   Optional earthquake-band filter 'fmin,fmax' in Hz: RAMN weights are computed on a bandpassed copy of the trace (Bensen et al. 2007 eq. 2); empty = weights from the raw trace

   *Used when winsorizing = -2.*

.. _param-cc-whitening:

.. confval:: cc.whitening

   str · default ``A`` · one of ``A/N/C`` · essential

   Whiten Traces before cross-correlation: [A]ll (except for autocorr), [N]one, or only if [C]omponents are different

.. _param-cc-whitening_type:

.. confval:: cc.whitening_type

   str · default ``B`` · one of ``B/PSD/HANN`` · essential

   Type of spectral whitening function to use: [B]rutal (amplitude to 1.0), divide spectrum by its [PSD] or by band-passing the white spectrum with a hanning-window [HANN]. B and HANN normalise each component separately: for rotated components (msnoise cc rotate) use whitening=N.

   *Used when whitening ≠ N.*

.. _param-cc-clip_after_whiten:

.. confval:: cc.clip_after_whiten

   bool · default ``N`` · one of ``Y/N``

   Do the clipping (winsorizing) after whitening?

   *Used when winsorizing ≠ 0.*

.. _param-cc-stack_method:

.. confval:: cc.stack_method

   str · default ``linear`` · one of ``linear/pws/tfpws``

   Stack Method: Linear Mean or Phase Weighted Stack or Time-Frequency Phase Weighted Stack

   *Used when keep_days = Y.*

.. _param-cc-pws_timegate:

.. confval:: cc.pws_timegate

   s · float · default ``10.0``

   If ``stack_method`` ='pws', width of the smoothing (in seconds)

   *Used when stack_method = pws.*

.. _param-cc-pws_power:

.. confval:: cc.pws_power

   float · default ``2.0``

   If ``stack_method`` is ``pws`` or ``tfpws``, power of the coherence weight

   *Used when stack_method = pws or tfpws.*

.. _param-cc-tfpws_nscales:

.. confval:: cc.tfpws_nscales

   int · default ``20``

   Number of log-spaced CWT scales for tf-PWS daily stacking (``stack_method`` = tfpws only)

   *Used when stack_method = tfpws.*

.. _param-cc-components_to_compute:

.. confval:: cc.components_to_compute

   str · default ``ZZ`` · essential

   Components correlated between two stations, comma separated (ZZ, ZE, …, NN). For R/T, compute all 9 Z/E/N pairs and set ``rotation_components``.

.. _param-cc-cc_type:

.. confval:: cc.cc_type

   str · default ``CC`` · one of ``CC/PCC``

   Correlation type: CC, classical FFT correlation; PCC, phase cross-correlation (FastPCC PCC2, Ventosa et al.), amplitude-independent.

.. _param-cc-components_to_compute_single_station:

.. confval:: cc.components_to_compute_single_station

   str · essential

   Components correlated within one station: ZZ, EE, NN are autocorrelations, ZE, ZN, EN… cross-components. Empty: no single-station correlation.

.. _param-cc-cc_type_single_station_AC:

.. confval:: cc.cc_type_single_station_AC

   str · default ``CC`` · one of ``CC/PCC``

   Correlation type for auto-correlations (same choices as ``cc_type``).

   *Used when components_to_compute_single_station is set.*

.. _param-cc-cc_type_single_station_SC:

.. confval:: cc.cc_type_single_station_SC

   str · default ``CC`` · one of ``CC/PCC``

   Cross-Correlation type for Cross-Components (same as for cc_type: CC or PCC)

   *Used when components_to_compute_single_station is set.*

.. _param-cc-keep_all:

.. confval:: cc.keep_all

   bool · default ``Y`` · one of ``Y/N`` · essential

   Keep all cross-corr (length: ``corr_duration``)

.. _param-cc-keep_days:

.. confval:: cc.keep_days

   bool · default ``Y`` · one of ``Y/N`` · essential

   Write the daily CCFs (all windows of a day stacked). The stack and reference steps read them: keep Y.

.. _param-cc-cc_taper_fraction:

.. confval:: cc.cc_taper_fraction

   fraction · float · default ``0.04``

   Fraction of each trace to taper (cosine) before cross-correlation. Applied symmetrically to both ends. Standard seismological convention is 0.04 (4%). Range: 0.0 (no taper) to 0.5 (full Hann window).

.. _param-cc-rotation_components:

.. confval:: cc.rotation_components

   str

   Rotated component CCFs produced by 'msnoise cc rotate' and picked up by downstream steps; empty (default) = no rotated components. Set e.g. 'ZZ,ZR,ZT,RZ,RR,RT,TZ,TR,TT' to enable them

.. _param-cc-rotation_azimuth_single_station:

.. confval:: cc.rotation_azimuth_single_station

   ° · float · default ``0.0``

   Reference azimuth (deg from North) used on both sides for single-station (A:A) tensor rotation

   *Used when rotation_components is set.*

.. _param-cc-whitening_psd_share:

.. confval:: cc.whitening_psd_share

   str · default ``ZEN`` · one of ``ZEN/EN``

   Components whose PSDs are averaged into a shared PSD before PSD whitening, preserving their relative amplitudes (EN = legacy E/N-only sharing)

   *Used when whitening ≠ N and whitening_type = PSD.*


.. _filter_params:

Filters
-------

Configuration set category: ``filter``

.. _param-filter-freqmin:

.. confval:: filter.freqmin

   Hz · float · default ``0.1`` · essential

   Low corner of the band (Hz). The CCFs are whitened and filtered in this band; MWCS / wavelet bands must lie inside it.

.. _param-filter-freqmax:

.. confval:: filter.freqmax

   Hz · float · default ``1.0`` · essential

   High corner of the band (Hz); below ``cc_sampling_rate``/2.

.. _param-filter-CC:

.. confval:: filter.CC

   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute cross-correlation between different stations

.. _param-filter-SC:

.. confval:: filter.SC

   bool · default ``N`` · one of ``Y/N`` · essential

   Compute cross-correlation between different components of same station

.. _param-filter-AC:

.. confval:: filter.AC

   bool · default ``N`` · one of ``Y/N`` · essential

   Compute auto-correlation from single station components


.. _stack_params:

Moving Stack
------------

Configuration set category: ``stack``

.. _param-stack-stack_method:

.. confval:: stack.stack_method

   str · default ``linear`` · one of ``linear/pws/tfpws`` · essential

   Stack Method: Linear Mean or Phase Weighted Stack

.. _param-stack-pws_timegate:

.. confval:: stack.pws_timegate

   s · float · default ``10.0``

   If ``stack_method`` ='pws', width of the smoothing (in seconds)

   *Used when stack_method = pws.*

.. _param-stack-pws_power:

.. confval:: stack.pws_power

   float · default ``2.0``

   If ``stack_method`` ="pws", Power of the Weighting

   *Used when stack_method = pws or tfpws.*

.. _param-stack-mov_stack:

.. confval:: stack.mov_stack

   timedelta · eval · default ``(('1D','1D'))`` · essential

   A list of two parameters: the time to "roll" over (default 1 day) and the granularity (step) of the resulting stacked CCFs (default 1 day) to stack for the Moving-window stacks. This can be a list of tuples, e.g. (('1d','1d'),('2d','1d')) corresponds to the MSNoise 1.6 "1,2" before. Time deltas can be anything pandas can interpret ("d", "min", "sec", etc).

.. _param-stack-wienerfilt:

.. confval:: stack.wienerfilt

   bool · default ``N`` · one of ``Y/N``

   Y: 2-D Wiener filter on the CCF image (date × lag) before stacking, to reduce incoherent noise.

.. _param-stack-wiener_mlen:

.. confval:: stack.wiener_mlen

   timedelta · str · default ``24h``

   Wiener smoothing length along the dates (time delta, e.g. 24h).

   *Used when wienerfilt = Y.*

.. _param-stack-wiener_nlen:

.. confval:: stack.wiener_nlen

   timedelta · str · default ``0.5s``

   Wiener smoothing length along the lags (time delta, e.g. 0.5s).

   *Used when wienerfilt = Y.*

.. _param-stack-tfpws_nscales:

.. confval:: stack.tfpws_nscales

   int · default ``20``

   Number of log-spaced CWT scales spanning freqmin–freqmax for tf-PWS stacking (``stack_method`` = tfpws only)

   *Used when stack_method = tfpws.*

.. _param-stack-wiener_mode:

.. confval:: stack.wiener_mode

   str · default ``scipy`` · one of ``scipy/adaptive``

   Wiener filter implementation: scipy (original) or adaptive (centred odd box, reflected edges, timestamp-aware gap segmentation)

   *Used when wienerfilt = Y.*


.. _refstack_params:

Reference Stack
---------------

Configuration set category: ``refstack``

.. _param-refstack-ref_begin:

.. confval:: refstack.ref_begin

   str · default ``1970-01-01`` · essential

   Start of REF period. Absolute date (YYYY-MM-DD) OR negative integer for rolling-index mode (e.g. -5 means 5 windows before current)

.. _param-refstack-ref_end:

.. confval:: refstack.ref_end

   str · default ``2100-01-01`` · essential

   End of REF period. Absolute date (YYYY-MM-DD) OR negative integer, inclusive (-1 = previous window; 0 is treated as -1). With moving stacks longer than their step, use ref_end <= -(window/step) to keep the current days out of the reference. Must be >= ref_begin.

.. _param-refstack-stack_method:

.. confval:: refstack.stack_method

   str · default ``linear`` · one of ``linear/pws/tfpws`` · essential

   Stack method for REF computation (Mode A only)

   *Used when ref_begin is not negative.*

.. _param-refstack-pws_timegate:

.. confval:: refstack.pws_timegate

   s · float · default ``10.0``

   If stack_method=pws: smoothing width in seconds (Mode A only)

   *Used when stack_method = pws.*

.. _param-refstack-pws_power:

.. confval:: refstack.pws_power

   float · default ``2.0``

   If stack_method=pws: power of the weighting (Mode A only)

   *Used when stack_method = pws or tfpws.*

.. _param-refstack-wienerfilt:

.. confval:: refstack.wienerfilt

   bool · default ``N`` · one of ``Y/N``

   Apply Wiener filter to daily CCFs before REF stacking (Mode A only). Y/N

   *Used when ref_begin is not negative.*

.. _param-refstack-wiener_mlen:

.. confval:: refstack.wiener_mlen

   timedelta · str · default ``24h``

   Wiener smoothing along date axis (time delta, e.g. 24h)

   *Used when wienerfilt = Y.*

.. _param-refstack-wiener_nlen:

.. confval:: refstack.wiener_nlen

   timedelta · str · default ``0.5s``

   Wiener smoothing along lag-time axis (time delta, e.g. 0.5s)

   *Used when wienerfilt = Y.*

.. _param-refstack-tfpws_nscales:

.. confval:: refstack.tfpws_nscales

   int · default ``20``

   Number of log-spaced CWT scales spanning freqmin–freqmax for tf-PWS stacking (``stack_method`` = tfpws only)

   *Used when stack_method = tfpws.*

.. _param-refstack-wiener_mode:

.. confval:: refstack.wiener_mode

   str · default ``scipy`` · one of ``scipy/adaptive``

   Wiener filter implementation: scipy (original) or adaptive (centred odd box, reflected edges, timestamp-aware gap segmentation)

   *Used when wienerfilt = Y.*


.. _mwcs_params:

MWCS
----

Configuration set category: ``mwcs``

.. _param-mwcs-freqmin:

.. confval:: mwcs.freqmin

   Hz · float · default ``0.1`` · essential

   Low end of the band (Hz) in which MWCS fits the cross-spectrum phase. Inside the filter band.

.. _param-mwcs-freqmax:

.. confval:: mwcs.freqmax

   Hz · float · default ``1.0`` · essential

   High end of the MWCS band (Hz). Inside the filter band.

.. _param-mwcs-mwcs_wlen:

.. confval:: mwcs.mwcs_wlen

   s · float · default ``12.0`` · essential

   Length of the sliding windows in which the delay is measured (s). Longer: more stable, fewer points. Hold at least one period of ``freqmin`` (12 s for the default 0.1 Hz).

.. _param-mwcs-mwcs_step:

.. confval:: mwcs.mwcs_step

   s · float · default ``2.0`` · essential

   Step between MWCS windows (s). Smaller than ``mwcs_wlen`` for overlapping windows.

.. _param-mwcs-mwcs_whiten:

.. confval:: mwcs.mwcs_whiten

   bool · default ``N`` · one of ``Y/N``

   Divide each correlation function (the REF and every stack) by its own smoothed amplitude spectrum in the MWCS band before measuring: zero phase, so delays are kept; removes the bias of a peaked spectrum (dt underestimated) and the spurious dv/v of a change of the noise spectrum (see :ref:`whitening_dvv`).

.. _param-mwcs-mwcs_whiten_smooth:

.. confval:: mwcs.mwcs_whiten_smooth

   fraction · float · default ``0.1``

   Width of the spectral smoothing and of the band edges, as a fraction of the MWCS band.

   *Used when mwcs_whiten = Y.*

.. _param-mwcs-mwcs_whiten_mute:

.. confval:: mwcs.mwcs_whiten_mute

   s · float · default ``5.0``

   Autocorrelations and single-station pairs: lags shorter than this are muted before whitening (zero-lag peak). Keep it ≤ ``dtt_minlag``.

   *Used when mwcs_whiten = Y.*


.. _mwcs_dtt_params:

MWCS dt/t
---------

Configuration set category: ``mwcs_dtt``

.. _param-mwcs_dtt-dtt_minlag:

.. confval:: mwcs_dtt.dtt_minlag

   s · float · default ``5.0`` · essential

   Start of the lag window (s): with ``dtt_lag`` = dynamic (default), the margin after the direct wave (distance / ``dtt_v`` + this; autocorrelations start here); with static, the start itself.

.. _param-mwcs_dtt-dtt_width:

.. confval:: mwcs_dtt.dtt_width

   s · float · default ``30.0`` · essential

   Length of the lag window (s), from its start.

.. _param-mwcs_dtt-dtt_lag:

.. confval:: mwcs_dtt.dtt_lag

   str · default ``dynamic`` · one of ``static/dynamic`` · essential

   dynamic (default): window starts ``dtt_minlag`` after the direct wave, at interstation distance / ``dtt_v`` + ``dtt_minlag``; static: at ``dtt_minlag`` for every pair.

.. _param-mwcs_dtt-dtt_v:

.. confval:: mwcs_dtt.dtt_v

   km/s · float · default ``1.0`` · essential

   Velocity of the direct (ballistic) waves the lag window skips in dynamic mode; lower is safer.

   *Used when dtt_lag = dynamic.*

.. _param-mwcs_dtt-dtt_sides:

.. confval:: mwcs_dtt.dtt_sides

   str · default ``both`` · one of ``both/left/right`` · essential

   Lags used for the fit: both, left (negative lags) or right (positive lags).

.. _param-mwcs_dtt-dtt_mincoh:

.. confval:: mwcs_dtt.dtt_mincoh

   0–1 · float · default ``0.65`` · essential

   MWCS windows with a lower coherence are left out of the dt/t fit (0–1).

.. _param-mwcs_dtt-dtt_maxerr:

.. confval:: mwcs_dtt.dtt_maxerr

   s · float · default ``0.1`` · essential

   MWCS windows with a larger delay error are left out of the dt/t fit (s).

.. _param-mwcs_dtt-dtt_maxdtt:

.. confval:: mwcs_dtt.dtt_maxdtt

   fraction · float · default ``0.02`` · essential

   MWCS windows with abs(dt/t) above this are left out of the fit (fraction; 0.02 = 2 %, the default stretching range).


.. _mwcs_dtt_dvv_params:

MWCS dv/v Aggregate
-------------------

Configuration set category: ``mwcs_dtt_dvv``

.. _param-mwcs_dtt_dvv-dvv_split_pair_type:

.. confval:: mwcs_dtt_dvv.dvv_split_pair_type

   bool · default ``Y`` · one of ``Y/N`` · essential

   Split dv/v by pair type (CC/SC/AC) separately. CC=inter-station; SC=same station different location; AC=autocorrelation.

.. _param-mwcs_dtt_dvv-dvv_split_components:

.. confval:: mwcs_dtt_dvv.dvv_split_components

   bool · default ``Y`` · one of ``Y/N`` · essential

   Split dv/v by component pair (ZZ/RR/TT/etc) separately.

.. _param-mwcs_dtt_dvv-dvv_cc_value:

.. confval:: mwcs_dtt_dvv.dvv_cc_value

   str · default ``m`` · one of ``m/m0``

   dv/v column to use for CC (inter-station) pairs. m=free-intercept slope; m0=forced-through-zero slope.

.. _param-mwcs_dtt_dvv-dvv_cc_error:

.. confval:: mwcs_dtt_dvv.dvv_cc_error

   str · default ``em`` · one of ``em/em0``

   Error column for CC pairs. Must match dvv_cc_value: em for m; em0 for m0.

.. _param-mwcs_dtt_dvv-dvv_sc_value:

.. confval:: mwcs_dtt_dvv.dvv_sc_value

   str · default ``m0`` · one of ``m/m0``

   dv/v column for SC (single-station different location) pairs. m0 recommended: no clock error expected.

.. _param-mwcs_dtt_dvv-dvv_sc_error:

.. confval:: mwcs_dtt_dvv.dvv_sc_error

   str · default ``em0`` · one of ``em/em0``

   Error column for SC (cross-component, same station) pairs: em for m, em0 for m0.

.. _param-mwcs_dtt_dvv-dvv_ac_value:

.. confval:: mwcs_dtt_dvv.dvv_ac_value

   str · default ``m0`` · one of ``m/m0``

   dv/v column for AC (autocorrelation) pairs. m0 recommended: no clock error expected.

.. _param-mwcs_dtt_dvv-dvv_ac_error:

.. confval:: mwcs_dtt_dvv.dvv_ac_error

   str · default ``em0`` · one of ``em/em0``

   Error column for AC (autocorrelation) pairs: em for m, em0 for m0.

.. _param-mwcs_dtt_dvv-dvv_quality_min:

.. confval:: mwcs_dtt_dvv.dvv_quality_min

   0–1 · float · default ``0.0`` · essential

   Minimum mean coherence (mcoh) to include a pair at a given time step. Set to 0 to disable.

.. _param-mwcs_dtt_dvv-dvv_weighted_mean:

.. confval:: mwcs_dtt_dvv.dvv_weighted_mean

   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute 1/error^2 weighted mean across pairs.

.. _param-mwcs_dtt_dvv-dvv_trimmed_mean:

.. confval:: mwcs_dtt_dvv.dvv_trimmed_mean

   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute a sigma-clipped mean: reject pairs whose dv/v deviates from the median by more than dvv_trim_limit robust sigmas (1.4826 x median absolute deviation, small-sample corrected). Needs at least 5 pairs per time step; with fewer pairs it equals the mean.

.. _param-mwcs_dtt_dvv-dvv_trim_limit:

.. confval:: mwcs_dtt_dvv.dvv_trim_limit

   σ · float · default ``3.0``

   Cutoff, in robust sigmas (1.4826 x MAD), for the sigma-clipped (trimmed) mean.

   *Used when dvv_trimmed_mean = Y.*

.. _param-mwcs_dtt_dvv-dvv_percentiles:

.. confval:: mwcs_dtt_dvv.dvv_percentiles

   % · str · default ``5,25,75,95``

   Comma-separated list of percentiles to save (e.g. 5,25,75,95).

.. _param-mwcs_dtt_dvv-dvv_output_percent:

.. confval:: mwcs_dtt_dvv.dvv_output_percent

   bool · default ``Y`` · one of ``Y/N`` · essential

   Output dv/v in percent (multiply slope by 100). If N output as fraction.

.. _param-mwcs_dtt_dvv-dvv_reconstruct:

.. confval:: mwcs_dtt_dvv.dvv_reconstruct

   str · default ``Y`` · one of ``Y/N/deconvolve`` · essential

   With a rolling reference (refstack.ref_begin < 0): Y = invert the measurements (each made against the mean of previous windows) into a dv/v series, as a fixed reference would give; deconvolve = also remove the moving-stack smoothing (ill-posed, relies on dvv_reconstruct_smooth); N = keep the relative measurements. No effect with a fixed reference.

.. _param-mwcs_dtt_dvv-dvv_reconstruct_smooth:

.. confval:: mwcs_dtt_dvv.dvv_reconstruct_smooth

   float · default ``0.01``

   Regularisation of the reconstruction: weight of the second-difference (smoothness) penalty, relative to the median data weight. Larger = smoother, less noise; 0.001-0.1 typical.

   *Used when dvv_reconstruct = Y or deconvolve.*

.. _param-mwcs_dtt_dvv-dvv_reconstruct_anchor:

.. confval:: mwcs_dtt_dvv.dvv_reconstruct_anchor

   str

   Period whose mean dv/v is set to zero, YYYY-MM-DD,YYYY-MM-DD (a rolling reference cannot see a constant). Empty: mean of each pair's whole series = 0. Use the same period for all pairs to compare them.

   *Used when dvv_reconstruct = Y or deconvolve.*


.. _stretching_params:

Stretching
----------

Configuration set category: ``stretching``

.. _param-stretching-stretching_minlag:

.. confval:: stretching.stretching_minlag

   s · float · default ``5.0`` · essential

   Start of the lag window (s): with ``stretching_lag`` = dynamic (default), the margin after the direct wave (distance / ``stretching_v`` + this; autocorrelations start here); with static, the start itself.

.. _param-stretching-stretching_width:

.. confval:: stretching.stretching_width

   s · float · default ``30.0`` · essential

   Length of the lag window (s), from its start.

.. _param-stretching-stretching_lag:

.. confval:: stretching.stretching_lag

   str · default ``dynamic`` · one of ``static/dynamic`` · essential

   dynamic (default): window starts ``stretching_minlag`` after the direct wave, at interstation distance / ``stretching_v`` + ``stretching_minlag``; static: at ``stretching_minlag`` for every pair.

.. _param-stretching-stretching_v:

.. confval:: stretching.stretching_v

   km/s · float · default ``1.0`` · essential

   Velocity of the direct (ballistic) waves the lag window skips in dynamic mode; lower is safer.

   *Used when stretching_lag = dynamic.*

.. _param-stretching-stretching_sides:

.. confval:: stretching.stretching_sides

   str · default ``both`` · one of ``both/left/right`` · essential

   Lags compared: both, left (negative lags) or right (positive lags).

.. _param-stretching-stretching_max:

.. confval:: stretching.stretching_max

   fraction · float · default ``0.02`` · essential

   Largest stretching tested, ± fraction (0.01 = ±1 %). A dv/v beyond it is not found.

.. _param-stretching-stretching_nsteps:

.. confval:: stretching.stretching_nsteps

   int · default ``1000`` · essential

   Number of stretching values tested between −max and +max (resolution 2·max/(nsteps−1)).

.. _param-stretching-stretching_whiten:

.. confval:: stretching.stretching_whiten

   bool · default ``N`` · one of ``Y/N``

   Divide each correlation function (the REF and every stack) by its own smoothed amplitude spectrum in the filter band before measuring: zero phase, so delays are kept; removes the bias of a peaked spectrum and the spurious dv/v of a change of the noise spectrum (see :ref:`whitening_dvv`).

.. _param-stretching-stretching_whiten_smooth:

.. confval:: stretching.stretching_whiten_smooth

   fraction · float · default ``0.1``

   Width of the spectral smoothing and of the band edges, as a fraction of the filter band.

   *Used when stretching_whiten = Y.*


.. _stretching_dvv_params:

Stretching dv/v Aggregate
-------------------------

Configuration set category: ``stretching_dvv``

.. _param-stretching_dvv-dvv_split_pair_type:

.. confval:: stretching_dvv.dvv_split_pair_type

   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by pair type (CC/SC/AC) separately. CC=inter-station; SC=same station different location; AC=autocorrelation.

.. _param-stretching_dvv-dvv_split_components:

.. confval:: stretching_dvv.dvv_split_components

   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by component pair (ZZ/RR/TT/etc) separately.

.. _param-stretching_dvv-dvv_quality_min:

.. confval:: stretching_dvv.dvv_quality_min

   0–1 · float · default ``0.65`` · essential

   Minimum cross-correlation coefficient (Coeff) between stretched reference and data. Pairs below this threshold at a given time step are excluded.

.. _param-stretching_dvv-dvv_weighted_mean:

.. confval:: stretching_dvv.dvv_weighted_mean

   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute 1/Error^2 weighted mean across pairs. Error is the half-width at full maximum of the Gaussian fit.

.. _param-stretching_dvv-dvv_trimmed_mean:

.. confval:: stretching_dvv.dvv_trimmed_mean

   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute a sigma-clipped mean: reject pairs whose dv/v deviates from the median by more than dvv_trim_limit robust sigmas (1.4826 x median absolute deviation, small-sample corrected). Needs at least 5 pairs per time step; with fewer pairs it equals the mean.

.. _param-stretching_dvv-dvv_trim_limit:

.. confval:: stretching_dvv.dvv_trim_limit

   σ · float · default ``3.0``

   Cutoff, in robust sigmas (1.4826 x MAD), for the sigma-clipped (trimmed) mean.

   *Used when dvv_trimmed_mean = Y.*

.. _param-stretching_dvv-dvv_percentiles:

.. confval:: stretching_dvv.dvv_percentiles

   % · str · default ``5,25,75,95``

   Comma-separated list of percentiles to save (e.g. 5,25,75,95).

.. _param-stretching_dvv-dvv_output_percent:

.. confval:: stretching_dvv.dvv_output_percent

   bool · default ``Y`` · one of ``Y/N`` · essential

   Output dv/v in percent: dv/v(%) = (Delta-1)*100. If N output as raw Delta-1 fraction.

.. _param-stretching_dvv-dvv_reconstruct:

.. confval:: stretching_dvv.dvv_reconstruct

   str · default ``Y`` · one of ``Y/N/deconvolve`` · essential

   With a rolling reference (refstack.ref_begin < 0): Y = invert the measurements (each made against the mean of previous windows) into a dv/v series, as a fixed reference would give; deconvolve = also remove the moving-stack smoothing (ill-posed, relies on dvv_reconstruct_smooth); N = keep the relative measurements. No effect with a fixed reference.

.. _param-stretching_dvv-dvv_reconstruct_smooth:

.. confval:: stretching_dvv.dvv_reconstruct_smooth

   float · default ``0.01``

   Regularisation of the reconstruction: weight of the second-difference (smoothness) penalty, relative to the median data weight. Larger = smoother, less noise; 0.001-0.1 typical.

   *Used when dvv_reconstruct = Y or deconvolve.*

.. _param-stretching_dvv-dvv_reconstruct_anchor:

.. confval:: stretching_dvv.dvv_reconstruct_anchor

   str

   Period whose mean dv/v is set to zero, YYYY-MM-DD,YYYY-MM-DD (a rolling reference cannot see a constant). Empty: mean of each pair's whole series = 0. Use the same period for all pairs to compare them.

   *Used when dvv_reconstruct = Y or deconvolve.*


.. _wavelet_params:

Wavelet Coherence
-----------------

Configuration set category: ``wavelet``

.. _param-wavelet-wct_freqmin:

.. confval:: wavelet.wct_freqmin

   Hz · float · default ``0.1`` · essential

   Low end of the wavelet band (Hz). Inside the filter band.

.. _param-wavelet-wct_freqmax:

.. confval:: wavelet.wct_freqmax

   Hz · float · default ``1.0`` · essential

   High end of the wavelet band (Hz). Inside the filter band.

.. _param-wavelet-wct_ns:

.. confval:: wavelet.wct_ns

   int · default ``5`` · essential

   Smoothing of the coherence across frequency: number of neighbouring frequencies of the grid averaged (linear grid: a fixed width in Hz; log grid: 1/wct_vpo octave each).

.. _param-wavelet-wct_nt:

.. confval:: wavelet.wct_nt

   float · default ``0.25`` · essential

   Smoothing of the coherence along time: Gaussian of standard deviation √(2·nt) × scale (0.25 as MATLAB wcoherence). Larger is smoother but mixes neighbouring lags: nt = 5 underestimated dv/v by ~20 % on synthetic tests.

.. _param-wavelet-wct_vpo:

.. confval:: wavelet.wct_vpo

   int · default ``12``

   Voices per octave of the log frequency grid (10–16 are usual for ambient-noise WCT).

   *Used when wct_freq_grid = log.*

.. _param-wavelet-wct_freq_grid:

.. confval:: wavelet.wct_freq_grid

   str · default ``linear`` · one of ``linear/log``

   Frequency grid of the WCT: linear (wct_nptsfreq points) or log (wct_vpo per octave, as MATLAB/Mao et al. 2020). The wavelet dv/v averages over these frequencies: linear puts most points at high frequency, which scatter less, so the averaged dv/v is smoother; log weights every octave the same, so the noisier low frequencies count more (consider dvv_freq_agg = median).

.. _param-wavelet-wct_nptsfreq:

.. confval:: wavelet.wct_nptsfreq

   int · default ``100``

   Number of evenly spaced frequencies of the linear grid between wct_freqmin and wct_freqmax.

   *Used when wct_freq_grid = linear.*

.. _param-wavelet-wct_norm:

.. confval:: wavelet.wct_norm

   bool · default ``Y`` · one of ``Y/N``

   If the REF and CCF are normalized before computing wavelet

.. _param-wavelet-wavelet_type:

.. confval:: wavelet.wavelet_type

   str · default ``('Morlet',6.)``

   Mother wavelet and its parameter, e.g. ('Morlet', 6.) (6 = non-dimensional central angular frequency ω0; Torrence & Compo tabulate their constants for 6).

.. _param-wavelet-wct_compute_dtt:

.. confval:: wavelet.wct_compute_dtt

   bool · default ``Y`` · one of ``Y/N`` · essential

   When True (default), compute dt/t inline during the wavelet step using ALL downstream wavelet_dtt config sets, and write only the compact DTT/ERR/COH output — no intermediate WCT files are stored on disk. This eliminates ~14000x of intermediate storage (a WCT file for a single pair/component/year is ~2.5 GB compressed vs ~175 KB for DTT). Set to False to store the full WCT arrays (WXamp, Wcoh, WXdt) for inspection or to re-run wavelet_dtt separately with different parameters without recomputing the CWT.

.. _param-wavelet-wct_whiten:

.. confval:: wavelet.wct_whiten

   bool · default ``N`` · one of ``Y/N``

   Divide each correlation function (the REF and every stack) by its own smoothed amplitude spectrum in the wavelet band before measuring: zero phase, so delays are kept; removes the bias of a peaked spectrum (dt underestimated) and the spurious dv/v of a change of the noise spectrum (see :ref:`whitening_dvv`).

.. _param-wavelet-wct_whiten_smooth:

.. confval:: wavelet.wct_whiten_smooth

   fraction · float · default ``0.1``

   Width of the spectral smoothing and of the band edges, as a fraction of the wavelet band.

   *Used when wct_whiten = Y.*


.. _wavelet_dtt_params:

Wavelet dt/t
------------

Configuration set category: ``wavelet_dtt``

.. _param-wavelet_dtt-wct_dtt_freqmin:

.. confval:: wavelet_dtt.wct_dtt_freqmin

   Hz · float · default ``0.1`` · essential

   The lower frequency bound to compute the dv/v from the WCT

.. _param-wavelet_dtt-wct_dtt_freqmax:

.. confval:: wavelet_dtt.wct_dtt_freqmax

   Hz · float · default ``1.0`` · essential

   The upper frequency bound to compute the dv/v from the WCT

.. _param-wavelet_dtt-wct_minlag:

.. confval:: wavelet_dtt.wct_minlag

   s · float · default ``5.0`` · essential

   Start of the lag window (s): with ``wct_lag`` = dynamic (default), the margin after the direct wave (distance / ``wct_v`` + this; autocorrelations start here); with static, the start itself.

.. _param-wavelet_dtt-wct_lag:

.. confval:: wavelet_dtt.wct_lag

   str · default ``dynamic`` · one of ``static/dynamic`` · essential

   dynamic (default): window starts ``wct_minlag`` after the direct wave, at interstation distance / ``wct_v`` + ``wct_minlag``; static: at ``wct_minlag`` for every pair.

.. _param-wavelet_dtt-wct_v:

.. confval:: wavelet_dtt.wct_v

   km/s · float · default ``1.0`` · essential

   Velocity of the direct (ballistic) waves the lag window skips in dynamic mode; lower is safer.

   *Used when wct_lag = dynamic.*

.. _param-wavelet_dtt-wct_sides:

.. confval:: wavelet_dtt.wct_sides

   str · default ``both`` · one of ``both/left/right`` · essential

   Which lags to use: both, left (negative lags) or right (positive lags)

.. _param-wavelet_dtt-wct_mincoh:

.. confval:: wavelet_dtt.wct_mincoh

   0–1 · float · default ``0.0`` · essential

   Points with a lower wavelet coherence are left out of the dt/t fit (0–1).

.. _param-wavelet_dtt-wct_maxdtt:

.. confval:: wavelet_dtt.wct_maxdtt

   fraction · float · default ``0.02`` · essential

   WCT points with abs(dt/t) above this are left out of the dt/t fit (fraction; 0.02 = 2 %), as mwcs_dtt.dtt_maxdtt for MWCS. A larger dv/v is rejected: raise it for large changes.

.. _param-wavelet_dtt-wct_codacycles:

.. confval:: wavelet_dtt.wct_codacycles

   periods · int · default ``5`` · essential

   Width of the lag window in periods of each frequency: lag_min … lag_min + N·period.

.. _param-wavelet_dtt-wct_min_nonzero:

.. confval:: wavelet_dtt.wct_min_nonzero

   fraction · float · default ``0.1``

   Minimum fraction of the coda samples with a non-zero weight for a frequency to be fitted (0.1 = 10 %).


.. _wavelet_dtt_dvv_params:

Wavelet dv/v Aggregate
----------------------

Configuration set category: ``wavelet_dtt_dvv``

.. _param-wavelet_dtt_dvv-dvv_freqmin:

.. confval:: wavelet_dtt_dvv.dvv_freqmin

   Hz · float · default ``0.1`` · essential

   Lower frequency bound (Hz) for dv/v extraction from the WCT-DTT output. Can be a subset of the parent wct_dtt computation band — enables multi-band analysis from one broadband WCT run.

.. _param-wavelet_dtt_dvv-dvv_freqmax:

.. confval:: wavelet_dtt_dvv.dvv_freqmax

   Hz · float · default ``1.0`` · essential

   Upper frequency bound (Hz) for dv/v extraction. Multiple wavelet_dtt_dvv configsets with different freqmin/freqmax can be linked to the same wct_dtt step.

.. _param-wavelet_dtt_dvv-dvv_freq_agg:

.. confval:: wavelet_dtt_dvv.dvv_freq_agg

   str · default ``mean`` · one of ``mean/median`` · essential

   How to collapse the frequency dimension to a scalar dv/v time series: mean or median over the selected band.

.. _param-wavelet_dtt_dvv-dvv_quality_min:

.. confval:: wavelet_dtt_dvv.dvv_quality_min

   0–1 · float · default ``0.5``

   Minimum wavelet coherence (coh) to include a time-frequency cell before frequency averaging. Cells below this threshold are masked.

.. _param-wavelet_dtt_dvv-dvv_split_pair_type:

.. confval:: wavelet_dtt_dvv.dvv_split_pair_type

   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by pair type (CC/SC/AC) separately. CC=inter-station; SC=same station different location; AC=autocorrelation.

.. _param-wavelet_dtt_dvv-dvv_split_components:

.. confval:: wavelet_dtt_dvv.dvv_split_components

   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by component pair (ZZ/RR/TT/etc) separately.

.. _param-wavelet_dtt_dvv-dvv_weighted_mean:

.. confval:: wavelet_dtt_dvv.dvv_weighted_mean

   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute 1/err^2 weighted mean across pairs after frequency averaging.

.. _param-wavelet_dtt_dvv-dvv_trimmed_mean:

.. confval:: wavelet_dtt_dvv.dvv_trimmed_mean

   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute a sigma-clipped mean: reject pairs whose dv/v deviates from the median by more than dvv_trim_limit robust sigmas (1.4826 x median absolute deviation, small-sample corrected). Needs at least 5 pairs per time step; with fewer pairs it equals the mean.

.. _param-wavelet_dtt_dvv-dvv_trim_limit:

.. confval:: wavelet_dtt_dvv.dvv_trim_limit

   σ · float · default ``3.0``

   Cutoff, in robust sigmas (1.4826 x MAD), for the sigma-clipped (trimmed) mean.

   *Used when dvv_trimmed_mean = Y.*

.. _param-wavelet_dtt_dvv-dvv_percentiles:

.. confval:: wavelet_dtt_dvv.dvv_percentiles

   % · str · default ``5,25,75,95``

   Comma-separated list of percentiles to save (e.g. 5,25,75,95).

.. _param-wavelet_dtt_dvv-dvv_output_percent:

.. confval:: wavelet_dtt_dvv.dvv_output_percent

   bool · default ``Y`` · one of ``Y/N`` · essential

   Y: dv/v in percent; N: as a fraction.

.. _param-wavelet_dtt_dvv-dvv_reconstruct:

.. confval:: wavelet_dtt_dvv.dvv_reconstruct

   str · default ``Y`` · one of ``Y/N/deconvolve`` · essential

   With a rolling reference (refstack.ref_begin < 0): Y = invert the measurements (each made against the mean of previous windows) into a dv/v series, as a fixed reference would give; deconvolve = also remove the moving-stack smoothing (ill-posed, relies on dvv_reconstruct_smooth); N = keep the relative measurements. No effect with a fixed reference.

.. _param-wavelet_dtt_dvv-dvv_reconstruct_smooth:

.. confval:: wavelet_dtt_dvv.dvv_reconstruct_smooth

   float · default ``0.01``

   Regularisation of the reconstruction: weight of the second-difference (smoothness) penalty, relative to the median data weight. Larger = smoother, less noise; 0.001-0.1 typical.

   *Used when dvv_reconstruct = Y or deconvolve.*

.. _param-wavelet_dtt_dvv-dvv_reconstruct_anchor:

.. confval:: wavelet_dtt_dvv.dvv_reconstruct_anchor

   str

   Period whose mean dv/v is set to zero, YYYY-MM-DD,YYYY-MM-DD (a rolling reference cannot see a constant). Empty: mean of each pair's whole series = 0. Use the same period for all pairs to compare them.

   *Used when dvv_reconstruct = Y or deconvolve.*


.. _psd_params:

PSD
---

Configuration set category: ``psd``

.. _param-psd-psd_components:

.. confval:: psd.psd_components

   str · default ``E,N,Z`` · essential

   Components to process for PSD, defaults to [E,N,Z], but can be any comma separated list (e.g. 'Z,E,N')

.. _param-psd-psd_ppsd_length:

.. confval:: psd.psd_ppsd_length

   s · float · default ``3600.0`` · essential

   Length of data segments passed to psd in seconds. In the paper by McNamara et al (2004) a value of 3600 (1 hour) was chosen. Longer segments increase the upper limit of analyzed periods but decrease the number of analyzed segments.

.. _param-psd-psd_ppsd_overlap:

.. confval:: psd.psd_ppsd_overlap

   fraction · float · default ``0.0``

   Overlap of segments passed to psd. Overlap may take values between 0 and 1 and is given as fraction of the length of one segment, e.g. `psd_ppsd_length=3600` and `psd_ppsd_overlap=0.5` result in an overlap of 1800s of the segments.

.. _param-psd-psd_ppsd_period_smoothing_width_octaves:

.. confval:: psd.psd_ppsd_period_smoothing_width_octaves

   octaves · float · default ``0.125``

   Width of the smoothing around each central period, in octaves (1 = one full octave). Finer than ObsPy's default (1) on purpose.

.. _param-psd-psd_ppsd_period_step_octaves:

.. confval:: psd.psd_ppsd_period_step_octaves

   octaves · float · default ``0.0125``

   Step between central periods, in octaves (0.125 = one value every 1/8 octave). Finer than ObsPy's default (0.125) on purpose.

.. _param-psd-psd_ppsd_period_limits:

.. confval:: psd.psd_ppsd_period_limits

   s · eval · default ``(0.01,100)`` · essential

   Set custom lower and upper end of period range (e.g. ``(0.01, 100)`` seconds). The specified lower end of period range will be set as the central period of the first bin (geometric mean of left/right edges of smoothing interval). At the upper end of the specified period range, no more additional bins will be added after the bin whose center frequency exceeds the given upper end for the first time. The upper end is limited to (2^(w/2) − 2^(−w/2)) × T_seg, with w the smoothing width (octaves) and T_seg ≈ psd_ppsd_length/4 to /8 (ObsPy's FFT segments): beyond, no FFT bin falls in the smoothing interval (~70 s for the defaults at 20 Hz). The PSD step uses the smaller of the two.

.. _param-psd-psd_ppsd_db_bins:

.. confval:: psd.psd_ppsd_db_bins

   dB · eval · default ``(-200, -50, 1.)``

   Specify the lower and upper boundary and the width of the db bins. The bin width might get adjusted to fit a number of equally spaced bins in between the given boundaries.


.. _psd_rms_params:

PSD RMS
-------

Configuration set category: ``psd_rms``

.. _param-psd_rms-psd_rms_frequency_ranges:

.. confval:: psd_rms.psd_rms_frequency_ranges

   Hz · eval · default ``[(1.0, 20.0), (4.0, 14.0), (4.0, 40.0), (4.0, 9.0)]`` · essential

   Specify the frequency bounds (in Hz) to compute the RMS from PSDs

.. _param-psd_rms-psd_rms_type:

.. confval:: psd_rms.psd_rms_type

   str · default ``DISP`` · one of ``DISP/VEL/ACC`` · essential

   Ground-motion unit of the RMS: DISP (displacement), VEL (velocity) or ACC (acceleration).

