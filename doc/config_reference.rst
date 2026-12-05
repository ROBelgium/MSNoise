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

``response_path``
   str · default ``inventory`` · essential

   Instrument correction file(s) location (path relative to db.ini), defaults to './inventory', i.e. a subfolder in the current project folder. All files in that folder will be parsed.

.. _param-global-startdate:

``startdate``
   str · default ``1970-01-01`` · essential

   Start Date to process: [1970-01-01]='since beginning of the archive'

.. _param-global-enddate:

``enddate``
   str · default ``2100-01-01`` · essential

   End Date to process: [2100-01-01]='No end'

.. _param-global-crondays:

``crondays``
   days · str · default ``1``

   Number of days to monitor with scan_archive, typically used in cron (should be a float representing a number of days, or a string designating weeks, days, and/or hours using the format 'Xw Xd Xh')

.. _param-global-plugins:

``plugins``
   str

   Comma separated list of plugin names. Plugins names should be importable Python modules.

.. _param-global-hpc:

``hpc``
   bool · default ``N`` · one of ``Y/N``

   Is MSNoise going to run on an HPC?

.. _param-global-output_folder:

``output_folder``
   str · default ``OUTPUT`` · essential

   Folder in which all the results will be output (base of the folder structure)

.. _param-global-fdsn_retries:

``fdsn_retries``
   int · default ``3``

   Number of retry attempts for transient FDSN/EIDA network errors (timeout etc)

.. _param-global-fdsn_min_coverage:

``fdsn_min_coverage``
   fraction · float · default ``0.5``

   Minimum fraction of the requested time window that must be returned by FDSN/EIDA for the job to succeed (0.0-1.0)

.. _param-global-fdsn_keep_raw:

``fdsn_keep_raw``
   bool · default ``N`` · one of ``Y/N``

   Y: cache raw fetched waveforms to _output/raw/<date>/ for re-use by other preprocess configsets without re-fetching


.. _preprocess_params:

Preprocessing
-------------

Configuration set category: ``preprocess``

.. _param-preprocess-cc_sampling_rate:

``cc_sampling_rate``
   Hz · float · default ``20.0`` · essential

   Sampling Rate for the CrossCorrelation (in Hz)

.. _param-preprocess-resampling_method:

``resampling_method``
   str · default ``Decimate`` · one of ``Lanczos/Decimate`` · essential

   Resampling method

.. _param-preprocess-preprocess_lowpass:

``preprocess_lowpass``
   Hz · float · default ``8.0`` · essential

   Preprocessing Low-pass value (in Hz)

.. _param-preprocess-preprocess_highpass:

``preprocess_highpass``
   Hz · float · default ``0.01`` · essential

   Preprocessing High-pass value (in Hz)

.. _param-preprocess-preprocess_max_gap:

``preprocess_max_gap``
   s · float · default ``10.0``

   Preprocessing maximum gap length that will be filled by interpolation (in seconds)

.. _param-preprocess-preprocess_taper_length:

``preprocess_taper_length``
   s · float · default ``20.0``

   Duration of the taper applied at the beginning and end of trace during the preprocessing, to allow highpass filtering (in seconds)

.. _param-preprocess-remove_response:

``remove_response``
   bool · default ``N`` · one of ``Y/N`` · essential

   Remove instrument response

.. _param-preprocess-response_prefilt:

``response_prefilt``
   Hz · eval · default ``(0.005, 0.006, 30.0, 35.0)``

   Remove instrument correction pre-filter (in Hz, see <a href='https://docs.obspy.org/packages/autogen/obspy.core.trace.Trace.remove_response.html' target="_blank">ObsPy Doc</a> for what it means.)

.. _param-preprocess-preprocess_components:

``preprocess_components``
   str · default ``E,N,Z`` · essential

   Components to preprocess: ``Z`` only is enough for ZZ Cross-Correlation (CC) jobs, while ``E,N,Z`` is needed if e.g. SC jobs are desired.


.. _cc_params:

Cross-Correlation
-----------------

Configuration set category: ``cc``

.. _param-cc-cc_sampling_rate:

``cc_sampling_rate``
   Hz · float · default ``20.0``

   Sampling Rate for the CrossCorrelation (in Hz)

.. _param-cc-cc_normalisation:

``cc_normalisation``
   str · default ``NO`` · one of ``NO/POW/MAX/ABSMAX`` · essential

   Normalisation method for individual `corr_duration`) CCFs, default is not normalized (NO), but can be normalized based on the power of the two traces (POW), or by the maximum (MAX) or absolute maximum (ABSMAX) of the CCF

.. _param-cc-maxlag:

``maxlag``
   s · float · default ``120.0`` · essential

   Maximum lag (in seconds)

.. _param-cc-corr_duration:

``corr_duration``
   s · float · default ``1800.0`` · essential

   Data windows to correlate (in seconds)

.. _param-cc-overlap:

``overlap``
   fraction · float · default ``0.0`` · essential

   Amount of overlap between data windows [0:1]

.. _param-cc-winsorizing:

``winsorizing``
   × RMS · float · default ``3.0`` · essential

   Winsorizing at N time RMS, 0 disables winsorizing, -1 enables 1-bit normalization, -2 enables running absolute mean normalization (RAMN, Bensen et al. 2007)

.. _param-cc-ramn_window:

``ramn_window``
   s · float · default ``10.0``

   RAMN window half-length in seconds (used when winsorizing=-2); rule of thumb: about a quarter of the maximum target period (full window about half the maximum period, Bensen et al. 2007)

.. _param-cc-ramn_eqfilt:

``ramn_eqfilt``
   Hz · str

   Optional earthquake-band filter 'fmin,fmax' in Hz: RAMN weights are computed on a bandpassed copy of the trace (Bensen et al. 2007 eq. 2); empty = weights from the raw trace

.. _param-cc-whitening:

``whitening``
   str · default ``A`` · one of ``A/N/C`` · essential

   Whiten Traces before cross-correlation: [A]ll (except for autocorr), [N]one, or only if [C]omponents are different

.. _param-cc-whitening_type:

``whitening_type``
   str · default ``B`` · one of ``B/PSD/HANN`` · essential

   Type of spectral whitening function to use: [B]rutal (amplitude to 1.0), divide spectrum by its [PSD] or by band-passing the white spectrum with a hanning-window [HANN]. B and HANN normalise each component separately: for rotated components (msnoise cc rotate) use whitening=N.

.. _param-cc-clip_after_whiten:

``clip_after_whiten``
   bool · default ``N`` · one of ``Y/N``

   Do the clipping (winsorizing) after whitening?

.. _param-cc-stack_method:

``stack_method``
   str · default ``linear`` · one of ``linear/pws/tfpws``

   Stack Method: Linear Mean or Phase Weighted Stack or Time-Frequency Phase Weighted Stack

.. _param-cc-pws_timegate:

``pws_timegate``
   s · float · default ``10.0``

   If ``stack_method`` ='pws', width of the smoothing (in seconds)

.. _param-cc-pws_power:

``pws_power``
   float · default ``2.0``

   If ``stack_method`` is ``pws`` or ``tfpws``, power of the coherence weight

.. _param-cc-tfpws_nscales:

``tfpws_nscales``
   int · default ``20``

   Number of log-spaced CWT scales for tf-PWS daily stacking (``stack_method`` = tfpws only)

.. _param-cc-components_to_compute:

``components_to_compute``
   str · default ``ZZ`` · essential

   List (comma separated) of components to compute between two different stations

.. _param-cc-cc_type:

``cc_type``
   str · default ``CC`` · one of ``CC/PCC``

   Cross-Correlation type: CC for classical FFT-based correlation ; PCC for Phase Crosse Correlation (FastPCC's PCC2, Ventosa et al)

.. _param-cc-components_to_compute_single_station:

``components_to_compute_single_station``
   str · essential

   List (comma separated) of components within a single station. ZZ would be the autocorrelation of Z component, while ZE or ZN are the cross-components. Defaults to [], no single-station computations are done.

.. _param-cc-cc_type_single_station_AC:

``cc_type_single_station_AC``
   str · default ``CC`` · one of ``CC/PCC``

   Auto-Correlation type (same as for cc_type)

.. _param-cc-cc_type_single_station_SC:

``cc_type_single_station_SC``
   str · default ``CC`` · one of ``CC/PCC``

   Cross-Correlation type for Cross-Components (same as for cc_type: CC or PCC)

.. _param-cc-keep_all:

``keep_all``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Keep all cross-corr (length: ``corr_duration``)

.. _param-cc-keep_days:

``keep_days``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Keep all daily cross-corr

.. _param-cc-cc_taper_fraction:

``cc_taper_fraction``
   fraction · float · default ``0.04``

   Fraction of each trace to taper (cosine) before cross-correlation. Applied symmetrically to both ends. Standard seismological convention is 0.04 (4%). Range: 0.0 (no taper) to 0.5 (full Hann window).

.. _param-cc-rotation_components:

``rotation_components``
   str

   Rotated component CCFs produced by 'msnoise cc rotate' and picked up by downstream steps; empty (default) = no rotated components. Set e.g. 'ZZ,ZR,ZT,RZ,RR,RT,TZ,TR,TT' to enable them

.. _param-cc-rotation_azimuth_single_station:

``rotation_azimuth_single_station``
   ° · float · default ``0.0``

   Reference azimuth (deg from North) used on both sides for single-station (A:A) tensor rotation

.. _param-cc-whitening_psd_share:

``whitening_psd_share``
   str · default ``ZEN`` · one of ``ZEN/EN``

   Components whose PSDs are averaged into a shared PSD before PSD whitening, preserving their relative amplitudes (EN = legacy E/N-only sharing)


.. _filter_params:

Filters
-------

Configuration set category: ``filter``

.. _param-filter-freqmin:

``freqmin``
   Hz · float · default ``0.1`` · essential

   Lower frequency bound (Hz)

.. _param-filter-freqmax:

``freqmax``
   Hz · float · default ``1.0`` · essential

   Upper frequency bound (Hz)

.. _param-filter-CC:

``CC``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute cross-correlation between different stations

.. _param-filter-SC:

``SC``
   bool · default ``N`` · one of ``Y/N`` · essential

   Compute cross-correlation between different components of same station

.. _param-filter-AC:

``AC``
   bool · default ``N`` · one of ``Y/N`` · essential

   Compute auto-correlation from single station components

.. _param-filter-used:

``used``
   bool · default ``Y`` · one of ``Y/N`` · **deprecated (not used)**

   Whether this filter is active


.. _stack_params:

Moving Stack
------------

Configuration set category: ``stack``

.. _param-stack-stack_method:

``stack_method``
   str · default ``linear`` · one of ``linear/pws/tfpws`` · essential

   Stack Method: Linear Mean or Phase Weighted Stack

.. _param-stack-pws_timegate:

``pws_timegate``
   s · float · default ``10.0``

   If ``stack_method`` ='pws', width of the smoothing (in seconds)

.. _param-stack-pws_power:

``pws_power``
   float · default ``2.0``

   If ``stack_method`` ="pws", Power of the Weighting

.. _param-stack-mov_stack:

``mov_stack``
   timedelta · eval · default ``(('1D','1D'))`` · essential

   A list of two parameters: the time to "roll" over (default 1 day) and the granularity (step) of the resulting stacked CCFs (default 1 day) to stack for the Moving-window stacks. This can be a list of tuples, e.g. (('1d','1d'),('2d','1d')) corresponds to the MSNoise 1.6 "1,2" before. Time deltas can be anything pandas can interpret ("d", "min", "sec", etc).

.. _param-stack-wienerfilt:

``wienerfilt``
   bool · default ``N`` · one of ``Y/N``

   Apply wiener filter before stacking? Y[N]

.. _param-stack-wiener_mlen:

``wiener_mlen``
   timedelta · str · default ``24h``

   Smoothing along date axis (time delta)

.. _param-stack-wiener_nlen:

``wiener_nlen``
   timedelta · str · default ``0.5s``

   Smoothing along lag time axis (time delta)

.. _param-stack-tfpws_nscales:

``tfpws_nscales``
   int · default ``20``

   Number of log-spaced CWT scales spanning freqmin–freqmax for tf-PWS stacking (``stack_method`` = tfpws only)

.. _param-stack-wiener_mode:

``wiener_mode``
   str · default ``scipy`` · one of ``scipy/adaptive``

   Wiener filter implementation: scipy (original) or adaptive (centred odd box, reflected edges, timestamp-aware gap segmentation)


.. _refstack_params:

Reference Stack
---------------

Configuration set category: ``refstack``

.. _param-refstack-ref_begin:

``ref_begin``
   str · default ``1970-01-01`` · essential

   Start of REF period. Absolute date (YYYY-MM-DD) OR negative integer for rolling-index mode (e.g. -5 means 5 windows before current)

.. _param-refstack-ref_end:

``ref_end``
   str · default ``2100-01-01`` · essential

   End of REF period. Absolute date (YYYY-MM-DD) OR negative integer, inclusive (-1 = previous window; 0 is treated as -1). With moving stacks longer than their step, use ref_end <= -(window/step) to keep the current days out of the reference. Must be >= ref_begin.

.. _param-refstack-stack_method:

``stack_method``
   str · default ``linear`` · one of ``linear/pws/tfpws`` · essential

   Stack method for REF computation (Mode A only)

.. _param-refstack-pws_timegate:

``pws_timegate``
   s · float · default ``10.0``

   If stack_method=pws: smoothing width in seconds (Mode A only)

.. _param-refstack-pws_power:

``pws_power``
   float · default ``2.0``

   If stack_method=pws: power of the weighting (Mode A only)

.. _param-refstack-wienerfilt:

``wienerfilt``
   bool · default ``N`` · one of ``Y/N``

   Apply Wiener filter to daily CCFs before REF stacking (Mode A only). Y/N

.. _param-refstack-wiener_mlen:

``wiener_mlen``
   timedelta · str · default ``24h``

   Wiener smoothing along date axis (time delta, e.g. 24h)

.. _param-refstack-wiener_nlen:

``wiener_nlen``
   timedelta · str · default ``0.5s``

   Wiener smoothing along lag-time axis (time delta, e.g. 0.5s)

.. _param-refstack-tfpws_nscales:

``tfpws_nscales``
   int · default ``20``

   Number of log-spaced CWT scales spanning freqmin–freqmax for tf-PWS stacking (``stack_method`` = tfpws only)

.. _param-refstack-wiener_mode:

``wiener_mode``
   str · default ``scipy`` · one of ``scipy/adaptive``

   Wiener filter implementation: scipy (original) or adaptive (centred odd box, reflected edges, timestamp-aware gap segmentation)


.. _mwcs_params:

MWCS
----

Configuration set category: ``mwcs``

.. _param-mwcs-freqmin:

``freqmin``
   Hz · float · default ``0.1`` · essential

   The lower frequency bound to apply MWCS

.. _param-mwcs-freqmax:

``freqmax``
   Hz · float · default ``1.0`` · essential

   The upper frequency bound to apply MWCS

.. _param-mwcs-mwcs_wlen:

``mwcs_wlen``
   s · float · default ``10.0`` · essential

   Window length to perform MWCS

.. _param-mwcs-mwcs_step:

``mwcs_step``
   s · float · default ``2.0`` · essential

   Step of the windowing procedure in MWCS


.. _mwcs_dtt_params:

MWCS dt/t
---------

Configuration set category: ``mwcs_dtt``

.. _param-mwcs_dtt-dtt_minlag:

``dtt_minlag``
   s · float · default ``5.0`` · essential

   Minimum lag time

.. _param-mwcs_dtt-dtt_width:

``dtt_width``
   s · float · default ``30.0`` · essential

   Width of the time lag window

.. _param-mwcs_dtt-dtt_lag:

``dtt_lag``
   str · default ``static`` · one of ``static/dynamic`` · essential

   How is the lag window defined for MWCS

.. _param-mwcs_dtt-dtt_v:

``dtt_v``
   km/s · float · default ``1.0`` · essential

   What velocity to use to avoid ballistic waves

.. _param-mwcs_dtt-dtt_sides:

``dtt_sides``
   str · default ``both`` · one of ``both/left/right`` · essential

   Which sides to use

.. _param-mwcs_dtt-dtt_mincoh:

``dtt_mincoh``
   0–1 · float · default ``0.5`` · essential

   Minimum coherence on dt measurement

.. _param-mwcs_dtt-dtt_maxerr:

``dtt_maxerr``
   s · float · default ``1.0`` · essential

   Maximum error on dt measurement

.. _param-mwcs_dtt-dtt_maxdtt:

``dtt_maxdtt``
   fraction · float · default ``1.0`` · essential

   Maximum dt/t value


.. _mwcs_dtt_dvv_params:

MWCS dv/v Aggregate
-------------------

Configuration set category: ``mwcs_dtt_dvv``

.. _param-mwcs_dtt_dvv-dvv_split_pair_type:

``dvv_split_pair_type``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Split dv/v by pair type (CC/SC/AC) separately. CC=inter-station; SC=same station different location; AC=autocorrelation.

.. _param-mwcs_dtt_dvv-dvv_split_components:

``dvv_split_components``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Split dv/v by component pair (ZZ/RR/TT/etc) separately.

.. _param-mwcs_dtt_dvv-dvv_cc_value:

``dvv_cc_value``
   str · default ``m`` · one of ``m/m0``

   dv/v column to use for CC (inter-station) pairs. m=free-intercept slope; m0=forced-through-zero slope.

.. _param-mwcs_dtt_dvv-dvv_cc_error:

``dvv_cc_error``
   str · default ``em`` · one of ``em/em0``

   Error column for CC pairs. Must match dvv_cc_value: em for m; em0 for m0.

.. _param-mwcs_dtt_dvv-dvv_sc_value:

``dvv_sc_value``
   str · default ``m0`` · one of ``m/m0``

   dv/v column for SC (single-station different location) pairs. m0 recommended: no clock error expected.

.. _param-mwcs_dtt_dvv-dvv_sc_error:

``dvv_sc_error``
   str · default ``em0`` · one of ``em/em0``

   Error column for SC pairs.

.. _param-mwcs_dtt_dvv-dvv_ac_value:

``dvv_ac_value``
   str · default ``m0`` · one of ``m/m0``

   dv/v column for AC (autocorrelation) pairs. m0 recommended: no clock error expected.

.. _param-mwcs_dtt_dvv-dvv_ac_error:

``dvv_ac_error``
   str · default ``em0`` · one of ``em/em0``

   Error column for AC pairs.

.. _param-mwcs_dtt_dvv-dvv_quality_min:

``dvv_quality_min``
   0–1 · float · default ``0.0`` · essential

   Minimum mean coherence (mcoh) to include a pair at a given time step. Set to 0 to disable.

.. _param-mwcs_dtt_dvv-dvv_weighted_mean:

``dvv_weighted_mean``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute 1/error^2 weighted mean across pairs.

.. _param-mwcs_dtt_dvv-dvv_trimmed_mean:

``dvv_trimmed_mean``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute a sigma-clipped mean: reject pairs whose dv/v deviates from the median by more than dvv_trim_limit robust sigmas (1.4826 x median absolute deviation, small-sample corrected). Needs at least 5 pairs per time step; with fewer pairs it equals the mean.

.. _param-mwcs_dtt_dvv-dvv_trim_limit:

``dvv_trim_limit``
   σ · float · default ``3.0``

   Cutoff, in robust sigmas (1.4826 x MAD), for the sigma-clipped (trimmed) mean.

.. _param-mwcs_dtt_dvv-dvv_percentiles:

``dvv_percentiles``
   % · str · default ``5,25,75,95``

   Comma-separated list of percentiles to save (e.g. 5,25,75,95).

.. _param-mwcs_dtt_dvv-dvv_output_percent:

``dvv_output_percent``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Output dv/v in percent (multiply slope by 100). If N output as fraction.


.. _stretching_params:

Stretching
----------

Configuration set category: ``stretching``

.. _param-stretching-stretching_minlag:

``stretching_minlag``
   s · float · default ``5.0`` · essential

   Minimum lag time

.. _param-stretching-stretching_width:

``stretching_width``
   s · float · default ``30.0`` · essential

   Width of the time lag window

.. _param-stretching-stretching_lag:

``stretching_lag``
   str · default ``static`` · one of ``static/dynamic`` · essential

   How the lag window is defined for stretching

.. _param-stretching-stretching_v:

``stretching_v``
   km/s · float · default ``1.0`` · essential

   What velocity to use to avoid ballistic waves

.. _param-stretching-stretching_sides:

``stretching_sides``
   str · default ``both`` · one of ``both/left/right`` · essential

   Which sides to use

.. _param-stretching-stretching_max:

``stretching_max``
   fraction · float · default ``0.02`` · essential

   Maximum stretching coefficient

.. _param-stretching-stretching_nsteps:

``stretching_nsteps``
   int · default ``1000`` · essential

   Number of stretching steps


.. _stretching_dvv_params:

Stretching dv/v Aggregate
-------------------------

Configuration set category: ``stretching_dvv``

.. _param-stretching_dvv-dvv_split_pair_type:

``dvv_split_pair_type``
   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by pair type (CC/SC/AC) separately. CC=inter-station; SC=same station different location; AC=autocorrelation.

.. _param-stretching_dvv-dvv_split_components:

``dvv_split_components``
   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by component pair (ZZ/RR/TT/etc) separately.

.. _param-stretching_dvv-dvv_quality_min:

``dvv_quality_min``
   0–1 · float · default ``0.65`` · essential

   Minimum cross-correlation coefficient (Coeff) between stretched reference and data. Pairs below this threshold at a given time step are excluded.

.. _param-stretching_dvv-dvv_weighted_mean:

``dvv_weighted_mean``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute 1/Error^2 weighted mean across pairs. Error is the half-width at full maximum of the Gaussian fit.

.. _param-stretching_dvv-dvv_trimmed_mean:

``dvv_trimmed_mean``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute a sigma-clipped mean: reject pairs whose dv/v deviates from the median by more than dvv_trim_limit robust sigmas (1.4826 x median absolute deviation, small-sample corrected). Needs at least 5 pairs per time step; with fewer pairs it equals the mean.

.. _param-stretching_dvv-dvv_trim_limit:

``dvv_trim_limit``
   σ · float · default ``3.0``

   Cutoff, in robust sigmas (1.4826 x MAD), for the sigma-clipped (trimmed) mean.

.. _param-stretching_dvv-dvv_percentiles:

``dvv_percentiles``
   % · str · default ``5,25,75,95``

   Comma-separated list of percentiles to save (e.g. 5,25,75,95).

.. _param-stretching_dvv-dvv_output_percent:

``dvv_output_percent``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Output dv/v in percent: dv/v(%) = (Delta-1)*100. If N output as raw Delta-1 fraction.


.. _wavelet_params:

Wavelet Coherence
-----------------

Configuration set category: ``wavelet``

.. _param-wavelet-wct_freqmin:

``wct_freqmin``
   Hz · float · default ``0.1`` · essential

   The lower frequency bound to apply WCT

.. _param-wavelet-wct_freqmax:

``wct_freqmax``
   Hz · float · default ``1.0`` · essential

   The upper frequency bound to apply WCT

.. _param-wavelet-wct_ns:

``wct_ns``
   float · default ``5`` · essential

   Smoothing parameter in frequency

.. _param-wavelet-wct_nt:

``wct_nt``
   float · default ``5`` · essential

   Smoothing parameter in time

.. _param-wavelet-wct_vpo:

``wct_vpo``
   float · default ``12`` · essential

   Voices per octave: controls the scale resolution of the CWT. Values of 10-12 are standard in ambient-noise WCT literature and give adequate time-frequency resolution for dv/v measurements. 20 (old default) is very fine and rarely changes results while tripling computation time. Default reduced from 20 to 12.

.. _param-wavelet-wct_nptsfreq:

``wct_nptsfreq``
   int · default ``100``

   Number of frequency points sampled linearly between wct_freqmin and wct_freqmax. Because adjacent wavelet scales are correlated over ~1/vpo octaves, having more points than ~vpo*(log2(freqmax/freqmin)) adds no independent information. For a 0.1-1.0 Hz band at vpo=12 that is ~40 independent scales; 100 points is a safe over-sample. Default reduced from 300 (overkill).

.. _param-wavelet-wct_norm:

``wct_norm``
   bool · default ``Y`` · one of ``Y/N``

   If the REF and CCF are normalized before computing wavelet

.. _param-wavelet-wavelet_type:

``wavelet_type``
   str · default ``('Morlet',6.)``

   Type of wavelet function used

.. _param-wavelet-wct_compute_dtt:

``wct_compute_dtt``
   bool · default ``Y`` · one of ``Y/N`` · essential

   When True (default), compute dt/t inline during the wavelet step using ALL downstream wavelet_dtt config sets, and write only the compact DTT/ERR/COH output — no intermediate WCT files are stored on disk. This eliminates ~14000x of intermediate storage (a WCT file for a single pair/component/year is ~2.5 GB compressed vs ~175 KB for DTT). Set to False to store the full WCT arrays (WXamp, Wcoh, WXdt) for inspection or to re-run wavelet_dtt separately with different parameters without recomputing the CWT.


.. _wavelet_dtt_params:

Wavelet dt/t
------------

Configuration set category: ``wavelet_dtt``

.. _param-wavelet_dtt-wct_dtt_freqmin:

``wct_dtt_freqmin``
   Hz · float · default ``0.1`` · essential

   The lower frequency bound to compute the dv/v from the WCT

.. _param-wavelet_dtt-wct_dtt_freqmax:

``wct_dtt_freqmax``
   Hz · float · default ``1.0`` · essential

   The upper frequency bound to compute the dv/v from the WCT

.. _param-wavelet_dtt-wct_minlag:

``wct_minlag``
   s · float · default ``5.0`` · essential

   Minimum lag time

.. _param-wavelet_dtt-wct_width:

``wct_width``
   s · float · default ``30.0`` · **deprecated (not used)**

   Not used: the lag window is wct_codacycles periods long, starting at the minimum lag (kept for compatibility).

.. _param-wavelet_dtt-wct_lag:

``wct_lag``
   str · default ``static`` · one of ``static/dynamic`` · essential

   How is the lag window defined for WCT

.. _param-wavelet_dtt-wct_v:

``wct_v``
   km/s · float · default ``1.0``

   Velocity parameter used for dynamic lag calculation

.. _param-wavelet_dtt-wct_sides:

``wct_sides``
   str · default ``both`` · one of ``both/left/right`` · essential

   Which lags to use: both, left (negative lags) or right (positive lags)

.. _param-wavelet_dtt-wct_mincoh:

``wct_mincoh``
   0–1 · float · default ``0.0`` · essential

   Minimum coherence on dt measurement

.. _param-wavelet_dtt-wct_maxdt:

``wct_maxdt``
   s · float · default ``1.0`` · essential

   Maximum dt values

.. _param-wavelet_dtt-wct_codacycles:

``wct_codacycles``
   periods · int · default ``5`` · essential

   Number of cycles of period

.. _param-wavelet_dtt-wct_min_nonzero:

``wct_min_nonzero``
   % · float · default ``0.1``

   Percentage of data points with non-zero weighting


.. _wavelet_dtt_dvv_params:

Wavelet dv/v Aggregate
----------------------

Configuration set category: ``wavelet_dtt_dvv``

.. _param-wavelet_dtt_dvv-dvv_freqmin:

``dvv_freqmin``
   Hz · float · default ``0.1`` · essential

   Lower frequency bound (Hz) for dv/v extraction from the WCT-DTT output. Can be a subset of the parent wct_dtt computation band — enables multi-band analysis from one broadband WCT run.

.. _param-wavelet_dtt_dvv-dvv_freqmax:

``dvv_freqmax``
   Hz · float · default ``1.0`` · essential

   Upper frequency bound (Hz) for dv/v extraction. Multiple wavelet_dtt_dvv configsets with different freqmin/freqmax can be linked to the same wct_dtt step.

.. _param-wavelet_dtt_dvv-dvv_freq_agg:

``dvv_freq_agg``
   str · default ``mean`` · one of ``mean/median`` · essential

   How to collapse the frequency dimension to a scalar dv/v time series: mean or median over the selected band.

.. _param-wavelet_dtt_dvv-dvv_quality_min:

``dvv_quality_min``
   0–1 · float · default ``0.5``

   Minimum wavelet coherence (coh) to include a time-frequency cell before frequency averaging. Cells below this threshold are masked.

.. _param-wavelet_dtt_dvv-dvv_split_pair_type:

``dvv_split_pair_type``
   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by pair type (CC/SC/AC) separately. CC=inter-station; SC=same station different location; AC=autocorrelation.

.. _param-wavelet_dtt_dvv-dvv_split_components:

``dvv_split_components``
   bool · default ``Y`` · one of ``Y/N``

   Split dv/v by component pair (ZZ/RR/TT/etc) separately.

.. _param-wavelet_dtt_dvv-dvv_weighted_mean:

``dvv_weighted_mean``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute 1/err^2 weighted mean across pairs after frequency averaging.

.. _param-wavelet_dtt_dvv-dvv_trimmed_mean:

``dvv_trimmed_mean``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Compute a sigma-clipped mean: reject pairs whose dv/v deviates from the median by more than dvv_trim_limit robust sigmas (1.4826 x median absolute deviation, small-sample corrected). Needs at least 5 pairs per time step; with fewer pairs it equals the mean.

.. _param-wavelet_dtt_dvv-dvv_trim_limit:

``dvv_trim_limit``
   σ · float · default ``3.0``

   Cutoff, in robust sigmas (1.4826 x MAD), for the sigma-clipped (trimmed) mean.

.. _param-wavelet_dtt_dvv-dvv_percentiles:

``dvv_percentiles``
   % · str · default ``5,25,75,95``

   Comma-separated list of percentiles to save (e.g. 5,25,75,95).

.. _param-wavelet_dtt_dvv-dvv_output_percent:

``dvv_output_percent``
   bool · default ``Y`` · one of ``Y/N`` · essential

   Output dv/v in percent.


.. _psd_params:

PSD
---

Configuration set category: ``psd``

.. _param-psd-psd_components:

``psd_components``
   str · default ``E,N,Z`` · essential

   Components to process for PSD, defaults to [E,N,Z], but can be any comma separated list (e.g. 'Z,E,N')

.. _param-psd-psd_ppsd_length:

``psd_ppsd_length``
   s · float · default ``3600.0`` · essential

   Length of data segments passed to psd in seconds. In the paper by McNamara et al (2004) a value of 3600 (1 hour) was chosen. Longer segments increase the upper limit of analyzed periods but decrease the number of analyzed segments.

.. _param-psd-psd_ppsd_overlap:

``psd_ppsd_overlap``
   fraction · float · default ``0.0``

   Overlap of segments passed to psd. Overlap may take values between 0 and 1 and is given as fraction of the length of one segment, e.g. `psd_ppsd_length=3600` and `psd_ppsd_overlap=0.5` result in an overlap of 1800s of the segments.

.. _param-psd-psd_ppsd_period_smoothing_width_octaves:

``psd_ppsd_period_smoothing_width_octaves``
   octaves · float · default ``0.125``

   Determines over what period/frequency range the psd is smoothed around every central period/frequency. Given in fractions of octaves (default of ``1`` means the psd is averaged over a full octave at each central frequency).

.. _param-psd-psd_ppsd_period_step_octaves:

``psd_ppsd_period_step_octaves``
   octaves · float · default ``0.0125``

   Step length on frequency axis in fraction of octaves (default of ``0.125`` means one smoothed psd value on the frequency axis is measured every 1/8 of an octave).

.. _param-psd-psd_ppsd_period_limits:

``psd_ppsd_period_limits``
   s · eval · default ``(0.01,100)`` · essential

   Set custom lower and upper end of period range (e.g. ``(0.01, 100)`` seconds). The specified lower end of period range will be set as the central period of the first bin (geometric mean of left/right edges of smoothing interval). At the upper end of the specified period range, no more additional bins will be added after the bin whose center frequency exceeds the given upper end for the first time.

.. _param-psd-psd_ppsd_db_bins:

``psd_ppsd_db_bins``
   dB · eval · default ``(-200, -50, 1.)``

   Specify the lower and upper boundary and the width of the db bins. The bin width might get adjusted to fit a number of equally spaced bins in between the given boundaries.


.. _psd_rms_params:

PSD RMS
-------

Configuration set category: ``psd_rms``

.. _param-psd_rms-psd_rms_frequency_ranges:

``psd_rms_frequency_ranges``
   Hz · eval · default ``[(1.0, 20.0), (4.0, 14.0), (4.0, 40.0), (4.0, 9.0)]`` · essential

   Specify the frequency bounds (in Hz) to compute the RMS from PSDs

.. _param-psd_rms-psd_rms_type:

``psd_rms_type``
   str · default ``DISP`` · one of ``DISP/VEL/ACC`` · essential

   What units do you want for the exported RMS

