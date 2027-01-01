Example notebooks
=================

Every notebook runs when the documentation is built: the figures are those
of the current version. Download any of them (link at the top of each page)
to run it yourself and change the parameters. The data come from SCEDC
(Ridgecrest 2019), from the MSNoise test data (Piton de la Fournaise 2014)
or are synthetic; the downloads are cached.

Tutorials
---------

Start here. How noise records become correlation functions, and what each
choice does, on synthetics first and then on Ridgecrest records. Read them
in order.

.. nbgallery::

   nb_quickstart_demo
   nb_tutorial_preprocessing
   nb_tutorial_stacking
   nb_tutorial_cc_pcc
   nb_tutorial_onebit

Benchmarks
----------

One processing step, an input whose answer is known, and the output against
that answer. Synthetic data, a few minutes each. The figures and numbers are
summarised in :doc:`../benchmarks`.

.. nbgallery::

   nb_unit_01_preprocessing
   nb_unit_02_cross_correlation
   nb_unit_04_moving_stacks
   nb_unit_05_mwcs
   nb_unit_06_stretching
   nb_unit_07_wct
   nb_unit_08_dvv_methods
   nb_unit_09_rolling_reference
   nb_unit_10_psd
   nb_unit_11_autocorrelation
   nb_unit_99_end_to_end

Methods
-------

The statistics behind the dv/v values: fits, error bars and significance
tests, on synthetics of known dv/v (pages: :doc:`../methods`).

.. nbgallery::

   nb_methods_statistics

Case studies
------------

MSNoise on real records, from the data to a result.

.. nbgallery::

   nb_case_three_components
   nb_case_large_earthquake
   nb_case_amplitude
   nb_case_obs_clock
   nb_clustering_ridgecrest
   nb_hvsr_psd

Results and reproducible papers
-------------------------------

Reading the results of a project, an archive or a published paper
(:doc:`../project`, :doc:`../papers`). The first one plots a small
synthetic project; the others download small result archives from the
MSNoise Reproducible Papers registry (cached). Per-pair dv/v (one pair,
groups, seasonal removal, virtual sources): ``nb_dvv_pairs``.

.. nbgallery::

   nb_results_plots
   nb_tsa_noise_levels
   nb_tsa_angles
   nb_dvv_pairs
   nb_mrp_analysis
