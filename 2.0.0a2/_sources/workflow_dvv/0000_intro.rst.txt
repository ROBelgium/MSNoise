.. _workflow_dvv:

Workflow: dv/v
==============

Four methods measure the change between each moving stack and the reference
(after the :ref:`workflow_ccf` steps); the aggregate step turns the per-pair
results of any of them into one dv/v curve. Run one chain or several on the
same stacks.

.. figure:: /.static/diagrams/dvv_methods.svg
   :width: 100%
   :alt: Four panels. MWCS: delays in moving windows, then a line whose
         slope is minus dv/v. Stretching: the trial stretch of the reference
         that correlates best with the current CCF. Wavelet coherence: delays
         per frequency and lag, then a line per frequency. Spectroscopy: the
         fine fluctuations of the amplitude spectrum, divided by the smooth
         source shape, shift in frequency by df/f = dv/v.

   How each method measures the change between the current CCF (teal) and
   the reference (navy): the relative delay δt/t = −dv/v in the coda (MWCS,
   stretching, wavelet coherence), or the relative frequency shift
   df/f = dv/v of the spectral fluctuations, after dividing out the source
   shape, which here changes too (:ref:`spectroscopy <step_spectro>`,
   opt-in). :ref:`physics` explains the assumptions; :doc:`/benchmarks`
   compares the methods on known inputs.

.. toctree::
   :maxdepth: 1
   :caption: MWCS

   007_compute_mwcs
   007b_plot_mwcs
   008_compute_dtt
   008b_plot_mwcs_dtt_timing

.. toctree::
   :maxdepth: 1
   :caption: Stretching

   011_compute_stretching
   011b_plot_stretching

.. toctree::
   :maxdepth: 1
   :caption: Wavelet coherence

   010_compute_wct
   010b_compute_wct_dtt
   010c_plot_wct

.. toctree::
   :maxdepth: 1
   :caption: Spectroscopy (df/f)

   013_compute_spectro

.. toctree::
   :maxdepth: 1
   :caption: All methods

   009_compute_dvv
   009b_plot_dvv
   009c_plot_virtual_source
   012_rolling_reference
