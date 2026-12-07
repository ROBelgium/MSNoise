.. _workflow_dvv:

Workflow: dv/v
==============

Three methods measure the change between each moving stack and the reference
(after the :ref:`workflow_ccf` steps); the aggregate step turns the per-pair
results of any of them into one dv/v curve. Run one chain or several on the
same stacks.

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
   :caption: All methods

   009_compute_dvv
   009b_plot_dvv
   012_rolling_reference
