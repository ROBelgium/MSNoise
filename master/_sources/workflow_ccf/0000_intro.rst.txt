.. _workflow_ccf:

Workflow: cross-correlations
============================

From the archive to moving stacks and references, after the
:ref:`project setup <workflow>`. The commands, in order: ``msnoise cc
preprocess``, ``compute-cc``, ``stack``, ``stack-refstack`` (the reference is
built from the stacked days). ``msnoise utils run-workflow`` runs them in
order.

.. toctree::
   :maxdepth: 1

   004b_preprocess
   005_compute_cc
   005b_plot_ccftime
   006_stack
   006c_stack_refstack
   006d_rotate
   006b_plot_distance
