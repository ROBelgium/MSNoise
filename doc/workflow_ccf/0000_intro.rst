.. include:: ../configs.hrst

.. _workflow_ccf:

*************************************
Workflow: Cross-Correlation Functions
*************************************

This section presents the CC pipeline, assuming :ref:`workflow`
(project initialisation) has been completed.

The steps run in this order: ``msnoise cc preprocess`` →
``msnoise cc compute_cc`` → ``msnoise cc stack`` (moving stacks) →
``msnoise cc stack_refstack`` (reference stacks, built from the Done stack
days, so **after** ``cc stack``). ``msnoise utils run_workflow`` runs them
in the right order for you.

.. toctree::
   :maxdepth: 1

   ../workflow_ccf/004b_preprocess
   ../workflow_ccf/005_compute_cc
   ../workflow_ccf/005b_plot_ccftime
   ../workflow_ccf/006_stack
   ../workflow_ccf/006c_stack_refstack
   ../workflow_ccf/006b_plot_distance
