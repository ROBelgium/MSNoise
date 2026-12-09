# Documentation module: the text below is the page "Workflow API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.workflow

Workflow graph, jobs and lineages: how MSNoise decides what to compute.

Concepts
--------
- **Step**: one config set of one category (``mwcs_2``), a row of
  ``WorkflowStep``. Steps are linked (``WorkflowLink``) into a graph that
  starts at ``global_1``.
- **Link scope** (``WorkflowLinkScope``): a link used only by lineages that
  go through one of its scope steps (``config link A B --via S``).
- **Lineage**: one path through the graph
  (``preprocess_1/cc_1/filter_1/stack_1/refstack_1/mwcs_1``). Results are
  stored per lineage under ``OUTPUT/<lineage>/``.
- **Job**: (step, lineage, pair, day) with a flag ``T`` to do, ``I`` in
  progress, ``D`` done, ``F`` failed. ``day`` is a date, ``REF`` (reference)
  or ``DVV`` (aggregate). ``lastmod`` is the time of the last flag change.

Life of a job
-------------
``new-jobs`` creates the entry jobs from new or modified data. A worker
claims a **batch** (:func:`get_next_lineage_batch`: jobs of one day or one
pair, with the merged parameters of their lineage), processes it, marks it
``D`` and calls :func:`propagate_downstream`, which creates or re-queues the
jobs of the next steps for that batch only. A Done job is queued again when
its upstream was recomputed after it (see the re-queue table in
ARCHITECTURE.md). :func:`resilient_worker` marks a crashing batch ``F``.

Main entry points
-----------------
- graph: :func:`get_workflow_order`, :func:`get_workflow_graph`,
  :func:`create_workflow_step`, :func:`create_workflow_link`,
  :func:`add_step_like`, :func:`set_link_scope`
- lineages: :func:`get_lineages_to_step_id`, :func:`lineage_allowed`,
  :func:`resolve_lineage_params`
- jobs: :func:`get_next_lineage_batch`, :func:`propagate_downstream`,
  :func:`reset_jobs`, :func:`get_workflow_job_counts`
- run plan: :func:`run_workflow_plan`, :func:`get_category_cli_command`
- references and moving stacks: :func:`build_ref_datelist`,
  :func:`refstack_is_rolling`, :func:`compute_rolling_ref`,
  :func:`build_movstack_datelist`
'''
