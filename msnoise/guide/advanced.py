# Documentation module: the text below is the page "Advanced workflow topics" of the
# MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _advanced:

Advanced workflow topics
========================

What :doc:`workflow_concepts` leaves out: rules between parameters, link
scopes, pass-through steps and reading lineages from your own code. Related:
:ref:`HPC clusters <hpc_cluster>` (how-to), :doc:`plugins` (your own steps and
commands), :doc:`table_def` (database tables).

.. contents::
    :local:

.. _advanced_depends:

Parameters that depend on others
--------------------------------

Some parameters only matter for some values of another one of the same set:
``pws_power`` only with ``stack_method`` = pws or tfpws, ``dtt_minlag`` only
with ``dtt_lag`` = static, the reference stack method only for a fixed
reference. The parameter reference says "Used when …"; the web form greys
these parameters out, ``config list`` and ``config explain`` mark them "no
effect", ``config set`` says when a change turns others on or off, and
``config check --all`` lists changed values that have no effect.

The rules are in the ``depends`` column of ``msnoise/config/config_*.csv``
(plugins can use it too): ``stack_method=pws|tfpws`` (equals one of),
``whitening!=N`` (none of), ``rotation_components!=`` (is set), ``!ref_begin<0``
(not negative); ``;`` joins conditions that must all hold.


.. _concepts_steps_links_scopes:

Link scopes
-----------

Results are stored per lineage, one path through the graph
(:ref:`concepts_lineages`). By default every link is used by every lineage that reaches it, so the number
of results is the product of the branches: 2 stacks × 2 ``mwcs_dtt`` sets
give 4 dv/v. When only some combinations make sense, give the link a
*scope*: it is then used only by lineages that go through one of the scope
steps.

.. code-block:: sh

    # mwcs_dtt_1 only after stack_1, mwcs_dtt_2 only after stack_2: 2 dv/v
    msnoise config link mwcs_1 mwcs_dtt_1 --via stack_1
    msnoise config link mwcs_1 mwcs_dtt_2 --via stack_2
    msnoise config links                     # list links and their scopes
    msnoise config link mwcs_1 mwcs_dtt_1 --all   # remove the scope

The same is available on the web Workflow page (click an arrow) and in the
project YAML (``via: [stack_1]`` next to ``after:``). Jobs of lineages a
scope excludes are deleted when the scope is set; result files stay on disk.

Steps are created from the config sets. The web interface
(``msnoise admin``) shows the workflow graph and lets you edit it.

Pass-through categories
-----------------------

Some categories (``filter``, ``global``) are *pass-through* steps: they have
no worker and no jobs. They only hold parameters. When jobs are created for
the next steps, MSNoise goes through them to the steps after them.

Reading lineages
----------------

.. code-block:: python

    from msnoise.plugins import connect, get_next_lineage_batch

    db = connect()
    batch = get_next_lineage_batch(db, "mwcs", group_by="pair_lineage")
    print(batch["lineage_str"])        # e.g. "preprocess_1/.../mwcs_1"
    print(batch["lineage_names"])      # ["preprocess_1", "cc_1", ..., "mwcs_1"]
    print(batch["params"].mwcs.freqmin)   # correct for this branch

'''
