MSNoise
=======

**Ambient seismic noise, end to end: velocity changes (dv/v), noise characterisation and time-series analysis of the results.**
MSNoise takes a seismic archive and returns dv/v time series: it computes
cross-correlations, stacks them, builds references and measures the
velocity changes with three methods (MWCS, stretching, wavelet coherence).
From the same archive it also computes single-station noise statistics
(``msnoise stats``): PSDs and noise levels, band envelopes (RSAM, DSAR, SARA)
and noise classes. All these results are time series: :doc:`tsa` finds their
daily and weekly cycles, seasons, breaks, trends and relations, for levels and
for directions alike.

.. graphviz::
   :align: center
   :alt: The MSNoise workflow: archive, preprocessing, cross-correlation,
         stacks and reference, then MWCS, stretching or wavelet coherence
         to dv/v; and the single-station statistics: PSD to RMS noise levels,
         amplitude (envelopes, noise classes). Click a box to open its page.

   digraph workflow {
     rankdir=LR; bgcolor="transparent"; nodesep=0.25; ranksep=0.35;
     node [shape=box, style="rounded,filled", fillcolor="#e8f0fa", color="#4a7ab5",
           fontname="Helvetica", fontsize=11, target="_top"];
     edge [color="#4a7ab5", arrowsize=0.6];
     archive [label="Seismic\narchive", fillcolor="#ffffff", URL="workflow_000/0000_intro.html"];
     pre  [label="Preprocess", URL="workflow_ccf/004b_preprocess.html"];
     cc   [label="Cross-\ncorrelate", URL="workflow_ccf/005_compute_cc.html"];
     stk  [label="Moving stacks\n+ reference", URL="workflow_ccf/006_stack.html"];
     mwcs [label="MWCS → dt/t", URL="workflow_dvv/007_compute_mwcs.html"];
     str  [label="Stretching", URL="workflow_dvv/011_compute_stretching.html"];
     wct  [label="Wavelet\ncoherence", URL="workflow_dvv/010_compute_wct.html"];
     dvv  [label="dv/v", fillcolor="#24467f", fontcolor="white", URL="workflow_dvv/009_compute_dvv.html"];
     subgraph cluster_stats {
       label="single-station statistics (msnoise stats)"; labeljust="l";
       fontname="Helvetica"; fontsize=10; fontcolor="#4a7ab5";
       style="rounded,dashed"; color="#4a7ab5"; URL="workflow_psd/0000_intro.html";
       psd  [label="PSD → RMS\nnoise levels", URL="workflow_psd/009_compute_psd.html"];
       amp  [label="Amplitude: RSAM, DSAR,\nSARA, noise classes", URL="workflow_psd/020_compute_amplitude.html"];
     }
     archive -> pre -> cc -> stk;
     stk -> mwcs -> dvv; stk -> str -> dvv; stk -> wct -> dvv;
     archive -> psd; archive -> amp;
   }

Start here
----------

.. rst-class:: start-paths

- **New to MSNoise?**

  :doc:`installation`, then :doc:`getting_started`: from an empty folder to
  a dv/v curve in ten steps.

- **Want to see it work?**

  :doc:`notebooks/index`: tutorials, benchmarks, case studies and published
  results, run on real and synthetic data.

- **Coming from MSNoise 1.x?**

  :doc:`migration_1x` maps the old commands and parameters to 2.x.

- **Want to understand a step?**

  :doc:`physics` explains what the processing assumes;
  :doc:`methods` how dv/v, its error and its significance are computed;
  :doc:`workflow_concepts` explains config sets, lineages and jobs;
  :doc:`benchmarks` shows what each step does to a known input;
  :doc:`comparison` compares 2.0 with 1.x on real data.

- **Looking something up?**

  :doc:`config_reference` (every parameter, also in the search box),
  :doc:`clickhelp/msnoise` (every command), :doc:`results` (Python access to
  the outputs).

How these pages are organised
-----------------------------

Getting started
    Install, a first project, the concepts, the web interface.
Examples
    Notebooks: tutorials, benchmarks, methods, case studies, published results.
Workflows
    Each step in order: what it does, its parameters, the command that runs
    it, and the plot that checks it.
Results
    Reading the outputs in Python, plots, project archives, and the results
    of published papers.
Methods and benchmarks
    The physics behind dv/v, which method to use, how good a result is, and
    what each step does to a known input.
Recipes and help
    How-to recipes and troubleshooting.
Reference
    Parameters, commands, Python API, database tables.
Development
    Writing the documentation, databases, references, release notes.

If you use MSNoise for your research, please cite :footcite:t:`Lecocq2014`.

.. footbibliography::


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Getting started

    installation
    getting_started
    workflow_concepts
    web_interface
    migration_1x

.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Examples

    notebooks/index

.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Workflows

    workflow_000/0000_intro.rst
    workflow_ccf/0000_intro.rst
    workflow_dvv/0000_intro.rst
    workflow_psd/0000_intro.rst

.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Results

    results
    tsa
    plotting
    project
    papers

.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Methods and benchmarks

    physics
    choose_dvv_method
    result_quality
    methods
    benchmarks
    comparison

.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Recipes and help

    how_tos
    troubleshooting

.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Reference

    glossary
    checks
    config_reference
    clickhelp/msnoise
    core
    api
    table_def
    plugins

.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Development

    writing_docs
    about_db_performances
    references
    contributors
    releasenotes
