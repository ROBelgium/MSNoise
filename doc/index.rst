MSNoise
=======

**Ambient seismic noise, end to end: velocity changes (dv/v), noise characterisation and time-series analysis of the results.**
MSNoise takes a seismic archive and returns dv/v time series
(``msnoise cc``): it computes cross-correlations, stacks them, builds
references and measures the velocity changes with four methods (MWCS,
stretching, wavelet coherence, spectroscopy df/f).
From the same archive it also computes single-station noise statistics
(``msnoise stats``): PSDs and noise levels, band envelopes (RSAM, DSAR, SARA)
and noise classes. H/V curves come from the autocorrelations or the PSDs.
All these results are time series: :doc:`tsa` finds their daily and weekly
cycles, seasons, breaks, trends and relations, for levels and for directions
alike.

.. graphviz::
   :align: center
   :alt: The MSNoise workflow: archive, preprocessing, cross-correlation,
         stacks and reference, then MWCS, stretching, wavelet coherence
         or spectroscopy (df/f) to dv/v; H/V from autocorrelations or PSDs;
         and the single-station statistics: PSD to RMS noise levels,
         amplitude (RSAM, DSAR, SARA, noise classes). Click a box to open its page.

   digraph workflow {
     rankdir=LR; newrank=true; bgcolor="transparent"; nodesep=0.12; ranksep=0.25;
     node [shape=box, style="rounded,filled", fillcolor="#e8f0fa", color="#4a7ab5",
           fontname="Helvetica", fontsize=11, height=0.4, margin="0.08,0.03", target="_top"];
     edge [color="#4a7ab5", arrowsize=0.6];
     archive [label="Seismic\narchive", fillcolor="#ffffff", URL="workflow_000/0000_intro.html"];
     pre  [label="Preprocess", URL="workflow_ccf/004b_preprocess.html"];
     cc   [label="Cross-\ncorrelate", URL="workflow_ccf/005_compute_cc.html"];
     stk  [label="Moving stacks\n+ reference", URL="workflow_ccf/006_stack.html"];
     mwcs [label="MWCS → dt/t", URL="workflow_dvv/007_compute_mwcs.html"];
     str  [label="Stretching", URL="workflow_dvv/011_compute_stretching.html"];
     wct  [label="Wavelet\ncoherence", URL="workflow_dvv/010_compute_wct.html"];
     spc  [label="Spectroscopy\ndf/f", URL="workflow_dvv/013_compute_spectro.html"];
     hv   [label="H/V", fillcolor="#24467f", fontcolor="white", URL="notebooks/nb_hvsr_psd.html"];
     dvv  [label="dv/v", fillcolor="#24467f", fontcolor="white", URL="workflow_dvv/009_compute_dvv.html"];
     subgraph cluster_stats {
       label="msnoise stats"; labeljust="l";
       fontname="Helvetica"; fontsize=10; fontcolor="#4a7ab5";
       style="rounded,dashed"; color="#4a7ab5"; margin=8; URL="workflow_psd/0000_intro.html";
       psd  [label="PSD → RMS\nnoise levels", URL="workflow_psd/009_compute_psd.html"];
       amp  [label="Amplitude: RSAM,\nDSAR, SARA, classes", URL="workflow_psd/020_compute_amplitude.html"];
     }
     archive -> pre -> cc -> stk;
     stk -> mwcs -> dvv; stk -> str -> dvv; stk -> wct -> dvv; stk -> spc -> dvv;
     archive -> psd; archive -> amp;
     stk -> hv [label="autocorr.", constraint=false, fontname="Helvetica", fontsize=9, fontcolor="#4a7ab5"];
     psd -> hv [label="PSD", fontname="Helvetica", fontsize=9, fontcolor="#4a7ab5"];
     {rank=same; pre; psd; amp}
     {rank=same; stk; hv}
   }

Start here
----------

.. rst-class:: start-paths

- **New to MSNoise?**

  1. **See a complete run**: the :doc:`Quickstart <notebooks/nb_quickstart_demo>`
     page shows a whole project on three days of real data, with its CCF and
     dv/v figures (5 minutes to read, nothing to install).
  2. **Install**: :doc:`installation`.
  3. **Run it yourself**: download the same notebook and run it, or follow
     :doc:`getting_started` with your own data (from an empty folder to a
     dv/v curve in ten steps).

  :doc:`workflow_concepts` explains the ideas behind them (config sets,
  lineages, jobs) when you need them.

- **Coming from MSNoise 1.x?**

  :doc:`migration_1x` maps the old commands and parameters to 2.x, gives the
  settings closest to 1.x and lists what computes differently; :doc:`releasenotes` gives every change and :doc:`comparison`
  compares 2.0 with 1.x on real data.

- **Adding a frequency band, a reference or a method to a project?**

  :doc:`workflow_000/005_configsets`: config sets, ``add-band``, a second
  MWCS set, resetting the jobs, project YAML files.

- **Processing your data?**

  The workflows, step by step: :doc:`workflow_ccf/0000_intro`,
  :doc:`workflow_dvv/0000_intro`, :doc:`workflow_psd/0000_intro`;
  :doc:`how_tos` and :doc:`troubleshooting` when a run needs help.

- **Choosing parameters, checking the result?**

  :doc:`choosing_parameters` (band, pairs, stacks, reference),
  :doc:`choose_dvv_method` (which method for which data),
  :doc:`result_quality` (a checklist for a dv/v curve) and
  :doc:`troubleshooting`.

- **Working with an AI assistant?**

  :doc:`using_ai`: what to give it so that it answers for MSNoise 2, not
  1.x, and how to check what it proposes.

- **Want to see it work?**

  :doc:`notebooks/index`: tutorials, benchmarks, case studies and published
  results, run on real and synthetic data.

- **Want to check what MSNoise does?**

  :doc:`audit_chain` lists every operation in order, with its parameter and
  whether it can be switched off; each step page has a *How it works*
  section with the formulas and a flow chart drawn from the code.
  :doc:`physics` explains what the processing assumes;
  :doc:`methods` how dv/v, its error and its significance are computed;
  :doc:`benchmarks` shows what each step does to a known input;
  :doc:`comparison` compares 2.0 with 1.x on real data.

- **Looking something up?**

  :doc:`config_reference` (every parameter, also in the search box),
  :doc:`glossary` (the words of the documentation),
  :doc:`clickhelp/msnoise` (every command), :doc:`results` (Python access to
  the outputs).

How these pages are organised
-----------------------------

Start here
    A first project on synthetic data, install, a first project on your data
    (local or FDSN), coming from 1.x, working with an AI assistant.
Workflows
    Each workflow step in order (what it does, its parameters, the command
    and the plot that checks it), multi-branch projects, the web interface,
    project checks and how-to recipes.
Choose & check
    Which parameters for your network and target, which dv/v method, is the
    result good, troubleshooting.
Results & examples
    The example notebooks, reading the outputs in Python, plots, time-series
    analysis, project archives, sharing a project and reproducible papers.
Understand
    The concepts (config sets, lineages, jobs), the physics behind dv/v, how
    it is measured, every operation of the chain, what each step does to a
    known input and how 2.0 compares with 1.x.
Reference
    Parameters, commands, Python API, database tables, advanced workflow
    topics, plugins, glossary, bibliography.
About & contribute
    Release notes, reporting and reviewing MSNoise processing, contributors,
    writing the documentation, databases and performance.

If you use MSNoise for your research, please cite :footcite:t:`Lecocq2014`.

.. footbibliography::


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Start here

    installation
    notebooks/nb_quickstart_demo
    getting_started
    migration_1x
    using_ai


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Workflows

    workflow_000/0000_intro.rst
    workflow_ccf/0000_intro.rst
    workflow_dvv/0000_intro.rst
    workflow_psd/0000_intro.rst
    web_interface
    checks
    how_tos


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Choose & check

    choosing_parameters
    choose_dvv_method
    result_quality
    troubleshooting


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Results & examples

    notebooks/index
    results
    plotting
    plot_themes
    tsa
    project
    share_project
    papers


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Understand

    workflow_concepts
    physics
    methods
    audit_chain
    benchmarks
    comparison


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Reference

    config_reference
    clickhelp/msnoise
    api
    core
    table_def
    advanced
    plugins
    glossary
    references


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: About & contribute

    releasenotes
    reviewing_papers
    contributors
    writing_docs
    about_db_performances
