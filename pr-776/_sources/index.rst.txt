MSNoise
=======

**Ambient seismic noise, end to end: velocity changes (dv/v), noise characterisation and time-series analysis of the results.**
MSNoise takes a seismic archive and returns dv/v time series
(``msnoise cc``): it computes cross-correlations, stacks them, builds
references and measures the velocity changes with three methods (MWCS,
stretching, wavelet coherence).
From the same archive it also computes single-station noise statistics
(``msnoise stats``): PSDs and noise levels, band envelopes (RSAM, DSAR, SARA)
and noise classes. All these results are time series: :doc:`tsa` finds their
daily and weekly cycles, seasons, breaks, trends and relations, for levels and
for directions alike.

.. graphviz::
   :align: center
   :alt: The MSNoise workflows. msnoise cc: preprocessing, cross-correlation,
         stacks and reference, then MWCS, stretching or wavelet coherence
         to dv/v. msnoise stats: PSD to RMS noise levels, and amplitude
         (RSAM, DSAR, SARA). The results go to time-series analysis; the PSDs
         and the autocorrelations also give H/V spectral ratios. Click a
         box to open its page.

   digraph workflow {
     rankdir=LR; newrank=true; bgcolor="transparent"; nodesep=0.22; ranksep=0.42;
     fontname="Helvetica";
     node [shape=box, style="rounded,filled", fillcolor="white", color="#7c8ba1", penwidth=1.3,
           fontname="Helvetica", fontsize=11, fontcolor="#141B24", width=1.35, height=0.46, margin="0.08,0.04", target="_top"];
     edge [color="#7c8ba1", arrowsize=0.55, penwidth=1.1];

     archive [label="Seismic\narchive", fillcolor="#141B24", fontcolor="white", color="#141B24", URL="workflow_000/0000_intro.html"];

     subgraph cluster_cc {
       label=<<b>msnoise cc</b>   cross-correlations → dv/v>; labeljust="l"; fontsize=11; fontcolor="#7E22CE";
       style="rounded,filled"; fillcolor="#F6EEFF"; color="#F6EEFF"; margin=12; URL="workflow_ccf/0000_intro.html";
       node [color="#9E42F6"];
       pre  [group=m, label="Preprocess", URL="workflow_ccf/004b_preprocess.html"];
       cc   [group=m, label="Cross-correlate", URL="workflow_ccf/005_compute_cc.html"];
       stk  [group=m, label="Moving stacks\n+ reference", URL="workflow_ccf/006_stack.html"];
       mwcs [label="MWCS → dt/t", URL="workflow_dvv/007_compute_mwcs.html"];
       str  [group=m, label="Stretching", URL="workflow_dvv/011_compute_stretching.html"];
       wct  [label="Wavelet coherence", URL="workflow_dvv/010_compute_wct.html"];
       dvv  [group=m, label="dv/v", fillcolor="#9E42F6", fontcolor="white", color="#9E42F6", URL="workflow_dvv/009_compute_dvv.html"];
     }
     subgraph cluster_stats {
       label=<<b>msnoise stats</b>   single-station statistics>; labeljust="l"; fontsize=11; fontcolor="#0277B6";
       style="rounded,filled"; fillcolor="#EAF6FD"; color="#EAF6FD"; margin=12; URL="workflow_psd/0000_intro.html";
       node [color="#0EA5E9"];
       psd  [group=s, label="PSD", URL="workflow_psd/009_compute_psd.html"];
       rms  [group=s, label="RMS noise levels", URL="workflow_psd/010_compute_psd_rms.html"];
       amp  [label="Amplitude\nRSAM · DSAR · SARA", URL="workflow_psd/020_compute_amplitude.html"];
     }
     tsa [label="Time-series\nanalysis", fillcolor="#DF0E80", fontcolor="white", color="#DF0E80", URL="tsa.html"];
     hv  [label="H/V spectral ratio\n(PSD or autocorrelations)", fillcolor="#DF0E80", fontcolor="white", color="#DF0E80", URL="notebooks/nb_hvsr_psd.html"];

     archive -> pre -> cc -> stk;
     stk -> wct; stk -> str; stk -> mwcs; wct -> dvv; str -> dvv; mwcs -> dvv;
     archive -> psd -> rms; archive -> amp;
     dvv -> tsa; rms -> tsa; amp -> tsa;
     psd -> hv;
     {rank=same; tsa; hv}
     {rank=same; pre; psd}
     {rank=same; cc; rms; amp}
   }

Start here
----------

.. rst-class:: start-paths

- **New to MSNoise?**

  :doc:`installation`, then :doc:`getting_started`: from an empty folder to
  a dv/v curve in ten steps. :doc:`workflow_concepts` explains config sets,
  lineages and jobs.

- **Processing your data?**

  The workflows, step by step: :doc:`workflow_ccf/0000_intro`,
  :doc:`workflow_dvv/0000_intro`, :doc:`workflow_psd/0000_intro`;
  :doc:`how_tos` and :doc:`troubleshooting` when a run needs help.

- **Want to see it work?**

  :doc:`notebooks/index`: tutorials, benchmarks, case studies and published
  results, run on real and synthetic data.

- **Want to understand a step?**

  :doc:`physics` explains what the processing assumes;
  :doc:`methods` how dv/v, its error and its significance are computed;
  :doc:`benchmarks` shows what each step does to a known input;
  :doc:`comparison` compares 2.0 with 1.x on real data.

- **Looking something up?**

  :doc:`config_reference` (every parameter, also in the search box),
  :doc:`clickhelp/msnoise` (every command), :doc:`results` (Python access to
  the outputs).

- **Coming from MSNoise 1.x?**

  :doc:`migration_1x` maps the old commands and parameters to 2.x.

How these pages are organised
-----------------------------

Start
    Install, a first project in ten steps, the concepts (config sets,
    lineages, jobs), coming from 1.x.
Workflows
    Each workflow step in order (what it does, its parameters, the command
    and the plot that checks it), the web interface and project checks to run
    and follow a project, how-to recipes and troubleshooting.
Results & examples
    The example notebooks, then reading the outputs in Python, plots,
    time-series analysis, project archives and published papers.
Understand the methods
    The physics behind dv/v, which method to use, how good a result is, how it
    is measured, and what each step does to a known input.
Reference
    Parameters, commands, Python API, database tables, plugins, glossary,
    bibliography.
About & contribute
    Release notes, contributors, writing the documentation, databases and
    performance.

If you use MSNoise for your research, please cite :footcite:t:`Lecocq2014`.

.. footbibliography::


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Start

    installation
    getting_started
    workflow_concepts
    migration_1x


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
    troubleshooting


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Results & examples

    notebooks/index
    results
    plotting
    tsa
    project
    papers


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: Understand the methods

    physics
    choose_dvv_method
    result_quality
    methods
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
    plugins
    glossary
    references


.. toctree::
    :hidden:
    :maxdepth: 2
    :caption: About & contribute

    releasenotes
    contributors
    writing_docs
    about_db_performances

