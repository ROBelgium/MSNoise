MSNoise
=======
Ambient seismic noise, end to end: velocity changes (dv/v), noise characterisation and time-series analysis of the results.

CI Builds: [![Github Action Status](https://github.com/ROBelgium/MSNoise/actions/workflows/test_full.yml/badge.svg)](https://github.com/ROBelgium/MSNoise/actions)
[![SPEC 0 — Minimum Supported Dependencies](https://img.shields.io/badge/SPEC-0-green?labelColor=%23004811&color=%235CA038)](https://scientific-python.org/specs/spec-0000/)
[![codecov](https://codecov.io/gh/ROBelgium/MSNoise/branch/master/graph/badge.svg)](https://codecov.io/gh/ROBelgium/MSNoise)

PyPI: [![PyPI version](https://badge.fury.io/py/msnoise.svg)](https://pypi.org/project/msnoise/) [![PyPI downloads](https://img.shields.io/pypi/dm/msnoise.svg)](https://pypi.org/project/msnoise/)

Conda: [![Conda Downloads](https://img.shields.io/conda/dn/conda-forge/msnoise.svg)](https://anaconda.org/conda-forge/msnoise) [![Conda Version](https://anaconda.org/conda-forge/msnoise/badges/version.svg)](https://anaconda.org/conda-forge/msnoise) [![Conda Platforms](https://img.shields.io/conda/pn/conda-forge/msnoise.svg)](https://anaconda.org/conda-forge/msnoise)

MSNoise is the first complete software package for computing and monitoring relative velocity variations using ambient seismic noise. 
MSNoise is a fully-integrated solution that automatically scans data archives and determines which jobs need to be done whenever the scheduled task is executed. 

MSNoise is developed by Thomas Lecocq (Royal Observatory of Belgium, ROB). Corentin Caudron used MSNoise during his PhD at ROB and still continuously provides invaluable debug information.
The group of active users (providing questions, feedback, snippets of code) is growing and the full list of Contributors is available here: https://robelgium.github.io/MSNoise/master/contributors.html. 


MSNoise 2.0 quick start
-----------------------

```sh
pip install git+https://github.com/ROBelgium/MSNoise.git   # 2.0 (master), Python >= 3.14
mkdir myproject && cd myproject
msnoise db init --tech 1 -y               # SQLite project, default workflow
msnoise datasource set local --uri /path/to/SDS --structure SDS   # or --uri fdsn://https://...
msnoise utils import-stationxml /path/to/stationxml/*.xml         # or an FDSN station query URL
msnoise config check                      # parameters wrong together?
msnoise scan-archive --init && msnoise new-jobs --init
msnoise utils run-workflow                # preprocess -> CC -> stacks -> dv/v (MWCS, stretching, WCT)
msnoise admin                             # web interface (opens with the printed token)
```

Full walk-through (local archive or FDSN): [Getting started](https://robelgium.github.io/MSNoise/master/getting_started.html).
Which band, pairs, stacks, reference: [Choosing parameters](https://robelgium.github.io/MSNoise/master/choosing_parameters.html).
Coming from 1.x: [migration guide](https://robelgium.github.io/MSNoise/master/migration_1x.html) (command and parameter maps).
Every operation of the chain, and what can be switched off: [Audit the processing chain](https://robelgium.github.io/MSNoise/master/audit_chain.html).
With an AI assistant: give it this repository at the version you run ([how](https://robelgium.github.io/MSNoise/master/using_ai.html)).
Published studies to reproduce (project files, results): [MSNoise Reproducible Papers](https://robelgium.github.io/MSNoise_Reproducible_Papers/).


History
-------

* 2010: MSNoise is based on Matlab, c++, csh and fortran codes developped at ISTerre/Univ. Grenoble and IPGP in the framework of the [ERC Whisper project](https://whisper.obs.ujf-grenoble.fr/).
* 2011/12: MSNoise is tested on Undervolc data, and used by Corentin for his PhD thesis.
* 2013: First release of MSNoise for the IAVCEI 2013 in Kagoshima ([Release Notes](http://msnoise.org/doc/releasenotes/msnoise-1.0.html)).
* 2014: Improvements and bugfixes, release 1.2.5. Publication of the [SRL article](http://srl.geoscienceworld.org/content/85/3/715.full) ([Release Notes](http://msnoise.org/doc/releasenotes/msnoise-1.2.5.html)).
* 2015: MSNoise 1.3: MSNoise is real python package, with a documented API and new plots ([Release Notes](http://msnoise.org/doc/releasenotes/msnoise-1.3.html)).
* 2016: MSNoise 1.4: new web admin interface, plugin support, instrument response removal and phase weighted stacking ([Release Notes](http://msnoise.org/doc/releasenotes/msnoise-1.4.html)).
* 2017: MSNoise 1.5: Autocorrelation / Single Station correlation support, rewritten preprocessing, new_jobs and scan_archive for more performance, better instrument response preloading ([Release Notes](http://msnoise.org/doc/releasenotes/msnoise-1.5.html)).
* 2019: MSNoise 1.6: Optimisation of the workflow (one job type per step), HPC support, faster *compute_cc* step, PSD-whitening, DB optimisations ([Release Notes](http://msnoise.org/doc/releasenotes/msnoise-1.6.html))
* 2019-2024: MSNoise dev: lots of work, lots of tests, lots of improvements, but no time to release a version ... 
* 2025: MSNoise 2.0 is really coming: Massive optimisation of all steps (xarray-based), sub-daily dv/v computation, PSD QC calculation, ... Already available if you install the "dev" version (could be unstable!).
* 2026: MSNoise 2.0 in preparation: workflow of config sets and lineages, four dv/v methods (MWCS, stretching, wavelet coherence, spectroscopy), rolling references, project archives and reproducible papers, documentation rewritten with benchmarks.


Documentation
-------------
The documentation of the _master_ branch (active development, MSNoise 2.0): https://robelgium.github.io/MSNoise/master/
(built and published by CI; it will move to docs.msnoise.org).
The documentation of MSNoise 1.6: http://www.msnoise.org/doc.


Installation
------------

Please follow the instructions in the documentation: https://robelgium.github.io/MSNoise/master/installation.html

Remember, always consider the current GitHub *master* as not stable!


Contributing
------------

Read [ARCHITECTURE.md](ARCHITECTURE.md) (workflow, jobs, lineages, where the documentation lives) and the
[Writing the documentation](https://robelgium.github.io/MSNoise/master/writing_docs.html) page.


Getting Help
------------

✨ Please make use of the https://github.com/ROBelgium/MSNoise/discussions the GitHub Discussions for questions !✨

--

You can also search the mailing list's archive on http://mailman-as.oma.be/pipermail/msnoise/ or https://www.mail-archive.com/msnoise@mailman-as.oma.be/.


Citing MSNoise
--------------

If you use MSNoise, even a small part of it, for your research and publications, please consider citing it:

**Lecocq, T., C. Caudron, et F. Brenguier (2014)**, MSNoise, a Python Package
for Monitoring Seismic Velocity Changes Using Ambient Seismic Noise,
*Seismological Research Letters*, 85(3), 715‑726, doi:10.1785/0220130073.

Thanks to all [who already did so](https://scholar.google.com/scholar?oi=bibs&hl=en&cites=7742894338804325257)! 

Disclaimer
----------

Although we have cross-checked the whole code, we cannot warranty it is exempt of bugs. The package is provided as-is, we will not be held responsible for any use you make of it, nor for the results and conclusions you may find using MSNoise.



Licence
-------

MSNoise is released under EUPL v1.1
