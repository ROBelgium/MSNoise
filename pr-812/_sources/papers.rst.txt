.. _msnoise_papers:

*******************
Reproducible papers
*******************

The `MSNoise Reproducible Papers registry
<https://robelgium.github.io/MSNoise_Reproducible_Papers/>`_ (MRP) holds, for
published studies, the MSNoise 2 project file that reproduces their
processing (every parameter annotated with the sentence of the paper it comes
from), and for some of them archives of the results.

- **Reproduce a paper on its data**: download its ``project_paper.yaml`` from
  the registry, then ``msnoise db init --from-yaml project_paper.yaml`` and
  ``msnoise utils run-workflow`` (the data come from the FDSN service the
  file names).
- **Look at its results without processing**:
  ``MRP().get_paper(ID).get_project("dvv")`` (below) downloads the archive
  and reads it like a local project.
- **Check how it was processed**: the project file lists every value that
  differs from the defaults; :doc:`reviewing_papers` says what else to look
  at.
- **Add your paper**: see "Contributing a paper" below.

Worked reproductions: :doc:`notebooks/index` (Results and reproducible
papers). Sharing a project of your own: :doc:`share_project`.

Python client
=============

.. automodule:: msnoise.guide.papers

.. automodule:: msnoise.papers
   :members:
