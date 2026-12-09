# Documentation module: the text below is the page "Demo data API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.demo.data

MSNoise test datasets and a real cross-correlation shipped with MSNoise.

- :func:`fetch_testdata` downloads (once, with ``pooch``) and returns the
  folder of one of the datasets the test suite uses:

  - ``"classic"``: network YA (Piton de la Fournaise), stations UV05, UV06,
    UV10, HHZ, one day (2010-09-01), PDF archive;
  - ``"3C"``: network PF, stations CSS, FJS, FOR, HHE/HHN/HHZ, three days
    (2014-06-20 to 06-22), SDS archive, with StationXML responses.

  Set ``MSNOISE_DATA_DIR`` to use (or fill) another cache folder.
- :func:`reference_ccf` loads real reference cross-correlations computed by
  MSNoise from the 3C data (see :func:`build_reference_ccf`, which rebuilds
  them): real waveforms and spectra to test the dv/v units on.
- :func:`fetch_ridgecrest` downloads (once) days of the Ridgecrest 2019
  records used by the tutorials and case studies (SCEDC), into one SDS
  archive shared by all the notebooks.
'''
