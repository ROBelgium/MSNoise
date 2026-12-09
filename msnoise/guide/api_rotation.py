# Documentation module: the text below is the page "Rotation API" of the MSNoise
# documentation (rendered by Sphinx automodule). Edit it here.
r'''.. currentmodule:: msnoise.core.rotation

Rotation of the 3x3 cross-correlation tensor into R/T coordinates.

Cross-correlation is bilinear in the two traces and stacking is linear, so
rotating the *stacked* CCF tensor is equivalent to rotating the traces
before correlating — provided preprocessing is linear and component-uniform
(response removal and bandpass are fine; clipping, one-bit/RAMN,
per-component whitening, the Wiener filter and non-linear stacks are not).
Rotation also assumes the same gain on E and N (response removed, or
identical sensors) and E/N channels oriented east/north.

Convention: for an inter-station pair A:B, R at both stations points
along the great circle from A toward B (azimuth A->B at A, back-azimuth
+ 180 deg at B; identical on a flat Earth).  For a single-station pair A:A both sides use the same
reference azimuth (config ``cc.rotation_azimuth_single_station``).
This is the convention used for the ambient-noise correlation tensor by
:footcite:t:`Lin2008` (Z, R, T with R along the inter-station great circle).

.. footbibliography::
'''
