# Documentation module: the text below is the page "Time-series analysis of
# results" of the MSNoise documentation (rendered by Sphinx automodule). Edit it here.
r'''.. _tsa:

Time-series analysis of results
===============================

Noise levels (PSD RMS), RSAM, SSAM, DSAR, SARA, envelopes and dv/v are time
series. MSNoise gives them the same analysis tools, for any
:class:`pandas.Series` with a time index:

- :mod:`msnoise.core.tsa`: computations (cycles, baseline change,
  decomposition, tests, trends, breaks, periodogram, relations between two
  series);
- :mod:`msnoise.plots.tsa`: the plots, from the clock plots of the 2020
  lockdown study :footcite:p:`Lecocq2020` to seasonal violins, calendars and
  hysteresis loops.

From the command line, ``msnoise stats plot-psd-rms … --type TYPE`` and
``msnoise stats plot-amplitude … --type TYPE`` draw them for the PSD RMS and
the RSAM (``--timezone``, ``--split-date``). The figures of this page use a
synthetic urban noise level with known cycles
(:func:`msnoise.demo.data.synthetic_noise_levels`: busier on weekdays, a
lockdown from 16 March 2020 that lowers the daytime noise, a Monday holiday on
13 April, a gap in February, a small semi-diurnal tide). Worked examples:
:doc:`/notebooks/nb_tsa_noise_levels`.

.. contents::
   :local:
   :depth: 1

Getting a series
----------------

.. code-block:: python

    from msnoise.core.db import connect
    from msnoise.results import MSNoiseResult
    from msnoise.core import tsa
    from msnoise.plots import tsa as tp

    db = connect()
    psd = MSNoiseResult.from_ids(db, psd=1, psd_rms=1)   # psd → psd_rms results
    amp = MSNoiseResult.from_ids(db, amplitude=1)        # amplitude step results
    dvv = MSNoiseResult.from_ids(db, preprocess=1, cc=1, filter=1, stack=1, refstack=1,
                                 mwcs=1, mwcs_dtt=1, mwcs_dtt_dvv=1)   # dv/v results

    # PSD RMS of one band (m): Dataset of the station → DataArray of the band
    s = psd.get_psd_rms("BE.UCC..HHZ").RMS.sel(bands="1.0-20.0")
    # RSAM of the 1–5 Hz envelope, 10-min means
    s = amp.get_rsam("BE.UCC..HHZ", "1-5", window="10min")
    # SARA: ratio of the 5–15 Hz envelopes of two stations
    s = amp.get_sara_ratio("BE.UCC..HHZ", "BE.MEM..HHZ", "5-15", window="10min")
    # dv/v: the mean of a dv/v Dataset (see :doc:`results`)
    s = dvv.get_dvv(pair_type="CC", components="ZZ", mov_stack=("1D", "1D"))["mean"]

Every function takes a :class:`pandas.Series` or a 1-D
:class:`xarray.DataArray` along ``times`` (as returned above);
:func:`~msnoise.core.tsa.as_series` does the conversion.

The times of MSNoise outputs are UTC. Human activity follows local time: the
plot functions take ``time_zone="Europe/Brussels"`` (an IANA name); for the
computations, convert first: ``s = tsa.to_local(s, "Europe/Brussels")``.
On daylight-saving days the repeated autumn hour is averaged into the same
bins and the spring hour is empty.

Daily and weekly cycles
-----------------------

**Clock plot** — the median of each half hour, one curve per weekday, around
a 24-hour clock: weekdays and weekends separate, rush hours stand out; with
``split=`` the two panels compare before and after a date (here the
lockdown). Night (outside 07–19 h by default,
:class:`~msnoise.plots.tsa.DayNightWindow`) is shaded.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    s = synthetic_noise_levels()
    tp.clockplot(s, scale=1e9, unit="nm", split="2020-03-16")

**Daily plot** — the same medians on a straight time-of-day axis, solid before
and dashed from ``split``: easier to read values off.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.dailyplot(synthetic_noise_levels(), scale=1e9, unit="nm", split="2020-03-16")

**Grid map** — every day (x) and time of day (y): the whole record at once.
Weekends are the darker columns, the gap is white, the lockdown starts mid-March.
For records of any length.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.gridmap(synthetic_noise_levels(), scale=1e9, unit="nm",
               annotations={"2020-03-16": "lockdown"})

**Hour map** — the same on a clock: radius = days from the centre (date
printed there), angle = time of day. Best for a few months to a year.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.hourmap(synthetic_noise_levels(), scale=1e9, unit="nm")

Seasonal distributions
----------------------

The cycle plots show medians; **violins** show the whole distribution per
group (``by="hour"``, ``"weekday"``, ``"month"``, ``"hour_of_week"``,
``"daynight"``, ``"weekend"``): the white dot is the median, the bar the
interquartile range. Side by side with ``split``; ``kind="box"`` or
``"band"`` (median and 5–95 %) for many groups.

.. plot::

    import matplotlib.pyplot as plt
    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    s = synthetic_noise_levels()
    fig, axes = plt.subplots(1, 2, figsize=(14, 4), gridspec_kw={"width_ratios": [2, 1]})
    tp.seasonal(s, by="hour", split="2020-03-16", scale=1e9, unit="nm", ax=axes[0])
    tp.seasonal(s, by="weekday", split="2020-03-16", scale=1e9, unit="nm", ax=axes[1])
    fig.tight_layout()

**Calendar** — the daily median on a week × weekday grid: holidays (the dark
Monday in April), outages and campaigns show up.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.calendar(synthetic_noise_levels(), scale=1e9, unit="nm")

Change from a baseline
----------------------

The question of :footcite:t:`Lecocq2020`: how much lower is the noise than
usual, *for that hour of that weekday*? :func:`~msnoise.core.tsa.baseline_change`
divides each value by the median of the same hour of the week in a
reference period (here before the lockdown), so the daily and weekly cycles
cancel and only the change remains (in %).

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.baseline(synthetic_noise_levels(), ref=("2020-01-06", "2020-03-15"),
                annotations={"2020-03-16": "lockdown"})

Decomposition
-------------

:func:`~msnoise.core.tsa.decompose` splits the series into a trend (rolling
median, here 7 days), a seasonal part (median per hour of the week: daily and
weekly cycles together) and a residual. ``log=True`` for amplitudes (the
cycles multiply). ``method="mstl"`` uses MSTL :footcite:p:`Bandara2021` (the
multi-period STL of :footcite:t:`Cleveland1990`) when statsmodels is
installed. A large residual is what the cycles do not explain: events,
outages, weather.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.decomposition(synthetic_noise_levels(), log=True, scale=1e9, unit="nm")

Breaks and trends
-----------------

:func:`~msnoise.core.tsa.change_points` finds changes of the mean level of
the daily medians: the PELT objective :footcite:p:`Killick2012`, solved
exactly, with a penalty set from the day-to-day scatter (ruptures :footcite:p:`Truong2020` if you prefer and have
it). The weekly cycle is removed first, or every weekend would be a break,
and the penalty grows with the day-to-day correlation of the noise, estimated
from the day-to-day differences, which a step barely changes (correlated days
otherwise look like many small breaks; very persistent series still give some). Breaks also follow
slow cycles: daily medians of a series with a 12.42-h tide oscillate with a
14.8-day period (the tide aliased by the daily sampling). Use breaks as
candidates, then look.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.breaks(synthetic_noise_levels(), log=True, scale=1e9, unit="nm")

:func:`~msnoise.core.tsa.trend` gives the Theil–Sen slope :footcite:p:`Sen1968`
of the daily medians and the Mann–Kendall test :footcite:p:`Mann1945`, both
corrected for the day-to-day correlation (a simplified lag-1 correction in the
spirit of :footcite:t:`HamedRao1998`: wider interval, inflated variance). A
step (the lockdown) is not a trend: test for breaks first.

Periodicities
-------------

The Lomb–Scargle periodogram :footcite:p:`Lomb1976,Scargle1982,VanderPlas2018`
works with gaps. Peaks at 7 days, 24 h and 12 h are human activity (and
wind, temperature); tides sit next to them (M2 12.42 h, K1 23.93 h, O1
25.82 h). Telling two periods apart needs a record longer than
1 / abs(1/P1 − 1/P2): M2 from 12 h or O1 from 24 h, about two weeks; K1 from 24 h,
about a year.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.periodogram(synthetic_noise_levels(), min_period="10h", max_period="10D")

Statistics: is the difference real?
-----------------------------------

.. code-block:: python

    tsa.group_test(s, by="weekday", freq="1D")    # ANOVA F and Kruskal–Wallis H, effect sizes
    tsa.pairwise(s, by="weekday", freq="1D")      # Mann–Whitney per pair, Holm-corrected
    tsa.compare_periods(s, ("2020-01-06", "2020-03-15"), ("2020-03-16", "2020-06-27"))
    tsa.trend(s)

- :func:`~msnoise.core.tsa.group_test`: one-way ANOVA and Kruskal–Wallis
  :footcite:p:`KruskalWallis1952` (ranks: robust to outliers and skew), with
  the effect sizes η² (share of the variance between groups) and ε².
  Months, weeks or days of the year are stretches of time: any slow change of
  the series looks like a group effect. The tests then shrink F and H by the
  persistence of the series and warn below two years of data; a seasonal
  effect is only convincing when it repeats from year to year.
- :func:`~msnoise.core.tsa.pairwise`: which groups differ, Mann–Whitney with
  the Holm correction :footcite:p:`Holm1979` for multiple tests.
- :func:`~msnoise.core.tsa.compare_periods`: change of the median between two
  periods with a 95 % interval from a block bootstrap (blocks of consecutive
  days keep their correlation; still too narrow for very persistent series,
  none when the periods are too short for it), Cliff's δ :footcite:p:`Cliff1993` (−1 to 1:
  how often one period is above the other) and a Mann–Whitney p corrected for
  the day-to-day correlation.

Consecutive values of a time series are not independent: tests on raw
10-min values give p-values far too small. The tests aggregate first
(``freq="auto"``: daily values for weekdays, months…; hourly values for
hours) and correct for the lag-1 correlation where they can. Daily values are
still correlated (weather, campaigns) and the corrections are approximate,
optimistic for persistent series: read p-values and intervals as
indications, and look at the effect sizes.
Relative changes (%) need positive values: for dB or dv/v use differences
(``relative=False``).

Two series: lags, causality, hysteresis
---------------------------------------

dv/v against temperature, rain or groundwater; RSAM against DSAR; two stations:

- :func:`~msnoise.core.tsa.lagged_correlation` and :func:`~msnoise.plots.tsa.lagcorr`:
  correlation of *y* with *x* shifted by each lag; the best lag is the delay
  of the response.
- :func:`~msnoise.core.tsa.lag_regression`: the linear fit at that lag (slope,
  r²) — e.g. dv/v per degree, after the thermal delay. Its p corrects for the
  autocorrelation (effective n) and for the lag search (Bonferroni), but not
  for shared cycles: two series with a daily cycle always correlate (remove
  the cycle first, see decomposition). Smooth series correlate by chance:
  check that the lag makes physical sense.
- :func:`~msnoise.core.tsa.granger`: does the past of *x* improve the
  prediction of *y* beyond its own past :footcite:p:`Granger1969`? On
  differenced series (stationarity). Predictive, not physical causality: a
  shared season gives the same answer.
- :func:`~msnoise.plots.tsa.hysteresis`: *y* against *x*; a lag makes a loop.
  The mean annual (or daily) cycle is drawn with its area and lag.

.. plot::

    import numpy as np, pandas as pd
    from msnoise.plots import tsa as tp
    t = pd.date_range("2018-01-01", periods=1100, freq="1D")
    rng = np.random.default_rng(1)
    temp = pd.Series(10 + 8 * np.sin(2 * np.pi * (t.day_of_year - 110) / 365.25), index=t) \
        + rng.normal(0, 1.5, len(t))
    dvv = pd.Series(0.05 * np.sin(2 * np.pi * (t.day_of_year - 150) / 365.25), index=t) \
        + rng.normal(0, 0.01, len(t))
    tp.hysteresis(temp, dvv, by="week", xlabel="temperature [°C]", ylabel="dv/v [%]")

Cautions
--------

- **Local time.** Group by hour in the time zone of the people, not UTC.
- **Gaps and units.** Medians per group ignore gaps; check the number of
  values per group (``cycle_table(..., agg="count")``). Keep amplitudes in
  log (``log=True``) when comparing levels that differ by factors.
- **Few weeks.** A clock plot of three weeks has three values per curve
  point; violins of small groups are noisy.
- **Correlation is not causation**; and a common season correlates
  everything with everything. Remove the seasonal part first
  (:func:`~msnoise.core.tsa.decompose`), then relate the residuals.

.. footbibliography::
'''
