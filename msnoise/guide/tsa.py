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

.. admonition:: Is my dv/v change significant?
   :class: tip

   On a dv/v series (e.g. the ``median`` of
   :meth:`~msnoise.results.MSNoiseResult.get_dvv` as a pandas Series), :func:`~msnoise.core.tsa.compare_periods` gives the change of the
   median between two periods with a 95 % interval that accounts for the
   day-to-day persistence, and :func:`~msnoise.core.tsa.robust_trend` fits a
   step or a recovery (:ref:`tsa_significance`, :ref:`tsa_trends`). If dv/v has
   a season, two periods at different times of the year differ without any
   event: compare the same months, or fit the season with ``robust_trend``.
   Use ``freq="10D"`` in these functions: on daily values, slow variations
   under the measurement noise pass for changes.
   Check the curve first: :doc:`/result_quality`.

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

**dv/v is labelled at the end of its stack.** The 1-day stack of Saturday
carries Sunday 00:00. For weekdays, shift it first:
``tsa.as_series(s).shift(freq="-1D")``. A stack of W days also shows
everything late: a peak or a lag by about W/2 (30-day stacks: 15 days, more
than the error given), a sudden change by 0 to W. PSD RMS and RSAM are
labelled at the start.

Daily and weekly cycles
-----------------------

Clock plot: the median of each half hour, one curve per weekday, around
a 24-hour clock: weekdays and weekends separate, rush hours stand out; with
``split=`` the two panels compare before and after a date (here the
lockdown). Night (outside 07–19 h by default,
:class:`~msnoise.plots.tsa.DayNightWindow`) is shaded.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    s = synthetic_noise_levels()
    tp.clockplot(s, scale=1e9, unit="nm", split="2020-03-16")

Daily plot: the same medians on a straight time-of-day axis, solid before
and dashed from ``split``: easier to read values off.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.dailyplot(synthetic_noise_levels(), scale=1e9, unit="nm", split="2020-03-16")

Grid map: every day (x) and time of day (y): the whole record at once.
Weekends are the darker columns, the gap is white, the lockdown starts mid-March.
For records of any length.

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.gridmap(synthetic_noise_levels(), scale=1e9, unit="nm",
               annotations={"2020-03-16": "lockdown"})

Hour map: the same on a clock: radius = days from the centre (date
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

Calendar: the daily median on a week × weekday grid: holidays (the dark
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

.. _tsa_trends:

Breaks and trends
-----------------

:func:`~msnoise.core.tsa.change_points` finds changes of the mean level of
the daily medians: the PELT objective :footcite:p:`Killick2012`, solved
exactly (ruptures :footcite:p:`Truong2020` if you prefer and have
it). The weekly cycle is removed first, or every weekend would be a break.
The penalty is set from the long-run variance of the noise about the
segment means (iterated from a liberal first segmentation), so that
correlated days and moving stacks do not look like many small breaks;
one year of very persistent data (φ ≥ 0.95) still gives some (warning). Breaks also follow
slow cycles: daily medians of a series with a 12.42-h tide oscillate with a
14.8-day period (the tide aliased by the daily sampling). Use breaks as
candidates, then look.

**Series from moving stacks** (dv/v of 10-day stacks, say) are smooth by
construction: consecutive values share most of their data. The penalty takes
it into account (calibration table: no false break in 2 years, 19 % in 1 year
of 30-day stacks), but one sudden change becomes a ramp, which can give two
breaks; the date is that of the change or later. For dv/v with slow
variations use ``freq="10D"`` (:ref:`tsa_significance`).

.. plot::

    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    tp.breaks(synthetic_noise_levels(), log=True, scale=1e9, unit="nm")

:func:`~msnoise.core.tsa.trend` gives the Theil–Sen slope :footcite:p:`Sen1968`
of the daily medians and the Mann–Kendall test :footcite:p:`Mann1945`, both
corrected for the day-to-day correlation with a lag-1 effective sample size
(as :footcite:t:`YueWang2004`; :footcite:t:`HamedRao1998` use the whole
autocorrelation function): wider interval, inflated variance. A step (the
lockdown) is not a trend: test for breaks first.

When the series has a seasonal cycle, known steps (a new sensor, a
re-installation) and outliers (earthquakes, glitches), fit them together:
:func:`~msnoise.core.tsa.robust_trend` (or ``trend(s, method="huber")``) fits
trend + sinusoids of the given periods + steps by a Huber M-estimator
:footcite:p:`Huber1964`: values far from the fit are downweighted, not removed
(95 % efficiency on Gaussian noise). The interval of the slope comes from a
sandwich covariance with a Newey–West long-run variance
:footcite:p:`NeweyWest1987` of the prewhitened scores
:footcite:p:`AndrewsMonahan1992` and a data-driven number of lags
:footcite:p:`Andrews1991`: robust to unequal variance and autocorrelation
(calibration: see below). Sinusoids model a regular season only; a season
that changes from year to year stays in the residuals.

.. plot::

    import numpy as np, pandas as pd
    from msnoise.plots import tsa as tp
    rng = np.random.default_rng(3)
    t = pd.date_range("2018-01-01", "2020-12-31", freq="1D")
    td = np.arange(len(t))
    dvv = (-0.0001 * td + 0.05 * np.sin(2 * np.pi * (td - 100) / 365.25)
           + np.where(t >= "2019-09-01", -0.04, 0) + rng.normal(0, 0.012, len(t)))
    dvv[rng.random(len(t)) < 0.02] -= 0.3                    # glitches
    s = pd.Series(dvv, index=t, name="dv/v")
    tp.robust_trend(s, steps=["2019-09-01"], unit="%")

After an earthquake or an eruption, dv/v drops and heals. ``recoveries``
adds the healing: ``(date, "exp")``, e^{−Δt/τ}, or ``(date, "log")``, the
superposition of relaxations between τmin and τmax
:footcite:p:`Snieder2017`; with the date also in ``steps`` the drop splits
into a permanent step and a transient part. τ is searched (or given) and
gets its own interval (``result["recoveries"]``). A τ of the order of the
record, or at the end of its grid, is not identified: it trades off with the
slope (``corr_slope``, warnings). ``slope_changes`` adds hinges where the
slope changes (e.g. a pre-event drift).

.. plot::

    import numpy as np, pandas as pd
    from msnoise.plots import tsa as tp
    rng = np.random.default_rng(5)
    t = pd.date_range("2012-01-01", "2016-12-31", freq="1D")
    td = np.arange(len(t)); t0 = (pd.Timestamp("2013-06-01") - t[0]).days
    e = np.zeros(len(t))
    for i in range(1, len(t)):
        e[i] = 0.8 * e[i - 1] + rng.normal(0, 0.03)
    dvv = (0.05 * np.sin(2 * np.pi * td / 365.25) + e
           + np.where(td >= t0, -0.3 - 0.3 * np.exp(-(td - t0) / 150), 0))
    s = pd.Series(dvv, index=t, name="dv/v")
    tp.robust_trend(s, steps=["2013-06-01"], recoveries=[("2013-06-01", "exp")], unit="%")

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

.. _tsa_significance:

Statistics: is the difference real?
-----------------------------------

.. code-block:: python

    tsa.group_test(s, by="weekday", freq="1D")    # Friedman, blocked by week
    tsa.pairwise(s, by="weekday", freq="1D")      # Wilcoxon per pair (week-paired), Holm
    tsa.compare_periods(s, ("2020-01-06", "2020-03-15"), ("2020-03-16", "2020-06-27"))
    tsa.trend(s)

- :func:`~msnoise.core.tsa.group_test`: for cycles (weekday, weekend, hour,
  day/night, hour of week) a test blocked by the cycle: Friedman (three
  groups or more) or Wilcoxon signed-rank of the per-week or per-day
  difference (two groups). Each week or day is compared with itself, so a
  slow evolution of the series cancels and persistent series keep their
  power. For contiguous groups (month, week, day of the year): one-way
  ANOVA and Kruskal–Wallis
  :footcite:p:`KruskalWallis1952` (ranks: robust to outliers and skew), with
  the effect sizes η² (share of the variance between groups) and ε²
  (:footcite:t:`TomczakTomczak2014`, after :footcite:t:`Kelley1935`). The
  tests use one value per run of consecutive samples in the same group (per
  month and year, per weekend, per day or night; a gap starts a new run):
  values within a run share the persistence of the series, run means much
  less. Runs of unequal length (weekends of 2 days, weekdays of 5) have
  unequal variances: Welch's ANOVA :footcite:p:`Welch1951` (``p_welch``) is
  then the safer test (given at least ten values per group). Month groups of a few years hold few values each:
  Kruskal–Wallis is then conservative. Months, weeks or days of the year need
  several years (warning below two): a seasonal effect is only convincing
  when it repeats from year to year. Days of the year (366 groups of a few
  values) are liberal for slowly varying series: prefer weeks or months.
- :func:`~msnoise.core.tsa.pairwise`: which groups differ, Wilcoxon of the
  block-paired values (cycles) or Mann–Whitney (contiguous groups), with
  the Holm correction :footcite:p:`Holm1979` for multiple tests (a warning
  when there are too few values per group to ever reach significance).
- :func:`~msnoise.core.tsa.compare_periods`: change of the median between two
  periods with a 95 % interval, the wider of a circular block bootstrap
  :footcite:p:`Kunsch1989,PolitisRomano1992` (blocks of consecutive days keep
  their correlation) and a normal approximation with an effective sample
  size (lag-1 autocorrelation corrected for its small-sample bias
  :footcite:p:`Kendall1954`); Cliff's δ :footcite:p:`Cliff1993` (−1 to 1:
  how often one period is above the other) and a Mann–Whitney p corrected for
  the day-to-day correlation.

Consecutive values of a time series are not independent: tests on raw
10-min values give p-values far too small. The tests aggregate first
(``freq="auto"``: daily values for weekdays, months…; hourly values for
hours) and correct for the lag-1 correlation where they can. The corrections
are approximate: read p-values and intervals as indications, next to the
effect sizes. The table below gives their calibration on simulated
autoregressive noise (AR(1), lag-1 correlation φ of the daily or hourly
values, no effect): the share of false detections at p < 0.05 (nominal 5 %)
or the share of 95 % intervals containing the truth (nominal 95 %).

.. warning::

   Use ``freq="10D"`` on daily dv/v. The tests correct for the lag-1
   correlation of the values. That is right for AR(1) noise, not for a slow
   variation with measurement noise on top, which is what dv/v often is: the
   measurement noise hides the slow part from the lag-1 correlation. With
   equal parts of both (φ = 0.95, 4 years, no trend, no event), daily values
   gave a false trend in 53 % of the series, a false break in all of them and a
   false difference between two half-years in 49 %; ``freq="10D"`` gave 5, 5
   and 0 % (100 series; breaks 40, with ``min_size=3, deseason=None``).
   To see whether your series is concerned, compare its autocorrelation at 1
   and 10 days: about 0.5 and 0.3 is this case; 0.5 and 0 is AR(1).
   ``trend``, ``robust_trend``, ``compare_periods`` and ``change_points`` make
   this comparison from 150 values and warn: 64–69 / 81–83 / 94–97 % of such
   series of 1 / 2 / 4 years, 0–4 % of AR(1) series. A season or several real
   steps give the warning too. No warning is not a proof.

.. list-table:: Calibration on AR(1) noise (φ = 0 / 0.5 / 0.8 unless stated)
   :header-rows: 1
   :widths: 36 38 26

   * - Method (setting)
     - Result
     - Simulation
   * - ``group_test`` month / week / doy, Kruskal–Wallis
     - false 1.4 / 1.6 / 3.0 %; 1.4 / 1.6 / 3.4 %; 1.6 / 5.4 / 14 %
     - 3 years daily, 500 runs
   * - ``group_test`` weekday (Friedman by week), φ = 0 / 0.9 / 0.99
     - false 5 / 1 / 1 %; weekend −0.3 σ_innovation found 74 / 50 / 42 % (weekday), 96 / 55 / 41 % (weekend, Wilcoxon)
     - 2 years daily, 100 runs (Dec 2026; the former run-mean tests: 0 % power at φ ≥ 0.9)
   * - ``group_test`` daynight (Wilcoxon by day), φ = 0.98 hourly
     - false 3 %
     - 60 days hourly, 100 runs (Dec 2026)
   * - ``compare_periods`` interval / Mann–Whitney
     - covers 99 / 99.5 / 97.5 %; false 1.0 / 1.5 / 2.5 %
     - 70 + 70 days, 200 runs
   * - ``trend`` (Theil–Sen, Mann–Kendall)
     - covers 95 / 97 / 94.7 %; false 5.0 / 2.7 / 4.7 %
     - 200 days, 300 runs
   * - ``robust_trend`` (Huber, annual sinusoid and a step)
     - false 4.5 / 3.0 / 5.0 % (4.5 % at φ = 0.95; 1.5 / 1.0 % with 30 % gaps at φ = 0.5 / 0.8)
     - 2 years daily, 200 runs
   * - ``robust_trend`` without the step, φ 0.8 / 0.95 / 0.98
     - slope false 9 / 15 / 25 %, seasonal term 8 / 21 / 21 % (warning from a residual
       lag-1 autocorrelation of 0.92)
     - 2 years daily, 200 runs (Dec 2026)
   * - ``robust_trend`` with an exp recovery searched (3 years daily, step −0.3, φ 0.5)
     - coverage of ``ci_*_tau`` (union over the τ set): step / drop / slope 98 / 100 / 97 %
       (true τ 600 d, not identified), 100 / 98 / 100 % (no recovery), 100 % (τ 100 d);
       ``p_present`` false 1 / 3 / 4 % (φ 0 / 0.5 / 0.8), power 99–100 % (τ 100–300 d);
       on moving stacks of 5 / 10 / 30 days: 31–75 / 0 / 0 %, a large p says nothing there
     - 100 runs (Dec 2026)
   * - ``change_points`` (≥ 1 false break), φ = 0 / 0.9 / 0.95; 10- and 30-day moving stacks
     - 2 years: 0 / 3 / 6 %; 0 / 0 %. 1 year: 0 / 5 / 20 %; 0 / 19 %. A 3σ step found within ±30 d: 88–100 %
     - daily, 100 runs (Dec 2026)
   * - ``circ_group_test`` (block permutation) weekday / month, uniform directions
     - false 5 / 2 %; power 96 % (weekend +30°, κ = 1)
     - 3 years daily, 100 runs (Dec 2026)
   * - ``circ_compare_periods`` p, uniform or dispersed (κ 0.7)
     - false ≤ 10 % of 60 (NaN when a period has no direction)
     - 70 + 70 days (Dec 2026)
   * - ``circ_trend`` interval
     - covers 100 / 97 / 96 %
     - 400 days, spread 30°, no rotation, 100 runs
   * - ``circ_change_points`` (≥ 1 false break), spread 30° φ 0.5 / 0.9, spread 90° φ 0.9
     - 1 / 2 / 0 %; a 30° step (φ 0.5) found within ±30 d: 96 % (φ 0.9: 17 %)
     - 2 years daily, 100 runs (Dec 2026)

The Monte Carlo uncertainty of a rate near 5 % is about ± 1 % (500 runs) to
± 2 % (100–200 runs). Days of the year are liberal for persistent series:
prefer weeks or months. Breaks are candidates: persistent series give
extra ones. Interleaved groups (weekdays, weekends, day and night) are
conservative for persistent series: slow changes cancel in their contrasts.
Relative changes (%) need positive values: for dB or dv/v use differences
(``relative=False``).

Two series: lags, causality, hysteresis
---------------------------------------

dv/v against temperature, rain or groundwater; RSAM against DSAR; two stations:

- :func:`~msnoise.core.tsa.lagged_correlation` and :func:`~msnoise.plots.tsa.lagcorr`:
  correlation of *y* with *x* shifted by each lag; the best lag is the delay
  of the response.
- :func:`~msnoise.core.tsa.lag_regression`: the linear fit at that lag (slope,
  r²): e.g. dv/v per degree, after the thermal delay. Its p corrects for the
  autocorrelation (effective n :footcite:p:`Bretherton1999`) and for the lag
  search (Bonferroni), but not
  for shared cycles: two series with a daily cycle always correlate (remove
  the cycle first, see decomposition). Smooth series correlate by chance:
  check that the lag makes physical sense.
- :func:`~msnoise.core.tsa.granger`: does the past of *x* improve the
  prediction of *y* beyond its own past :footcite:p:`Granger1969`? On the
  levels, with one extra lag (Toda & Yamamoto 1995: valid for stationary and
  integrated series), the lag order by BIC. Moving stacks are detected and
  only every stack-th value is tested (overlapping stacks made the test
  reject 10–18 % of independent pairs; now about 5 %). Predictive, not
  physical causality: a shared season gives the same answer.
- :func:`~msnoise.plots.tsa.hysteresis`: *y* against *x*; a lag makes a loop.
  The mean annual (or daily) cycle is drawn with its area, lag and the
  correlation at that lag (negative: *y* falls when *x* rises).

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

Circular spectrograms
---------------------

A time × frequency table (PSD in dB, SSAM) summarised over a cycle: angle =
time of day (or weekday, hour of week, month, day of year), radius =
frequency, colour = the median :footcite:p:`Bowman2025`. Cultural noise is a
daytime sector at high frequency; the microseism, at low frequency, has no
daily cycle. :func:`~msnoise.core.tsa.cycle_spectrum` computes the table.

.. plot::

    import numpy as np, pandas as pd
    from msnoise.demo.data import synthetic_noise_levels
    from msnoise.plots import tsa as tp
    s = synthetic_noise_levels()
    f = np.geomspace(0.05, 40, 30)
    x = np.clip(np.log10(f) / np.log10(4), 0, 1)       # cultural share: 0 below 1 Hz
    psd = pd.DataFrame({fi: -150 + 10 * np.log10(1 + (0.2 / fi) ** 2)
                        + 20 * xi * np.log10(s.values / s.median())
                        for fi, xi in zip(f, x)}, index=s.index)
    tp.cycle_spectrogram(psd, "hour", time_zone="Europe/Brussels", unit="dB")

Angles: directions and axes
---------------------------

Azimuths, polarisation, sensor orientation, the direction of the H/V
maximum: the average of 359° and 1° is 0°, not 180°, and a wrap from 359° to
1° is not a step. The functions above are wrong on angles. Their circular
counterparts (:mod:`msnoise.core.tsa_circular`, also in ``msnoise.core.tsa``;
plots in :mod:`msnoise.plots.tsa_circular`) work on unit vectors
:math:`e^{ik\theta}` (phasors) :footcite:p:`Fisher1993,MardiaJupp2000`:

- ``period=360``: directions (back-azimuth, sensor orientation, source
  direction). ``period=180``: axes, defined modulo 180° (linear particle
  motion, polarisation, H/V maximum, anisotropy); they are doubled (k = 2),
  averaged, then halved. Degrees; the plots draw compass azimuths (0° up,
  clockwise; ``compass=False`` otherwise).
- Mean direction and R. The mean resultant length R (0: no preferred
  direction, 1: all equal) is the circular counterpart of the spread; the
  circular standard deviation is :math:`\sqrt{-2\ln R}/k` (radians,
  returned in degrees). R of a few random directions is not 0 (about
  :math:`1/\sqrt{n}`): the plots fade colours by R corrected for the number
  of samples (:func:`~msnoise.core.tsa.debias_R`). Optional
  ``weights`` (rectilinearity, coherence, H/V ratio): weighted phasor means.
  :func:`~msnoise.core.tsa.circ_stats` adds the Rayleigh test (is there a
  preferred direction?) :footcite:p:`Zar2010`.
- Tests. :func:`~msnoise.core.tsa.circ_group_test` (block permutation; it
  replaces the Watson–Williams test :footcite:p:`WatsonWilliams1956`, not
  valid for dispersed directions, κ < 2),
  :func:`~msnoise.core.tsa.circ_compare_periods` (change of the mean
  direction, block-bootstrap interval; NaN when a period has no preferred
  direction).
- Rotation and breaks. :func:`~msnoise.core.tsa.circ_trend` fits a steady
  rotation (degrees per day, through any number of turns);
  :func:`~msnoise.core.tsa.circ_change_points` finds changes of the mean
  direction (a re-installed sensor), across 0°. As for levels, persistent
  series and slow swings give extra breaks (calibration: see above).
- Relations. :func:`~msnoise.core.tsa.circ_lin_corr` (direction against
  a value, e.g. wind speed :footcite:p:`Mardia1976`),
  :func:`~msnoise.core.tsa.circ_circ_corr` (two directions, e.g. polarisation
  and wind direction :footcite:p:`JammalamadakaSenGupta2001`),
  :func:`~msnoise.core.tsa.circ_lagged_corr`.
- Time and frequency. For a table of angles per frequency (H/V or
  polarisation azimuth): :func:`~msnoise.plots.tsa_circular.circ_tf` (time ×
  frequency), :func:`~msnoise.plots.tsa_circular.circ_rose_freq` (direction ×
  frequency) and :func:`~msnoise.plots.tsa_circular.circ_cycle_spectrogram`
  (time of day × frequency).

Colours are a cyclic map (the wheel inset) faded to white where the
directions of a cell disagree (low R). Convert to local time with
:func:`~msnoise.core.tsa.local_index` (index only:
:func:`~msnoise.core.tsa.to_local` averages linearly).

The synthetic polarisation below (:func:`~msnoise.demo.data.synthetic_azimuths`):
the microseism axis swings with the season, a road (20°) dominates on
weekdays 07–19 h, and the sensor is re-installed 25° rotated on 2022-03-01.

.. plot::

    from msnoise.demo.data import synthetic_azimuths
    from msnoise.plots import tsa_circular as tc
    d = synthetic_azimuths()
    tc.circ_overview(d["azimuth"], 180, d["rectilinearity"], "Europe/Brussels")

.. plot::

    from msnoise.demo.data import synthetic_azimuths
    from msnoise.plots import tsa_circular as tc
    d = synthetic_azimuths()
    tc.circ_clockplot(d["azimuth"], 180, d["rectilinearity"], "Europe/Brussels")

H/V maximum direction per frequency
(:func:`~msnoise.demo.data.synthetic_hv_azimuths`): the microseism below
1 Hz, the road above 2 Hz in the daytime.

.. plot::

    from msnoise.demo.data import synthetic_hv_azimuths
    from msnoise.plots import tsa_circular as tc
    az, w = synthetic_hv_azimuths()
    tc.circ_cycle_spectrogram(az, 180, w, "hour", "Europe/Brussels")

.. plot::

    from msnoise.demo.data import synthetic_hv_azimuths
    from msnoise.plots import tsa_circular as tc
    az, w = synthetic_hv_azimuths()
    tc.circ_rose_freq(az, 180, w)

Seasonal and daily mixtures of sources lower R; a single "mean direction"
of all data can point between the sources (the first rose above): split by
time of day or frequency first.

Cautions
--------

- Local time. Group by hour in the time zone of the people, not UTC.
- Gaps and units. Medians per group ignore gaps; check the number of
  values per group (``cycle_table(..., agg="count")``). Keep amplitudes in
  log (``log=True``) when comparing levels that differ by factors.
- Few weeks. A clock plot of three weeks has three values per curve
  point; violins of small groups are noisy.
- Angles need the circular functions (above); tilt or dip angles that
  do not wrap are ordinary values.
- Correlation is not causation; and a common season correlates
  everything with everything. Remove the season first (the seasonal terms of
  :func:`~msnoise.core.tsa.robust_trend`), then relate the rest.
  :func:`~msnoise.core.tsa.decompose` removes daily and weekly cycles, and
  its 7-day trend takes every slower change with it.

.. footbibliography::
'''
