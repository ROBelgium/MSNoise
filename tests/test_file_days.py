"""Days a data file makes jobs for: short spills over midnight are ignored."""
import datetime

from msnoise.s02_new_jobs import _file_days

D, d = datetime.datetime, datetime.date


def test_spills_ignored():
    assert _file_days(D(2020, 1, 1, 23, 59, 59), D(2020, 1, 3, 0, 0, 2)) == (d(2020, 1, 2), d(2020, 1, 2))


def test_end_at_midnight():
    assert _file_days(D(2020, 1, 2), D(2020, 1, 3)) == (d(2020, 1, 2), d(2020, 1, 2))


def test_real_data_on_both_days():
    assert _file_days(D(2020, 1, 1, 23), D(2020, 1, 3, 0, 5)) == (d(2020, 1, 1), d(2020, 1, 3))


def test_short_file():
    assert _file_days(D(2020, 1, 2, 23, 59, 50), D(2020, 1, 3, 0, 0, 10)) == (d(2020, 1, 2), d(2020, 1, 3))
