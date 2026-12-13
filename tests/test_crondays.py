"""``global.crondays``: how far back scan_archive looks (s01_scan_archive.parse_crondays)."""
import datetime as dt

import pytest

from msnoise import FatalError
from msnoise.s01_scan_archive import parse_crondays

D, H = dt.timedelta(days=1), dt.timedelta(hours=1)


@pytest.mark.parametrize("text,expected", [
    ("2.5", 2.5 * D), ("2w", 14 * D), ("5d", 5 * D), ("12h", 12 * H),
    ("2w 3d 12h", 17 * D + 12 * H), ("1w 6h", 7 * D + 6 * H),
    ("3w4d12h", 25 * D + 12 * H),
    ("-3", None), ("16h 3d", None), ("about 16h", None),   # rejected
    ("", None), ("  ", None), ("nan", None), ("inf", None), (None, None),
])
def test_parse_crondays(text, expected):
    if expected is None:
        with pytest.raises(FatalError):
            parse_crondays(text)
    else:
        assert parse_crondays(text) == expected
