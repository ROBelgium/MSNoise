"""Configuration values and config sets."""
import pytest


def test_is_yes_accepts_parsed_bools():
    from msnoise.core.io import _is_yes
    assert _is_yes(True) and _is_yes("Y") and _is_yes("y") and _is_yes("True")
    assert not _is_yes(False) and not _is_yes("N") and not _is_yes(None)


def test_copy_config_set(project):
    from msnoise.core.config import copy_config_set, create_config_set
    from msnoise.msnoise_table_def import Config
    create_config_set(project, "filter")  # filter_2 exists already: copy to 3
    n = copy_config_set(project, "filter", 1)
    assert n == 3
    src = project.query(Config).filter_by(category="filter", set_number=1).count()
    dst = project.query(Config).filter_by(category="filter", set_number=3).count()
    assert src == dst > 0


def test_bad_stored_value_raises(project):
    from msnoise.core.config import get_config_set_details
    from msnoise.msnoise_table_def import Config
    row = project.query(Config).filter_by(category="cc", name="maxlag").first()
    row.value = "abc"                       # edited in the database
    project.commit()
    with pytest.raises(ValueError, match="cc_1.maxlag"):
        get_config_set_details(project, "cc", 1, format="AttribDict")
