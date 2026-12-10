"""Getting-started checklist of the web overview."""


def test_scan_step_only_for_local_archives(project):
    from msnoise.core.actions import getting_started
    from msnoise.msnoise_table_def import DataSource
    labels = [x[0] for x in getting_started(project)]
    assert "Scan the archive" in labels
    for ds in project.query(DataSource).all():
        ds.uri = "fdsn://https://x.org"
    project.commit()
    labels = [x[0] for x in getting_started(project)]
    assert "Scan the archive" not in labels
