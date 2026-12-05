"""New web interface: every page renders, live validation, save, add band."""
import pytest



@pytest.fixture
def client(project):  # noqa: F811
    import msnoise.msnoise_admin as adm
    from msnoise.core.db import connect
    adm.db_session = connect()
    app = adm.get_app()
    app.config.update(TESTING=True, WTF_CSRF_ENABLED=False)
    return app.test_client()


def test_pages_render(client, project):  # noqa: F811
    from msnoise.msnoise_table_def import WorkflowStep
    urls = ["/", "/parameters", "/workflow", "/jobs", "/jobs?flag=all", "/data", "/results", "/api/check"]
    urls += [f"/step/{s.step_name}" for s in project.query(WorkflowStep).all()]
    for u in urls:
        r = client.get(u)
        assert r.status_code == 200, (u, r.data[-500:])


def test_live_validation_does_not_save(client, project):  # noqa: F811
    from msnoise.core.config import get_config
    r = client.post("/step/filter_1/live", data={"freqmin": "0.1", "freqmax": "12"})
    assert r.status_code == 200 and b"Nyquist" in r.data
    assert float(get_config(project, "freqmax", category="filter", set_number=1)) == 1.0
    r = client.post("/step/filter_1/live", data={"freqmin": "abc", "freqmax": "1"})
    assert b'id="err-freqmin"' in r.data


def test_save_and_add_band(client, project):  # noqa: F811
    from msnoise.core.config import get_config
    r = client.post("/step/mwcs_1/save", data={"freqmin": "0.2", "freqmax": "0.9"})
    assert r.status_code == 302
    project.expire_all()
    assert float(get_config(project, "freqmin", category="mwcs", set_number=1)) == 0.2
    r = client.post("/workflow/add-band", data={"freqmin": "1", "freqmax": "2",
                                                  "from_filter": "1"})
    assert r.status_code == 302
    assert client.get("/step/mwcs_2").status_code == 200


def test_parameters_actions(client, project):  # noqa: F811
    from msnoise.msnoise_table_def import WorkflowStep, Config
    r = client.post("/parameters/mwcs/1/copy")
    assert r.status_code == 302 and "/step/mwcs_2" in r.headers["Location"]
    assert project.query(WorkflowStep).filter_by(step_name="mwcs_2").count() == 1
    r = client.post("/parameters/mwcs/2/delete", data={"cascade": "1"})
    assert r.status_code == 302
    project.expire_all()
    assert project.query(Config).filter_by(category="mwcs", set_number=2).count() == 0
    r = client.post("/parameters/stretching/new")
    assert r.status_code == 302
    assert client.get("/parameters/mwcs/1/delete").status_code == 405  # no GET
