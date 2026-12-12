"""New web interface: every page renders, live validation, save, add band."""
import pytest



@pytest.fixture
def client(project):  # noqa: F811
    import msnoise.msnoise_admin as adm
    app = adm.get_app()
    app.config.update(TESTING=True, CSRF_ENABLED=False)
    return app.test_client()


def test_pages_render(client, project):  # noqa: F811
    from msnoise.msnoise_table_def import WorkflowStep
    urls = ["/", "/parameters", "/workflow", "/jobs", "/jobs?flag=all", "/data", "/results", "/api/check", "/yaml"]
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


def test_copy_set_stays_in_its_branch(client, project):  # noqa: F811
    from msnoise.core.actions import add_frequency_band
    from msnoise.msnoise_table_def import WorkflowLink, WorkflowStep
    add_frequency_band(project, 1.0, 2.0)          # second branch: *_2
    client.post("/parameters/mwcs/1/copy")          # -> mwcs_3 next to mwcs_1
    ids = {s.step_name: s.step_id for s in project.query(WorkflowStep).all()}
    links = {(l.from_step_id, l.to_step_id) for l in project.query(WorkflowLink).all()}
    assert (ids["refstack_1"], ids["mwcs_3"]) in links
    assert (ids["mwcs_3"], ids["mwcs_dtt_1"]) in links
    assert (ids["refstack_2"], ids["mwcs_3"]) not in links
    assert (ids["mwcs_3"], ids["mwcs_dtt_2"]) not in links
    assert client.post("/parameters/global/new").status_code == 400


def test_failed_save_keeps_edits(client, project):  # noqa: F811
    from msnoise.core.config import get_config
    r = client.post("/step/mwcs_1/save", data={"freqmin": "0.3", "freqmax": "abc"})
    assert r.status_code == 400
    assert b'value="0.3"' in r.data and b'value="abc"' in r.data
    project.expire_all()
    assert float(get_config(project, "freqmin", category="mwcs", set_number=1)) == 0.1


def test_link_scope_from_web(client, project):  # noqa: F811
    from msnoise.core.workflow import get_link_scopes
    assert client.get("/workflow").status_code == 200
    r = client.post("/workflow/link-scope", data={"from": "mwcs_1", "to": "mwcs_dtt_1",
                                                   "via": ["stack_1"]})
    assert r.status_code == 302
    assert get_link_scopes(project)[("mwcs_1", "mwcs_dtt_1")] == {"stack_1"}
    r = client.get("/workflow")
    assert b"only after" in r.data
    client.post("/workflow/link-scope", data={"from": "mwcs_1", "to": "mwcs_dtt_1"})
    assert ("mwcs_1", "mwcs_dtt_1") not in get_link_scopes(project)


def test_unused_params_greyed(client, project):  # noqa: F811
    r = client.get("/step/stack_1")
    assert b'class="param unused" data-param="pws_power"' in r.data
    assert b"No effect: <span>stack_method is linear</span>" in r.data
    assert b'id="param-rules"' in r.data and b"stack_method=pws|tfpws" in r.data
    assert b"Used when stack_method = pws or tfpws." in r.data
    assert client.post("/step/stack_1/save", data={"stack_method": "pws",
                                                    "mov_stack": "(('1D','1D'))"}
                       ).status_code == 302
    r = client.get("/step/stack_1")
    assert b'class="param" data-param="pws_power"' in r.data


def test_project_yaml_view_and_download(client, project):  # noqa: F811
    import yaml
    r = client.get("/yaml")
    assert r.status_code == 200 and b"msnoise_project_version" in r.data
    r = client.get("/project.yaml?all=1")
    assert r.status_code == 200 and "attachment" in r.headers["Content-Disposition"]
    doc = yaml.safe_load(r.data)
    assert doc["msnoise_project_version"] == 1


def test_volume_sim_and_live_disk(client, project):  # noqa: F811
    r = client.get("/volume?stations=100&days=30")
    assert r.status_code == 200 and b"4,950 pairs" in r.data and b"30 days" in r.data
    r = client.post("/step/cc_1/live", data={"keep_all": "Y", "maxlag": "300"})
    assert r.status_code == 200 and b"Disk &amp; jobs" in r.data


def test_access_token(project, monkeypatch):  # noqa: F811
    from msnoise.msnoise_admin import get_app
    app = get_app()
    monkeypatch.setitem(app.config, "ACCESS_TOKEN", "s3cret")
    c = app.test_client()
    assert c.get("/").status_code == 403
    assert c.get("/?token=nope").status_code == 403
    r = c.get("/?token=s3cret&x=1")
    assert r.status_code == 302 and r.headers["Location"].endswith("/?x=1")
    assert c.get("/").status_code != 403          # the session remembers it
