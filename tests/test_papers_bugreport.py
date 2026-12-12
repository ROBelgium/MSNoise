"""Reproducible papers client (offline, fake registry) and bugreport."""
import io
import tarfile
import urllib.error

import pytest
import yaml

REGISTRY = {"papers": [
    {"id": "2020_A_one", "year": 2020, "network": "XX",
     "levels_available": ["stack"], "validated": True},
    {"id": "2021_B_two", "year": 2021, "network": "YY",
     "project_files": ["project_pdf.yaml", "project_rua.yaml"]},
    {"id": "2022_C_runs", "year": 2022, "network": "ZZ",
     "projects": [{"file": "project_paper.yaml", "variant": "paper", "site": None},
                  {"file": "project_recommended.yaml", "variant": "recommended",
                   "site": None}]},
], "examples": [
    {"id": "2019_Case", "kind": "case_study",
     "projects": [{"file": "project_recommended.yaml", "variant": "recommended",
                   "site": None}]},
]}


@pytest.fixture
def server(monkeypatch):
    """URL → bytes; anything else is an HTTP 404."""
    from msnoise import papers
    files = {}

    def download(url, dest):
        if url not in files:
            raise urllib.error.HTTPError(url, 404, "Not Found", {}, None)
        dest.parent.mkdir(parents=True, exist_ok=True)
        dest.write_bytes(files[url])

    monkeypatch.setattr(papers.MRP, "_download", staticmethod(download))
    files[papers._REGISTRY_URL] = yaml.safe_dump(REGISTRY).encode()
    return files


def _base(pid):
    from msnoise import papers
    return f"{papers._REGISTRY_BASE}/papers/{pid}"


def test_registry_and_list(server, tmp_path, capsys):
    from msnoise.papers import MRP
    mrp = MRP(cache_dir=tmp_path)
    mrp.list_papers()
    out = capsys.readouterr().out
    assert "2020_A_one" in out and "2021_B_two" in out
    with pytest.raises(KeyError):
        mrp.get_paper("nope")


def test_paper_metadata_and_errors(server, tmp_path, capsys):
    from msnoise.papers import MRP, AmbiguousProject, LevelNotAvailable
    b = _base("2021_B_two")
    server[f"{b}/meta.yaml"] = b"title: Two\n"
    server[f"{b}/project_pdf.yaml"] = b"a: 1\n"
    server[f"{b}/project_rua.yaml"] = b"a: 2\n"
    server[f"{b}/bundle_pointer.yaml"] = yaml.safe_dump(
        {"levels": {"stack": {"url": "http://x/s.tar.zst", "sha256": "0" * 64}}}).encode()
    paper = MRP(cache_dir=tmp_path).get_paper("2021_B_two")
    assert set(paper.projects) == {"pdf", "rua"}
    paper.info()
    assert "title: Two" in capsys.readouterr().out
    with pytest.raises(AmbiguousProject):
        paper.get_project("stack")
    with pytest.raises(KeyError):
        paper.get_project("stack", project="other")
    with pytest.raises(LevelNotAvailable):
        paper.get_project("dvv", project="pdf")


def test_paper_without_bundle_pointer(server, tmp_path):
    from msnoise.papers import MRP
    server[f"{_base('2020_A_one')}/project.yaml"] = b"a: 1\n"
    paper = MRP(cache_dir=tmp_path).get_paper("2020_A_one")   # 404s skipped
    assert paper.projects == {"default": str(tmp_path / "2020_A_one" / "project.yaml")}
    assert paper.project_yaml == {"a": 1}
    with pytest.raises(FileNotFoundError):
        paper.get_project("stack")


def test_paper_and_recommended_runs(server, tmp_path):
    from msnoise import papers
    b = _base("2022_C_runs")
    server[f"{b}/project_paper.yaml"] = b"a: paper\n"
    server[f"{b}/project_recommended.yaml"] = b"a: rec\n"
    paper = papers.MRP(cache_dir=tmp_path).get_paper("2022_C_runs")
    assert [(r["variant"], r["site"]) for r in paper.runs] == [("paper", None),
                                                               ("recommended", None)]
    assert paper.projects == {"default": str(tmp_path / "2022_C_runs" / "project_paper.yaml")}
    assert paper.project_yaml == {"a": "paper"}
    assert paper.project_file(variant="recommended").endswith("project_recommended.yaml")
    with pytest.raises(KeyError):
        paper.project_file(site="x")


def test_example(server, tmp_path, capsys):
    from msnoise import papers
    base = f"{papers._REGISTRY_BASE}/examples/2019_Case"
    server[f"{base}/project_recommended.yaml"] = b"a: ex\n"
    mrp = papers.MRP(cache_dir=tmp_path)
    mrp.list_examples()
    assert "2019_Case" in capsys.readouterr().out
    ex = mrp.get_example("2019_Case")
    assert ex.project_yaml == {"a": "ex"}            # no paper run: the recommended one
    with pytest.raises(KeyError):
        mrp.get_example("2022_C_runs")               # a paper, not an example


def test_sha_mismatch_deletes_archive(server, tmp_path):
    from msnoise.papers import MRP
    b = _base("2020_A_one")
    server[f"{b}/project.yaml"] = b"a: 1\n"
    server[f"{b}/bundle_pointer.yaml"] = yaml.safe_dump(
        {"levels": {"stack": {"url": "http://x/s.tar.zst", "sha256": "0" * 64}}}).encode()
    buf = io.BytesIO()
    with tarfile.open(fileobj=buf, mode="w"):
        pass
    server["http://x/s.tar.zst"] = buf.getvalue()
    paper = MRP(cache_dir=tmp_path).get_paper("2020_A_one")
    with pytest.raises(ValueError, match="SHA-256"):
        paper.get_project("stack")
    assert not list((tmp_path / "2020_A_one").glob("*.tar.zst"))


def test_clear_cache_only_archives(server, tmp_path, capsys):
    from msnoise.papers import MRP
    mrp = MRP(cache_dir=tmp_path)
    d = tmp_path / "2020_A_one"
    d.mkdir()
    (d / "level_stack_x.tar.zst").write_bytes(b"x" * 10)
    (d / "meta.yaml").write_text("a: 1\n")
    mrp.clear_cache()
    assert not (d / "level_stack_x.tar.zst").exists() and (d / "meta.yaml").exists()
    assert (tmp_path / "registry.yaml").exists()


def test_bugreport_sections_and_hidden_secrets(monkeypatch):
    from msnoise import bugreport
    monkeypatch.setenv("MSNOISE_FDSN_TOKEN", "s3cret")
    out = bugreport.main(all=True, show=False)
    text = "\n".join(out)
    for section in ("+SYSTEM+", "+PYTHON+", "+MODULES+", "+ENV+"):
        assert section in text
    assert "s3cret" not in text
    i = out.index("MSNOISE_FDSN_TOKEN")
    assert out[i + 1] == "  (hidden)"
    assert bugreport.ispresent("surely_not_a_module_xyz").startswith("[ ]")
    assert bugreport.ispresent("numpy").startswith("[X] numpy")
    assert any(line.startswith("[X] numpy") for line in out)   # requirements listed
