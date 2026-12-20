"""scan-archive workers get the data source from their arguments, not by fork."""
import multiprocessing


def _record(folders, out):
    from msnoise import s01_scan_archive as s01
    out.put((folders, s01._data_source_root, s01._data_source_id))


def test_spawned_worker_gets_data_source(monkeypatch):
    from msnoise import s01_scan_archive as s01
    ctx = multiprocessing.get_context("spawn")
    monkeypatch.setattr(s01.multiprocessing, "Process", ctx.Process)
    monkeypatch.setattr(s01, "_data_source_root", "/data/sds")
    monkeypatch.setattr(s01, "_data_source_id", 3)
    q, out = ctx.Queue(), ctx.Queue()
    q.put("2020/XX"); q.put(None)
    children = s01.spawn_processes(q, 1, _record, (out,))
    s01.await_children(children)
    assert out.get(timeout=30) == (["2020/XX"], "/data/sds", 3)


def _log_and_record(folders, out, loglevel):
    import logging
    logging.getLogger("msnoise.scan_archive").warning("scanned %s", folders[0])
    out.put(folders[0])


def test_spawned_workers_count_folders_and_log_to_file(monkeypatch, tmp_path):
    # progress bar: the workers count the folders and log into the bar's file
    from msnoise import s01_scan_archive as s01
    ctx = multiprocessing.get_context("spawn")
    monkeypatch.setattr(s01.multiprocessing, "Process", ctx.Process)
    logfile = tmp_path / "scan.log"
    monkeypatch.setattr(s01, "_bar_log", str(logfile))
    q, out, counter = ctx.Queue(), ctx.Queue(), ctx.Value("i", 0)
    for f in ("a", "b", "c", None, None):
        q.put(f)
    children = s01.spawn_processes(q, 2, _log_and_record, (out, "INFO"), counter)
    s01.await_children(children)
    assert counter.value == 3
    assert sorted(out.get(timeout=30) for _ in range(3)) == ["a", "b", "c"]
    assert logfile.read_text().count("scanned") == 3


def test_scan_archive_single_process_bar(monkeypatch, tmp_path):
    from msnoise import s01_scan_archive as s01
    for d in ("x", "y", "z"):
        (tmp_path / d).mkdir()
    seen = []

    class FakeBar:
        def __init__(self, total):
            seen.append(("total", total))

        def advance(self):
            seen.append("+")

        def update(self, done):
            pass

        def close(self):
            seen.append("closed")

    def fake_scan(folders, *args, on_folder=None):
        for _ in folders:
            on_folder()

    monkeypatch.setattr(s01, "_ProgressBar", FakeBar)
    monkeypatch.setattr(s01, "scan_folders", fake_scan)
    monkeypatch.setattr(s01, "_bar_log", str(tmp_path / "scan.log"))
    s01.scan_archive([str(tmp_path / "*")], 1, None, None, None, 0.0, "")
    assert seen == [("total", 3), "+", "+", "+", "closed"]


def test_availability_batched_per_folder(tmp_path, monkeypatch):
    """existing + commit=False: one query and one commit per folder, same flags."""
    import datetime
    from click.testing import CliRunner
    from msnoise.scripts.msnoise import cli
    from msnoise.core.db import connect
    from msnoise.core.stations import folder_availability, update_data_availability
    monkeypatch.chdir(tmp_path)
    assert CliRunner().invoke(cli, ["db", "init", "--tech", "1", "-y"], obj={}).exit_code == 0
    db = connect()
    t0, t1 = datetime.datetime(2020, 1, 1), datetime.datetime(2020, 1, 2)
    ex = folder_availability(db, "2020/XX/A/HHZ.D")
    args = ("XX", "A", "--", "HHZ", "2020/XX/A/HHZ.D", "f1", t0, t1, 86400, 0, 100.0)
    assert update_data_availability(db, *args, existing=ex, commit=False) == 1
    assert update_data_availability(db, *args, existing=ex, commit=False) == 0
    db.commit()
    ex = folder_availability(db, "2020/XX/A/HHZ.D")
    assert len(ex) == 1 and next(iter(ex.values())).flag == "N"
    mod = list(args)
    mod[8] = 43200                       # data_duration changed
    assert update_data_availability(db, *mod, existing=ex, commit=False) == -1
    db.commit()
    assert next(iter(folder_availability(db, "2020/XX/A/HHZ.D").values())).flag == "M"
    db.close()
