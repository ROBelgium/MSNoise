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
