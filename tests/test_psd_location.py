"""PSD finds the archive files of a station with an empty location code.

DataAvailability stores an empty location as "--" (as in the job pair);
the PSD worker queried "" and marked every such job Failed.
"""
import datetime

from obspy import Stream


def test_psd_empty_location_finds_files(project, monkeypatch):
    from msnoise import s20_psd_compute as s20
    from msnoise.core.workflow import get_workflow_steps, update_job
    from msnoise.msnoise_table_def import declare_tables

    db = project
    DA = declare_tables().DataAvailability
    day = datetime.datetime(2019, 6, 20)
    db.add(DA(net="XX", sta="AAA", loc="--", chan="HHZ",
              path="2019/XX/AAA/HHZ.D", file="XX.AAA..HHZ.D.2019.171",
              data_source_id=1, starttime=day,
              endtime=day + datetime.timedelta(seconds=86399),
              data_duration=86400.0, gaps_duration=0.0, samplerate=20.0,
              flag="A"))
    step = next(s for s in get_workflow_steps(db) if s.category == "psd")
    update_job(db, "2019-06-20", "XX.AAA.--", step.step_name, "T",
               step_id=step.step_id, lineage=step.step_name)

    seen = []

    def _read(db_, records, *a, **k):
        seen.extend(records)
        return Stream()          # nothing to compute: the job is Failed after

    monkeypatch.setattr(s20, "read_waveforms_from_availability", _read)
    s20.main()
    assert [r.file for r in seen] == ["XX.AAA..HHZ.D.2019.171"]
