"""The process fallback of the job status finds paths that contain an 's'."""

from __future__ import annotations

from types import SimpleNamespace

from delfin.dashboard.calculations_browser import job_status


def _running(monkeypatch, tmp_path, command):
    calc = tmp_path / "calcs"
    (calc / "samples").mkdir(parents=True)
    monkeypatch.setenv("USER", "someone")
    # A pid with no /proc entry: the cwd lookup fails, the regexes decide.
    monkeypatch.setattr(job_status, "_recent_user_processes",
                        lambda user: "999999999 " + command.format(calc=calc))
    return calc, job_status.calc_collect_running_process_dirs(
        SimpleNamespace(calc_dir=calc))


def test_an_input_file_names_its_job_folder(monkeypatch, tmp_path):
    calc, found = _running(monkeypatch, tmp_path,
                           "orca {calc}/samples/job.inp --flag")
    assert found == {calc.resolve() / "samples"}


def test_an_existing_path_names_its_job_folder(monkeypatch, tmp_path):
    calc, found = _running(monkeypatch, tmp_path, "delfin run {calc}/samples")
    assert found == {calc.resolve() / "samples"}
