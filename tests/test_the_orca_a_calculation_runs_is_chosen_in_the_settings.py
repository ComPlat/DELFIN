"""The ORCA a calculation runs: "default", "highest" or one install.

``runtime.orca_choice`` in the settings. "default" (or no setting) gives
exactly the ORCA DELFIN chose before the setting existed. "highest" gives
the install with the highest version read from its binary, so a later
ORCA found beside the others is taken without a change to the settings;
an install whose version cannot be read never wins. A path must be an
ORCA directory, or the error names what was found and where DELFIN looks.
The ORCA in effect is written into every run's PROVENANCE.json.
"""
from __future__ import annotations

import os
import shutil
from pathlib import Path

import pytest

from delfin import api, orca_choice, qm_runtime, tool_versions
from delfin.dashboard import backend_local, backend_slurm
from delfin.orca_choice import OrcaChoiceError, chosen_orca_dir, orca_choices
from delfin.runtime_setup import chosen_orca_base

_ORCA_ENV = ("DELFIN_ORCA_BASE", "ORCA_BINARY", "ORCA_PATH", "DELFIN_ORCA_BINARY",
             "ORCA_DIR", "ORCA_PLOT", "DELFIN_TOOL_ROOTS")


@pytest.fixture
def host(tool_shadow, tmp_path, monkeypatch):
    """ORCA 6.1.1 on PATH (what DELFIN takes today), ORCA 7.0.0 unpacked in ~/software."""
    home = tmp_path / "home"
    (home / "software").mkdir(parents=True)
    monkeypatch.setenv("HOME", str(home))
    for key in _ORCA_ENV:
        monkeypatch.delenv(key, raising=False)
    old = tool_shadow.fake_install("orca", "6.1.1", tmp_path / "opt" / "orca_6_1_1")
    new = tool_shadow.fake_install(
        "orca", "7.0.0", home / "software" / "orca_7_0_0_linux_x86-64_shared_openmpi418_avx2")
    monkeypatch.setenv("PATH", f"{old.parent}{os.pathsep}/usr/bin{os.pathsep}/bin")
    # The fixed system directories and module trees of the real host stay out.
    monkeypatch.setattr(qm_runtime, "discover_system_tool_candidates", lambda *a, **k: [])
    monkeypatch.setattr(qm_runtime, "_iter_locator_candidates", lambda *a, **k: iter(()))
    qm_runtime.clear_resolver_cache()

    class Host:
        orca_611 = str(old.parent.resolve())
        orca_700 = str(new.parent.resolve())
        software = home / "software"
        shadow = tool_shadow
    return Host


def test_no_setting_and_default_give_todays_orca_without_reading_a_version(host, monkeypatch):
    before = chosen_orca_base({}, "local")
    assert before == host.orca_611

    def no_read(*_a, **_k):
        raise AssertionError("the default must not read a version")
    monkeypatch.setattr(tool_versions, "read_version", no_read)
    for runtime in ({}, {"orca_choice": "default"}, {"orca_choice": ""},
                    {"orca_choice": None}, {"orca_choice": " Default "}):
        for backend in ("local", "slurm"):
            assert chosen_orca_base(runtime, backend) == before


def test_a_chosen_orca_base_still_wins_with_the_default(host):
    runtime = {"orca_base": host.orca_700, "orca_choice": "default"}
    assert chosen_orca_base(runtime, "local") == host.orca_700


def test_highest_takes_the_highest_version_found(host):
    assert chosen_orca_base({"orca_choice": "highest"}, "local") == host.orca_700
    assert chosen_orca_base({"orca_choice": "HIGHEST"}, "slurm") == host.orca_700


def test_highest_takes_a_later_install_without_a_change_to_the_settings(host):
    later = host.shadow.fake_install("orca", "7.1.0", host.software / "orca_7_1_0")
    assert chosen_orca_base({"orca_choice": "highest"}, "local") == str(later.parent.resolve())


def test_highest_compares_versions_not_names(host):
    # 7.10.0 is higher than 7.9.0 although "7.9" sorts after "7.1" as text,
    # and the directory names say nothing.
    a = host.shadow.fake_install("orca", "7.9.0", host.software / "orca_a")
    b = host.shadow.fake_install("orca", "7.10.0", host.software / "orca_b")
    assert chosen_orca_base({"orca_choice": "highest"}, "local") == str(b.parent.resolve())
    assert a.exists()


def test_an_install_whose_version_cannot_be_read_never_wins(host):
    mute = host.software / "orca_99_0_0"
    mute.mkdir()
    for name in ("orca", "orca_plot"):
        (mute / name).write_text("#!/bin/sh\necho 'no version here'\n")
        (mute / name).chmod(0o755)
    assert chosen_orca_base({"orca_choice": "highest"}, "local") == host.orca_700


def test_highest_with_no_readable_version_is_the_default(host, monkeypatch):
    monkeypatch.setattr(tool_versions, "read_version", lambda *a, **k: None)
    assert chosen_orca_dir("highest") == ""
    assert chosen_orca_base({"orca_choice": "highest"}, "local") == host.orca_611


def test_highest_sees_a_stand_in(host):
    stand_in = host.shadow.stand_in("orca", version="8.0.0")
    assert chosen_orca_dir("highest") == str(stand_in.parent)


def test_a_path_names_that_orca(host):
    assert chosen_orca_base({"orca_choice": host.orca_611}, "local") == host.orca_611
    assert chosen_orca_base({"orca_choice": host.orca_700}, "local") == host.orca_700
    binary = str(Path(host.orca_700) / "orca")
    assert chosen_orca_base({"orca_choice": binary}, "slurm") == host.orca_700


def test_a_path_that_is_not_an_orca_directory_says_what_was_found(host, tmp_path):
    lone = tmp_path / "screenreader"
    lone.mkdir()
    (lone / "orca").write_text("#!/bin/sh\n")
    (lone / "orca").chmod(0o755)
    for bad in (str(lone), str(tmp_path / "missing")):
        with pytest.raises(OrcaChoiceError) as err:
            chosen_orca_base({"orca_choice": bad}, "local")
        message = str(err.value)
        assert bad in message
        assert f"{host.orca_611}/orca (6.1.1, PATH)" in message
        assert f"{host.orca_700}/orca (7.0.0, unpacked)" in message
        assert "looked in:" in message and "~/software/orca_*" in message
    with pytest.raises(OrcaChoiceError, match="absolute"):
        chosen_orca_base({"orca_choice": "software/orca_7"}, "local")


def test_an_explicit_orca_base_argument_still_comes_first(host):
    picked = chosen_orca_base({"orca_choice": "highest"}, "local",
                              explicit_orca_base=host.orca_611)
    assert picked == host.orca_611


def test_the_agents_jobs_get_the_choice(host, monkeypatch):
    built = {}

    class _Backend:
        def __init__(self, **kwargs):
            built.update(kwargs)

    real_which = shutil.which
    monkeypatch.setattr(shutil, "which", lambda name, *a, **k: None
                        if name in ("sbatch", "squeue") else real_which(name, *a, **k))
    monkeypatch.setattr(backend_local, "LocalJobBackend", _Backend)
    monkeypatch.setattr(backend_slurm, "SlurmJobBackend", _Backend)
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda: {"runtime": {"orca_choice": "highest"}})
    api._resolve_backend()
    assert built["orca_base"] == host.orca_700


# --- what the settings page shows --------------------------------------------

def test_the_choice_list_names_each_install_with_its_version(host):
    shown = orca_choices({}, "local")
    assert shown["setting"] == "runtime.orca_choice"
    assert shown["selected"] == "default"
    values = [c["value"] for c in shown["choices"]]
    assert values == ["default", "highest", host.orca_611, host.orca_700]
    by_value = {c["value"]: c for c in shown["choices"]}
    assert by_value["default"]["label"] == f"Standard: 6.1.1 ({host.orca_611})"
    assert by_value["highest"]["label"] == (
        "Highest version (automatic): 7.0.0 "
        "(~/software/orca_7_0_0_linux_x86-64_shared_openmpi418_avx2)")
    assert by_value[host.orca_700]["label"] == (
        "7.0.0 (~/software/orca_7_0_0_linux_x86-64_shared_openmpi418_avx2)")
    assert by_value[host.orca_700]["version"] == "7.0.0"
    assert shown["in_effect"] == {"path": host.orca_611, "version": "6.1.1",
                                  "label": f"6.1.1 ({host.orca_611})"}
    assert shown["error"] == ""


def test_the_choice_list_shows_what_highest_puts_in_effect(host):
    shown = orca_choices({"orca_choice": "highest"}, "local")
    assert shown["selected"] == "highest"
    assert shown["in_effect"]["path"] == host.orca_700
    assert shown["in_effect"]["version"] == "7.0.0"
    # The default entry still says what "default" would run.
    assert shown["choices"][0]["path"] == host.orca_611


def test_a_stored_path_that_is_gone_is_listed_with_the_error(host, tmp_path):
    gone = str(tmp_path / "orca_6_0_1")
    shown = orca_choices({"orca_choice": gone}, "local")
    assert shown["selected"] == gone
    assert shown["choices"][-1]["value"] == gone
    assert shown["choices"][-1]["label"].endswith("(not found)")
    assert shown["in_effect"]["path"] == ""
    assert gone in shown["error"] and "found:" in shown["error"]


def test_the_settings_file_is_read_when_no_runtime_is_given(host):
    settings = Path(os.environ["HOME"]) / ".delfin_settings.json"
    settings.write_text('{"runtime": {"orca_choice": "highest"}}')
    assert orca_choice.choice_setting() == "highest"
    assert orca_choices()["in_effect"]["path"] == host.orca_700


# --- the setting survives load and save --------------------------------------

def test_the_setting_is_kept_by_the_settings_normaliser_and_a_dashboard_save():
    from delfin.user_settings import _normalized_settings_dict as normalize
    from delfin.user_settings import carry_runtime_sections

    assert "orca_choice" not in normalize({"runtime": {}})["runtime"]
    for stored, kept in (("highest", "highest"), ("Default", "default"), ("", "default"),
                         ("/opt/orca_7_0_0", "/opt/orca_7_0_0"),
                         # kept, so loading never fails; refused where a job runs it
                         ("orca7", "orca7")):
        normalized = normalize({"runtime": {"orca_choice": stored}})
        assert normalized["runtime"]["orca_choice"] == kept
    with pytest.raises(ValueError):
        normalize({"runtime": {"orca_choice": "/opt/orca\n7"}})
    merged = carry_runtime_sections({"orca_choice": "highest"}, {"backend": "local"})
    assert merged["orca_choice"] == "highest"
    assert carry_runtime_sections({"orca_choice": "highest"},
                                  {"orca_choice": "default"})["orca_choice"] == "default"


# --- the job runs it ---------------------------------------------------------

def test_a_local_job_runs_the_orca_its_backend_passed(host, monkeypatch):
    from delfin.dashboard import local_runner

    monkeypatch.setenv("DELFIN_ORCA_BASE", host.orca_700)
    monkeypatch.setenv("PATH", os.environ["PATH"])
    local_runner._export_job_orca()
    qm_runtime.clear_resolver_cache()
    assert os.environ["ORCA_PATH"] == host.orca_700
    assert qm_runtime.find_tool_executable("orca") == str(Path(host.orca_700) / "orca")


def test_a_job_base_that_is_not_an_orca_directory_is_not_exported(host, monkeypatch, tmp_path):
    from delfin.dashboard import local_runner

    monkeypatch.setenv("DELFIN_ORCA_BASE", str(tmp_path))
    monkeypatch.setenv("PATH", os.environ["PATH"])
    local_runner._export_job_orca()
    assert "ORCA_PATH" not in os.environ


# --- the record of a run -----------------------------------------------------

def _run_folder(tmp_path) -> Path:
    run = tmp_path / "run"
    run.mkdir(parents=True)
    (run / "CONTROL.txt").write_text("method=classic\n")
    return run


def test_the_record_of_a_run_names_the_orca_install_and_its_version(host, tmp_path):
    from delfin.provenance_record import build_record

    record = build_record(_run_folder(tmp_path))
    assert record["orca_install"] == {"path": host.orca_611, "version": "6.1.1"}
    host.shadow.stand_in("orca", version="7.0.0")
    record = build_record(_run_folder(tmp_path / "b"))
    assert record["orca_install"]["version"] == "7.0.0"


def test_the_record_writes_a_home_directory_as_a_tilde(host, tmp_path, monkeypatch):
    from delfin.provenance_record import build_record

    monkeypatch.setenv("ORCA_PATH", host.orca_700)
    qm_runtime.clear_resolver_cache()
    record = build_record(_run_folder(tmp_path))
    assert record["orca_install"] == {
        "path": "~/software/orca_7_0_0_linux_x86-64_shared_openmpi418_avx2",
        "version": "7.0.0"}


def test_the_record_says_missing_without_an_orca(host, tmp_path):
    from delfin.provenance_record import MISSING, build_record

    host.shadow.hide("orca")
    record = build_record(_run_folder(tmp_path))
    assert record["orca_install"] == {"path": MISSING, "version": MISSING}
