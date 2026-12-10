"""The ORCA chosen in the settings tab is the one every job runs.

Three ORCA versions can sit side by side under ~/software (6.1.0, 6.1.1,
7.0.0); the settings tab lists them and stores the choice as
``runtime.orca_base`` (or per backend). The dashboard preferred a directory
named ``6_1_1`` when nothing was chosen, and ``delfin.api`` -- every
submission of the agent -- passed no ORCA at all, so the job script took the
first ``orca_*`` in alphabetical order (6.1.0). A choice made in the settings
never reached the agent's jobs, and with nothing chosen the dashboard and the
agent ran different versions. Both now ask ``chosen_orca_base``.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from delfin import api
from delfin.dashboard import backend_local, backend_slurm
from delfin.runtime_setup import chosen_orca_base, discover_orca_installations

VERSIONS = ("orca_6_1_0_linux_x86-64_shared_openmpi418_avx2",
            "orca_6_1_1_linux_x86-64_shared_openmpi418_avx2",
            "orca_7_0_0_linux_x86-64_shared_openmpi418_avx2")


@pytest.fixture
def home(tmp_path, monkeypatch):
    """A HOME with three unpacked ORCA versions and no ORCA named anywhere else."""
    software = tmp_path / "software"
    for name in VERSIONS:
        d = software / name
        d.mkdir(parents=True)
        for program in ("orca", "orca_plot", "orca_mdci"):
            exe = d / program
            exe.write_text("#!/bin/sh\n", encoding="utf-8")
            exe.chmod(0o755)
    monkeypatch.setenv("HOME", str(tmp_path))
    empty_bin = tmp_path / "bin"
    empty_bin.mkdir()
    monkeypatch.setenv("PATH", str(empty_bin))
    for key in ("DELFIN_ORCA_BASE", "ORCA_BINARY", "ORCA_PATH", "DELFIN_ORCA_BINARY",
                "ORCA_DIR"):
        monkeypatch.delenv(key, raising=False)
    # The product also searches fixed system directories (/opt/orca, module
    # trees); a host that has an ORCA there must not appear in the fixture.
    monkeypatch.setattr("delfin.runtime_setup.discover_system_tool_candidates",
                        lambda *a, **k: [])
    from delfin import qm_runtime
    if hasattr(qm_runtime, "clear_resolver_cache"):
        qm_runtime.clear_resolver_cache()
    return software


def _api_orca(monkeypatch, runtime, *, slurm=True):
    built = {}

    class _Backend:
        def __init__(self, **kwargs):
            built.update(kwargs)

    real_which = shutil.which
    monkeypatch.setattr(shutil, "which",
                        lambda name, *a, **k: (f"/usr/bin/{name}" if slurm else None)
                        if name in ("sbatch", "squeue") else real_which(name, *a, **k))
    monkeypatch.setattr(backend_slurm, "SlurmJobBackend", _Backend)
    monkeypatch.setattr(backend_local, "LocalJobBackend", _Backend)
    monkeypatch.setattr("delfin.user_settings.load_settings", lambda: {"runtime": runtime})
    api._resolve_backend()
    return built["orca_base"]


def test_the_settings_tab_lists_all_three_versions_newest_first(home):
    found = discover_orca_installations(search_roots=[home])
    assert [Path(p).name for p in found] == list(reversed(VERSIONS))


@pytest.mark.parametrize("where", ["slurm section", "top level"])
def test_the_agents_jobs_run_the_version_chosen_in_the_settings(home, monkeypatch, where):
    chosen = str(home / VERSIONS[1])
    runtime = ({"slurm": {"orca_base": chosen}} if where == "slurm section"
               else {"orca_base": chosen})
    assert _api_orca(monkeypatch, runtime) == chosen


def test_a_version_chosen_for_slurm_wins_over_the_top_level_one(home, monkeypatch):
    runtime = {"orca_base": str(home / VERSIONS[0]),
               "slurm": {"orca_base": str(home / VERSIONS[2])}}
    assert _api_orca(monkeypatch, runtime) == str(home / VERSIONS[2])


def test_with_nothing_chosen_the_agent_gets_what_delfin_doctor_names(home, monkeypatch):
    from delfin.qm_runtime import find_orca_dir

    expected = find_orca_dir()
    assert Path(expected).name == VERSIONS[2]
    assert _api_orca(monkeypatch, {}) == expected
    assert chosen_orca_base({}, "slurm") == expected


def test_the_agent_on_a_host_without_slurm_runs_the_local_choice(home, monkeypatch):
    chosen = str(home / VERSIONS[0])
    runtime = {"local": {"orca_base": chosen}}
    assert _api_orca(monkeypatch, runtime, slurm=False) == chosen


def test_an_orca_named_in_the_environment_comes_before_the_newest(home, monkeypatch):
    named = str(home / VERSIONS[1])
    monkeypatch.setenv("DELFIN_ORCA_BASE", named)
    assert chosen_orca_base({}, "slurm") == named


def test_the_dashboard_asks_the_same_function():
    """No version name is preferred in the dashboard's own code any more."""
    import delfin.dashboard as dashboard
    from delfin import runtime_setup

    assert dashboard.chosen_orca_base is runtime_setup.chosen_orca_base
    source = Path(dashboard.__file__).read_text(encoding="utf-8")
    assert "'6_1_1'" not in source and '"6_1_1"' not in source


def test_no_orca_anywhere_gives_an_empty_choice(tmp_path, monkeypatch):
    monkeypatch.setenv("HOME", str(tmp_path))
    monkeypatch.setenv("PATH", str(tmp_path))
    for key in ("DELFIN_ORCA_BASE", "ORCA_BINARY", "ORCA_PATH", "DELFIN_ORCA_BINARY"):
        monkeypatch.delenv(key, raising=False)
    monkeypatch.setattr("delfin.runtime_setup.find_orca_dir", lambda *a, **k: "")
    assert chosen_orca_base({}, "slurm") == ""
