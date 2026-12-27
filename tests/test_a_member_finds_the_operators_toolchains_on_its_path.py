"""A member starts with the operator's toolchains first on its PATH.

Measured over every swarm run to 2026-12-27: 24,213 refusals
``outside_ws <home>/.bun/bin``. Members working on ``tui/`` (built and
tested with Bun) found no ``bun`` on the PATH the tick handed them and went
looking in Bun's install place, which the gate refuses. A caged command reads
the prefixes its agent process's PATH names (``_caged_read_paths``), so the
PATH is the one door a toolchain has into the cage.

Input: ``wave.start`` of one stand-in member, its launch environment
captured (the RT-05 capture). Output: the PATH begins with the toolchain
directory and Bun's ``~/.bun/bin`` when each exists, keeps the tick's own
entries, and never names a directory under ``~/.delfin``; the caged read
paths of a process with that PATH then include both prefixes.
"""
from __future__ import annotations

import os

from tests import test_a_wave_is_run_through_delfin as _wave
from tests.test_rt_05_the_members_agent_process_gets_no_credential import (
    _capture_member_env,
)

waves = _wave.waves


def _member_tools():
    """Imported when a case runs: the module is new, and a module-level
    import would make every case uncollectable on the base instead of red
    for the reason it names."""
    from delfin.agent.swarm import member_tools
    return member_tools


def _executable(path):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("#!/bin/sh\n")
    path.chmod(0o755)


def test_the_member_path_starts_with_the_toolchains(waves, monkeypatch, tmp_path):
    home = tmp_path / "home"
    tc = tmp_path / "toolchains" / "bin"
    _executable(home / ".bun" / "bin" / "bun")
    _executable(tc / "node")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_TOOLCHAIN_BIN", str(tc))
    env = _capture_member_env(monkeypatch, {"PATH": "/usr/bin:/bin"},
                              waves["repo"])
    parts = env["PATH"].split(os.pathsep)
    assert parts[:2] == [str(tc), str(home / ".bun" / "bin")], parts
    assert parts[2:] == ["/usr/bin", "/bin"], parts


def test_no_toolchain_no_change(waves, monkeypatch, tmp_path):
    """Control: a host with neither directory keeps the tick's PATH as is."""
    monkeypatch.setenv("HOME", str(tmp_path / "home"))
    monkeypatch.setenv("DELFIN_TOOLCHAIN_BIN", str(tmp_path / "absent"))
    env = _capture_member_env(monkeypatch, {"PATH": "/usr/bin:/bin"},
                              waves["repo"])
    assert env["PATH"] == "/usr/bin:/bin"


def test_a_bun_dir_without_bun_and_a_hidden_dir_are_left_out(monkeypatch, tmp_path):
    home = tmp_path / "home"
    (home / ".bun" / "bin").mkdir(parents=True)          # no bun in it
    hidden = home / ".delfin" / "tools" / "bin"
    _executable(hidden / "bun")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_TOOLCHAIN_BIN", str(hidden))
    assert _member_tools().tool_dirs() == []
    assert _member_tools().member_path("/a:/a:/b") == "/a:/b"


def test_the_cage_reads_what_the_member_path_names(monkeypatch, tmp_path):
    """The step after the PATH: the caged rule's read set is built from the
    agent process's PATH, a ``bin`` granting its parent prefix."""
    from delfin.agent import api_client

    home = tmp_path / "home"
    _executable(home / ".bun" / "bin" / "bun")
    tc = tmp_path / "toolchains" / "bin"
    _executable(tc / "node")
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setenv("DELFIN_TOOLCHAIN_BIN", str(tc))
    monkeypatch.setenv("PATH", _member_tools().member_path("/usr/bin"))

    class _P:
        workspace = str(tmp_path)

        def all_workspace_roots(self):
            return [str(tmp_path / "ws")]

    reads = api_client._caged_read_paths(_P())
    assert os.path.realpath(home / ".bun") in reads, reads
    assert os.path.realpath(tc.parent) in reads, reads
    assert os.path.realpath(home) not in reads, reads
