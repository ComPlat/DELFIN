# SPDX-License-Identifier: MIT
"""RT-05 (b): every name the harness must not hand a member's agent process.

``wave._launch`` starts the member as a subprocess with ``env=dict(os.environ,
...)``, so before PR #997 the tick's whole environment arrived in the member's
*agent process*: a GitHub token, an SSH agent socket, an askpass helper, git
configuration that names a program to run, and Python start-up hooks. The
member's own shell children were already scrubbed separately
(``_scrubbed_bash_env``); the agent process was not.

PR #997 added ``_MEMBER_ENV_DROPPED`` (wave.py:883) and the pop in ``_launch``
(wave.py:922). The test that shipped with it covers eight of the names. The
rest were readable in the source and never exercised, so an edit to the set
could drop one and CI would stay green.

This test is a ratchet over the WHOLE declared set plus the ``VSCODE_``
prefix. It is green before and after this package's changes by design: it is
not a red test, and PR.md says so rather than claiming one. Its value is that
it fails if a name leaves the set or the pop stops running -- which is the
question worth asking of an allow-list that only the source vouches for.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent.swarm import wave
from tests import test_a_wave_is_run_through_delfin as _wave

waves = _wave.waves
_task = _wave._task


def _capture_member_env(monkeypatch, planted: dict[str, str], repo) -> dict:
    """Start one member and return the environment its process was given."""
    for name, value in planted.items():
        monkeypatch.setenv(name, value)
    seen: list[dict] = []
    real = subprocess.Popen

    def capture(*args, **kwargs):
        # wave.start also runs a harness smoke check (refresh_harness) whose
        # Popen inherits the tick's whole ambient env -- including an ambient
        # DELFIN_AGENT_LABEL, so the env alone cannot tell the two apart.
        # Select the member by its argv: the fixture's stand-in script.
        argv = args[0] if args else kwargs.get("args") or []
        if "member.py" in " ".join(str(a) for a in argv):
            seen.append(dict(kwargs.get("env") or {}))
        return real(*args, **kwargs)

    monkeypatch.setattr(wave.subprocess, "Popen", capture)
    out = wave.start("r5", [_task("a", "commit prmd")], repo, wait=False)
    assert out["started"] == ["a"]
    assert seen, "the member was launched through subprocess.Popen"
    return seen[0]


def test_the_declared_set_is_what_the_launch_drops(waves, monkeypatch):
    """One row per declared name, plus the VSCODE_ prefix.

    ``_MEMBER_ENV_DROPPED`` is the contract; the launch is what enforces it.
    Every name is planted at once, so a name that is declared but no longer
    popped shows up as a leak rather than in a per-test sample.
    """
    planted = {name: f"/planted/{name}" for name in wave._MEMBER_ENV_DROPPED}
    planted["VSCODE_GIT_ASKPASS_MAIN"] = "/planted/vscode"
    planted["VSCODE_IPC_HOOK_CLI"] = "/planted/vscode-ipc"

    env = _capture_member_env(monkeypatch, planted, waves["repo"])

    leaked = sorted(name for name in planted if name in env)
    assert not leaked, (
        f"the member's agent process inherited {leaked}; "
        f"_MEMBER_ENV_DROPPED declares {len(wave._MEMBER_ENV_DROPPED)} names "
        f"and _launch must pop every one plus the VSCODE_ prefix")


def test_a_member_keeps_the_variables_it_needs_to_run(waves, monkeypatch):
    """The control: the scrub must not empty the environment.

    A set that dropped everything would pass the test above and break every
    member. HOME and PATH must still reach it.
    """
    planted = {name: f"/planted/{name}" for name in wave._MEMBER_ENV_DROPPED}
    env = _capture_member_env(monkeypatch, planted, waves["repo"])
    assert env.get("PATH"), "the member lost PATH"
    # The member knows the run it belongs to, and that is the run the
    # harness started -- not whatever run the ambient environment names.
    # (A whole wave runs from a member's shell, so DELFIN_SWARM_RUN is in
    # the ambient env too; _launch must overwrite it, not inherit it.)
    assert env.get("DELFIN_SWARM_RUN") == "r5", (
        "the member's DELFIN_SWARM_RUN is not the run it was started for")
    assert env.get("DELFIN_AGENT_LABEL", "").startswith("r5/"), (
        "the member does not carry its own label")


@pytest.mark.parametrize("name", [
    "GH_TOKEN", "GITHUB_TOKEN", "SSH_AUTH_SOCK", "GIT_CONFIG_GLOBAL",
    "PYTHONSTARTUP", "LD_PRELOAD",
])
def test_the_names_that_matter_most_are_declared(waves, name):
    """The names a push or an import could not happen without.

    Parametrized so a future edit that removes one from the set names the
    missing credential in the report instead of failing anonymously.
    """
    assert name in wave._MEMBER_ENV_DROPPED, (
        f"{name} is no longer dropped from a member's environment")
