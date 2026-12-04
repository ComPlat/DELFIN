"""The automatic test run starts without the provider keys.

Every other command the agent runs is built from ``_scrubbed_bash_env``.
The automatic test run after an edit was not: a test the model had written
read ``KIT_TOOLBOX_API_KEY`` inside the cage and its output came back into
the conversation (review of #1007, 2026-12-03, measured on main).
"""
from __future__ import annotations

import subprocess

from delfin.agent import api_client as A


def test_the_test_command_runs_with_the_scrubbed_environment(tmp_path, monkeypatch):
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "probe-key-value")
    monkeypatch.setenv("BLABLADOR_API_KEY", "probe-key-value")
    monkeypatch.setattr(A, "_auto_verify_confinement", lambda perms: True)
    monkeypatch.setattr(A, "_bash_isolation_argv",
                        lambda command, ws, perms: ["true"])
    seen = {}
    real = subprocess.run

    def run(argv, **kw):
        seen["env"] = kw.get("env")
        return real(argv, **kw)

    monkeypatch.setattr(A.subprocess, "run", run)
    A._run_test_command("python -m pytest -q", tmp_path, 30)
    env = seen["env"]
    assert env is not None, "the test run inherited the whole environment"
    assert "KIT_TOOLBOX_API_KEY" not in env
    assert "BLABLADOR_API_KEY" not in env
