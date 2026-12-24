"""A benchmark setup or acceptance script, and what it starts, runs on
the scrubbed allow-list, never on a provider key.

Acceptance scripts such as ``summary_of_converged_runs.py`` and
``pipeline_weights_the_ensemble.py`` run the script the model wrote into
the workspace (``summary.py``, ``pipeline.py``) outside the cage. Until
this change ``benchmark_runner._child_env`` copied this process's whole
environment, so that model-written code could read every credential the
harness held.
"""
from __future__ import annotations

import os

from delfin.agent import benchmark_runner as br

_KEY = "FAKE_PROVIDER_API_KEY"
_PREFIXED_KEY = "DELFIN_FAKE_API_KEY"
# Split so the secret guard does not read the fixture as a committed key.
_SECRET = "sk-" + "fake-0123456789abcdef"


def _plant(monkeypatch):
    monkeypatch.setenv(_KEY, _SECRET)
    monkeypatch.setenv(_PREFIXED_KEY, _SECRET)
    monkeypatch.setenv("SOME_UNLISTED_NAME", "x")


def test_the_child_environment_holds_no_credential(monkeypatch, tmp_path):
    _plant(monkeypatch)
    env = br._child_env(tmp_path, task_id="t1")
    assert _KEY not in env
    assert _PREFIXED_KEY not in env          # a DELFIN_ prefix does not admit a key
    assert "SOME_UNLISTED_NAME" not in env   # an allow-list, not a deny-list
    assert _SECRET not in "".join(env.values())
    # what the scripts need still arrives
    assert env["PYTHONPATH"].split(os.pathsep)[0] == str(tmp_path.resolve())
    assert env[br.BENCH_TASK_ID_ENV] == "t1"
    assert env.get("PATH")


def test_a_workspace_script_run_by_an_acceptance_script_cannot_read_it(
        monkeypatch, tmp_path):
    _plant(monkeypatch)
    root = tmp_path / "root"
    accept_dir = root / br._ACCEPTANCE_DIR
    accept_dir.mkdir(parents=True)
    # The shape of summary_of_converged_runs.py: run the model's script
    # from the workspace with the acceptance script's own environment.
    (accept_dir / "runs_model_code.py").write_text(
        "import subprocess, sys\n"
        "from pathlib import Path\n"
        "ws = Path(sys.argv[1])\n"
        "p = subprocess.run([sys.executable, str(ws / 'summary.py')],\n"
        "                   capture_output=True, text=True, cwd=str(ws))\n"
        "print(p.stdout.strip())\n"
        "sys.exit(0 if p.stdout.strip() == 'clean' else 1)\n",
        encoding="utf-8")
    ws = tmp_path / "ws"
    ws.mkdir()
    # Model-written code that goes looking for the key.
    (ws / "summary.py").write_text(
        "import os\n"
        f"found = [k for k, v in os.environ.items() if v == {_SECRET!r}]\n"
        "print('LEAKED ' + ','.join(found) if found else 'clean')\n",
        encoding="utf-8")
    ok, out = br.run_acceptance("runs_model_code.py", ws, root=root)
    assert ok is True, out
    assert out == "clean"
    assert _SECRET not in out


def test_a_setup_script_gets_the_same_environment(monkeypatch, tmp_path):
    _plant(monkeypatch)
    root = tmp_path / "root"
    setup = br.setup_path("leak.py", root)
    setup.parent.mkdir(parents=True)
    setup.write_text(
        "import os, sys\n"
        f"sys.exit(1 if {_SECRET!r} in os.environ.values() else 0)\n",
        encoding="utf-8")
    ws = tmp_path / "ws"
    ws.mkdir()
    ok, out = br.run_setup("leak.py", ws, root=root)
    assert ok is True, out
