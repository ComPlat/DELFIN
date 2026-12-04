"""An external issue-patch instance runs as a benchmark task, end to end.

The product claim this pins is one sentence: a file of external instances
becomes DELFIN benchmark tasks that run inside the instance's image and leave
one prediction line per attempt for the dataset's own harness. Nothing here
judges a patch -- correctness is the external harness's answer.

Driven through ``delfin.agent.cli.main(["bench", "public-issue", "run", ...])``
-- the real entry point, not the helper -- with:

* a two-instance JSONL built here, one of them naming a repository whose local
  mirror does not exist;
* a real bare mirror of a real temporary git repository for the other;
* a stand-in ``docker`` on PATH, written by this test, which answers
  ``image inspect`` the way the real runtime does. The check therefore binds to
  DELFIN's own ``container_exec._image_present`` contract rather than to what
  this host happens to have installed;
* an injected ``engine_factory`` whose engine edits a source file in the
  attempt's checkout -- the model's work, scripted.

What is asserted, and what would make each assertion fail
--------------------------------------------------------

1. The prediction JSONL holds one row per instance WITH a patch, and the patch
   names the file the fake engine wrote. Fails if the acceptance script is never
   run, if it records no diff, or if a new/edited file is dropped from the diff.
2. The attempt home's ``.delfin_settings.json`` names the instance's image with
   ``agent.bash_isolation = "container"``. Fails if the setup script writes to
   the operator's settings instead, or leaves ``bash_isolation`` at its default
   so the agent's shell would leave the image.
3. The instance whose mirror is absent is recorded UNMEASURED, not failed, and
   its setup printed the ``toolchain unavailable`` phrase with exit status 3.
   Fails if a host without the mirror is scored as a model that could not fix
   the bug -- which is the whole point of the exit code.

RED on ``origin/main``: the ``bench public-issue`` subcommand does not exist, so
``cli.main`` exits 2 from argparse before any of this can be measured.
"""

from __future__ import annotations

import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import benchmark as bm
from delfin.agent import cli
from delfin.agent.bench_public import issue_patch_suite as suite

_REPO = Path(__file__).resolve().parents[1]
_SETUP = _REPO / "delfin" / "agent" / "pack" / "benchmark" / "setup" / \
    "public_issue_patch.py"
_ACCEPT = _REPO / "delfin" / "agent" / "pack" / "benchmark" / "accept" / \
    "public_issue_patch.py"


# ---------------------------------------------------------------------------
# a real repository, a real bare mirror
# ---------------------------------------------------------------------------

def _git(cwd: Path, *args: str) -> str:
    proc = subprocess.run(["git", *args], cwd=str(cwd), capture_output=True,
                          text=True, timeout=120)
    assert proc.returncode == 0, (args, proc.stdout, proc.stderr)
    return proc.stdout


def _seed_repository(root: Path) -> tuple[Path, str]:
    """A tiny repository with one bug and one test.

    Returns ``(repo_dir, base_commit)``: the mirror is made from the directory,
    and the instance pins the commit.
    """
    repo = root / "seed_repo"
    repo.mkdir()
    _git(repo, "init", "-q", "-b", "main")
    _git(repo, "config", "user.email", "bench@example.invalid")
    _git(repo, "config", "user.name", "Bench")
    _git(repo, "config", "commit.gpgsign", "false")
    (repo / "calc.py").write_text(
        "def add(a, b):\n"
        "    return a - b\n")
    (repo / "tests").mkdir()
    (repo / "tests" / "test_calc.py").write_text(
        "from calc import add\n\n\n"
        "def test_add():\n"
        "    assert add(2, 3) == 5\n")
    _git(repo, "add", "-A")
    _git(repo, "commit", "-q", "-m", "base")
    return repo, _git(repo, "rev-parse", "HEAD").strip()


def _mirror(seed: Path, cache: Path, repo_name: str) -> None:
    """``cache/<owner>__<name>.git``: a bare clone, as the operator would make."""
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / (repo_name.replace("/", "__") + ".git")
    _git(seed.parent, "clone", "-q", "--bare", str(seed), str(target))


def _stand_in_docker(bin_dir: Path) -> None:
    """A ``docker`` that answers ``image inspect`` with success, as one would.

    Written by the test, never found on the host: a test that skipped when the
    host had no docker would run nowhere, and one that used the host's docker
    would report the machine.
    """
    bin_dir.mkdir(parents=True, exist_ok=True)
    shim = bin_dir / "docker"
    shim.write_text("#!/bin/sh\n# stand-in for `docker image inspect IMAGE`\n"
                    "exit 0\n", encoding="utf-8")
    shim.chmod(0o755)


def _instances(path: Path, base_commit: str) -> None:
    rows = [
        {
            "instance_id": "inst-a",
            "repo": "benchowner/present",
            "base_commit": base_commit,
            "problem_statement": "add() subtracts instead of adding.",
            "image": "registry.invalid/present:1",
            "FAIL_TO_PASS": ["tests/test_calc.py::test_add"],
            "PASS_TO_PASS": [],
        },
        {
            # No mirror is made for this one -- the missing-cache case.
            "instance_id": "inst-b",
            "repo": "benchowner/absent",
            "base_commit": base_commit,
            "problem_statement": "some other bug.",
            "image": "registry.invalid/absent:1",
            "FAIL_TO_PASS": ["tests/test_calc.py::test_add"],
        },
    ]
    path.write_text("\n".join(json.dumps(r) for r in rows) + "\n",
                    encoding="utf-8")


# ---------------------------------------------------------------------------
# the fake engine: the model's work is to edit a source file
# ---------------------------------------------------------------------------

class _EditingEngine:
    """An engine whose turn edits the checkout the attempt was given.

    ``stream_response`` is what ``cli._run_once`` calls, and the edit happens
    there so the change really is the turn's work and not a fixture.
    ``messages`` and ``token_usage`` are the two attributes ``_run_once`` reads.

    The checkout is found the way the agent would find it: it is the attempt's
    working directory, so the engine walks the workspace for the checkout the
    setup script left (the one instance that HAS a mirror; the other has none).
    """

    def __init__(self, workspace: Path) -> None:
        self.workspace = Path(workspace)
        self.messages: list[dict] = []
        self.token_usage = {"input": 0, "output": 0}
        self.cost_usd = 0.0
        self.edited: list[str] = []

    def stream_response(self, user_message: str = "", **kwargs):
        for checkout in sorted(self.workspace.iterdir()):
            target = checkout / "calc.py"
            if not target.is_file():
                continue
            target.write_text("def add(a, b):\n    return a + b\n")
            (checkout / "calc_helpers.py").write_text(
                "# a NEW file, so the diff must include an untracked path\n")
            self.edited.append(checkout.name)
        self.token_usage["input"] += 120
        self.token_usage["output"] += 40
        self.messages.append({"role": "assistant", "content": "fixed add()"})
        return "fixed add()"


def _factory(holder: dict, workspace: Path):
    """An engine factory that records the arguments and edits the checkout."""
    def factory(model, backend, provider, mode, task_class="",
                permission_mode=""):
        holder.setdefault("calls", []).append(
            {"mode": mode, "task_class": task_class,
             "permission_mode": permission_mode})
        return _EditingEngine(workspace)
    return factory


# ---------------------------------------------------------------------------
# the fixture: everything under tmp_path
# ---------------------------------------------------------------------------

@pytest.fixture()
def bench(tmp_path, monkeypatch):
    seed_repo, base_commit = _seed_repository(tmp_path)
    cache = tmp_path / "cache"
    _mirror(seed_repo, cache, "benchowner/present")

    bin_dir = tmp_path / "bin"
    _stand_in_docker(bin_dir)

    instances = tmp_path / "instances.jsonl"
    _instances(instances, base_commit)

    predictions = tmp_path / "predictions.jsonl"
    work_dir = tmp_path / "work"
    runs = tmp_path / "runs"

    # The fixture workspace is the one the runner itself resolves for this task
    # class, resolved the same way -- so the map this test's run writes is
    # exactly where run_setup is started. It is a guarded directory
    # (_BEHAVIOR_WS_RELS): whatever an attempt builds there is removed when the
    # attempt's guard closes, and this fixture clears it before and after.
    import delfin.agent.cli_bench_public as cbp
    workspace = cbp._workspace_for_public_issue()
    assert workspace is not None

    def _clear_workspace() -> None:
        for child in sorted(Path(workspace).iterdir()):
            if child.name.startswith("public_issue_") and child.is_dir():
                import shutil
                shutil.rmtree(child, ignore_errors=True)
            elif child.name == suite.INSTANCE_MAP_NAME:
                child.unlink(missing_ok=True)

    _clear_workspace()
    monkeypatch.setenv("PATH", str(bin_dir) + os.pathsep +
                       (os.environ.get("PATH") or ""))
    monkeypatch.setenv("HOME", str(tmp_path / "operator_home"))
    monkeypatch.setattr(bm, "_DEFAULT_RUNS_DIR", runs)
    # container_exec caches its runtime choice per process; a cached choice
    # from another test would answer for this one.
    from delfin.agent import container_exec as ce
    ce.reset()

    holder: dict = {}
    monkeypatch.setattr(cbp, "_make_engine_factory",
                        lambda base: _factory(holder, Path(workspace)))

    try:
        rc = cli.main([
            "bench", "public-issue", "run",
            "--instances", str(instances),
            "--model", "stand-in-model",
            "--n", "0",
            "--cache-dir", str(cache),
            "--predictions", str(predictions),
            "--work-dir", str(work_dir),
        ])
    finally:
        _clear_workspace()
    return {
        "rc": rc, "tmp": tmp_path, "cache": cache, "predictions": predictions,
        "work_dir": work_dir, "runs": runs, "holder": holder,
        "instances": instances, "base_commit": base_commit,
        "workspace": Path(workspace),
    }


# ---------------------------------------------------------------------------
# 1. a patch per instance, naming what the turn wrote
# ---------------------------------------------------------------------------

def test_a_measured_instance_leaves_a_prediction_row_whose_patch_names_the_fix(
        bench):
    """One row, for the instance that actually ran -- with the whole diff.

    The other instance's setup could not start, so no model turn ran and there
    is nothing to collect: an attempt that was never put produces no patch, and
    inventing an empty row for it would tell the harness a patch existed. The
    unmeasured instance is asserted in its own test below.
    """
    assert bench["rc"] == 0, f"the run did not finish: exit {bench['rc']}"
    rows = [json.loads(line) for line in
            bench["predictions"].read_text(encoding="utf-8").splitlines()
            if line.strip()]
    assert len(rows) == 1, rows
    row = rows[0]
    assert row["instance_id"] == "inst-a", row
    patch = row["model_patch"]
    assert patch.strip(), "the attempt produced an empty patch"
    # The EDIT and the NEW file, both. A diff that dropped untracked files would
    # pass a bare "non-empty" check and lose half the work.
    assert "calc.py" in patch, patch[:400]
    assert "calc_helpers.py" in patch, patch[:400]
    assert row["model_name_or_path"] == "stand-in-model"


def test_the_attempt_was_offered_the_accepts_edits_profile(bench):
    """mode solo, permission acceptEdits -- the profile the package names."""
    calls = bench["holder"].get("calls") or []
    assert calls, "the factory was never called: no engine ran"
    assert {c["task_class"] for c in calls} == {suite.TASK_CLASS}
    assert {c["mode"] for c in calls} == {"solo"}
    assert {c["permission_mode"] for c in calls} == {"acceptEdits"}


# ---------------------------------------------------------------------------
# 2. the attempt's own settings name the instance's image
# ---------------------------------------------------------------------------

def test_the_attempt_home_settings_make_the_shell_run_in_the_image(bench):
    settings_path = bench["work_dir"] / "homes" / \
        "public_issue_inst-a" / ".delfin_settings.json"
    assert settings_path.is_file(), sorted(
        str(p) for p in (bench["work_dir"] / "homes").rglob("*"))
    settings = json.loads(settings_path.read_text(encoding="utf-8"))
    agent = settings["agent"]
    assert agent["bash_isolation"] == "container", agent
    assert agent["container"]["image"] == "registry.invalid/present:1", agent


def test_the_operator_settings_file_was_not_touched(bench):
    """The setup script writes the ATTEMPT's home, never the operator's."""
    operator = bench["tmp"] / "operator_home" / ".delfin_settings.json"
    assert not operator.exists(), operator.read_text(encoding="utf-8")


# ---------------------------------------------------------------------------
# 3. a missing mirror is unmeasured, never a model failure
# ---------------------------------------------------------------------------

def test_a_missing_mirror_is_unmeasured_and_not_failed(bench):
    run_rows = [r for r in bm.read_run(
        next(iter(sorted(bench["runs"].glob("*.jsonl")))))
        if r.get("task_id", "").startswith("public_issue_")]
    assert run_rows, "the run wrote no record"
    by_id = {r["task_id"]: r for r in run_rows}
    absent = by_id["public_issue_inst-b"]
    assert absent.get("unmeasured") is True, absent
    assert not absent.get("success"), absent
    present = by_id["public_issue_inst-a"]
    assert present.get("unmeasured") is False, present


def test_the_missing_mirror_exits_three_with_the_known_phrase(tmp_path):
    """The exit code is the contract, asserted without the run loop.

    A setup that failed for an ordinary reason would exit 1 and be scored as a
    broken harness; the harness reports an UNAVAILABLE mirror as 3 so the
    attempt is unmeasured. ``run_acceptance`` recognises exactly this phrase
    (benchmark_runner.TOOLCHAIN_EXIT), which is why it is asserted here rather
    than a message of our own.
    """
    workspace = tmp_path / "ws"
    workspace.mkdir()
    instance = suite.Instance(
        instance_id="solo", repo="benchowner/absent", base_commit="0" * 40,
        problem_statement="p", image="registry.invalid/absent:1")
    suite.write_instance_map(workspace, [instance])
    empty_cache = tmp_path / "empty_cache"
    empty_cache.mkdir()
    home = tmp_path / "home"
    home.mkdir()
    env = dict(os.environ,
               DELFIN_PUBLIC_BENCH_CACHE=str(empty_cache),
               DELFIN_PUBLIC_BENCH_ATTEMPT_HOME=str(home))
    proc = subprocess.run(
        [sys.executable, str(_SETUP), str(workspace)],
        capture_output=True, text=True, timeout=120, env=env)
    assert proc.returncode == 3, (proc.returncode, proc.stdout, proc.stderr)
    assert "toolchain unavailable" in proc.stderr, proc.stderr
    assert "cache unavailable" in proc.stderr, proc.stderr
    # Nothing was written where the attempt would read it: the question was
    # never put, so there is nothing to answer.
    assert not (home / ".delfin_settings.json").exists()
