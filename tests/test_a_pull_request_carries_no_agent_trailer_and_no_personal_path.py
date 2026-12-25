"""The required CI check refuses a pull request whose commits carry an
``Agent:`` trailer or whose commits or description name a personal path.

Before this, the rule lived only in the operator's landing steps: a branch
pushed without them reached main with swarm trailers, and a description
with a scratch path was published (both happened, 2026-12-04/05).
"""
from __future__ import annotations

import importlib.util
import os
import subprocess
from pathlib import Path

import pytest
import yaml

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / ".github" / "ci" / "pr_hygiene.py"


def _load():
    spec = importlib.util.spec_from_file_location("pr_hygiene", SCRIPT)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


H = _load()

# Built from parts so this file itself names no personal path.
_PERSONAL_HOME = "/" + "home" + "/" + "alice" + "/DELFIN/x.py"
_SCRATCH = "/" + "tmp" + "/" + "claude-" + "1001/scratch/x"


def test_an_agent_trailer_is_refused():
    found = H.problems([("a" * 40, "Fix x\n\nAgent: zz-land\n")], "")
    assert any("Agent: trailer" in p for p in found), found


def test_the_word_agent_inside_a_sentence_is_not_a_trailer():
    assert H.problems([("a" * 40, "Agent: is a word here only\n")], "") != []
    assert H.problems([("a" * 40, "The agent: now commits\n")], "") == []


@pytest.mark.parametrize("text", [_PERSONAL_HOME, _SCRATCH,
                                  "/" + "Users" + "/bob/code/x"])
def test_a_personal_path_is_refused_in_a_message_and_in_the_description(text):
    assert H.problems([("b" * 40, f"see {text}")], "")
    assert H.problems([], f"see {text}")


_HOME = "/" + "home" + "/"


@pytest.mark.parametrize("text", [_HOME + "<user>/DELFIN", _HOME + "user/x",
                                  _HOME + "runner/work/DELFIN", _HOME + "you/x",
                                  _HOME + "$USER/x", _HOME + "delfin/.delfin"])
def test_a_placeholder_home_passes(text):
    assert H.problems([("c" * 40, f"see {text}")], f"see {text}") == []


def test_a_person_side_mark_the_change_adds_is_listed():
    diff = "\n".join([
        "+++ b/tests/test_x.py",
        "+@pytest.mark.person_side",
        "+pytestmark = [pytest.mark.person_side]",
        "+from tests.tui_service import ServiceProcess",
        "+    # person_side is mentioned, not used",
        "-@pytest.mark.person_side",
        "+++ b/tests/_person_side.py",
        "+@pytest.mark.person_side",
        "+++ b/delfin/x.py",
        "+@pytest.mark.person_side",
    ])
    assert H.person_side_added(diff) == [
        "tests/test_x.py: @pytest.mark.person_side",
        "tests/test_x.py: pytestmark = [pytest.mark.person_side]",
        "tests/test_x.py: from tests.tui_service import ServiceProcess",
    ]


def test_the_script_reads_the_range_and_the_environment(tmp_path):
    """End to end: a real repository, the range the workflow passes."""
    env = {**os.environ, "GIT_AUTHOR_NAME": "t", "GIT_AUTHOR_EMAIL": "t@t",
           "GIT_COMMITTER_NAME": "t", "GIT_COMMITTER_EMAIL": "t@t"}

    def git(*a):
        return subprocess.run(["git", "-C", str(tmp_path), *a], check=True,
                              capture_output=True, text=True, env=env).stdout

    git("init", "-q", "-b", "main")
    git("commit", "-q", "--allow-empty", "-m", "base")
    git("checkout", "-q", "-b", "pr")
    git("commit", "-q", "--allow-empty", "-m", "work\n\nAgent: a1\n")
    git("checkout", "-q", "main")
    git("merge", "-q", "--no-ff", "-m", "merge", "pr")
    run = subprocess.run(["python3", str(SCRIPT), "--range", "HEAD^1..HEAD^2"],
                         cwd=tmp_path, capture_output=True, text=True,
                         env={**env, "PR_BODY": f"notes in {_SCRATCH}"})
    assert run.returncode == 1, run.stdout + run.stderr
    assert "Agent: trailer" in run.stdout
    assert "description names a personal path" in run.stdout


def test_the_required_check_runs_it_and_passes_the_description_by_environment():
    """In the job the ruleset requires, on pull requests, and the body never
    inside the ``run`` line (an expression there is a script injection)."""
    wf = yaml.safe_load((REPO / ".github" / "workflows" / "ci.yml").read_text())
    job = next(j for j in wf["jobs"].values() if j.get("name") == "tests (py3.11)")
    step = next(s for s in job["steps"] if "pr_hygiene.py" in str(s.get("run", "")))
    assert "pull_request" in step["if"]
    assert "github.event.pull_request.body" in str(step["env"]["PR_BODY"])
    assert "${{" not in step["run"]
