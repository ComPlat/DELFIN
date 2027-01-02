"""A pull request description must prove its effect, checkably.

``delfin.agent.ci_proof_of_effect`` reads the ``## Proof of effect`` section
of a description and checks, without running anything, that it is there,
that its four lines have content, that the tests it names exist in the head
tree and that it mentions the changed code. Each test builds a repository
with real git revisions whose true answer is known; the last ones run the
CI script and read the two callers (the lint step, the land gate).
"""
from __future__ import annotations

import os
import subprocess
import sys
from pathlib import Path

import pytest

from delfin.agent import ci_proof_of_effect as poe

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / ".github" / "ci" / "effect_check.py"


def _git(root: Path, *args: str) -> str:
    r = subprocess.run(["git", "-C", str(root), *args], capture_output=True,
                       text=True, check=True)
    return r.stdout.strip()


def _commit(root: Path, files: dict[str, str], message: str) -> str:
    for rel, text in files.items():
        path = root / rel
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text, encoding="utf-8")
    _git(root, "add", "--", *files)
    _git(root, "-c", "user.name=t", "-c", "user.email=t@example.org",
         "commit", "-q", "-m", message)
    return _git(root, "rev-parse", "HEAD")


@pytest.fixture()
def repo(tmp_path: Path):
    """Base: one module. Head: the module changed, with a test of it."""
    root = tmp_path / "repo"
    root.mkdir()
    _git(root, "init", "-q")
    base = _commit(root, {"delfin/agent/preview.py": "def render():\n    return 1\n"},
                   "base")
    head = _commit(root, {
        "delfin/agent/preview.py": "def render():\n    return 2\n",
        "tests/test_the_preview_renders.py":
            "from delfin.agent import preview\n\n"
            "def test_it_renders_two():\n    assert preview.render() == 2\n",
    }, "change")
    return root, base, head


GOOD = """Title line

## Proof of effect
- Entry path: `delfin-agent preview` (delfin/agent/preview.py)
- Real run: `python -m delfin.agent.preview --once`
- Evidence: tests/test_the_preview_renders.py::test_it_renders_two red on the base, green here
- Artifact: scratch/realrun/preview.log

## Notes
nothing else
"""


def _failures(repo, body):
    root, base, head = repo
    return poe.findings(root, base, head, body)[0]


def test_a_complete_section_passes(repo):
    assert _failures(repo, GOOD) == []
    root, base, head = repo
    assert poe.check(root, f"{base}..{head}", GOOD)[0] == 0


def test_a_description_without_the_section_is_rejected(repo):
    failures = _failures(repo, "Title\n\nIt works, trust me.\n")
    assert len(failures) == 1 and "has no '## Proof of effect'" in failures[0]
    root, base, head = repo
    assert poe.check(root, f"{base}..{head}", "no section")[0] == 1


def test_a_section_inside_a_code_fence_is_no_section(repo):
    body = "Title\n\n```\n" + GOOD.split("\n", 2)[2] + "\n```\n"
    assert "has no '## Proof of effect'" in _failures(repo, body)[0]


@pytest.mark.parametrize("label", ["Entry path", "Real run", "Evidence", "Artifact"])
def test_each_of_the_four_lines_is_required(repo, label):
    body = "\n".join(line for line in GOOD.splitlines()
                     if not line.startswith(f"- {label}:"))
    assert any(f"no '{label.capitalize()}:' line" in f for f in _failures(repo, body))


@pytest.mark.parametrize("value", ["n/a", "TODO", "<the command>", "-", ""])
def test_a_placeholder_is_no_content(repo, value):
    body = GOOD.replace("`python -m delfin.agent.preview --once`", value)
    assert any("no 'Real run:' line" in f for f in _failures(repo, body))


def test_the_alternative_labels_count(repo):
    body = (GOOD.replace("- Real run:", "- **Replay**:")
            .replace("- Evidence:", "- Before/after:").replace("- Artifact:", "- Log:"))
    assert _failures(repo, body) == []


def test_a_named_test_file_that_does_not_exist_is_rejected(repo):
    body = GOOD.replace("test_the_preview_renders.py", "test_the_preview_is_fast.py")
    failures = _failures(repo, body)
    assert any("tests/test_the_preview_is_fast.py, which is not in the tree" in f
               for f in failures)


def test_a_named_test_function_that_does_not_exist_is_rejected(repo):
    body = GOOD.replace("::test_it_renders_two", "::test_it_renders_three")
    failures = _failures(repo, body)
    assert failures == [
        "the Proof of effect section names "
        "tests/test_the_preview_renders.py::test_it_renders_three, and "
        "tests/test_the_preview_renders.py defines no test_it_renders_three"]


def test_a_parametrised_test_id_is_read_by_its_function(repo):
    body = GOOD.replace("::test_it_renders_two", "::test_it_renders_two[fast-1]")
    assert _failures(repo, body) == []


def test_a_section_that_mentions_none_of_the_changed_code_is_rejected(tmp_path):
    root = tmp_path / "repo"
    root.mkdir()
    _git(root, "init", "-q")
    base = _commit(root, {"delfin/agent/preview.py": "X = 1\n",
                          "tests/test_other.py": "def test_x():\n    assert True\n"},
                   "base")
    head = _commit(root, {"delfin/agent/preview.py": "X = 2\n"}, "change")
    body = ("T\n\n## Proof of effect\n- Entry path: the dashboard\n"
            "- Real run: `pytest tests/test_other.py`\n"
            "- Evidence: tests/test_other.py::test_x green\n- Artifact: ci log\n")
    failures = poe.findings(root, base, head, body)[0]
    assert len(failures) == 1 and "mentions the changed code" in failures[0]
    assert "delfin/agent/preview.py" in failures[0]


def test_a_named_test_that_imports_the_changed_module_is_the_mention(repo):
    body = ("T\n\n## Proof of effect\n- Entry path: the agent's tool call\n"
            "- Real run: `pytest -q`\n"
            "- Evidence: tests/test_the_preview_renders.py green, was red\n"
            "- Artifact: ci log of the run\n")
    assert _failures(repo, body) == []


@pytest.mark.parametrize("files", [
    {"docs/manual.md": "text\n"},
    {"README.md": "text\n"},
    {"tests/test_new.py": "def test_x():\n    assert True\n",
     "tests/fixtures/data.json": "{}\n"},
])
def test_documentation_and_test_only_changes_are_exempt(repo, files):
    root, _base, head = repo
    new = _commit(root, files, "exempt")
    failures, info = poe.findings(root, head, new, "no section at all")
    assert failures == [] and info and info[0].startswith("exempt")


@pytest.mark.parametrize("files", [
    {"delfin/agent/test_runner.py": "def run_all():\n    return 1\n"},
    {"delfin/agent/pack/skills/pr.md": "Run the helper, then open the PR.\n"},
    {"delfin/agent/prompts/system.rst": "You are careful.\n"},
    {"delfin/agent/tests/test_inner.py": "def test_y():\n    assert True\n"},
    {"delfin/agent/tests/conftest.py": "import pytest\n"},
])
def test_product_code_that_looks_like_a_test_or_a_document_is_charged(repo, files):
    """Everything under ``delfin/`` is charged: a ``test_*.py`` there is a
    product module, Markdown a skill or a prompt, and a ``tests`` directory
    ships with the product."""
    root, _base, head = repo
    new = _commit(root, files, "product")
    failures, _info = poe.findings(root, head, new, "no section at all")
    assert failures and "has no '## Proof of effect'" in failures[0]
    assert "push again" in failures[0]


def test_one_product_file_among_the_documents_is_charged(repo):
    root, _base, head = repo
    new = _commit(root, {"docs/manual.md": "text\n",
                         "delfin/agent/preview.py": "def render():\n    return 3\n"},
                  "mixed")
    assert poe.findings(root, head, new, "no section")[0]


def test_a_batch_is_not_asked_for_a_section_of_its_own(repo):
    root, base, head = repo
    body = "Lands these pull requests together.\n\n- #12 one\n- #13 two\n"
    code, lines = poe.check(root, f"{base}..{head}", body, "Batch: #12 #13")
    assert code == 0 and "batch of #12 #13" in lines[0]


def test_a_pull_request_opened_before_the_rule_is_reported_not_failed(repo, monkeypatch):
    root, base, head = repo
    monkeypatch.setattr(poe, "ENFORCED_FROM_PR", 100)
    code, lines = poe.check(root, f"{base}..{head}", "no section", pr_number=99)
    assert code == 0 and any(line.startswith("WARN: ") for line in lines)
    assert poe.check(root, f"{base}..{head}", "no section", pr_number=100)[0] == 1
    assert poe.check(root, f"{base}..{head}", "no section")[0] == 1   # no number: enforced


def test_a_range_git_refuses_is_refused_not_passed(repo):
    root, _base, head = repo
    assert poe.check(root, f"nosuchrev..{head}", GOOD)[0] == 2
    assert "could not be checked" in poe.refusal(root, "nosuchrev", GOOD)


def test_the_land_gates_form_is_one_sentence_or_empty(repo):
    root, base, _head = repo
    assert poe.refusal(root, base, GOOD) == ""
    assert "has no '## Proof of effect'" in poe.refusal(root, base, "nothing")


# ---------------------------------------------------------------------------
# The callers
# ---------------------------------------------------------------------------

def _script(root: Path, rev_range: str, body: str, *extra: str):
    env = dict(os.environ, PR_BODY=body, PR_TITLE="", PR_NUMBER="")
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--only", "proof", "--range", rev_range,
         "--tree", str(root), *extra],
        capture_output=True, text=True, timeout=300, env=env)


def test_the_ci_script_rejects_a_bare_description_and_passes_a_proven_one(
        repo, tmp_path):
    root, base, head = repo
    bad = _script(root, f"{base}..{head}", "Title\n\nno section\n")
    assert bad.returncode == 1, bad.stdout + bad.stderr
    assert "FAIL: the description has no '## Proof of effect'" in bad.stdout
    missing = _script(root, f"{base}..{head}", GOOD.replace(
        "test_the_preview_renders.py", "test_no_such_file.py"))
    assert missing.returncode == 1 and "is not in the tree" in missing.stdout
    good = _script(root, f"{base}..{head}", GOOD)
    assert good.returncode == 0, good.stdout + good.stderr
    body_file = tmp_path / "body.md"
    body_file.write_text(GOOD, encoding="utf-8")
    from_file = _script(root, f"{base}..{head}", "ignored", "--body-file",
                        str(body_file), "--pr", "7")
    assert from_file.returncode == 0, from_file.stdout + from_file.stderr


def test_the_ci_step_hands_the_description_over_in_the_environment():
    text = (ROOT / ".github" / "workflows" / "ci.yml").read_text(encoding="utf-8")
    step = text.split("No new dead code, and the pull request proves its effect", 1)[1]
    step = step.split("\n      - name:", 1)[0]
    assert "PR_BODY: ${{ github.event.pull_request.body }}" in step
    assert "PR_NUMBER: ${{ github.event.pull_request.number }}" in step
    assert "github.event_name == 'pull_request'" in step
    run = step.rsplit("        run:", 1)[1]
    assert "${{" not in run          # anyone's text never reaches a command line


def test_the_land_gate_asks_before_it_publishes_and_the_brief_says_so():
    from delfin.agent.swarm import compose, land

    assert land.ci_proof_of_effect is poe
    source = Path(land.__file__).read_text(encoding="utf-8")
    assert "ci_proof_of_effect.refusal(wt, base, body)" in source
    assert "## Proof of effect" in compose.DELIVERY_RULES
    for label in ("Entry path:", "Real run:", "Evidence:", "Artifact:"):
        assert label in compose.DELIVERY_RULES
