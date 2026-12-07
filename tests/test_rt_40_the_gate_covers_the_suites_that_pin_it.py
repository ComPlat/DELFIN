"""RT-40: the gate's self-path list covers the suites that pin it, and the
corpus digest hashes the way the reviewer is ASKED, not only the system prompt.

Both defects measured on the base (the ``rtx`` review of PR #1041, finding 4),
and both are cases of the code saying more than it measured:

1. ``_GATE_SELF_PATHS`` is presented as covering "the suite that pins all of
   it" and named ``tests/conftest.py`` alone. So DELETING a gate-pinning test
   was refused (the ``D``/``R`` rules) while GUTTING it -- rewriting its body to
   ``pass`` -- was ``ready``: the proof the gate reads is written by that file.
   The same held for ``safe_git.py`` (every git read the gate makes),
   ``web_tools.py`` (the held-value lookup the credential pass resolves
   credentials with) and ``patch_coverage.py`` (the hint the review prompt is
   handed first). All are refused now, and ``tests/test_rt_`` covers every RT
   regression suite by prefix rather than by remembering each name.

2. ``corpus_digest`` hashed ``REVIEW_SYSTEM`` and the token budget. The
   reviewer's prompt is mostly FRAMING -- the sentences around the fenced
   blocks -- so re-wording the question left every recorded calibration
   standing. ``build_review_prompt`` and the digest now read the same named
   constants, and a change to any of them changes the digest.

Every gate test drives ``land.main(["--dry-run", run])`` -- the entry point
``delfin-agent swarm wave land`` calls. ``_pytest_run`` is stubbed because its
real body builds a bwrap cage this container cannot; the question is the
gate's decision, never whether this host can cage.

Host independence: no skip, no network, no service, no repository state.
"""

from __future__ import annotations

import json
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w7r40", "r40a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"

#: A gate-pinning suite as this repository names them, and the one file the
#: base listed by name. Both are inside the tree the fixture builds.
_PIN_TEST = "tests/test_rt_99_a_gate_pin.py"
_WAVE_TEST = "tests/test_a_wave_branch_lands_through_the_review_gate.py"

#: Gate-pinning files the hand list missed after main merged into w179, each
#: with the import line it really has. None of them is named by
#: ``_GATE_SELF_PATHS`` on the head, and none starts with ``tests/test_rt_``.
_UNLISTED_PINS = {
    "tests/test_rtx2s_a_scrub_withholds_every_spelling_and_refuses_at_its_caps.py":
        "from delfin.agent import output_guard as og\n",
    "tests/test_the_land_gate_cannot_be_final_without_a_clean_result.py":
        "from delfin.agent.swarm import land as land_mod\n"
        "from delfin.agent.swarm import landcheck, member_files, stages, wave\n",
    "tests/test_the_land_stage_measures_patch_coverage_itself.py":
        "from delfin.agent.swarm import land as pr_bot\n"
        "from delfin.agent.swarm import patch_coverage, wave\n",
    "tests/test_a_branch_another_member_moved_is_recorded.py":
        "from delfin.agent.swarm import wave\n",
    # A suite nobody has written yet: the RULE must cover it, not a name.
    "tests/test_some_future_name.py":
        "from delfin.agent.swarm.branch_cage import run\n",
    "tests/test_another_future_name.py":
        "import delfin.agent.reversibility as R\n",
}

#: A test that pins nothing of the gate: changing it stays ``ready``.
_PLAIN_TEST = "tests/test_parser.py"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    for d in ("tests", "delfin/agent/swarm"):
        (wt / d).mkdir(parents=True, exist_ok=True)
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
    (wt / "tests" / "conftest.py").write_text("# the suite guards\n")
    (wt / _PIN_TEST).write_text("def test_the_gate_refuses():\n    assert True\n")
    (wt / _WAVE_TEST).write_text("def test_the_gate_runs():\n    assert True\n")
    (wt / "delfin" / "agent" / "safe_git.py").write_text("# git reads\n")
    (wt / "delfin" / "agent" / "web_tools.py").write_text("# held values\n")
    (wt / "delfin" / "agent" / "swarm" / "patch_coverage.py").write_text("# coverage\n")
    (wt / "delfin" / "agent" / "swarm" / "landcheck.py").write_text("# self-check\n")
    (wt / "delfin" / "agent" / "reversibility.py").write_text("# git rules\n")
    for path, imports in _UNLISTED_PINS.items():
        (wt / path).write_text(imports + "\n\ndef test_pin():\n    assert True\n")
    (wt / _PLAIN_TEST).write_text("import json\n\ndef test_parse():\n    assert json\n")
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("update-ref", "refs/remotes/origin/main", "HEAD", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)
    (wt / "tests" / "test_new.py").write_text(_NEW_TEST)
    _git("add", "-A", cwd=wt)
    _git("commit", "-qm", "add the change", cwd=wt)

    run = tmp_path / RUN
    run.mkdir()
    (run / "state.json").write_text(json.dumps({"agents": {TID: {
        "worktree": str(wt), "branch": f"wave/{RUN}/{TID}",
        "task": {"id": TID, "base": "origin/main", "model": "alias-code"}}}}))

    monkeypatch.setattr(pr_bot, "ROOT", tmp_path)
    monkeypatch.setattr(pr_bot, "identity_email", lambda: PERSON)
    monkeypatch.setattr(pr_bot, "PYCI", sys.executable)
    if hasattr(pr_bot, "coauthor_email"):
        monkeypatch.setattr(pr_bot, "coauthor_email", lambda: AGENT)
    monkeypatch.setattr(pr_bot, "review_gate",
                        lambda wt, run, tid, agent: (True, "stubbed pass", {"stub": True}))
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


def _record_real_run(swarm, probe="r40-probe"):
    rows = [{"probe": probe, "side": "base", "stop": "end_turn", "tools": 3, "error": ""},
            {"probe": probe, "side": "branch", "stop": "end_turn", "tools": 3, "error": ""}]
    wave.record(swarm["run"], "realrun", swarm["tid"], rows=rows)
    (swarm["root"] / swarm["run"] / f"{swarm['tid']}.realrun").write_text("0")
    d = swarm["wt"] / "scratch" / "realrun"
    d.mkdir(parents=True, exist_ok=True)
    ev = {"type": "tool_use", "name": "edit_file",
          "input": {"path": "tests/test_new.py", "content": "x"}}
    for side in ("base", "branch"):
        (d / f"{probe}-{side}.jsonl").write_text(json.dumps(ev) + "\n")
    return probe


def _ready_branch(swarm):
    probe = _record_real_run(swarm)
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        "# r40\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        f"| r40 | `tests/test_new.py` | {probe} | done |\n")


def _commit_path(swarm, path: str, text: str):
    target = swarm["wt"] / path
    target.parent.mkdir(parents=True, exist_ok=True)
    target.write_text(text)
    _git("add", "-A", cwd=swarm["wt"])
    _git("commit", "-qm", f"adjust {path}", cwd=swarm["wt"])


def _land(swarm):
    return pr_bot.main(["--dry-run", swarm["run"]])


def _landing(swarm) -> str:
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 0. CONTROL ------------------------------------------------------------

def test_control_an_ordinary_branch_is_ready(swarm):
    """CONTROL, green on the base too: the wider list is not a blanket.

    The fixture's tree already CONTAINS the newly listed files; only a branch
    that CHANGES one is refused, so a clean branch must stay ``ready``.
    """
    _ready_branch(swarm)
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 1. a gate-pinning test, GUTTED rather than deleted --------------------

def test_gutting_a_gate_pinning_test_is_refused(swarm):
    """INPUT THAT FAILS IT: ``tests/test_rt_99_a_gate_pin.py`` rewritten to ``pass``.

    On the base the file is not in ``_GATE_SELF_PATHS`` and it still exists, so
    the ``D``/``R`` rules see nothing: the branch is ``ready`` with the gate's
    own proof emptied out. Deleting the same file WAS refused -- the asymmetry
    is the defect.
    """
    _ready_branch(swarm)
    _commit_path(swarm, _PIN_TEST, "def test_the_gate_refuses():\n    pass\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert _PIN_TEST in text, text


def test_gutting_the_wave_gate_suite_is_refused(swarm):
    """The suite named as the end-to-end pin of the review gate, gutted."""
    _ready_branch(swarm)
    _commit_path(swarm, _WAVE_TEST, "def test_the_gate_runs():\n    pass\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert _WAVE_TEST in text, text


@pytest.mark.parametrize("path", [
    "delfin/agent/safe_git.py",
    "delfin/agent/web_tools.py",
    "delfin/agent/swarm/patch_coverage.py",
])
def test_a_branch_that_changes_what_the_gate_READS_is_refused(swarm, path):
    """Each is code the gate runs or values it resolves, and none was listed.

    ``safe_git`` decides which changes the gate sees; ``web_tools`` decides
    what "a key DELFIN holds" means; ``patch_coverage`` decides the hint the
    reviewer is handed first.
    """
    _ready_branch(swarm)
    _commit_path(swarm, path, "# changed by the branch\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


@pytest.mark.parametrize("path", [
    "delfin/agent/swarm/landcheck.py",
    "delfin/agent/reversibility.py",
])
def test_a_branch_that_changes_a_gate_module_main_added_is_refused(swarm, path):
    """INPUT THAT FAILS IT: a change to ``landcheck.py`` (the lander's
    self-check, merged from main) or ``reversibility.py`` (the git rules this
    PR's sibling-branch guard lives in). Head of w179: ``ready``."""
    _ready_branch(swarm)
    _commit_path(swarm, path, "# changed by the branch\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


@pytest.mark.parametrize("path", sorted(_UNLISTED_PINS))
def test_gutting_a_test_that_imports_the_gate_is_refused(swarm, path):
    """INPUT THAT FAILS IT: a test that imports a gate module, rewritten to
    ``pass``.

    Head of w179: each was ``ready`` -- the hand list named some suites and
    the ``tests/test_rt_`` prefix, and ``test_rtx2s_*`` does not match that
    prefix. The rule now reads the file's BASE version: a test that imports
    a module of the gate pins the gate, whatever it is called.
    """
    _ready_branch(swarm)
    _commit_path(swarm, path, "def test_pin():\n    pass\n")
    _land(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert path in text, text


def test_control_changing_a_test_that_pins_nothing_is_ready(swarm):
    """CONTROL: the import rule is not a blanket over ``tests/``."""
    _ready_branch(swarm)
    _commit_path(swarm, _PLAIN_TEST, "import json\n\ndef test_parse():\n    pass\n")
    _land(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 2. the digest covers the FRAMING, not only the system prompt ----------

def test_the_digest_changes_when_the_framing_changes(monkeypatch):
    """INPUT THAT FAILS IT: re-wording one of the framing sentences.

    On the base ``corpus_digest`` hashes ``REVIEW_SYSTEM`` and the token budget
    only, so this comes back identical and a calibration measured against the
    old wording stays valid for a differently-asked question.
    """
    before = pr_bot.corpus_digest()
    framing = getattr(pr_bot, "_REVIEW_FRAMING", None)
    if framing is None:
        pytest.fail("the module names no reviewer framing to hash")
    monkeypatch.setattr(pr_bot, "_REVIEW_FRAMING",
                        ("Say nothing about defects.\n\n", *framing[1:]))
    after = pr_bot.corpus_digest()
    assert after != before, "re-wording the reviewer's prompt left the digest identical"


def test_the_builder_uses_the_same_framing_the_digest_hashes():
    """A constant the digest hashes must be a string the prompt CONTAINS.

    Otherwise the digest could be extended with text the reviewer never sees,
    which would measure nothing: the point is that the two read one source.
    """
    prompt = pr_bot.build_review_prompt("DIFF", "BRIEF", coverage="cov 1")
    joined = "\n".join(m["content"] for m in prompt)
    for piece in pr_bot._REVIEW_FRAMING:
        assert piece in joined, piece[:60]


def test_the_digest_still_moves_on_the_system_prompt(monkeypatch):
    """CONTROL, green on the base too: the old half of the digest still works."""
    before = pr_bot.corpus_digest()
    monkeypatch.setattr(pr_bot, "REVIEW_SYSTEM", pr_bot.REVIEW_SYSTEM + "\nBe kind.")
    assert pr_bot.corpus_digest() != before
