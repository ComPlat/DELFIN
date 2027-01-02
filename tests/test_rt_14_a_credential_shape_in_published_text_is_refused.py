"""RT-14: a credential that reaches the land gate's PUBLIC text is refused.

The lander pushes a member's branch to a forge and opens a pull request with
``scratch/PR.md`` as the body. Before this package, ``credential_refusal``
searched that text for the values DELFIN *holds* (``realrun.secret_in``) and
for nothing else: a key the member's model was shown by another route, or one
it invented that still looks like a key, had no held value to match and went
out in the commit message, in ``scratch/PR.md``, or in the branch's own name.

Each test drives the gate the product runs -- ``land.main(["--dry-run", run])``,
which ``delfin-agent swarm wave land`` calls -- against a real git repository,
and reads the outcome from the record and from ``scratch/LANDING.txt``. No
network, no model: ``review_gate`` is stubbed to a pass, because the item is
the gate BEFORE the review. The refusal must never quote the value it found.

Controls here are what keep the refusal a gate rather than a blanket: a clean
branch is ``ready``, and prose that merely TALKS about key prefixes is
``ready`` -- the shape patterns have no free-text anchor, so this is a
property of the check, not a hope.

Host independence: ``land._pytest_run`` is stubbed. Its real body runs branch
code in a bwrap cage, which this container cannot build, and the question here
is the gate's decision, never whether the host can cage.
"""

from __future__ import annotations

import base64
import json
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import wave

RUN, TID = "w7r14", "r14a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"

#: A GitHub-token SHAPE assembled from parts so this file is not itself a
#: secret-guard finding. It is synthetic; it authenticates nothing.
TOKEN = "ghp_" + "A1b2C3d4E5f6G7h8I9j0K1l2M3n4O5p6Q7r8"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


@pytest.fixture(autouse=True)
def _the_proof_of_effect_rule_has_its_own_cases(monkeypatch):
    """These cases measure another refusal of the land stage. The rule that
    a PR.md carries a Proof of effect section is measured in
    tests/test_a_pull_request_proves_its_effect.py and, through the land
    loop, in tests/test_the_pr_cut_waits_for_the_fixer.py; here it answers
    "" so the fixture descriptions stay about their own rule."""
    from delfin.agent import ci_proof_of_effect

    monkeypatch.setattr(ci_proof_of_effect, "refusal", lambda *a, **k: "")


def _git(*args, cwd, env=None):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True,
                       env=env)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    """A real repository, a base, a branch with one commit, and a run dir.

    ``identity_email`` is the person the fixture's commits are signed as, so
    ``signers_refusal`` has something to agree with; ``review_gate`` passes,
    because this file measures the gate in front of it.
    """
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    (wt / "tests").mkdir()
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", PERSON, cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "scratch" / ".gitignore").write_text("*\n")
    (wt / "tests" / "test_old.py").write_text(_OLD_TEST)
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
    # The branch's own tests would run in a cage this host cannot build; the
    # question is the decision above them.
    monkeypatch.setattr(pr_bot, "_pytest_run",
                        lambda python, tree, tests, **kw: (True, "1 passed (stubbed)"))
    monkeypatch.setattr(wave, "root", lambda: tmp_path)
    return {"root": tmp_path, "wt": wt, "run": RUN, "tid": TID}


def _commit(swarm, message: str, *, content: str = "x\n", name: str = "note.txt",
            env: dict | None = None):
    path = swarm["wt"] / name
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(content)
    _git("add", "-A", cwd=swarm["wt"])
    import os
    _git("commit", "-qm", message, cwd=swarm["wt"], env={**os.environ, **(env or {})})


def _proof_table(*rows) -> str:
    head = "| package | test | realrun | decision |\n|---|---|---|---|\n"
    return head + "".join(f"| {p} | `{t}` | {r} | {d} |\n" for p, t, r, d in rows)


def _record_real_run(swarm, probe="r14-probe"):
    """The rows the stage records outside the member's cage, through the
    product's own writer, plus the log the probe wrote."""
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
    """A branch that satisfies every rule the gate had before this package."""
    probe = _record_real_run(swarm)
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        "# r14\n\n" + _proof_table(("r14", "tests/test_new.py", probe, "done")) + "\n")


def _gate(swarm):
    return pr_bot.main(["--dry-run", swarm["run"]])


def _landing(swarm) -> str:
    return (swarm["wt"] / "scratch" / "LANDING.txt").read_text()


# --- 0. CONTROLS: the refusal is a gate, not a blanket ---------------------


def test_control_a_clean_branch_is_ready(swarm):
    """CONTROL. Passes on the base and on the branch: without it the refusals
    below could be a blanket that refuses everything."""
    _ready_branch(swarm)
    _gate(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


def test_control_prose_that_names_a_key_prefix_is_not_a_key(swarm):
    """CONTROL, and the one that makes the check usable: a branch may discuss
    credentials. "the token starts with ghp_ and then characters" carries no
    shape, so it is not refused."""
    _ready_branch(swarm)
    _commit(swarm, "document the token format: the token starts with ghp_ and "
                   "then characters follow")
    (swarm["wt"] / "scratch" / "PR.md").write_text(
        (swarm["wt"] / "scratch" / "PR.md").read_text()
        + "\nA ghp_ token has 36 characters after its prefix.\n")
    _gate(swarm)
    assert _landing(swarm).startswith("ready:"), _landing(swarm)


# --- 1. the places RT-14 names, one branch each ----------------------------


def test_a_key_shape_in_a_commit_message_is_refused(swarm):
    """(a) The commit message is the text a squash merge publishes."""
    _ready_branch(swarm)
    _commit(swarm, f"add a helper, token {TOKEN}")
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "commit message" in text, text
    assert TOKEN not in text, "the refusal quoted the credential"


def test_a_key_shape_in_the_pr_body_is_refused(swarm):
    """(d) ``scratch/PR.md`` is the pull request's body, published verbatim."""
    _ready_branch(swarm)
    with open(swarm["wt"] / "scratch" / "PR.md", "a") as fh:
        fh.write(f"\nDeployment note: export GITHUB_TOKEN={TOKEN}\n")
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "PR.md" in text, text
    assert TOKEN not in text, "the refusal quoted the credential"


def test_a_key_shape_in_an_added_file_name_is_refused(swarm):
    """(c) A path is published by ``git push`` like any other byte."""
    _ready_branch(swarm)
    _commit(swarm, "record the key material", content="note\n", name=f"{TOKEN}.txt")
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "file name" in text, text
    assert TOKEN not in text, "the refusal quoted the credential"


def test_a_key_shape_in_the_branch_ref_name_is_refused(swarm):
    """(f) ``git push origin local:refs/heads/<name>`` publishes the ref NAME.

    Before this package nothing looked at it: the name reaches the forge's
    reflog even when no commit, file name or PR body holds the value.
    """
    _ready_branch(swarm)
    _git("branch", "-m", f"wave/{RUN}/{TOKEN}", cwd=swarm["wt"])
    state = json.loads((swarm["root"] / swarm["run"] / "state.json").read_text())
    state["agents"][TID]["branch"] = f"wave/{RUN}/{TOKEN}"
    (swarm["root"] / swarm["run"] / "state.json").write_text(json.dumps(state))
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "branch's name" in text, text
    assert TOKEN not in text, "the refusal quoted the credential"


def test_a_pem_block_in_a_commit_message_is_refused(swarm):
    """A private key is not a vendor-prefixed token, so the vendor patterns
    alone would miss it; the PEM block is its own shape."""
    _ready_branch(swarm)
    pem = "-----BEGIN RSA PRIVATE KEY-----\nMIIEowIBAAKCAQEA\n-----END RSA PRIVATE KEY-----"  # secret-guard: allow (synthetic DELFIN test sample)
    _commit(swarm, "add the deploy key\n\n" + pem)
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert "private-key" in text, text
    assert "MIIEowIBAAKCAQEA" not in text, "the refusal quoted the key material"


def test_a_base64_encoded_key_shape_in_the_pr_body_is_refused(swarm):
    """A key pasted as base64 has no prefix for a pattern to see. The scan
    decodes every long run, at every alignment (``realrun._decodes``)."""
    _ready_branch(swarm)
    encoded = base64.b64encode(TOKEN.encode()).decode()
    with open(swarm["wt"] / "scratch" / "PR.md", "a") as fh:
        fh.write(f"\nBuild log: {encoded}\n")
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert TOKEN not in text and encoded not in text, "the refusal quoted the credential"


def test_a_coauthor_line_carrying_a_key_shape_is_refused(swarm):
    """(e) ``Co-Authored-By:`` names an account the forge CREDITS, so a key in
    that name is published as an identity. ``signers_refusal`` checks the
    ACCOUNT, not its content; the shape check covers the content."""
    _ready_branch(swarm)
    _commit(swarm, f"a normal change\n\nCo-Authored-By: {TOKEN} <x@example.org>")
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("refused:"), text
    assert TOKEN not in text, "the refusal quoted the credential"


def test_the_refusal_does_not_depend_on_a_credential_store(swarm, monkeypatch):
    """The shape half stands on its own: a key DELFIN never HELD is the whole
    point. Proved by making the store unreadable -- the held-value half cannot
    run, and the shape is still refused with its own reason."""
    from delfin.agent import web_tools
    _ready_branch(swarm)
    _commit(swarm, f"add a helper, token {TOKEN}")
    monkeypatch.setattr(web_tools, "_known_secret_values",
                        lambda: web_tools._HeldValues())
    why = pr_bot._shape_refusal(swarm["wt"], "origin/main")
    assert why and "commit message" in why, why
    assert TOKEN not in why, "the refusal quoted the credential"


# --- the residue, stated rather than hidden ---------------------------------


def test_a_shape_in_an_added_line_is_not_refused_by_shape(swarm):
    """DOCUMENTED RESIDUE, asserted so it cannot drift silently.

    The shape pass reads the PROSE (messages, identities, file names, PR.md,
    the ref name) and not the diff BODIES, because DELFIN's own security tests
    carry key-shaped fixtures by design -- measured: the whole redaction
    pipeline matches 205 lines of this repository and 172 are ordinary prose,
    so a body scan as a refusal is a blanket. A key in an added line is still
    caught when it is one the harness HOLDS, by the exact-value pass
    (tests/test_the_run_key_leaves_in_no_encoding.py). This test pins the
    boundary; the day the diff body is scanned it fails, and this paragraph is
    the reason it was not."""
    _ready_branch(swarm)
    _commit(swarm, "add a fixture", content=f"KEY = {TOKEN}\n",
            name="tests/test_key_fixture.py")
    _gate(swarm)
    text = _landing(swarm)
    assert text.startswith("ready:"), text
