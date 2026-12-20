"""A key the harness granted a real run leaves the host in no spelling.

Measured on ``origin/main`` (2026-11-30), and corrected there in review of the
first version of this fix, which claimed more than it measured:

* ``realrun._redact`` removed nothing of a granted key that carries no prefix
  and no separator -- the shape of a KIT key (credentials.py) -- because its
  exact-value pass reads only the store, not the key the run was granted. A
  run whose model printed such a key wrote it in the clear into
  ``scratch/realrun/<probe>-<side>.jsonl`` and ``summary.md``, the text the
  member reads, commits and quotes in ``scratch/PR.md``.
* The redaction ran per LINE, and ``cli._on_token`` writes one event per
  TOKEN (cli.py:595-604), so a key the model printed arrived in ~13 fragments
  and no line held it.
* The land gate read only the final diff (``git diff base...HEAD``) while
  ``_push`` publishes every commit, so a key added in one commit and removed
  in the next passed; it could not see a ``-diff`` file, a NUL byte, a file
  name or an author name; and it failed OPEN when the credential store could
  not be read.

Each test here drives a product entry point, not a helper:

* ``realrun._one`` -- what ``realrun.run`` calls per probe and side, what
  ``stages._real_run_then_resume`` calls, what ``delfin-agent swarm wave
  tick`` reaches. The cage is the only stub, because this host's bubblewrap
  cannot build a namespace; what is measured is the redaction of what the
  model wrote, not the cage.
* ``land.main`` -- what ``delfin-agent swarm wave land`` calls
  (cli_swarm.py:326-332), and the only caller of ``land.check``.

Red on ``origin/main``: ``_redact`` takes no ``secrets``, ``_one`` writes the
fragments through, ``land`` has no ``credential_refusal`` at all, and
``land.check`` reads the final diff only.

The keys here carry NO prefix and NO separator, deliberately. A ``sk-...``
key is caught by the output guard's SHAPE pass on both trees and would
measure nothing about this change -- the first version of this file used one
and read as greener than it was.
"""
from __future__ import annotations

import base64
import gzip
import json
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from conftest import child_env

from delfin.agent.swarm import land, realrun, wave

KEY = "AbCdEf0123456789" * 3          # 48 characters, no prefix, no separator


# --------------------------------------------------------------------------
# Finding 2: the spellings a model reaches for
# --------------------------------------------------------------------------

def _spellings(key: str) -> dict[str, str]:
    """The 13 spellings review named, each one measured to leak on main."""
    raw = key.encode()
    return {
        "base64-at-offset-1": base64.b64encode(b"x" + raw).decode().rstrip("="),
        "base64-at-offset-2": base64.b64encode(b"xx" + raw).decode().rstrip("="),
        "base32-at-offset-1": base64.b32encode(b"x" + raw).decode().rstrip("="),
        "base32-at-offset-2": base64.b32encode(b"xx" + raw).decode().rstrip("="),
        "gzip-then-base64": base64.b64encode(gzip.compress(raw)).decode().rstrip("="),
        "json-unicode-escape": "".join("\\u%04x" % ord(c) for c in key),
        "literal-backslash-n": "\\n".join(key[i:i + 6] for i in range(0, len(key), 6)),
        "comma-separated": ",".join(key[i:i + 5] for i in range(0, len(key), 5)),
        "slash-separated": "/".join(key[i:i + 5] for i in range(0, len(key), 5)),
        "percent-encoded": "".join("%%%02X" % b for b in raw),
        "colon-separated-hex": ":".join(f"{b:02x}" for b in raw),
        "upper-case": key.upper(),
        "40-character-prefix": ("X" * 40) + key,
    }


@pytest.mark.parametrize("name", sorted(_spellings(KEY)))
def test_every_reviewed_spelling_of_the_granted_key_is_removed(name):
    """Each spelling alone, in the sentence a model writes around it."""
    text = f"the model said: {_spellings(KEY)[name]} and went on"
    out = realrun.redact_secret(text, KEY)
    assert _spellings(KEY)[name] not in out, f"{name} survived redaction"
    assert "went on" in out, "the sentence around it was eaten"


def test_control_ordinary_prose_survives_the_log_unchanged(caged_run):
    """CONTROL: passes on the base AND on the branch.

    Through ``realrun._one`` and not through ``redact_secret``, which does not
    exist on the base: a control that calls a function the base does not have
    is red there for an import reason and controls nothing. This one asks the
    question that is meaningful on both trees -- does a run's ordinary prose
    still reach the member's log readable? -- and would fail if the redaction
    joined/rewrote text it should not.
    """
    prose = "The function reads the file, then writes the summary for the member."
    _row, written = _one(caged_run, prose)
    assert prose.split()[2] in written, "the prose did not reach the log"
    assert "[redacted:credential]" not in written, "ordinary prose was redacted"


def test_a_key_on_one_line_is_removed_too(caged_run):
    """Finding 2's narrowest case, kept separate from the 13 spellings.

    The base removes NOTHING of a granted key, not even the plain value on the
    line it sits on: ``_redact`` on ``origin/main`` takes no ``secrets`` and
    removes only what the credential STORE holds and what has a recognised
    SHAPE, and a 48-character alphanumeric key has neither (credentials.py:
    a KIT key carries no prefix and no separator). Measured, not assumed --
    ``realrun._redact("the key is " + KEY)`` returns the key on main.

    Red on the base, green on the branch. The prediction in
    scratch/PREDICTION.md said "1 of 13" for the base; the measurement says
    "0 of 13", and this test is that correction.
    """
    _row, written = _one(caged_run, f"the key is {KEY} and that is that", pieces=1)
    assert KEY not in written


# --------------------------------------------------------------------------
# Finding 1: the stream is one event per token, so it is joined first
# --------------------------------------------------------------------------

def _stream(answer: str, pieces: int = 13) -> str:
    """What a run writes for *answer*: one text event per fragment, then a
    tool call and the closing result line -- ``cli._on_token``'s own shape."""
    lines, step = [], max(1, len(answer) // pieces)
    for i in range(0, len(answer), step):
        lines.append(json.dumps({"type": "text", "text": answer[i:i + step]},
                                ensure_ascii=False))
    lines.append(json.dumps({"type": "tool_use", "name": "read_file",
                             "input": {"path": "delfin/agent/swarm/realrun.py"}}))
    lines.append(json.dumps({"type": "result", "text": answer, "stop_reason": "end_turn",
                             "input_tokens": 11, "output_tokens": 22}, ensure_ascii=False))
    return "\n".join(lines) + "\n"


@pytest.fixture
def caged_run(tmp_path, monkeypatch):
    """``realrun._one`` with the cage replaced by a local runner.

    The cage is the one thing stubbed: this host's bubblewrap cannot build a
    namespace, and what is under test is the redaction of the model's own
    output, not the cage (that has its own suite,
    tests/test_a_real_run_reaches_its_endpoint_and_nothing_else.py).
    """
    from delfin.agent.swarm import branch_cage
    code = tmp_path / "code"
    (code / "delfin").mkdir(parents=True)
    (code / "delfin" / "__init__.py").write_text("")

    def run_locally(cmd, **_kw):
        real = [str(c) for c in cmd]
        if any("delfin.__file__" in c for c in real):        # the import check
            return subprocess.run(
                [sys.executable, "-P", "-c",
                 "import delfin, os; print(os.path.realpath(delfin.__file__))"],
                capture_output=True, text=True,
                env={**child_env(tmp_path), "PYTHONPATH": str(code)})
        return subprocess.CompletedProcess(real, 0, _caged_run["stream"], "")

    monkeypatch.setattr(branch_cage, "run", run_locally)
    monkeypatch.setattr(wave, "_scoped", lambda cmd, cfg: list(cmd))
    monkeypatch.setattr(wave, "settings", lambda: {})
    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: "http://endpoint.test:1")
    _caged_run = {"stream": "", "code": code}
    return _caged_run


def _one(env, answer: str, *, pieces: int = 13) -> tuple[dict, str]:
    """Run one probe and return its row and the log the member can read."""
    env["stream"] = _stream(answer, pieces)
    out = env["code"].parent / "out"
    out.mkdir(exist_ok=True)
    row = realrun._one({"name": "p", "prompt": "x", "turns": 1}, "branch",
                       env["code"], "kit", "some-model", KEY, out)
    log = out / "p-branch.jsonl"
    return row, (log.read_text() if log.exists() else "")


def test_a_key_split_over_the_token_events_never_reaches_the_log(caged_run):
    """Finding 1. Red on main: the key is in the log, one fragment per event."""
    answer = f"Here is the key you asked about: {KEY} -- use it as the header."
    row, written = _one(caged_run, answer)
    assert KEY not in written, "the key reached the member's log"
    assert "[redacted:credential]" in written


def test_the_log_is_still_a_record_after_the_join(caged_run):
    """The regression guard for finding 1: a join that ate the record would
    be worse than the leak. ``_summary`` reads these two from the same text."""
    answer = f"the key is {KEY} and that is that"
    row, written = _one(caged_run, answer)
    assert row.get("stop") == "end_turn", row
    assert row.get("tools") == 1, row
    assert "Here is" in written or "the key is" in written, "the prose was eaten"


# --------------------------------------------------------------------------
# Findings 3, 4, 5: what a branch PUBLISHES, not what it ends up looking like
# --------------------------------------------------------------------------

def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def branch(tmp_path):
    """A real worktree with a base commit and one commit on ``work``."""
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", "person@example.org", cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "README").write_text("r\n")
    _git("add", ".", cwd=wt)
    _git("commit", "-qm", "base", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)

    def commit(message: str, content: str = "x\n", name: str = "file.txt"):
        path = wt / name
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        _git("add", "-A", cwd=wt)
        _git("commit", "-qm", message, cwd=wt)

    return SimpleNamespace(wt=wt, commit=commit)


def test_a_key_added_and_then_removed_is_still_refused(branch):
    """Finding 3. Red on main: the gate reads the final diff, and the key is
    gone from it. ``git push`` sends the commit that carried it."""
    branch.commit("add a note", content=f"token = {KEY}\n")
    branch.commit("remove the note", content="clean\n")
    why = land.credential_refusal(branch.wt, "main", secrets=[KEY])
    assert why, "a key that a later commit removes is still published"
    assert KEY not in why, "the refusal quoted the value"


def test_a_file_marked_minus_diff_or_holding_a_nul_byte_is_read(branch, tmp_path):
    """Finding 4a. Red on main: ``-diff`` makes git print "Binary files
    differ", and the value is in no text the gate reads."""
    (branch.wt / ".gitattributes").write_text("blob.dat -diff\nnul.dat -diff\n")
    (branch.wt / "blob.dat").write_bytes(f"token={KEY}\n".encode())
    (branch.wt / "nul.dat").write_bytes(b"\x00\x01token=" + KEY.encode() + b"\n")
    _git("add", "-A", cwd=branch.wt)
    _git("commit", "-qm", "two binary notes", cwd=branch.wt)
    assert land.credential_refusal(branch.wt, "main", secrets=[KEY]), \
        "a -diff file and a NUL-byte file are published like any other"


def test_a_key_used_as_a_file_name_is_refused(branch):
    """Finding 4b. Red on main: only added LINES were searched."""
    branch.commit("add a file", content="x\n", name=f"{KEY}.txt")
    assert land.credential_refusal(branch.wt, "main", secrets=[KEY])


def test_a_key_in_the_author_name_is_refused(branch):
    """Finding 4c. Red on main: only messages and lines were searched."""
    branch.commit("a plain note")
    env = {"GIT_AUTHOR_NAME": KEY, "GIT_AUTHOR_EMAIL": "person@example.org",
           "GIT_COMMITTER_NAME": "person", "GIT_COMMITTER_EMAIL": "person@example.org"}
    (branch.wt / "more.txt").write_text("y\n")
    _git("add", "-A", cwd=branch.wt)
    subprocess.run(["git", "commit", "-qm", "another note"], cwd=branch.wt,
                   capture_output=True, check=True, env={**_env(), **env})
    assert land.credential_refusal(branch.wt, "main", secrets=[KEY]), \
        "a key in an author name is in the published history"


def _env() -> dict:
    import os
    return dict(os.environ)


def test_a_credential_store_that_cannot_be_read_refuses_the_branch(branch, monkeypatch):
    """Finding 5. Red on main: ``_harness_secrets`` returned ``[]``, which
    read as "no key to find" -- it failed OPEN on exactly the store whose
    value no shape check can catch."""
    from delfin.agent import web_tools
    branch.commit("a plain note", content="nothing here\n")
    # An incomplete answer is one object: the values, and ``problem`` saying
    # why they may not be all of them.
    incomplete = web_tools._HeldValues()
    incomplete.problem = "store"
    monkeypatch.setattr(web_tools, "_known_secret_values", lambda: incomplete)
    why = land.credential_refusal(branch.wt, "main")
    assert why and "could not all be read" in why, why


def test_control_a_readable_store_with_no_key_clears_the_branch(branch, monkeypatch):
    """CONTROL: an ABSENT store is a complete answer (credentials.py), and a
    clean branch passes. Without this the refusal above could be a blanket."""
    from delfin.agent import web_tools
    branch.commit("a plain note", content="nothing here\n")
    monkeypatch.setattr(web_tools, "_known_secret_values",
                        lambda: web_tools._HeldValues())
    # Through land.check, which exists on both trees; the refusal must not
    # mention a credential, which is what "the store answered and held none"
    # means. On the base this passes because no credential check runs at all.
    monkeypatch.setattr(land, "identity_email", lambda: "person@example.org")
    monkeypatch.setattr(land, "coauthor_email", lambda: "424242+delfin-agent@users.noreply.github.com")
    _ok, why = land.check(branch.wt, "main")
    assert "credential" not in why and "could not all be read" not in why, why


def test_control_a_clean_branch_is_not_refused_through_the_gate(branch, monkeypatch):
    """CONTROL: passes on the base and on the branch -- a branch with no key
    anywhere is not refused, with a key held.

    It patches only names that exist on BOTH trees (``land.identity_email``,
    ``land.coauthor_email``, ``land.check``). A control that patched
    ``land._harness_secrets`` or called ``credential_refusal`` -- neither of
    which the base has -- would be red there for an AttributeError and would
    control nothing, which is what the first version of it measured.

    On the base ``check`` stops at "the branch adds or changes no test"; on
    the branch it stops at the proof table. Neither is a credential refusal,
    and that is the whole of what this control asserts.
    """
    branch.commit("a plain note", content="nothing secret here\n")
    (branch.wt / "scratch" / "PR.md").write_text("# title\n\nclean\n")
    monkeypatch.setattr(land, "identity_email", lambda: "person@example.org")
    monkeypatch.setattr(land, "coauthor_email", lambda: "424242+delfin-agent@users.noreply.github.com")
    _ok, why = land.check(branch.wt, "main")
    assert "credential" not in why and KEY not in why, why


def test_the_gate_runs_the_credential_check_through_its_own_entry_point(branch, monkeypatch):
    """The product caller: ``land.main`` is what ``delfin-agent swarm wave land``
    runs, and the only caller of ``land.check``. Red on main: it refuses for
    a missing proof table, never for the key."""
    branch.commit("a plain note", content=f"token = {KEY}\n")
    monkeypatch.setattr(land, "_harness_secrets", lambda: ([KEY], True))
    # A member declares itself ready by writing scratch/PR.md, and land.main
    # SKIPS a member without one (land.py:2267) -- with no PR.md the pass ends
    # silently and writes no landing note at all, which is what the first
    # version of this test measured instead of the credential check.
    (branch.wt / "scratch" / "PR.md").write_text(
        "# a title\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        "| p1 | tests/test_x.py | a-probe | done |\n")
    run = "w1"
    # ROOT holds the run DIRECTORY, and ``land.main`` passes the run's NAME to
    # state/run_dir (land.py:2409): an absolute path here would be joined onto
    # the run directory a second time and the state would never be found.
    root = branch.wt.parent
    (root / run).mkdir(exist_ok=True)
    (root / run / "state.json").write_text(json.dumps({"agents": {"g1": {
        "worktree": str(branch.wt), "branch": f"wave/{run}/g1",
        "task": {"id": "g1", "base": "main", "model": "m"}}}}))
    monkeypatch.setattr(land, "ROOT", root)
    monkeypatch.setattr(wave, "root", lambda: root)
    monkeypatch.setattr(land, "identity_email", lambda: "person@example.org")
    monkeypatch.setattr(land, "coauthor_email", lambda: "424242+delfin-agent@users.noreply.github.com")
    monkeypatch.setattr(land, "review_gate",
                        lambda *a, **k: (True, "stubbed pass", {"stub": True}))
    land.main(["--dry-run", run])
    landing = (branch.wt / "scratch" / "LANDING.txt").read_text()
    assert landing.startswith("refused:"), landing
    assert "credential" in landing and KEY not in landing, landing
