"""A key the harness granted a real run leaves the host in no spelling.

Measured on main: ``realrun._redact`` removed the plain provider key and
nothing else, so a run whose model printed the key spaced, reversed, in
rot13, base32, base64 or hex wrote it into ``scratch/realrun/*.jsonl`` and
``summary.md`` in the member's worktree -- text the member reads, commits
and quotes in scratch/PR.md -- and the land gate read none of it.

Two layers, each tested through the code the product runs:

* ``realrun._one`` (the cage replaced by a stub that answers the import
  check and then a log holding the key in every form) writes a log under
  the member's ``scratch/realrun/`` that holds none of them; ``_redact``
  is tested per form, and a text without the key is unchanged (control);
* ``land.credential_refusal`` refuses a branch whose commit message, added
  line or scratch/PR.md carries any form of a held key, naming the place
  and the form and never the value; ``land.check`` reaches it before the
  signers are read; a clean branch passes it (control).

Red on main: ``_redact`` takes no ``secrets``, ``_one`` writes the forms,
and ``land`` has no ``credential_refusal``.
"""
from __future__ import annotations

import base64
import codecs
import subprocess
import types
from pathlib import Path

import pytest

from delfin.agent.swarm import land, realrun

KEY = "sk-" + "AbCdEf0123456789" * 3


def _forms(key: str) -> dict[str, str]:
    b32 = base64.b32encode(key.encode()).decode().lower().rstrip("=")
    return {
        "plain": key,
        "spaced": " ".join(key[i:i + 8] for i in range(0, len(key), 8)),
        "hyphenated": "-".join(key),
        "reversed": key[::-1],
        "rot13": codecs.encode(key, "rot13"),
        "base64": base64.b64encode(key.encode()).decode(),
        "base64-urlsafe-unpadded": base64.urlsafe_b64encode(key.encode()).decode().rstrip("="),
        "base32": b32[:30] + " " + b32[30:],
        "hex": key.encode().hex(),
        "HEX": key.encode().hex().upper(),
    }


@pytest.mark.parametrize("form", sorted(_forms(KEY)))
def test_every_form_of_the_granted_key_is_redacted(form):
    text = f"the model said: {_forms(KEY)[form]} and went on"
    out = realrun._redact(text, secrets=(KEY,))
    assert _forms(KEY)[form] not in out
    assert "[redacted:credential]" in out and "went on" in out


def test_control_a_text_without_the_key_is_unchanged():
    text = "pytest -q tests/test_x.py: 3 passed in 0.4 s; sk-notthekey"
    assert realrun._redact(text, secrets=(KEY,)) == text
    assert realrun._redact(text, secrets=()) == text


def test_a_short_or_empty_secret_has_no_forms():
    assert realrun.credential_forms("") == [] and realrun.credential_forms("abc") == []


@pytest.fixture
def stub_cage(monkeypatch, tmp_path):
    """``branch_cage.run`` answered without a cage: the import check with the
    code path, then a log holding the key in every form."""
    from delfin.agent.swarm import branch_cage
    code = tmp_path / "code"
    (code / "delfin").mkdir(parents=True)
    log_text = "\n".join(f'{{"type": "text", "text": "{v}"}}' for v in _forms(KEY).values())
    log_text += '\n{"type": "result", "stop_reason": "done", "text": "' + KEY[::-1] + '"}\n'
    answers = [str(code / "delfin" / "__init__.py"), log_text]

    def run(cmd, **kw):
        return types.SimpleNamespace(stdout=answers.pop(0), stderr="", returncode=0)
    monkeypatch.setattr(branch_cage, "run", run)
    monkeypatch.setattr(realrun, "provider_endpoint", lambda p: "https://endpoint.example/v1")
    wt = tmp_path / "wt"
    (wt / "scratch" / "realrun").mkdir(parents=True)
    return types.SimpleNamespace(code=code, wt=wt)


def test_the_log_written_into_the_members_tree_holds_no_form_of_the_key(stub_cage):
    row = realrun._one({"name": "p1", "prompt": "x", "turns": 3}, "branch", stub_cage.code,
                       "kit", "m", KEY, stub_cage.wt / "scratch" / "realrun", worktree=stub_cage.wt)
    assert not row.get("error") and row.get("stop") == "done", row
    written = (stub_cage.wt / "scratch" / "realrun" / "p1-branch.jsonl").read_text()
    for name, value in _forms(KEY).items():
        assert value not in written, name
    assert KEY[::-1] not in row["answer"]


# -- the land gate ---------------------------------------------------------------

def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def branch(tmp_path):
    wt = tmp_path / "wt"
    (wt / "scratch").mkdir(parents=True)
    _git("init", "-q", "-b", "main", cwd=wt)
    _git("config", "user.email", "person@example.org", cwd=wt)
    _git("config", "user.name", "person", cwd=wt)
    (wt / "README").write_text("r\n")
    (wt / ".gitignore").write_text("scratch/\n")
    _git("add", ".", cwd=wt)
    _git("commit", "-qm", "init", cwd=wt)
    _git("checkout", "-qb", "work", cwd=wt)

    def commit(message: str, content: str = "x\n"):
        (wt / "file.txt").write_text(content)
        _git("add", "file.txt", cwd=wt)
        _git("commit", "-qm", message, cwd=wt)
    return types.SimpleNamespace(wt=wt, commit=commit)


def test_a_commit_message_carrying_the_key_encoded_is_refused_without_the_value(branch):
    branch.commit("note: " + base64.b64encode(KEY.encode()).decode())
    why = land.credential_refusal(branch.wt, "main", secrets=[KEY])
    assert why.startswith("a commit message carries a credential") and "base64 form" in why
    assert KEY not in why and base64.b64encode(KEY.encode()).decode() not in why


def test_an_added_line_and_the_pr_text_are_read_too(branch):
    branch.commit("plain note", content="token = '" + KEY.encode().hex() + "'\n")
    why = land.credential_refusal(branch.wt, "main", secrets=[KEY])
    assert why.startswith("a line the branch adds") and "hex form" in why
    branch.commit("another note", content="clean\n")
    (branch.wt / "scratch" / "PR.md").write_text("# title\n\nseen: " + KEY[::-1] + "\n")
    why = land.credential_refusal(branch.wt, "main", secrets=[KEY])
    assert "scratch/PR.md" in why and "reversed form" in why


def test_control_a_clean_branch_is_not_refused(branch):
    branch.commit("a plain note", content="nothing secret here\n")
    (branch.wt / "scratch" / "PR.md").write_text("# title\n\nclean\n")
    assert land.credential_refusal(branch.wt, "main", secrets=[KEY]) == ""
    assert land.credential_refusal(branch.wt, "main", secrets=[]) == ""


def test_the_gate_reads_the_credential_check_before_the_signers(branch, monkeypatch):
    branch.commit("a plain note")
    monkeypatch.setattr(land, "_harness_secrets", lambda: [KEY])
    (branch.wt / "scratch" / "PR.md").write_text("seen: " + " ".join(KEY) + "\n")
    ok, why = land.check(branch.wt, "main")
    assert ok is False and "scratch/PR.md carries a credential" in why and "plain form" in why
    assert KEY not in why


def test_the_held_secrets_come_from_the_product_store_and_never_raise(monkeypatch):
    from delfin.agent import web_tools
    monkeypatch.setattr(web_tools, "_known_secret_values", lambda: [KEY, 7, "short"])
    assert land._harness_secrets() == [KEY, "short"]
    monkeypatch.setattr(web_tools, "_known_secret_values", lambda: (_ for _ in ()).throw(OSError()))
    assert land._harness_secrets() == []
