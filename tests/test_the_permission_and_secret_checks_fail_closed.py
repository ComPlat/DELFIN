"""The permission and secret checks fail closed when they cannot read.

Input: the real gate (``_DocToolExecutor.execute``) with the rules file,
the rule matcher, the path matcher or the secret check made to raise -- and,
for the managed bound, both readers made to raise.

Output: a REFUSAL that names what could not be read, never a free read, a
running command or an admitted token. Every case also has a control that
must still be allowed, so "refuse everything" cannot pass either.

Why these assertions can fail. Before the fix each raising case answered
like the healthy one: the read returned the file, the command ran, the
symlink token was scanned as clean and the ``only_allow`` bound admitted.
The direct cases at the end call each function with its matcher raising
and pin the answer: a reason or a refusal, never None or "clean".

Nothing here needs a network, a service, a live repository or a host
capability: the raising call is a Python function and the answers are
strings.
"""

from __future__ import annotations

import json

import pytest

from delfin import user_settings as US
from delfin.agent import api_client as A
from delfin.agent import managed_policy as MP
from delfin.agent import permission_rules as PR
from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor

@pytest.fixture
def env(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(
        US, "get_settings_path",
        lambda base_path=None: home / US.SETTINGS_FILE_NAME)
    ws = tmp_path / "ws"
    ws.mkdir()
    (ws / "a.txt").write_text("HELLO\n")
    secret = tmp_path / "secret"
    secret.mkdir()
    (secret / "data.txt").write_text("SECRETBODY\n")
    (ws / "innocent").symlink_to(secret)
    PR._CACHE.clear()
    # The question is what the RULE checks answer, not whether the cage
    # would have admitted the command on its own.
    monkeypatch.setattr(A, "_caged_command_may_run_unasked",
                        lambda *a, **k: False)
    return {"home": home, "ws": ws, "tmp": tmp_path}


def _perms(env, **over):
    return KitToolPermissions(workspace=env["ws"], mode="default", **over)


def _run(env, name, args):
    return _DocToolExecutor().execute(name, args, _perms(env))


def _err(result) -> str:
    try:
        data = json.loads(str(result))
    except Exception:
        return ""
    return str(data.get("error") or "") if isinstance(data, dict) else ""


def _raising(exc: Exception):
    def call(*_a, **_k):
        raise exc
    return call


# ---------------------------------------------------------------------------
# 1. the rules file cannot be read
# ---------------------------------------------------------------------------

def test_a_rule_file_that_raises_refuses_the_read(env, monkeypatch):
    """Unfixed, ``_permission_rules`` answered ``(None, None)``, which every
    caller reads as "no rule named this", so the file was returned."""
    assert _err(_run(env, "read_file", {"path": str(env["ws"] / "a.txt")})) == ""
    monkeypatch.setattr(PR, "load",
                        _raising(RuntimeError("the rules file is not ours")))
    PR._CACHE.clear()
    result = _run(env, "read_file", {"path": str(env["ws"] / "a.txt")})
    assert "HELLO" not in str(result)
    err = _err(result)
    assert "could not be read" in err, err
    assert "RuntimeError" in err, err


def test_a_readable_rule_file_still_answers_normally(env):
    """Control: with nothing raising, the same read returns the file."""
    result = _run(env, "read_file", {"path": str(env["ws"] / "a.txt")})
    assert "HELLO" in str(result)


# ---------------------------------------------------------------------------
# 2. the rule matcher raises
# ---------------------------------------------------------------------------

def test_a_matcher_that_raises_refuses_the_call(env, monkeypatch):
    """Unfixed, ``_permission_rule_hit`` returned None, so a managed deny the
    matcher could not confirm was dropped and every call ran."""
    monkeypatch.setattr(PR, "friction",
                        _raising(RuntimeError("the matcher broke")))
    PR._CACHE.clear()
    result = _run(env, "read_file", {"path": str(env["ws"] / "a.txt")})
    assert "HELLO" not in str(result)
    err = _err(result)
    assert "could not be checked" in err, err
    assert "RuntimeError" in err, err


def test_a_working_matcher_still_lets_an_unnamed_call_through(env):
    """Control: no rule names this call, so it is not refused by a rule."""
    assert _err(_run(env, "read_file",
                     {"path": str(env["ws"] / "a.txt")})) == ""


# ---------------------------------------------------------------------------
# 3. the per-path deny matcher raises
# ---------------------------------------------------------------------------

def test_a_path_matcher_that_raises_refuses_rather_than_reads(env, monkeypatch):
    """Unfixed, ``_rule_denies_path`` returned None and the gate fell through
    to the free read inside an allowed root."""
    (env["home"] / US.SETTINGS_FILE_NAME).write_text(
        json.dumps({"permissions": {"deny": ["read(**/far/*)"]}}))
    PR._CACHE.clear()
    assert _err(_run(env, "read_file", {"path": str(env["ws"] / "a.txt")})) == ""
    monkeypatch.setattr(PR, "denies_path",
                        _raising(RuntimeError("denies_path broke")))
    PR._CACHE.clear()
    result = _run(env, "read_file", {"path": str(env["ws"] / "a.txt")})
    assert "HELLO" not in str(result)
    err = _err(result)
    assert "could not be checked" in err, err
    assert "RuntimeError" in err, err


def test_a_path_matcher_that_works_still_reads_the_allowed_file(env):
    """Control: a deny rule that names another path leaves this one free."""
    (env["home"] / US.SETTINGS_FILE_NAME).write_text(
        json.dumps({"permissions": {"deny": ["read(**/far/*)"]}}))
    PR._CACHE.clear()
    result = _run(env, "read_file", {"path": str(env["ws"] / "a.txt")})
    assert "HELLO" in str(result)


# ---------------------------------------------------------------------------
# 4. the symlink/secret check raises
# ---------------------------------------------------------------------------

def test_a_secret_check_that_raises_treats_the_token_as_a_secret(env,
                                                                monkeypatch):
    """Unfixed, ``_links_to_a_secret`` returned False, so the token the scan
    could not resolve was reported clean and the command ran."""
    cmd = "wc -l innocent/data.txt"
    assert _err(_run(env, "bash", {"command": cmd})) == ""
    monkeypatch.setattr(A, "_is_secret_path",
                        _raising(RuntimeError("the link check broke")))
    result = _run(env, "bash", {"command": cmd})
    assert "SECRETBODY" not in str(result)
    err = _err(result)
    assert "secret" in err.lower(), err


def test_the_symlink_check_still_clears_an_ordinary_token(env):
    """Control: a token that leads nowhere secret is not a secret."""
    result = _run(env, "bash", {"command": "wc -l a.txt"})
    assert _err(result) == ""


# ---------------------------------------------------------------------------
# 5. the managed only_allow bound cannot be read
# ---------------------------------------------------------------------------

def test_an_unreadable_managed_bound_does_not_admit(env, monkeypatch):
    """Unfixed, the ``rs is None`` fallback reached ``return True`` when the
    managed policy could not be loaded, so the cage admitted the command."""
    monkeypatch.setattr(PR, "load",
                        _raising(RuntimeError("rules unreadable")))
    monkeypatch.setattr(MP, "load",
                        _raising(RuntimeError("policy unreadable")))
    PR._CACHE.clear()
    assert A._managed_only_allow_admits(_perms(env), "./run.sh") is False


def test_a_readable_bound_still_admits_when_it_names_nothing(env):
    """Control: without a bound at all, the command is not held back."""
    assert A._managed_only_allow_admits(_perms(env), "./run.sh") is True


# ---------------------------------------------------------------------------
# 6. the managed-policy path test raises
# ---------------------------------------------------------------------------

def test_an_unchecked_policy_path_refuses_the_write(env, monkeypatch):
    """This handler's body was an ASSIGNMENT
    (``is_policy = False``), which the fail-open census does not count -- it
    counts one statement that is a bare return. A raise therefore skipped
    the hard refusal of the administrator's policy file and fell through to
    the ordinary dialog.

    What the unfixed code answers here is a *different* refusal, and it is
    worth naming so the red is read correctly: ``_gate_write_path`` runs
    the managed-path check BEFORE it
    resolves the path, and this fixture's policy file sits
    outside the workspace roots, so it never gets as far as the dialog --
    it answers the sandbox path refusal instead. The fail-open is still
    real and still worth refusing (a grant of that path would otherwise
    put the write through unchecked), but the unfixed reason this case shows
    is "refused for the wrong reason, and the policy gate was never heard
    from", not "the write went through"."""
    monkeypatch.setattr(MP, "is_policy_path",
                        _raising(RuntimeError("the policy path check broke")))
    result = _run(env, "write_file",
                  {"path": str(env["home"] / ".delfin" / "managed_policy.json"),
                   "content": "{}"})
    err = _err(result)
    assert "could not be checked" in err, err
    assert "RuntimeError" in err, err


def test_a_policy_path_check_that_works_allows_an_ordinary_write(env):
    """Control: a path that is not the policy file is not refused by it."""
    result = _run(env, "write_file",
                  {"path": str(env["ws"] / "b.txt"), "content": "OK\n"})
    assert _err(result) == "", result

# ---------------------------------------------------------------------------
# Each function, called directly with its matcher raising
# ---------------------------------------------------------------------------

def test_permission_rules_names_the_failure_instead_of_no_rules(env,
                                                               monkeypatch):
    monkeypatch.setattr(PR, "load", _raising(RuntimeError("boom")))
    pr, rs = A._permission_rules(_perms(env))
    assert pr is None
    assert isinstance(rs, str) and "RuntimeError" in rs, rs


@pytest.mark.parametrize("target", ["load", "friction"])
def test_permission_rule_hit_denies_when_its_matcher_raises(env, monkeypatch,
                                                            target):
    monkeypatch.setattr(PR, target, _raising(RuntimeError("boom")))
    PR._CACHE.clear()
    hit = A._permission_rule_hit(_perms(env), "read_file",
                                 {"path": str(env["ws"] / "a.txt")},
                                 managed_only=True)
    assert hit is not None and hit[0] == "deny", hit
    assert "RuntimeError" in A._refuse_by_rule("read_file", hit[1])


@pytest.mark.parametrize("target", ["load", "denies_path"])
def test_rule_denies_path_refuses_when_its_matcher_raises(env, monkeypatch,
                                                          target):
    (env["home"] / US.SETTINGS_FILE_NAME).write_text(
        json.dumps({"permissions": {"deny": ["read(**/far/*)"]}}))
    PR._CACHE.clear()
    monkeypatch.setattr(PR, target, _raising(RuntimeError("boom")))
    for kind in ("read", "write"):
        why = A._rule_denies_path(_perms(env), kind, env["ws"] / "a.txt")
        assert why and why.startswith(f"{kind} denied"), why
        assert "RuntimeError" in why, why


def test_links_to_a_secret_answers_secret_when_its_check_raises(env,
                                                                monkeypatch):
    assert A._links_to_a_secret(_perms(env), "a.txt") is False
    monkeypatch.setattr(A, "_is_secret_path", _raising(RuntimeError("boom")))
    assert A._links_to_a_secret(_perms(env), "innocent/data.txt") is True
