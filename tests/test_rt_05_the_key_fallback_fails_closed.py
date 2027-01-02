"""RT-05/RT-14 follow-up: the key fallback fails CLOSED, and the skip is SAID.

Two defects, both measured on the base (``land/w135``):

* ``wave._provider_keys_not_this_members`` docstring says a provider missing
  from ``realrun.PROVIDER_KEYS`` "keeps no key at all (fail-closed)", but the
  ``try`` around the import returns ``set()`` -- the initiator of the set --
  so an import failure drops NOTHING and the member holds every key. And the
  names come from ``PROVIDER_KEYS`` alone, so a credential named only in
  ``agent.swarm.key_pool`` (a second key of one provider, which
  ``wave.pick_key`` hands out) is never dropped.

* ``output_guard.held_value_form_skip_reason`` has no caller anywhere in
  ``delfin/``: it exists so a caller whose decision is a security verdict can
  say which part of the search did not run, and the land gate -- the one such
  caller -- never asked. A held value that reads as addresses is searched for
  in plain form only, and the branch was cleared without a word about it.

Both are driven at the entry point that runs: ``_launch``'s environment for
the first (the dict a member's process is started with), ``land.main`` for
the second (``delfin-agent swarm wave land``).
"""

from __future__ import annotations

import json
import os
import subprocess
import sys

import pytest

from delfin.agent.swarm import land as pr_bot
from delfin.agent.swarm import realrun, wave


# ---------------------------------------------------------------------------
# 1. RT-05: the dropped-key set fails closed.
# ---------------------------------------------------------------------------

def test_an_import_failure_drops_every_credential_name(monkeypatch):
    """INPUT THAT FAILS IT: the import of ``realrun`` raises.

    Base: ``set()`` -- nothing is dropped, and the member holds every key on
    the host. The docstring promises the opposite.
    """
    import builtins

    real_import = builtins.__import__

    def refuse(name, *args, **kwargs):
        if name == "realrun" or name.endswith(".realrun"):
            raise ImportError("realrun is not importable")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", refuse)
    dropped = wave._provider_keys_not_this_members("blablador")
    assert dropped, ("an import failure dropped no credential name at all, so a "
                     "member of one provider holds every other provider's key")
    assert {"OPENAI_API_KEY", "ANTHROPIC_API_KEY", "KIT_TOOLBOX_API_KEY"} <= dropped


def test_the_fallback_still_keeps_the_members_own_key(monkeypatch):
    """CONTROL: the fixed list must not take the key the member runs on.

    A fail-closed fallback that also drops the member's own provider key
    would end every member at its first request, which is worse than the
    leak it closes.
    """
    import builtins

    real_import = builtins.__import__

    def refuse(name, *args, **kwargs):
        if name == "realrun" or name.endswith(".realrun"):
            raise ImportError("realrun is not importable")
        return real_import(name, *args, **kwargs)

    monkeypatch.setattr(builtins, "__import__", refuse)
    assert "BLABLADOR_API_KEY" not in wave._provider_keys_not_this_members("blablador")


def test_a_key_pool_name_is_dropped_too(monkeypatch):
    """INPUT THAT FAILS IT: a second key of one provider, named only in
    ``agent.swarm.key_pool``.

    ``pick_key`` hands a member one of those names, so the pool's names are
    credentials the harness holds; on the base only ``PROVIDER_KEYS`` values
    are dropped and ``RT45_KEY_B`` reaches a member started on another
    provider.
    """
    cfg = dict(wave.settings(), key_pool={"openai": ["POOL_KEY_A", "POOL_KEY_B"]})
    monkeypatch.setattr(wave, "settings", lambda: cfg)
    dropped = wave._provider_keys_not_this_members("blablador")
    assert {"POOL_KEY_A", "POOL_KEY_B"} <= dropped, (
        f"a key-pool credential survived: {sorted(dropped)}")


def test_the_launch_environment_does_not_hand_it_over(monkeypatch):
    """The entry point: ``_launch`` builds the env a member's process gets.

    Not ``_provider_keys_not_this_members`` in isolation -- the dict
    ``subprocess.Popen`` is handed.
    """
    cfg = dict(wave.settings(), key_pool={"openai": ["POOL_KEY_A", "POOL_KEY_B"]})
    monkeypatch.setattr(wave, "settings", lambda: cfg)
    seen = {}

    class _Proc:
        # A pid that is nobody's child: ``_launch`` hands the Popen to
        # ``child_reap.remember``, and a stand-in with ``pid = 0`` would
        # register the REAP-ANY sentinel -- ``waitpid(0, ...)`` collects the
        # exit of whatever child this process happens to have, stealing it
        # from another test. A very large pid fails ECHILD and is dropped.
        pid = 0x7FFFFFFF

        def wait(self):
            # ``wave._launch`` hands the Popen to ``child_reap.remember``,
            # which waits on it in a later pass (a member that ended is
            # collected, not left a zombie). A stand-in must answer ``wait``
            # or it is not a stand-in for that object.
            return 0

    real_popen = wave.subprocess.Popen

    def fake_popen(argv, **kwargs):
        # The patch is global (wave.subprocess IS subprocess): the harness's
        # own git reads during the launch (member_objects.launch_env) pass
        # through; only the member's spawn (member_spawn: pass_fds) is held.
        if "pass_fds" not in kwargs:
            return real_popen(argv, **kwargs)
        seen.update(kwargs.get("env") or {})
        # The detached launcher (member_spawn) reports the member's pid.
        os.write(kwargs["pass_fds"][0], b"2147483647")
        return _Proc()

    monkeypatch.setattr(wave.subprocess, "Popen", fake_popen)
    monkeypatch.setenv("POOL_KEY_A", "sk-not-a-real-key-0000000000000000")  # secret-guard: allow (synthetic DELFIN test sample)
    monkeypatch.setenv("POOL_KEY_B", "sk-not-a-real-key-1111111111111111")  # secret-guard: allow (synthetic DELFIN test sample)
    import tempfile
    from pathlib import Path
    root = Path(tempfile.mkdtemp(prefix="rt05-"))
    (root / "r1").mkdir()
    monkeypatch.setattr(wave, "root", lambda: root)
    monkeypatch.setattr(wave, "run_dir", lambda run: root / run)
    monkeypatch.setattr(wave, "_git", lambda *a, **k: "")
    monkeypatch.setattr(wave, "pick_key", lambda provider, cfg=None: "")
    monkeypatch.setattr(wave, "member_argv", lambda *a, **k: ["true"])
    (root / "r1" / "r05").mkdir()
    wave._launch("r1", {"id": "r05", "provider": "blablador"}, root, session="")
    assert "POOL_KEY_A" not in seen and "POOL_KEY_B" not in seen, (
        "a member's process was started with a key-pool credential of another "
        "provider")


# ---------------------------------------------------------------------------
# 2. RT-14: the skip is reported by the gate that decides.
# ---------------------------------------------------------------------------

RUN, TID = "w7r06", "r06a"
PERSON = "person@example.org"
AGENT = "424242+delfin-agent@users.noreply.github.com"
#: A held value that reads as a MAC or a list of hex offsets: searched in
#: plain form only.
ADDRESS_SHAPED = "1000 2000 3000 4000 5000 6000"

_OLD_TEST = "def test_already_passing():\n    assert True\n"
_NEW_TEST = "def test_the_change():\n    assert 1 + 1 == 2\n"


def _git(*args, cwd):
    r = subprocess.run(["git", *args], cwd=cwd, capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    return r.stdout


@pytest.fixture
def swarm(tmp_path, monkeypatch):
    wt = tmp_path / "wt"
    for d in ("scratch", "tests"):
        (wt / d).mkdir(parents=True, exist_ok=True)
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
    (wt / "scratch" / "PR.md").write_text(
        "# a title\n\n| package | test | realrun | decision |\n|---|---|---|---|\n"
        "| r06 | `tests/test_new.py` | probe | done |\n")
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


def test_the_gate_reports_a_value_it_did_not_search_in_encoded_form(swarm):
    """INPUT THAT FAILS IT: a held value that reads as addresses.

    ``held_value_form_skip_reason`` says the encodings of that value were not
    searched for. The gate must carry that sentence into its refusal, so the
    reader knows the search was partial. On the base nothing is said at all.
    """
    reason = pr_bot.credential_refusal(swarm["wt"], "origin/main",
                                       secrets=[ADDRESS_SHAPED])
    assert reason, "a partial search was reported as a complete one"
    assert "address" in reason.lower(), reason
    assert ADDRESS_SHAPED not in reason, "the refusal quoted the value"


def test_a_value_that_is_searched_everywhere_is_not_reported(swarm):
    """CONTROL: a normal key leaves the gate silent about skipped forms, or
    the refusal would fire on every branch that holds any key."""
    assert pr_bot.credential_refusal(
        swarm["wt"], "origin/main", secrets=["kitKEYa8f3Q9zLmN2pR7sT4vW6xY1bC5dE0"]) == ""
