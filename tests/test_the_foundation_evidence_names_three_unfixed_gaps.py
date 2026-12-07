"""The three gaps ``test-evidence/the-foundation-claims.md`` names, pinned.

Each of these is a place where the foundation code answers a question it
could not check, with the same words it uses for a good answer. They are
measured in the evidence file (with the probes that found them) and NOT
fixed by that bundle: the fix is a decision about what a missing measurement
means at the gate, and the evidence file says so. This file is the pin.

Each test asserts the behaviour a fix must produce, so it is **red on the
base for the reason it states** -- which is why every one carries a STRICT
``xfail``. Strict is the whole point: when someone fixes the gap the call
starts passing, pytest reports XPASS(strict) as a FAILURE, and the fix cannot
land without deleting the marker. An ``xfail`` that is not strict would
report the same red as a fixed gap, and the pin would rot silently.

The gaps, by the item name the evidence file uses:

* **F1** ``landcheck.blocking_findings`` returns ``[]`` for a duty result
  that reached no measurement at all, so ``run`` would set ``ok = True``.
* **F7** a corrupt ``.guard.json`` reads exactly like "nothing is held", so
  the start door starts members on a model that may still be held.
* **F9** ``security_posture._audit_log`` reports ``active`` (and
  ``missing=False``) when the chain was never read, and ``audit_log`` is the
  one layer every unattended start requires -- so the start goes ahead.

Input: a duty result dict; a waves root with a damaged hold file; and
``cli.main`` for an unattended start, with the audit log's verification
forced to raise.

Output: the finding the gate must produce, whether a corrupt store is
distinguishable from an empty one, and the exit code of the start.
"""

from __future__ import annotations

import io
import json
from pathlib import Path

import pytest

from delfin.agent import cli as agent_cli
from delfin.agent.swarm import guard, landcheck, wave

#: The model the F7 hold names. Any name works; it is only an identity.
_MODEL = "alias-a-model-the-tick-holds"


@pytest.mark.xfail(strict=True, raises=AssertionError, reason="F1: blocking_findings returns [] for a duty "
                   "result that reached no measurement (a1's probe)")
def test_an_empty_duty_is_a_blocking_finding():
    """F1: a duty that reached no measurement must not be certified ``ok``.

    ``blocking_findings`` is the only thing that decides a landing:
    ``landcheck.run`` sets ``result["ok"] = not blocking_findings(result)``.
    A result with no merge, no test run and the cage left at its default
    ``available: True`` reaches the verdict with nothing measured, and today
    the verdict is ``[]`` -- an empty findings list, which the gate reads as
    a clean landing.

    The input that would make this pass is the fix: an empty ``tests`` list
    is "measured nothing" whether or not the cage could have run (the cage's
    availability says the selection *could* have been made, not that it was).
    """
    result = {"merged": {}, "tests": [], "cage": {"available": True}}
    findings = landcheck.blocking_findings(result)
    # Any blocking finding is the fix; its wording is the fix's to choose.
    assert findings, (
        "a duty result that reached no measurement was certified clean: "
        f"{findings!r}")


def _waves_root(tmp_path) -> Path:
    """A waves root of our own: ``guard._state_file()`` is ``root()/.guard.json``.

    Created ONCE and returned as a value: a ``mkdir()`` inside the settings
    lambda would raise ``FileExistsError`` on the second resolution, and
    ``model_holds`` swallows that as an unreadable store -- the test would
    then be measuring its own harness rather than the product.
    """
    root = tmp_path / "waves"
    root.mkdir(exist_ok=True)
    return root


@pytest.mark.xfail(strict=True, raises=AssertionError, reason="F7: guard.model_holds() turns a ValueError into "
                   "{} so a corrupt .guard.json reads as 'nothing held' (a1's probe)")
def test_a_corrupt_hold_file_does_not_read_as_no_hold(tmp_path, monkeypatch):
    """F7: an unreadable hold store must not answer "nothing is held".

    ``guard.model_holds`` does ``except (OSError, ValueError): return {}``,
    and ``wave.held_by_mass_failure`` turns that into ``None``. The start
    door calls exactly that function before it starts a member
    (``wave.py``: ``if held_by_mass_failure(...)``), so a truncated
    ``.guard.json`` -- a full disk, a killed write, an older schema -- lets
    it start members on a model the tick may still be holding.

    The assertion is deliberately not about *how* a fix reports it (a raise,
    a sentinel, a third state): it is that the two cases stop being
    indistinguishable, which is the whole defect. Both are read here, so a
    fix that breaks the healthy case fails this too.
    """
    root = _waves_root(tmp_path)
    monkeypatch.setattr(wave, "settings",
                        lambda: dict(wave._DEFAULTS, waves_root=str(root)))
    path = guard._state_file()

    path.write_text(json.dumps({"model_holds": {}}))
    empty = (guard.model_holds(), wave.held_by_mass_failure(_MODEL))

    path.write_text(json.dumps(
        {"model_holds": {_MODEL: {"kind": "mass-failure", "reason": "same 400",
                                  "members": ["a", "b"], "since": 0.0}}}))
    healthy = (guard.model_holds(), wave.held_by_mass_failure(_MODEL))

    path.write_text(json.dumps({"model_holds": {_MODEL: {"kind": "mass-failure"}}})[:40])
    try:
        corrupt = (guard.model_holds(), wave.held_by_mass_failure(_MODEL))
    except Exception as exc:  # a fix that refuses by raising tells the cases apart
        corrupt = ("raised", type(exc).__name__)

    assert healthy[1] == "mass-failure", (
        f"the control failed: a well-formed hold did not read as one ({healthy!r}); "
        "the damage below is not what the assertion is about")
    assert corrupt != empty, (
        "a corrupt hold file answers exactly like an empty one "
        f"({corrupt!r} == {empty!r}), so the start door cannot tell 'nothing "
        "is held' from 'the holds could not be read'")


class _Engine:
    """The parts of an engine the start path touches; no turn is made here."""

    session_id = "sess-gap-f9"
    token_usage = {"input": 1, "output": 1}

    def __init__(self, workspace: Path, mode: str):
        from delfin.agent import api_client as A
        self.kit_permissions = A.KitToolPermissions(workspace=workspace, mode=mode)
        self.messages = [{"role": "user", "content": "x"}]

    def set_kit_permission_mode(self, mode):
        self.kit_permissions.mode = mode
        return True

    def record_cycle_outcome(self, *a, **k):
        return None

    def export_state(self):
        return {"engine_state": {}}


def _unattended_start(tmp_path, monkeypatch, *, verify_raises: bool):
    """``cli.main`` for an unattended start; returns its exit code.

    ``audit_log`` is the one layer a ``default``-mode unattended start
    requires, so this drives the F9 gap on its own: no cage is involved and
    the mode is not lowered, so the verdict is entirely the audit-log layer's.
    """
    from delfin.agent import audit_log

    home = tmp_path / "home"
    (home / ".delfin").mkdir(parents=True, exist_ok=True)
    monkeypatch.setenv("HOME", str(home))
    monkeypatch.setattr(Path, "home", classmethod(lambda cls: home))
    monkeypatch.delenv("DELFIN_SWARM_RUN", raising=False)
    monkeypatch.delenv("DELFIN_REMOTE_CLIENT", raising=False)
    monkeypatch.setattr("delfin.user_settings.load_settings",
                        lambda *a, **k: {"agent": {}})

    log = home / ".delfin" / "audit.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    log.write_text("")
    monkeypatch.setattr(audit_log, "_default_log_path", lambda: log)
    monkeypatch.setattr(audit_log.os, "access", lambda path, mode: True)
    if verify_raises:
        def _boom(path=None):
            raise RuntimeError("the chain could not be read")
        monkeypatch.setattr(audit_log, "verify", _boom)
    else:
        monkeypatch.setattr(audit_log, "verify", lambda path=None: {
            "path": str(log), "ok": True, "records": 0, "chained": 0,
            "legacy": 0, "problems": [], "notes": []})

    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)

    def _build(args):
        return _Engine(ws, args.permission_mode or "default")

    ran = []
    monkeypatch.setattr(agent_cli, "_build_engine", _build)
    monkeypatch.setattr(agent_cli, "_run_once", lambda engine, prompt, **kw: ran.append(1) or {
        "text": "done", "tool_calls": [], "input_tokens": 1,
        "output_tokens": 1, "error": "", "session_id": "sess-gap-f9"})
    monkeypatch.setattr(agent_cli, "_save_session", lambda *a, **k: "s")
    monkeypatch.setattr(agent_cli, "_resume_or_create", lambda *a, **k: None)
    monkeypatch.setattr("sys.stdin", io.TextIOWrapper(io.BytesIO(b"")))
    monkeypatch.chdir(Path.cwd())
    rc = agent_cli.main(["-p", "do it", "--permission-mode", "default",
                         "--unattended", "--cwd", str(ws)])
    return rc, ran


@pytest.mark.xfail(strict=True, raises=AssertionError, reason="F9: security_posture._audit_log reports "
                   "ACTIVE when verify() raised, so the one layer every unattended "
                   "start requires can never refuse it (a1's probe)")
def test_an_unverifiable_audit_log_refuses_an_unattended_start(
        tmp_path, monkeypatch, capsys):
    """F9: the layer every unattended start needs must not report ``active``
    when it was never read.

    ``_audit_log`` catches the exception around ``verify()`` and returns
    ``Layer(..., ACTIVE, ...)``. ``Layer.missing`` is ``state ==
    UNAVAILABLE``, so neither that branch nor the ``_CHAIN_SCAN_LIMIT`` one
    can reach ``missing_required``, and ``cmd_run`` sees no refusal: the run
    goes ahead with its only required evidence unread.

    The control is the same start with a chain that IS read, and it must
    keep running -- a fix that refuses every start would pass the first
    assertion and fail that one.
    """
    rc, ran = _unattended_start(tmp_path, monkeypatch, verify_raises=False)
    capsys.readouterr()
    assert rc == 0 and ran == [1], (
        f"the control failed: a readable audit log did not let the start run "
        f"(exit {rc}, turns {ran})")

    rc, ran = _unattended_start(tmp_path, monkeypatch, verify_raises=True)
    err = capsys.readouterr().err
    assert rc == 2 and ran == [], (
        "an unattended start ran with its audit log never read "
        f"(exit {rc}, turns {ran}, stderr {err!r}); the layer reported active "
        "because the exception was turned into an 'active' answer")
