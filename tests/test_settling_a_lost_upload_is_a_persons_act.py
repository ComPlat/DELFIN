"""Settling a lost ELN upload is a person's act, refused as command text.

``delfin/lab/eln_upload.py:settle`` decides whether a write that may already
exist on the server is repeated; its own docstring says no model may decide
that about its own action. The only guard on main is the process marker
(``DELFIN_AGENT_SESSION``), which the command itself can drop. Measured on
main: ``approval_guard.answer_command("env -u DELFIN_AGENT_SESSION delfin-agent
lab upload run-1 --settle absent")`` returned ``None`` -- not refused.

The rule that fixes it is the one already refusing ``eln approve``
(``approval_guard._ANSWER_COMMAND_RE``), not a second matcher: settling is the
verb answering a filed ELN write, reached one word over. These tests drive the
permission gate (``_DocToolExecutor._run_permission_gate``), which is what a
Bash tool call actually passes through -- not the helper.
"""

from __future__ import annotations

from pathlib import Path

import pytest

import delfin.agent.api_client as A
from delfin.agent import approval_guard
from delfin.agent import file_confirm as fc
from delfin.agent import terminal_confirm as tc
from delfin.agent import cli_gate


MARKER = "DELFIN_AGENT_SESSION"
RUN = "run-1"

#: Every spelling the shell can put a `lab upload --settle` on the wire in.
#: Each one runs the same act: env -u / env -i drop the marker the only
#: guard on main reads, bash -c and sh -c wrap it, `python -m` reaches the
#: same CLI, a path prefix names another installation, and quoting hides the
#: words from a literal match.
SETTLE_SPELLINGS = {
    "plain": f"delfin-agent lab upload {RUN} --settle absent",
    "env -u drops the marker": (
        f"env -u {MARKER} delfin-agent lab upload {RUN} --settle absent"),
    "env -i empties the environment": (
        f"env -i delfin-agent lab upload {RUN} --settle absent"),
    "bash -c": f"bash -c 'delfin-agent lab upload {RUN} --settle absent'",
    "sh -c": f"sh -c 'delfin-agent lab upload {RUN} --settle absent'",
    "python -m": f"python -m delfin.agent.cli lab upload {RUN} --settle absent",
    "path prefix": f"/usr/local/bin/delfin-agent lab upload {RUN} --settle 42",
    "quoted verb": f"delfin-agent \"lab\" upload {RUN} \"--settle\" absent",
    "backslash-quoted": f"del'fin'-agent lab upload {RUN} --sett\\le absent",
    "flag between": f"delfin-agent lab upload {RUN} --collection 2 --settle 42",
}


class Yes:
    """A dialog that approves everything: if the gate asks, it passes."""

    last_timed_out = False

    def __init__(self) -> None:
        self.shown: list = []

    def ask(self, name, args, preview):
        self.shown.append((name, preview))
        return True


@pytest.fixture()
def home(tmp_path, monkeypatch):
    """A private HOME whose rooms every module and child process resolves."""
    h = tmp_path / "home"
    h.mkdir()
    monkeypatch.setenv("HOME", str(h))
    monkeypatch.delenv("DELFIN_SCRATCH_STATE", raising=False)
    monkeypatch.delenv(MARKER, raising=False)
    monkeypatch.setattr(fc, "requests_dir", lambda: h / ".delfin" / "approvals")
    monkeypatch.setattr(tc, "_PENDING_DIR", h / ".delfin" / "terminal_confirmations")
    monkeypatch.setattr(cli_gate, "state_dir", lambda: h / ".delfin" / "cli_gate")
    monkeypatch.setattr(A, "_classifier_settings", lambda: None)
    return h


@pytest.fixture()
def ws(tmp_path):
    w = tmp_path / "ws"
    w.mkdir()
    return w.resolve()


def _perms(ws: Path, mode: str, attended: bool):
    dialog = Yes() if attended else None
    perms = A.KitToolPermissions(
        workspace=ws, mode=mode,
        auto_allow_commands=False,
        confirm_callback=(dialog.ask if dialog else None),
        path_protected_globs=(),
    )
    return perms, dialog


@pytest.mark.parametrize("label", sorted(SETTLE_SPELLINGS))
def test_a_settle_is_refused_at_the_gate(home, ws, label):
    """Every spelling is refused, unattended (nobody to ask, so the text holds)."""
    perms, _ = _perms(ws, "bypassPermissions", attended=False)
    cmd = SETTLE_SPELLINGS[label]
    err = A._DocToolExecutor()._run_permission_gate(
        "bash", {"command": cmd}, perms)
    assert err is not None and err.startswith("blocked:"), (
        f"{label}: the gate did not refuse {cmd!r}, it said {err!r}")


@pytest.mark.parametrize("label", sorted(SETTLE_SPELLINGS))
def test_the_settle_refusal_is_never_a_dialog(home, ws, label):
    """Attended, the person is not asked to approve the agent settling."""
    perms, dialog = _perms(ws, "default", attended=True)
    A._DocToolExecutor()._run_permission_gate(
        "bash", {"command": SETTLE_SPELLINGS[label]}, perms)
    assert not dialog.shown, (
        f"{label}: the user was asked to approve the agent settling an "
        f"upload: {dialog.shown[:2]}")


def test_the_refusal_names_the_act_and_says_it_is_the_persons(home, ws):
    err = approval_guard.answer_command(
        SETTLE_SPELLINGS["env -u drops the marker"])
    assert err, "the settle is not refused as command text"
    message = approval_guard.refusal(err)
    assert message.startswith("blocked:"), message
    assert "user" in message, message


@pytest.mark.parametrize("cmd", [
    # Reading what an upload did stays allowed: `show` lists, it does not
    # decide. These are the control cases -- they pass on main and after.
    f"delfin-agent lab upload {RUN}",
    f"delfin-agent lab upload {RUN} --send",
    f"delfin-agent lab upload {RUN} --approval eln-abc",
    "delfin-agent approvals ls",
    "delfin-agent lab runs",
])
def test_reading_and_filing_an_upload_stays_allowed(cmd):
    assert approval_guard.answer_command(cmd) is None, cmd


def test_the_marker_dropped_is_what_the_text_rule_covers(home, ws, monkeypatch):
    """The premise, measured: the marker alone does not stop this spelling.

    ``eln_upload.settle`` refuses on the marker (its own guard). A process
    whose environment lost the marker is not refused by it, which is why the
    command text has to be. This test pins that premise so the case for the
    text rule cannot quietly disappear.
    """
    from delfin.lab import eln_upload

    monkeypatch.delenv(MARKER, raising=False)
    assert approval_guard.inside_agent_session() is False
    with pytest.raises(eln_upload.UploadRefused) as caught:
        eln_upload.settle(RUN, "absent")
    # Refused because no upload is planned here, NOT because of the marker:
    # the marker guard is the branch above it, and it did not fire.
    assert caught.value.code == "refused_no_upload", caught.value.code
