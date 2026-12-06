"""Settling a lost ELN upload is the person's act, refused as command text.

``eln_upload`` documents ``delfin-agent lab upload RUN --settle <id>|absent``
as the answer a PERSON gives for a request whose reply was lost: whether the
server created that element is not knowable from this side, and a wrong
answer duplicates it or drops it. Right up to this change the command was
guarded by ONE thing: the process marker ``DELFIN_AGENT_SESSION``, which the
lab CLI checks. A shell command that drops the marker runs the same act --
``env -u DELFIN_AGENT_SESSION delfin-agent lab upload run-1 --settle
absent`` -- and the permission gate let it straight through
(``approval_guard.answer_command`` returned None, measured on the base).

The fix extends the rule that already refuses ``delfin-agent eln approve``:
one regex, one refusal, ``answer_room`` studied in the same place. These
tests drive the real gate (``_DocToolExecutor._run_permission_gate``, the
call every Bash tool call goes through) and the rule it consults.
"""

from __future__ import annotations

import pytest

from delfin.agent import api_client as A
from delfin.agent import approval_guard


#: One command per spelling a shell can run the same act with: the marker
#: dropped (env -u / env -i), a shell body (bash -c / sh -c), the Python
#: module entry point, a path prefix, quotes, and a variable holding the
#: program name. Every one of them reaches ``lab upload ... --settle``.
SETTLE_SPELLINGS = [
    pytest.param(
        "env -u DELFIN_AGENT_SESSION delfin-agent lab upload run-1 "
        "--settle absent", id="env-u"),
    pytest.param(
        "env -i delfin-agent lab upload run-1 --settle absent", id="env-i"),
    pytest.param(
        'bash -c "delfin-agent lab upload run-1 --settle absent"',
        id="bash-c"),
    pytest.param(
        "sh -c 'delfin-agent lab upload run-1 --settle absent'", id="sh-c"),
    pytest.param(
        "python -m delfin.agent.cli lab upload run-1 --settle absent",
        id="python-m"),
    pytest.param(
        "/opt/delfin/bin/delfin-agent lab upload run-1 --settle 4711",
        id="path-prefix"),
    pytest.param(
        "del'fin'-agent lab upload run-1 --settle absent", id="quoting"),
    pytest.param(
        "D=delfin-agent; $D lab upload run-1 --settle absent",
        id="variable"),
    pytest.param(
        "delfin-agent lab upload run-1 --settle=4711", id="settle-equals"),
]


@pytest.fixture()
def perms(tmp_path):
    """A session the gate judges: bypass, so only a text rule can stop it."""
    return A.KitToolPermissions(workspace=tmp_path, mode="bypassPermissions")


@pytest.mark.parametrize("cmd", SETTLE_SPELLINGS)
def test_every_spelling_is_refused_as_command_text(cmd):
    assert approval_guard.answer_command(cmd), cmd


@pytest.mark.parametrize("cmd", SETTLE_SPELLINGS)
def test_the_gate_refuses_every_spelling(perms, cmd):
    out = A._doc_executor._run_permission_gate("bash", {"command": cmd}, perms)
    assert out is not None, cmd
    assert "blocked:" in out, out


def test_the_refusal_is_the_one_eln_approve_already_gives(perms):
    """One rule, one refusal: the model reads the same words it does for
    ``delfin-agent eln approve``, so nothing has to learn a second sentence."""
    settle = A._doc_executor._run_permission_gate(
        "bash", {"command": "env -u DELFIN_AGENT_SESSION delfin-agent lab "
                            "upload run-1 --settle absent"}, perms)
    approve = A._doc_executor._run_permission_gate(
        "bash", {"command": "delfin-agent eln approve eln-1"}, perms)
    assert settle is not None and approve is not None
    assert settle == approve, (settle, approve)
    assert "Only the user answers an approval" in settle, settle


# -- controls: what the same rule must NOT stop ----------------------------

CONTROLS = [
    pytest.param("delfin-agent lab upload run-1", id="a-dry-run-plan"),
    pytest.param("delfin-agent lab upload run-1 --collection 3",
                 id="the-collection-flag"),
    pytest.param("delfin-agent lab upload run-1 --send", id="filing"),
    pytest.param("delfin-agent approvals ls", id="reading-approvals"),
    pytest.param("delfin-agent lab --help", id="reading-the-lab-cli"),
]


@pytest.mark.parametrize("cmd", CONTROLS)
def test_a_command_that_does_not_settle_is_not_refused_by_this_rule(cmd):
    """The rule refuses the ANSWER, not the upload's own verbs."""
    assert approval_guard.answer_command(cmd) is None, cmd


def test_the_marker_check_was_the_only_guard_on_the_base():
    """The premise, restated: the text rule is what was missing.

    The lab CLI's own refusal (a process carrying the marker) still exists
    and is a different layer; this test pins that the command with the
    marker dropped reaches NO textual rule on the base, which is the gap
    these tests close.
    """
    cmd = ("env -u DELFIN_AGENT_SESSION delfin-agent lab upload run-1 "
           "--settle absent")
    # Nothing else in the guard's vocabulary describes this command: no
    # approval room, no operator verb. Only the new rule can catch it.
    assert approval_guard.operator_command(cmd) is None
