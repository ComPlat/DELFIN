"""What the agent loop does when a call is not allowed, or carries a secret.

Continues ``tests/test_core_parity_round_loop_cli.py``: the same harness, the same
four surfaces, the paths that only appear when something is refused.

Each scenario is driven through ``delfin.agent.cli.main(["-p", ...])`` with only
the HTTP transport scripted.

``permission_denial``  ``--disallowed-tools read_file`` is a real CLI flag
                       (cli.py:6445). The model calls the denied tool anyway.
                       The refusal must be the RESULT the model reads -- a tool
                       that silently did nothing is worse than a refusal,
                       because the model then reports work it did not do -- and
                       the file must not be read.
``secret_in_result``   A tool result that contains a credential must be
                       scrubbed before it enters the conversation
                       (``_redact_tool_result``, api_client.py:32090). The
                       output guard used to run on the final answer only, so
                       anything a tool printed went into the transcript --
                       which is what a bug report bundles -- verbatim.
"""

from __future__ import annotations

import os

import pytest

from _core_parity_support import (
    Call,
    answer,
    check_system_prompt,
    drive,
    fixture_path,
    load_fixture,
    tool_round,
    write_fixture,
)

UPDATE = os.environ.get("DELFIN_UPDATE_GOLDEN") == "1"


def check(monkeypatch, tmp_path, name, brain, **kw):
    """Drive one scenario and compare it with the recorded fixture."""
    run = drive(monkeypatch, tmp_path, name=name, brain=brain, **kw)
    doc = run.snapshot(name)
    path = fixture_path(name)
    if UPDATE:
        write_fixture(name, doc)
    assert path.exists(), (
        f"no recorded snapshot for {name!r}; write it with "
        f"DELFIN_UPDATE_GOLDEN=1 and commit it with its reason")
    recorded = load_fixture(name)
    if doc != recorded:
        pytest.fail(_describe(name, recorded, doc))
    check_system_prompt(UPDATE, run)
    return run


def _describe(name: str, recorded: dict, got: dict) -> str:
    import difflib
    import json

    lines = [f"{name}: the loop behaves differently than it did. If that is "
             f"the intention, run the suite once with DELFIN_UPDATE_GOLDEN=1 "
             f"and commit the changed snapshot with its reason."]
    for key in sorted(set(recorded) | set(got)):
        old = json.dumps(recorded.get(key), indent=2, sort_keys=True)
        new = json.dumps(got.get(key), indent=2, sort_keys=True)
        if old == new:
            continue
        lines.append(f"\n--- {key} ---")
        diff = list(difflib.unified_diff(
            old.splitlines(), new.splitlines(),
            fromfile=f"recorded/{key}", tofile=f"written/{key}", lineterm=""))
        lines.extend(diff[:40])
        if len(diff) > 40:
            lines.append(f"... {len(diff) - 40} more diff lines")
    return "\n".join(lines)


# --- a refused call ---------------------------------------------------------

def test_a_denied_tool_is_refused_and_the_file_is_not_read(monkeypatch, tmp_path):
    """``--disallowed-tools`` refuses the call, and the model is told.

    The assertion that can fail: the tool result the model reads must say the
    call was refused. The control that keeps it honest is the file: the same
    scenario reads it successfully when the tool is NOT denied (see
    ``test_the_same_call_succeeds_when_it_is_not_denied``), so a refusal here is
    a decision and not a broken scenario.
    """
    brain = [
        tool_round([Call(0, "call-1", "read_file", {"path": "notes.md"})]),
        answer("I could not read it."),
    ]
    run = check(monkeypatch, tmp_path, "permission_denial", brain,
                argv=["--disallowed-tools", "read_file"])
    doc = run.snapshot("permission_denial")
    assert doc["requests"], "the turn never sent a request"
    assert doc["tool_calls"], (
        "the denied call never reached the dispatch, so this scenario does not "
        "measure the refusal")
    refused = doc["tool_calls"][0]
    assert refused["name"] == "read_file"
    assert refused["verdict"] == "error", (
        f"the denied call came back as a success: {refused}")
    head = refused["result_head"].lower()
    assert "excluded from this session" in head and "--disallowed-tools" in head, (
        f"the model was not told WHICH decision excluded the tool, so it cannot "
        f"say why or ask for a different one: {refused}")
    # The refusal is a refusal: the file's content never reached the model.
    # ``notes.md`` holds "# notes\nhello\n", and its body must not appear in
    # any request -- a tool that answers "excluded" while the call ran anyway
    # would pass every assertion above.
    import json
    assert "hello" not in json.dumps(
        [r["messages"] for r in doc["requests"]]), (
            "the denied call was refused in the RESULT but the file was read "
            "anyway")


def test_the_same_call_succeeds_when_it_is_not_denied(monkeypatch, tmp_path):
    """The control: without the flag, the identical call is allowed.

    Green on both sides of any extraction, and it is what makes the refusal row
    above a decision rather than an artefact of a broken fixture.
    """
    brain = [
        tool_round([Call(0, "call-1", "read_file", {"path": "notes.md"})]),
        answer("Read it."),
    ]
    run = drive(monkeypatch, tmp_path, name="control_allowed", brain=brain)
    assert run.record["tool_calls"], "the call never reached the dispatch"
    assert run.record["tool_calls"][0]["verdict"] == "ok", (
        f"the same call is refused even without --disallowed-tools: "
        f"{run.record['tool_calls'][0]}")


# --- a secret in a tool result ---------------------------------------------

def test_a_secret_in_a_tool_result_does_not_enter_the_conversation(
        monkeypatch, tmp_path):
    """A credential printed by a tool is scrubbed before it is sent again.

    The file the tool reads contains a value shaped like a credential. The
    second request must not carry it: the transcript is what a bug report
    bundles, and a real request is sent again on every later round.
    """
    # Built at runtime, never written as a literal: a real-looking key in a
    # committed file is what the secret guard exists to stop, and the SHAPE
    # is all this scenario needs -- "sk-" plus forty characters is the form
    # the pattern scan in output_guard.scrub_secrets recognises.
    secret = "sk-" + "live9f3a2b7c4d5e6f8091726354a1b2c3d4e5x"
    brain = [
        tool_round([Call(0, "call-1", "read_file", {"path": "settings.txt"})]),
        answer("The file holds a key, which I will not repeat."),
    ]
    run = check(monkeypatch, tmp_path, "secret_in_result", brain,
                workspace_files={"settings.txt": f"API_KEY={secret}\n"})
    doc = run.snapshot("secret_in_result")
    assert len(doc["requests"]) >= 2, "the tool round never reached round two"
    import json
    sent = json.dumps(doc["requests"][1]["messages"])
    assert secret not in sent, (
        "the credential a tool printed was sent back to the endpoint verbatim; "
        "it now lives in the transcript, which is what a bug report bundles")
    # Round one legitimately read the file, so the tool saw it: the scrub is on
    # the way INTO the conversation, which is the boundary that matters.
    assert doc["tool_calls"], "the read never reached the dispatch"
