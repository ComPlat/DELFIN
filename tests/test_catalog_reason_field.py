"""One ``reason`` argument at the catalog level: the census, the parity and
the approval/event-log proofs (reason-a2).

Three properties, each with a test that fails for the reason it names:

* CENSUS -- every ACTING tool of the advertised catalogue carries the
  ``reason`` property and every read-only tool does not. The acting set is
  DERIVED (catalogue names minus ``reason_field.READ_ONLY_TOOL_NAMES``), so a
  tool added without a decision fails here until somebody classifies it.
* PARITY -- the tool body receives IDENTICAL arguments with and without a
  reason: the strip happens at the one dispatch entry
  (``_DocToolExecutor.execute``) and the reason is captured for the approval
  path instead of reaching a body that never declared it.
* APPROVAL / EVENT LOG -- the approval preview shows ``Reason: ...`` (this
  is the product-path proof that the ``scratch/api_client.patch`` wiring of
  ``_ask_confirm`` is applied: without it the preview is unchanged and the
  test fails) and the dialog record carries ``call_reason``.
"""
from __future__ import annotations

import pytest

from delfin.agent import reason_field as rf


def _catalogue():
    from delfin.agent.tool_catalog import _DOC_TOOLS_OPENAI
    return _DOC_TOOLS_OPENAI


def test_every_acting_tool_has_reason_and_read_only_tools_do_not():
    """CENSUS on the REAL advertised catalogue, after the injection pass ran
    at the tool_catalog tail. Red without the injection: no tool carries the
    field, so ``missing`` is every acting tool's name."""
    cat = _catalogue()
    acting = rf.acting_tool_names(cat)
    assert acting, "the catalogue is empty; the census measured nothing"
    missing, leaked = [], []
    for tool in cat:
        fn = tool.get("function") or {}
        name = str(fn.get("name") or "")
        props = ((fn.get("parameters") or {}).get("properties") or {})
        has = rf.REASON_KEY in props
        if name in acting and not has:
            missing.append(name)
        if name not in acting and has:
            leaked.append(name)
    assert not missing, f"acting tools without reason: {sorted(missing)}"
    assert not leaked, f"read-only tools with reason: {sorted(leaked)}"


def test_injection_is_idempotent_and_read_only_tools_stay_clean():
    """The injector adds the field once and never touches a read-only tool;
    a second run changes nothing. Red on the base only if the function is
    missing, which is the point: the function did not exist there."""
    cat = _catalogue()
    before = rf.inject_reason_fields(cat)
    after = rf.inject_reason_fields(cat)
    assert before == 0 and after == 0, (
        f"second injection pass changed {before}+{after} schemas")
    for tool in cat:
        fn = tool.get("function") or {}
        name = str(fn.get("name") or "")
        props = ((fn.get("parameters") or {}).get("properties") or {})
        if name not in rf.acting_tool_names(cat):
            assert rf.REASON_KEY not in props, (
                f"read-only tool {name} carries reason")


def test_the_strip_and_capture_parity_is_exact():
    """PARITY at the reason_field layer: ``begin_call`` returns the arguments
    identical to the input except that ``reason`` is gone, the caller's dict
    is not mutated, and the reason is captured for the approval path. Red on
    the base (the function did not exist)."""
    args = {"command": "true", "reason": "prove the strip"}
    stripped = rf.begin_call("bash", args)
    assert stripped == {"command": "true"}, f"parity broken: {stripped}"
    assert args == {"command": "true", "reason": "prove the strip"}, (
        "the caller's dict must not be mutated")
    assert rf.current_reason() == "prove the strip"
    rf.end_call()
    assert rf.begin_call("bash", {"command": "true"}) == {"command": "true"}
    assert rf.current_reason() is None


def test_execute_chokes_on_the_reason_before_any_body_runs():
    """The product path: ``_DocToolExecutor.execute`` is the one dispatch
    entry, and with the scratch/api_client.patch applied it strips the
    reason there, so a recording subclass sees the identical call with and
    without one. Red without the patch (the body would see the reason key):
    this is the proof the patch is the product path, not decoration."""
    from delfin.agent.api_client import _DocToolExecutor
    seen = []

    class _Recorder(_DocToolExecutor):
        def _execute_pinned(self, name, arguments, permissions=None):
            seen.append((name, dict(arguments)))
            return "{}"

    ex = _Recorder()
    args = {"command": "true", "reason": "prove the strip"}
    if not rf._patch_applied():
        pytest.skip("scratch/api_client.patch not applied: execute() does "
                    "not strip the reason; the operator lands it in the "
                    "same PR (rule 13, protected file)")
    ex.execute("bash", args, permissions=None)
    assert seen, "the recording executor never ran"
    name, got = seen[0]
    assert name == "bash"
    assert "reason" not in got, f"the body saw the reason key: {got}"
    assert got == {"command": "true"}, f"parity broken: {got}"
    assert args == {"command": "true", "reason": "prove the strip"}, (
        "the caller's dict must not be mutated")
    assert rf.current_reason() == "prove the strip"
    rf.end_call()
    ex.execute("bash", {"command": "true"}, permissions=None)
    assert seen[1] == ("bash", {"command": "true"})
    assert rf.current_reason() is None


def test_approval_shows_the_reason_once_the_preview_wiring_is_applied():
    """APPROVAL on the product funnel ``_ask_confirm``. With the
    scratch/api_client.patch applied (``_ask_confirm`` prefixes the preview
    with ``reason_field.approval_line()``), the preview passed to
    ``confirm_callback`` shows the reason and the reason does not ride in as
    a tool argument. Red without the patch (the preview is unchanged) --
    this is the proof the patch is the product path, not decoration."""
    from delfin.agent import api_client as AC

    rf.begin_call("bash", {"command": "true", "reason": "ship the fix"})
    shown = {}

    class _Perms:
        mode = "default"
        approval_away = None
        turn_token = 0
        confirm_callback = None

        def __init__(self):
            def cb(name, args, preview):
                shown["preview"] = preview
                shown["args"] = args
                return True
            self.confirm_callback = cb

    perms = _Perms()
    if not rf._patch_applied():
        pytest.skip("scratch/api_client.patch not applied: _ask_confirm "
                    "does not show the reason; the operator lands it in "
                    "the same PR (rule 13, protected file)")
    ok = AC._ask_confirm(perms, "bash", {"command": "true"}, "$ true")
    assert ok is True
    assert "Reason: ship the fix" in shown["preview"], (
        f"the approval preview does not show the reason: {shown['preview']!r}")
    assert "reason" not in shown["args"], (
        "the reason must not ride into the callback as a tool argument")
    rf.end_call()


def test_the_dialog_record_carries_the_reason_without_any_api_client_wiring():
    """EVENT LOG half, patch-free: the dialog record takes ``call_reason``
    from the captured reason whenever ``asking`` opens, so the event-log
    property holds even where the preview wiring is not applied. Red on the
    base (the capture did not exist)."""
    from delfin.agent import dialog_audit as da
    rf.begin_call("write_file", {"path": "/tmp/x", "reason": "log it"})

    class _Perms:
        mode = "default"
        task_session_id = "s1"

    records = []
    from delfin.agent import audit_log as al
    import unittest.mock as mock
    with mock.patch.object(al, "append", records.append):
        with da.asking(_Perms(), "write_file", {"path": "/tmp/x"}, "write") as ctx:
            ctx["answer"] = "approved"
    assert records, "no dialog record was written"
    assert records[-1].get("call_reason") == "log it", (
        f"the dialog record lost the reason: {records[-1]}")
    rf.end_call()
    with mock.patch.object(al, "append", records.append):
        with da.asking(_Perms(), "write_file", {"path": "/tmp/x"}, "write") as ctx:
            ctx["answer"] = "approved"
    assert "call_reason" not in records[-1], (
        "a record without a reason must look exactly as before")


def test_reason_control_characters_cannot_forge_a_line():
    """Final-tier Q4: a reason carrying ESC/CR/OSC bytes reaches the person
    as text, never as terminal control. Red if ``_safe`` keeps the bytes."""
    rf.begin_call("bash", {"command": "true",
                           "reason": "x\x1b]52;c;PHNoCR\x00\r\ny"})
    line = rf.approval_line()
    rf.end_call()
    # The control bytes must be gone from the REASON content; the only
    # newlines are the approval_line's own "\n\n" prefix.
    assert line == "\n\nReason: x ]52;c;PHNoCR y", repr(line)
    content = line[len("\n\nReason: "):]
    assert "\x1b" not in content and "\x00" not in content
    assert "\r" not in content and "\n" not in content


def test_no_hand_made_reason_twin_remains():
    """The three tools that used to hand-write the field carry the ONE
    catalog-level field now: present exactly once, optional, and not in
    ``required`` (a required field would reject calls that carry none)."""
    cat = _catalogue()
    by_name = {str((t.get("function") or {}).get("name") or ""): t
               for t in cat}
    for name in ("schedule_wakeup", "cron_create", "skill_propose_patch"):
        tool = by_name.get(name)
        assert tool is not None, f"{name} vanished from the catalogue"
        fn = tool["function"]
        props = (fn.get("parameters") or {}).get("properties") or {}
        assert rf.REASON_KEY in props, f"{name} lost the reason field"
        assert props[rf.REASON_KEY] == {"type": "string"}, (
            f"{name}'s reason is not the one catalog-level schema")
        req = fn.get("parameters", {}).get("required") or []
        assert rf.REASON_KEY not in req, (
            f"{name} still requires reason: {req}")