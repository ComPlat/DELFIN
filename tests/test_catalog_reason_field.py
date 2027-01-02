"""One ``reason`` argument at the catalog level: the census, the parity and
the approval/event-log proofs (reason-a2).

Three properties, each with a test that fails for the reason it names:

* CENSUS -- every ACTING tool of the advertised catalogue carries the
  ``reason`` property and every read-only tool does not. The acting set is
  DERIVED (catalogue names minus ``reason_field.READ_ONLY_TOOL_NAMES``), so a
  tool added without a decision fails here until somebody classifies it.
* PARITY -- the tool body receives IDENTICAL arguments with and without a
  reason: ``begin_call`` returns the arguments with the ``reason`` key gone
  and the caller's dict unmutated, and the reason is captured for the
  approval path instead of reaching a body that never declared it. The
  product wiring that calls ``begin_call`` at the dispatch entry
  (``_DocToolExecutor.execute``) lives in the protected ``api_client.py``
  and has NOT landed with this module: until that change lands,
  ``begin_call``/``end_call``/``approval_line`` have no product caller and
  the ``reason`` argument reaches the tool body unstripped. These tests
  prove the module the wiring will call, so they are green on the branch and
  red on the base (where ``reason_field`` did not exist).
* APPROVAL / EVENT LOG -- ``approval_line`` renders ``Reason: ...`` for the
  preview (red on the base: the function did not exist) and the dialog record
  carries ``call_reason``. The preview wiring that calls ``approval_line`` in
  ``_ask_confirm`` is the same protected-file patch.
"""
from __future__ import annotations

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


def test_begin_call_strips_and_captures_before_dispatch():
    """The strip half of PARITY, on the landed module the dispatch wiring
    calls. ``begin_call`` is the one function the product patch invokes at the
    dispatch entry (``_DocToolExecutor.execute``) before any body runs: it
    returns the arguments with the ``reason`` key gone, leaves the caller's
    dict unmutated, and captures the reason for the approval path. Red on the
    base (``reason_field.begin_call`` did not exist there), green on the
    branch. The ``api_client.py`` call site is a separate protected-file
    change that has not landed; this test proves the module that wiring
    drives."""
    args = {"command": "true", "reason": "prove the strip"}
    stripped = rf.begin_call("bash", args)
    assert stripped == {"command": "true"}, f"parity broken: {stripped}"
    assert "reason" not in stripped, (
        f"the body would see the reason key: {stripped}")
    assert args == {"command": "true", "reason": "prove the strip"}, (
        "the caller's dict must not be mutated")
    assert rf.current_reason() == "prove the strip"
    rf.end_call()
    assert rf.current_reason() is None
    # a second call with no reason captures nothing and strips nothing
    assert rf.begin_call("bash", {"command": "true"}) == {"command": "true"}
    assert rf.current_reason() is None


def test_approval_line_renders_the_reason_for_the_preview():
    """The APPROVAL half, on the landed module the preview wiring calls.
    ``approval_line`` is the one function the product patch invokes in
    ``_ask_confirm`` to prefix the preview: with a reason captured it renders
    ``Reason: ...``, and with none it renders ``""`` so an approval without a
    reason looks exactly as before. Red on the base
    (``reason_field.approval_line`` did not exist there), green on the branch.
    The ``api_client.py`` call site is a separate protected-file change that
    has not landed; this test proves the module that wiring drives."""
    rf.begin_call("bash", {"command": "true", "reason": "ship the fix"})
    line = rf.approval_line()
    rf.end_call()
    assert line == "\n\nReason: ship the fix", (
        f"the approval preview does not show the reason: {line!r}")
    # no reason captured -> the preview is unchanged (empty line)
    assert rf.approval_line() == ""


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
    # newlines are the approval_line's own "\n\n" prefix. The OSC 52 is
    # never terminated, so the terminal would swallow everything after ESC
    # ]: the cleaner takes the whole sequence out, payload included.
    assert line == "\n\nReason: x", repr(line)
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

def test_a_reason_cannot_reorder_or_hide_text_and_stays_bounded():
    """A C1 CSI (U+009B), a bidi override (U+202E) or a zero-width space in
    the reason reaches the person as a space, and the reason is cut at 300
    characters. Red if ``_safe`` strips only C0 control bytes: the override
    would reverse what the approver reads, the CSI drive a C1 terminal."""
    rf.begin_call("bash", {"command": "true",
                           "reason": "ok\u009b2J\u202eevil\u2066\u200bend"})
    line = rf.approval_line()
    rf.end_call()
    content = line[len("\n\nReason: "):]
    for ch in ("\u009b", "\u202e", "\u2066", "\u200b"):
        assert ch not in content, (hex(ord(ch)), repr(line))
    rf.begin_call("bash", {"command": "true", "reason": "r" * 1000})
    assert len(rf.current_reason() or "") == 300
    rf.end_call()
