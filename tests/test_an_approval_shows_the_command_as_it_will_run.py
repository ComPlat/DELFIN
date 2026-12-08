"""An approval shows the command EXACTLY as it will run.

Input: an approval whose command is built to read differently on screen
than it runs -- ``true\\ngit stash pop`` (two commands, one line), a
carriage return, an ESC/ANSI sequence, a tab, a zero-width space, a bidi
override (U+202E) and an isolate (U+2066..U+2069), and a command long
enough to be cut.

Output and semantics, for every surface a person answers on:

* every line of the command is its own visible line -- the two-line
  command never reads as the one-line ``true git stash pop``;
* a control character is NAMED (``\\r``, ``\\x1b``, ``\\x07``), never
  deleted and never acted on; a tab stays a tab (it cannot move a line);
* a zero-width or bidi character is named as ``\\u200b`` / ``\\u202e``, so
  the text cannot reverse its own drawing order;
* nothing is cut without saying so: a cut line or a cut list of lines
  reports how much it hid ("N more lines");
* the credential mask still runs, on the RAW text, before the escaping.

Surfaces, and how each is reached the way the product reaches it:

- ``cli_approve.Confirm.callback`` -- the one-keypress CLI prompt;
- ``cli_approve.command_lines`` -- the funnel the terminal dialog, the
  dashboard card, the Jupyter dialog and the phone all draw through;
- ``messenger.render.approval_card`` / ``preview_block`` -- the phone's
  card and its ``show`` block;
- ``service.approvals.ProtocolBroker.describe`` -- the payload every
  window (dashboard card, TUI pane) draws itself;
- ``dashboard.live_sessions.Transcript.apply`` -> ``_tool_line`` -- the
  live transcript row a dashboard reader checks the approval against.
"""

from __future__ import annotations

import io
import time

import pytest

from delfin.agent import cli_approve as ca
from delfin.agent import repl_render as rr
from delfin.agent.service.approvals import ProtocolBroker

# The backlog item's own input: two commands, and only the second one
# touches the stash. As one line it reads as a single harmless command.
TWO_LINES = "true\ngit stash pop"
COLLAPSED = "true git stash pop"


# ---------------------------------------------------------------------------
# The one helper: exactness rules, stated once
# ---------------------------------------------------------------------------

@pytest.mark.parametrize("raw, expected", [
    # Every line stays a line.
    ("true\ngit stash pop", ["true", "git stash pop"]),
    # A carriage return is named, not acted on and not deleted.
    ("true\rgit stash pop", ["true\\x0dgit stash pop"]),
    # A tab is kept: it cannot move the cursor to another line.
    ("true\tgit stash pop", ["true\tgit stash pop"]),
    # An ESC sequence is named whole -- the reader sees the colour code.
    ("ok\x1b[31mred\x1b[0m", ["ok\\x1b[31mred\\x1b[0m"]),
    ("ring\x07", ["ring\\x07"]),
    ("nul\x00here", ["nul\\x00here"]),
    # Zero-width: U+200B, U+200C, U+200D, U+FEFF.
    ("git stash\u200bpop", ["git stash\\u200bpop"]),
    ("git stash\u200dpop", ["git stash\\u200dpop"]),
    # Bidi overrides and isolates: U+202A..U+202E, U+2066..U+2069.
    ("git \u202estash pop", ["git \\u202estash pop"]),
    ("git \u2066stash\u2069 pop", ["git \\u2066stash\\u2069 pop"]),
    # A plain command comes through untouched -- the control case.
    ("pytest -q tests/", ["pytest -q tests/"]),
])
def test_every_deceptive_character_is_named_and_nothing_else_changes(
        raw, expected):
    assert rr.visible_command(raw) == expected


def test_the_two_line_command_never_reads_as_one_line():
    rows = rr.visible_command(TWO_LINES)
    assert rows == ["true", "git stash pop"]
    assert COLLAPSED not in "\n".join(rows)


def test_a_long_command_says_how_many_lines_it_hid():
    command = "\n".join(f"echo line {i}" for i in range(40))
    rows = rr.visible_command(command, max_lines=5)
    assert rows[-1] == "… 36 more lines", rows[-1]
    assert len(rows) == 5


def test_a_long_line_says_how_much_it_hid():
    rows = rr.visible_command("x" * 80, width=30)
    assert len(rows) == 1
    assert "chars hidden" in rows[0]
    # Both ends are kept (a command's meaning is at both ends).
    assert rows[0].startswith("x") and rows[0].split("…")[-1].startswith("x")


def test_the_credential_mask_runs_on_the_raw_text_before_escaping():
    rows = ca.command_lines("export API_TOKEN=sk-live-1234 && true\ngit stash pop")
    text = "\n".join(rows)
    assert "sk-live-1234" not in text
    assert "<redacted>" in text
    # The escaping still happened after masking.
    assert rows[-1] == "git stash pop"


# ---------------------------------------------------------------------------
# The terminal prompt: cli_approve.Confirm, through its callback
# ---------------------------------------------------------------------------

def _cli_prompt(command: str) -> str:
    """What the one-keypress CLI prompt prints, via the gate's binding."""
    out = io.StringIO()
    confirm = ca.Confirm(stdin=io.StringIO("n\n"), stdout=out,
                         key_source=lambda deadline: "n")
    confirm.callback("bash", {"command": command}, "$ " + command)
    return out.getvalue()


def test_the_cli_prompt_shows_both_lines_inside_its_frame():
    shown = _cli_prompt(TWO_LINES)
    assert COLLAPSED not in shown
    body = [ln for ln in shown.splitlines() if ln.startswith("│")]
    assert "│  $ true" in body
    assert "│  git stash pop" in body
    # Every drawn row belongs to the frame: the command's own newline
    # used to start a row outside it ("command=true\ngit stash pop").
    for line in shown.splitlines():
        assert line.startswith(("┌─", "│", "└─")), repr(line)


def test_the_cli_prompt_names_a_control_character_instead_of_dropping_it():
    shown = _cli_prompt("true\rgit stash pop")
    assert "\\x0d" in shown
    assert "truegit stash pop" not in shown


def test_the_cli_prompt_names_a_bidi_override():
    shown = _cli_prompt("git \u202estash pop")
    assert "\\u202e" in shown


# ---------------------------------------------------------------------------
# The phone: messenger card and its "show" block
# ---------------------------------------------------------------------------

def _card(text: str) -> str:
    from delfin.messenger import render as mr
    return mr.approval_card({"kind": "confirm", "tool": "bash", "text": text,
                             "options": [], "phoneApproval": True})


def test_the_phone_card_keeps_every_line_and_names_a_control_character():
    from delfin.messenger import render as mr
    card = _card("$ " + TWO_LINES)
    assert COLLAPSED not in card
    assert "$ true" in card and "git stash pop" in card

    shown = _card("$ true\rgit stash pop")
    assert "\\x0d" in shown
    assert "truegit stash pop" not in shown

    block = mr.preview_block({"text": "$ git \u200bstash pop"})
    assert "\\u200b" in block


# ---------------------------------------------------------------------------
# The windows' payload: what every dashboard card and TUI pane draws
# ---------------------------------------------------------------------------

def _payload_preview(command: str) -> str:
    """permission.asked's preview field, as a window receives it."""
    events = []
    broker = ProtocolBroker(lambda name, **fields: events.append((name, fields)))
    import threading

    def ask():
        broker.callback("bash", {"command": command}, "$ " + command)

    worker = threading.Thread(target=ask, daemon=True)
    worker.start()
    try:
        for _ in range(300):
            asked = [f for n, f in events if n == "permission.asked"]
            if asked:
                return str(asked[0].get("preview") or "")
            time.sleep(0.005)
        raise AssertionError("the request was never announced")
    finally:
        broker.abort_all()
        worker.join(timeout=2)


def test_the_window_payload_keeps_the_lines():
    preview = _payload_preview(TWO_LINES)
    assert COLLAPSED not in preview
    assert preview.splitlines() == ["$ true", "git stash pop"]


def test_the_window_payload_names_an_escape_instead_of_stripping_it():
    preview = _payload_preview("ok\x1b[2Jdone")
    assert "\\x1b" in preview, preview
    assert "\x1b" not in preview


# ---------------------------------------------------------------------------
# The live transcript row: what a dashboard reader checks it against
# ---------------------------------------------------------------------------

def _transcript_rows(command: str) -> str:
    from delfin.dashboard import live_sessions as LS
    transcript = LS.Transcript("s1")
    # load() is what build_live_tab's attach() does with the service's
    # answer; before it an event is only queued (Transcript._early).
    transcript.load({"session": {"sessionId": "s1", "workspace": "/w"},
                     "state": "running", "events": [], "pending": [],
                     "summary": {"sessionId": "s1", "state": "running"}})
    transcript.apply({"type": "tool.started", "session": "s1", "name": "bash",
                      "input": {"command": command}, "callId": "c1"})
    with transcript.lock:
        tool_rows = [e for e in transcript.entries if e.get("role") == "tool"]
    assert tool_rows, transcript.entries
    return str(tool_rows[0].get("text") or "")


def test_the_transcript_row_keeps_the_second_line_visible():
    row = _transcript_rows(TWO_LINES)
    assert COLLAPSED not in row
    assert "true" in row and "git stash pop" in row
    assert len(row.splitlines()) >= 2, row


def test_the_transcript_row_names_a_carriage_return():
    row = _transcript_rows("true\rgit stash pop")
    assert "\\x0d" in row
    assert "truegit stash pop" not in row


# ---------------------------------------------------------------------------
# The three surfaces whose files are the agent's own safety layer
# ---------------------------------------------------------------------------
#
# terminal_confirm.py, kit_confirm.py and dashboard/tab_agent.py are on
# ``api_client._DEFAULT_PATH_PROTECTED_GLOBS``: a person confirms a change
# to them, so the change is delivered as a patch under ``patches/`` and a
# tree without it does not have the behaviour. Each test below therefore
# asserts that its patch is applied and FAILS naming the patch when it is
# not. It must not skip: a skipped test never runs, so it is neither red on
# a tree without the change nor green on one with it, and it reports
# nothing either way.

def test_the_terminal_dialog_shows_both_lines_inside_its_frame():
    import inspect
    from delfin.agent import terminal_confirm as tc
    assert "command_lines" in inspect.getsource(tc.render_request), (
        "needs patches/terminal_confirm.approval-exact.patch: "
        "render_request still draws the preview without the shared funnel")
    req = tc.ConfirmRequest(kind=tc.CONFIRM, tool="bash",
                            args={"command": TWO_LINES},
                            preview="$ " + TWO_LINES)
    shown = tc.render_request(req)
    assert COLLAPSED not in shown
    body = [ln for ln in shown.splitlines() if ln.startswith("│")]
    assert "│  $ true" in body and "│  git stash pop" in body

    cr = tc.render_request(tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash",
        args={"command": "true\rgit stash pop"},
        preview="$ true\rgit stash pop"))
    assert "\\x0d" in cr and "truegit stash pop" not in cr


def _kit_dialog(command: str) -> str:
    import inspect
    from delfin.agent import kit_confirm as kc
    assert "_visible_pre" in inspect.getsource(kc), (
        "needs patches/kit_confirm_pre.patch: kit_confirm has no "
        "_visible_pre, so it draws the command without the shared funnel")
    return kc._visible_pre("$ " + command)


def test_the_jupyter_dialog_keeps_every_line_and_names_a_control_character():
    shown = _kit_dialog(TWO_LINES)
    assert COLLAPSED not in shown
    assert "$ true" in shown and "git stash pop" in shown
    assert "\\x0d" in _kit_dialog("true\rgit stash pop")


def test_the_action_confirmation_list_keeps_every_line():
    import inspect
    from delfin.dashboard import tab_agent as T
    src = inspect.getsource(T._render_action_confirmation_html)
    assert "command_lines" in src, (
        "needs patches/tab_agent_actions.patch: the action confirmation "
        "list still joins the lines without the shared funnel")
    html = T._render_action_confirmation_html([TWO_LINES])
    assert COLLAPSED not in html
    assert "true\ngit stash pop" in html

