"""An approval's command is rendered ONCE, by one renderer, on every surface.

``repl_render.visible_escapes`` spells each character that is not visibly
itself (``\\r``, ``\\x1b``, ``\\u202E``) and a literal backslash doubled, so
one spelling means one character. Rendering a rendered text again breaks
that: a carriage return's ``\\r`` becomes ``\\\\r``, which by the same rule is
a backslash and an ``r`` -- the person reads a harmless literal where a
cursor jump runs. The service renders an approval's preview for every
window (``service.approvals._preview``); a surface that receives that text
only cuts it. A surface that receives the RAW command renders it.

Each test here is one surface, driven the way the product drives it, and
each failed on the tree before its repair (named in its docstring):

* the CLI frame's diff and write arguments (escaped a second time);
* the live view's approval card (escaped the service's text again);
* the phone, through a service session and through a room (one path was
  escaped twice, the other drawn raw), and a fence inside a command;
* the credential mask, which must read the raw text, not its escape;
* the terminal dialog, the dashboard's tool description and its action
  list, which cut a long command without saying so.
"""
from __future__ import annotations

import asyncio
import io
import time

import pytest

from delfin.agent import cli_approve as ca
from delfin.agent import repl_render as rr
from delfin.agent import terminal_confirm as tc
from delfin.agent.service.approvals import ProtocolBroker

CR = "true\rgit stash pop"
ONCE = "true\\rgit stash pop"           # the CR named once
TWICE = "true\\\\rgit stash pop"        # a backslash and an r: another command


def _cli_frame(tool: str, args: dict, preview: str) -> str:
    out = io.StringIO()
    confirm = ca.Confirm(stdin=io.StringIO("n\n"), stdout=out,
                         key_source=lambda deadline: "n")
    confirm.callback(tool, args, preview)
    return out.getvalue()


# ---------------------------------------------------------------------------
# The CLI frame
# ---------------------------------------------------------------------------

def test_the_cli_diff_names_a_tab_once():
    """RED before: ``_diff_lines`` re-rendered ``redact_preview``'s text, so
    a TAB in a diff showed as ``\\\\t``."""
    frame = _cli_frame("write_file", {"path": "x.py"}, "+++ b/x.py\n+a\tb")
    assert "│    +a\\tb" in frame.splitlines(), frame
    assert "\\\\t" not in frame, frame


def test_the_cli_write_arguments_keep_the_dumps_own_escapes():
    """The arguments of a write are a JSON dump, which spells a newline
    ``\\n`` itself and leaves a bidi override raw (``ensure_ascii=False``).
    RED before: the dump was rendered as raw text, so its ``\\n`` showed as
    ``\\\\n`` (a different value) -- and on main the override was drawn raw."""
    frame = _cli_frame("write_file", {"path": "x", "content": "a\nb‮c"}, "")
    assert '"content": "a\\nb\\u202Ec"' in frame, frame
    assert "‮" not in frame and "\\\\n" not in frame, frame


# ---------------------------------------------------------------------------
# The live view's approval card
# ---------------------------------------------------------------------------

def _payload(command: str) -> dict:
    """permission.asked as a window receives it, from the real broker."""
    import threading
    events = []
    broker = ProtocolBroker(lambda name, **fields: events.append((name, fields)))
    worker = threading.Thread(
        target=lambda: broker.callback("bash", {"command": command}, "$ " + command),
        daemon=True)
    worker.start()
    try:
        for _ in range(400):
            asked = [f for n, f in events if n == "permission.asked"]
            if asked:
                return dict(asked[0])
            time.sleep(0.005)
        raise AssertionError("the request was never announced")
    finally:
        broker.abort_all()
        worker.join(timeout=2)


class _Client:
    """Just what build_live_tab calls before anything is clicked."""

    def subscribe(self, _fn):
        return lambda: None

    def choices(self, _sid, _what):
        raise RuntimeError("no pickers here")

    def detach(self, _sid):
        return None


def test_the_live_view_card_names_a_cr_once():
    """RED before: the card ran the service's rendering through the
    renderer again and drew ``true\\\\rgit stash pop``."""
    pytest.importorskip("ipywidgets")
    import ipywidgets as widgets

    from delfin.dashboard import live_tab

    asked = _payload(CR)
    assert ONCE in asked["preview"]            # the service rendered it
    attached = {"session": {"sessionId": "s1", "workspace": "/w"},
                "state": "needs_input", "events": [], "pending": [asked],
                "summary": {"sessionId": "s1", "state": "needs_input"}}
    _root, refs = live_tab.build_live_tab(_Client(), "s1", attached=attached)
    try:
        box = refs["approval_box"]
        for _ in range(200):
            if box.children:
                break
            refs["render_now"]()
            time.sleep(0.01)

        def walk(w):
            for child in getattr(w, "children", ()):
                yield child
                yield from walk(child)

        html = "".join(c.value for c in walk(box) if isinstance(c, widgets.HTML))
        pre = html[html.index("<pre>"):]
        assert ONCE in pre, pre
        assert TWICE not in pre, pre
    finally:
        refs["close"]()


# ---------------------------------------------------------------------------
# The phone
# ---------------------------------------------------------------------------

@pytest.fixture
def acct(tmp_path, monkeypatch):
    from test_one_answer_closes_a_request_everywhere import make_account
    return make_account(tmp_path, monkeypatch)


def _wait_for(cond, seconds=5.0):
    deadline = time.monotonic() + seconds
    while time.monotonic() < deadline:
        if cond():
            return True
        time.sleep(0.02)
    return False


def _ask(fn, *args):
    import threading
    th = threading.Thread(target=lambda: fn(*args), daemon=True)
    th.start()
    return th


def _phone_card_of_a_service_request(acct, command: str) -> str:
    broker = acct.service.broker
    th = _ask(broker.callback, "bash", {"command": command}, "$ " + command)
    try:
        assert _wait_for(lambda: acct.service.pending)
        before = len(acct.daemon.to("#a1"))
        acct.say("21", "#a1", "pending")
        return "\n".join(acct.daemon.to("#a1")[before:])
    finally:
        broker.abort_all()
        th.join(5)


def test_the_phone_names_a_cr_of_a_service_request_once(acct):
    """RED before: the service rendered the preview and the phone's card
    rendered it again (``true\\\\rgit stash pop``)."""
    card = _phone_card_of_a_service_request(acct, CR)
    assert ONCE in card, card
    assert TWICE not in card and "\r" not in card, card


def test_the_phone_draws_a_fence_in_a_command_as_backticks_named(acct):
    """Three backticks in a shell open a command substitution. RED on main
    and before: the card spelled them ``'''``, so
    ``echo ```id```  `` read as a quoted string. They are named."""
    card = _phone_card_of_a_service_request(acct, "echo ```id```")
    assert "'''" not in card, card
    assert "\\x60\\x60\\x60id\\x60\\x60\\x60" in card, card


def test_the_phone_names_a_cr_of_a_room_request_once(acct):
    """A session outside the service reaches the phone through its room,
    whose record holds the RAW preview. RED on main: drawn raw, the CR
    reached the handset. Rendered at the bridge now, once."""
    from delfin.messenger import activation

    activation.configure("s-repl", directory=acct.activation_dir("anna"))
    repl = tc.TerminalConfirmBroker(session_id="s-repl", poll_s=0.02)
    th = _ask(repl.callback, "bash", {"command": CR}, "$ " + CR)
    try:
        assert _wait_for(lambda: list(tc._PENDING_DIR.glob("*.request.json")))
        from test_one_answer_closes_a_request_everywhere import _refresh
        asyncio.run(_refresh(acct))
        card = "\n".join(acct.daemon.to("@21"))
        assert "git stash pop" in card, card
        assert ONCE in card, card
        assert TWICE not in card and "\r" not in card, card
    finally:
        for path in tc._PENDING_DIR.glob("*.request.json"):
            path.unlink()
        th.join(5)


# ---------------------------------------------------------------------------
# The mask reads what runs
# ---------------------------------------------------------------------------

def test_the_mask_does_not_swallow_the_command_after_a_tab():
    """``TOKEN=x`` + TAB + ``rm -rf ~``: the shell sets TOKEN and runs rm.
    RED on main and before: ``redact_preview`` masked the ESCAPED text, where
    the TAB is the two characters ``\\t``, so ``x\\trm`` was one value and the
    terminal dialog showed ``TOKEN=<redacted> -rf ~`` -- the program gone."""
    command = "TOKEN=x\trm -rf ~"
    for shown in (ca.redact_preview(command),
                  tc.render_request(tc.ConfirmRequest(
                      kind=tc.CONFIRM, tool="bash", args={"command": command},
                      preview="$ " + command), theme=rr.Theme(False), width=120)):
        assert "\\trm -rf ~" in shown, shown
        assert "x\\t" not in shown, shown      # the value is masked


def test_a_cr_at_the_end_of_a_line_is_named():
    """``true`` + CR + LF runs ``true\\r``, a different program from
    ``true``. RED before: the row renderer folded CR LF into a line break
    and disagreed with ``render_run_command``."""
    assert rr.visible_command("true\r\nls") == ["true\\r", "ls"]
    assert "\n".join(rr.visible_command("true\r\nls")) == \
        rr.render_run_command("true\r\nls")


# ---------------------------------------------------------------------------
# A cut is counted, and stays inside its frame
# ---------------------------------------------------------------------------

def test_the_terminal_dialog_counts_what_it_cuts_inside_its_width():
    """RED on main and before: ``render_request`` cut a long line with a bare
    middle ellipsis and no count."""
    command = "python -c " + "print('x');" * 20
    frame = tc.render_request(tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash", args={"command": command},
        preview="$ " + command), theme=rr.Theme(False), width=80)
    row = next(ln for ln in frame.splitlines() if "python -c" in ln)
    assert "chars hidden" in row, row
    assert len(row) <= 80, (len(row), row)


def test_a_short_line_is_drawn_whole_and_counts_nothing():
    """Control: a line that fits is not cut and says nothing."""
    frame = tc.render_request(tc.ConfirmRequest(
        kind=tc.CONFIRM, tool="bash", args={"command": "true"},
        preview="$ true"), theme=rr.Theme(False), width=80)
    assert "chars hidden" not in frame and "│  $ true" in frame


def _describe(command: str) -> str:
    from delfin.dashboard import tab_agent
    return tab_agent._format_tool_description(repr(
        {"tool_name": "Bash", "tool_input": {"command": command}}))


def test_the_dashboard_description_is_one_row_that_counts_its_cut():
    """RED on main and before: ``Run: {cmd[:120]}`` cut silently and kept a
    raw CR."""
    long = "for i in 1 2 3; do echo $i; done; " * 8
    row = _describe(long)
    assert "chars hidden" in row and "\n" not in row, row
    row = _describe("true\ngit stash pop\r")
    assert row == "Run: true\\ngit stash pop\\r", row


def test_the_dashboard_approval_message_shows_the_command_as_code():
    """The approval message is markdown. RED on main and before: it was the
    description itself, and ``*a*`` became an emphasised ``a`` with its
    asterisks gone. (Where ``_approval_message`` does not exist, the message
    is the description, as the chat built it then.)"""
    from delfin.dashboard import tab_agent
    detail = repr({"tool_name": "Bash",
                   "tool_input": {"command": "rm *a* b\ngit stash pop ```"}})
    message = getattr(tab_agent, "_approval_message",
                      tab_agent._format_tool_description)
    html = tab_agent._md_to_html(message(detail))
    assert "<em>" not in html and "<code>" in html, html
    code = html[html.index("<code>"):]
    assert "rm *a* b\ngit stash pop ```" in code, html


def test_the_dashboard_action_list_keeps_every_line():
    """RED on main and before: ``cmd[:160]`` in an ``<li>`` drew the line
    break as a space."""
    from delfin.dashboard import tab_agent
    html = tab_agent._render_action_confirmation_html(["true\ngit stash pop\x1b[2J"])
    assert "white-space:pre-wrap" in html
    assert "true\ngit stash pop\\x1b[2J" in html, html


def test_the_kit_dialog_subtitle_is_one_row():
    """The KIT dialog's subtitle is inline HTML, where a line break draws as
    a space. RED on main and before: ``true`` + LF + ``git stash pop`` read
    as the one command ``true git stash pop`` there."""
    pytest.importorskip("ipywidgets")
    import ipywidgets as widgets

    from delfin.agent.kit_confirm import KitConfirmBroker, _ConfirmRequest

    broker = KitConfirmBroker(default_timeout_s=1.0,
                              persist_callback=lambda kind, pat: (True, pat))
    command = "true\ngit stash pop"
    row = broker._build_request_row(
        _ConfirmRequest(seq=1, tool_name="bash", args={"command": command},
                        preview="$ " + command), widgets)

    def walk(box):
        for child in getattr(box, "children", ()):
            yield child
            yield from walk(child)

    html = "".join(c.value for c in walk(row) if isinstance(c, widgets.HTML))
    assert "<code>true\\ngit stash pop</code>" in html, html


def test_the_approvals_listing_keeps_a_second_line_on_its_row():
    """``delfin-agent approvals ls`` shows one row per request. RED on main
    and before: ``" ".join(split())`` folded ``true`` + LF + ``git stash
    pop`` into the one command ``true git stash pop``, turned a CR into a
    space, and printed a credential raw."""
    from delfin.agent import approval_answers as aa
    assert aa.preview_line({"command": "true\ngit stash pop"}, width=200) \
        == "true\\ngit stash pop"
    assert aa.preview_line({"command": CR}, width=200) == ONCE
    row = aa.preview_line({"command": "export TOKEN=sk-live-1 && true"}, width=200)
    assert "sk-live-1" not in row and "TOKEN=<redacted>" in row, row
    row = aa.preview_line({"command": "echo " + "x" * 300}, width=60)
    assert "chars hidden" in row and len(row) <= 60, row


@pytest.mark.parametrize("sep", ["\r", " ", "\x0b", "\x0c", "\x1c",
                                 "\x85", " ", "　"])
def test_a_secret_is_masked_whole_across_a_character_the_shell_keeps(sep):
    """Masked on the raw line, the value class stopped at every character
    Python calls whitespace; the shell does not split a word there, so the
    tail of the secret was shown (second review of w253)."""
    shown = ca.redact_preview(f"export TOKEN=sk-AAAA{sep}BBBBSECRET && ls")
    assert "SECRET" not in shown, shown
    assert "ls" in shown
