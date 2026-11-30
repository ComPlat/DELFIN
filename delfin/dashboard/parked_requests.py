"""What an agent tab's session asked and nobody answered in time.

A question (ask_user_question) or a confirmation waits five minutes in the
tab. Unanswered, it is parked in the attention inbox
(``delfin.agent.attention``) -- and until now the only way back to it was
the ``/attention`` command, which nobody knew: a session told "if you are
not sure, ask" asked, the question expired unseen, and the decision was
never made by the person whose it was (2026-11-30).

This panel stays in the tab while such a request is open: the question
with its options and a field for a free answer, a confirmation with
"Allow now", each with "Dismiss". An answer goes into the inbox and, as a
prompt, to the session at once -- the same hand-over the agent service
makes for the terminal and the phone (attention_feed.continuation).
"""

from __future__ import annotations

import html
import time
from typing import Callable

#: The kinds shown: what blocks a session's work.
KINDS = ("question_pending", "confirm_pending")

#: The answer a later approval gives. The agent runs the command again,
#: and the tab asks once more, now with the person there.
ALLOW_TEXT = "Allowed. Run it again now; approve it when asked."


def pending_for(session_id: str, *, now: float | None = None) -> list[dict]:
    """The parked requests of *session_id*, oldest first. Never raises."""
    if not session_id:
        return []
    try:
        from delfin.agent import attention
        from delfin.agent.service.attention_feed import parked
        events = attention.list_pending() or []
    except Exception:
        return []
    now = time.time() if now is None else now
    return [e for e in events
            if str(e.get("session_id") or "") == session_id
            and e.get("kind") in KINDS and parked(e, now)]


def answer(item: dict, text: str, send: Callable[[str], object]) -> dict:
    """Answer *item* and hand the answer to the session (*send*: the tab's
    own send, as if typed). Never raises."""
    try:
        from delfin.agent import attention
        from delfin.agent.service.attention_feed import continuation
        done = attention.answer_item(str(item.get("id") or ""), text)
    except Exception as exc:
        return {"ok": False, "error": str(exc)}
    if done.get("ok"):
        try:
            send(continuation(str(item.get("kind") or ""), str(item.get("title") or ""), text))
        except Exception:
            pass                 # answered all the same: the next prompt hands it over
    return done


def dismiss(item: dict) -> dict:
    """Clear *item* without an answer; it never reaches the model."""
    try:
        from delfin.agent import attention
        return attention.dismiss_item(str(item.get("id") or ""))
    except Exception as exc:
        return {"ok": False, "error": str(exc)}


def describe(item: dict) -> str:
    """One line of HTML: what is open."""
    kind = item.get("kind")
    detail = str(item.get("detail") or item.get("title") or "")
    if kind == "question_pending":
        head = "Open question -- not answered in time, the agent did not decide it"
    else:
        head = "Approval not given in time -- the agent did not run it"
    return (f"<b>&#8987; {html.escape(head)}</b><br>"
            f"<span style='white-space:pre-wrap'>{html.escape(detail[:600])}</span>")


def build(get_session_id: Callable[[], str], send: Callable[[str], object]):
    """(widget, refresh): the panel, hidden while nothing is open, and the
    call that redraws it from the inbox."""
    import ipywidgets as widgets

    box = widgets.VBox(layout=widgets.Layout(display="none", margin="4px 0"))
    box.add_class("delfin-agent-request")
    box.add_class("delfin-parked-requests")
    shown: dict[str, object] = {"ids": None}

    def refresh() -> None:
        items = pending_for(str(get_session_id() or ""))
        ids = tuple(str(i.get("id") or "") for i in items)
        if ids == shown["ids"]:
            return
        shown["ids"] = ids
        rows = [_row(item) for item in items]
        box.children = tuple(rows)
        box.layout.display = "" if rows else "none"

    def _done(result: dict, note) -> None:
        if result.get("ok"):
            shown["ids"] = None
            refresh()
        else:
            note.value = html.escape(str(result.get("error") or "not done"))

    def _row(item: dict):
        text = widgets.HTML(describe(item))
        note = widgets.HTML("")
        buttons = []
        if item.get("kind") == "question_pending":
            for option in item.get("options") or []:
                b = widgets.Button(description=str(option)[:60], tooltip=str(option))
                b.on_click(lambda _b, o=str(option): _done(answer(item, o, send), note))
                buttons.append(b)
            free = widgets.Text(placeholder="or type an answer")
            go = widgets.Button(description="Answer", button_style="primary")
            go.on_click(lambda _b: free.value.strip() and _done(answer(item, free.value.strip(), send), note))
            buttons += [free, go]
        else:
            allow = widgets.Button(description="Allow now", button_style="primary",
                                   tooltip="The agent runs it again and asks once more, with you here.")
            allow.on_click(lambda _b: _done(answer(item, ALLOW_TEXT, send), note))
            buttons.append(allow)
        drop = widgets.Button(description="Dismiss", tooltip="Clear it; the agent is not told.")
        drop.on_click(lambda _b: _done(dismiss(item), note))
        buttons.append(drop)
        return widgets.VBox([text, widgets.HBox(buttons, layout=widgets.Layout(flex_flow="row wrap", gap="6px")),
                             note])

    return box, refresh
