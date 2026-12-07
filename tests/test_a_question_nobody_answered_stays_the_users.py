"""A question the agent asked and nobody answered in time stays the user's.

2026-11-30, a dashboard session: the user wrote "if you are not sure, ask".
The agent asked how to treat sheets with two names on them; nobody
answered within 300 s, and the tool result told it to "proceed with a
sensible default" -- it merged them on its own recommendation. The parked
question was then nowhere to be seen: the agent service leaves out the
entries of the sessions it runs (their rows say what they ask), and once a
question has expired the session's rows say nothing. Only the ``/attention``
command still had it.

Now:
* the timed-out tool result says the decision stays the user's -- no option
  picked, nothing done that depends on it, the question named as open;
* a parked question (and a confirmation past its window) of a session the
  service runs is listed with what needs the user, in every window;
* answered from any window, the answer goes to that session at once, as a
  prompt -- it does not wait for somebody to type the next one;
* the agent tab keeps such a request on screen, answerable, until it is
  answered or dismissed.
"""

from __future__ import annotations

import json
import time
from pathlib import Path

import pytest

from delfin.agent import state_paths
from delfin.agent.service import attention_feed
from test_the_agent_service_lists_what_needs_you import _entry, _service_inbox, _write, service  # noqa: F401


# -- the tool result ---------------------------------------------------------------------------

def _timed_out(tmp_path, *, consult):
    from delfin.agent.api_client import KitToolPermissions, _DocToolExecutor
    perms = KitToolPermissions(workspace=tmp_path, mode="default")
    perms.consult_requested = consult
    perms.ask_user_callback = lambda payload: {"answers": [], "timed_out": True}
    with state_paths.RedirectedUserState(tmp_path):
        return json.loads(_DocToolExecutor()._execute_ask_user_question({
            "question": "How should sheets with two names be treated?",
            "options": [{"label": "(Recommended) merge by surname"},
                        {"label": "keep them apart"}]}, perms))


def test_told_to_ask_the_agent_does_not_decide_a_timed_out_question(tmp_path):
    out = _timed_out(tmp_path, consult=True)
    note = out["note"].lower()
    assert out["timed_out"] is True and out["answers"] == []
    assert "do not pick an option" in note and "not even the one you recommended" in note
    assert "still open" in note and "default" not in note


def test_not_told_to_ask_it_may_take_a_safe_default_and_name_it(tmp_path):
    note = _timed_out(tmp_path, consult=False)["note"].lower()
    assert "safe, reversible default" in note and "which one you took" in note
    assert "can still change it" in note


@pytest.mark.parametrize("text, wanted", [
    ("Führe die Blätter zusammen. Wenn du nicht sicher bist, frage nach", True),
    ("wenn du unsicher bist frag nach", True),
    ("frag mich vorher", True),
    ("bitte mit Rückfrage, bevor du löschst", True),
    ("entscheide das nicht selbst", True),
    ("ask me if unsure", True),
    ("check with me before merging", True),
    ("mach das ohne Rückfrage", False),
    ("frag mich nicht, mach einfach", False),
    ("lege für jeden collaborator ein Tabellenblatt an", False),
    ("die SQL-Anfrage schlägt fehl", False),
])
def test_what_counts_as_keeping_the_decision(text, wanted):
    from delfin.agent.go_ahead import wants_to_be_consulted
    assert wants_to_be_consulted(text) is wanted


# -- what the service lists -------------------------------------------------------------------

@pytest.fixture
def home(tmp_path):
    with state_paths.RedirectedUserState(tmp_path):
        yield tmp_path / ".delfin"


def _inbox():
    from delfin.agent import attention
    return attention._inbox_path()


def test_a_parked_request_of_a_session_run_here_is_listed(home):
    _write(_inbox(), [
        _entry("question_pending", "Question waiting: two names?", session_id="ours", age=400),
        _entry("confirm_pending", "Confirmation required: bash", session_id="ours", age=400),
        _entry("confirm_pending", "Confirmation required: read_file", session_id="ours", age=20),
        _entry("budget_warning", "Run budget nearly spent", session_id="ours", age=30),
    ])
    items = attention_feed.snapshot(frozenset({"ours"}))
    # The expired question and the confirmation past its window: nobody
    # asks them any more. The live confirmation and the notice: its rows.
    assert sorted(i["text"] for i in items) == ["confirm: bash", "question: two names?"]


def test_an_answer_names_the_session_it_belongs_to(home):
    q = _entry("question_pending", "Question waiting: two names?", session_id="ours")
    _write(_inbox(), [q])
    done = attention_feed.answer(q["id"], "keep them apart")
    assert done["ok"] is True
    assert (done["sessionId"], done["kind"]) == ("ours", "question_pending")
    prompt = attention_feed.continuation(done["kind"], done["title"], "keep them apart")
    assert prompt.startswith("keep them apart")
    assert "open question: two names?" in prompt and "Continue" in prompt


# -- the agent tab's panel --------------------------------------------------------------------

def test_the_tab_shows_its_own_parked_requests_and_answers_them(home):
    from delfin.dashboard import parked_requests
    mine = _entry("question_pending", "Question waiting: two names?", session_id="s1",
                  options=["merge", "apart"])
    live = _entry("confirm_pending", "Confirmation required: bash", session_id="s1", age=10)
    other = _entry("question_pending", "Question waiting: elsewhere?", session_id="s2")
    _write(_inbox(), [mine, live, other])
    assert [e["id"] for e in parked_requests.pending_for("s1")] == [mine["id"]]
    assert parked_requests.pending_for("") == []
    sent = []
    assert parked_requests.answer(mine, "apart", sent.append)["ok"] is True
    assert len(sent) == 1 and sent[0].startswith("apart")
    assert parked_requests.pending_for("s1") == []
    # Dismissed: gone, and nothing is sent.
    assert parked_requests.dismiss(other)["ok"] is True
    assert parked_requests.pending_for("s2") == []


def test_the_panel_draws_the_options_and_hides_when_nothing_is_open(home):
    from delfin.dashboard import parked_requests
    q = _entry("question_pending", "Question waiting: two names?", session_id="s1",
               detail="How should sheets with two names be treated?", options=["merge", "apart"])
    _write(_inbox(), [q])
    sent = []
    box, refresh = parked_requests.build(lambda: "s1", sent.append)
    refresh()
    assert box.layout.display == ""
    row = box.children[0]
    labels = [w.description for w in row.children[1].children if hasattr(w, "description")]
    assert labels[:2] == ["merge", "apart"] and "Dismiss" in labels
    row.children[1].children[1].click()                       # "apart"
    assert sent and sent[0].startswith("apart")
    assert box.layout.display == "none" and box.children == ()


# -- the service, for real --------------------------------------------------------------------

def test_an_answer_from_any_window_goes_on_in_the_session_at_once(service):  # noqa: F811
    c = service.client()
    sid = c.request("session.create", {"cwd": str(service.workspace()), "fake": True,
                                       "fakeDelay": 0.003}, timeout=60)["sessionId"]
    q = _entry("question_pending", "Question waiting: two names?", session_id=sid,
               detail="How should sheets with two names be treated?", options=["merge", "apart"])
    _write(_service_inbox(service), [q])
    got, _ = c.wait_for(lambda e: e.get("type") == "attention.updated"
                        and [i["id"] for i in e["items"]] == [q["id"]], timeout=15)
    assert got["items"][0]["sessionId"] == sid
    start = len(c.events)
    assert c.request("attention.answer", {"id": q["id"], "text": "keep them apart"})["ok"] is True
    said, _ = c.wait_for(lambda e: e.get("session") == sid and e.get("type") == "user.message",
                         after=start, timeout=30)
    assert said["text"].startswith("keep them apart")
    assert "open question: two names?" in said["text"]
    got, _ = c.wait_for(lambda e: e.get("type") == "attention.updated" and e["items"] == [],
                        after=start, timeout=15)
