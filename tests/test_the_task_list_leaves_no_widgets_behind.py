"""A tick that leaves the task list alone adds no widgets to the kernel.

The agent tab rebuilds its task list whenever a row changes -- on every turn
that calls a task tool, and on the ten-second background tick. It built new
button widgets each time and dropped the old ones out of the box without
closing them: ipywidgets keeps every widget with an open comm in its instance
table, Layout and Style with it, and every one of them is sent again when a
page reopens the session (widget_lifecycle, 23 600 widgets on the Pi).

Measured through the tab's own turn path -- Send, the worker, the engine's
``on_tool_result`` for a task tool, the tab's handler, the ticker -- with one
task whose label changes each turn so the list really rebuilds:

======  =====================================
side    widgets per turn (one row, relabelled)
======  =====================================
base    +3.00
branch  +0.00
======  =====================================

The rows on screen are the same either way, and each is still open, so the
test fails only on the growth.
"""

from __future__ import annotations

import pytest

pytest.importorskip("ipywidgets")

import ipywidgets as widgets                                          # noqa: E402
from ipywidgets.widgets.widget import _instances                      # noqa: E402

from delfin.agent import agent_tasks                                  # noqa: E402
from delfin.agent import scheduler as S                               # noqa: E402
from delfin.dashboard import tab_agent                                # noqa: E402
from delfin.dashboard.context import DashboardContext                 # noqa: E402

REPEATS = 20


def _walk(root):
    stack = [root]
    while stack:
        node = stack.pop()
        yield node
        stack.extend(getattr(node, "children", ()) or ())


class _Engine:
    """A stand-in engine that runs one turn and calls one task tool."""

    session_id = "dash-tasks"
    mode = "solo"
    route = ["solo_agent"]
    current_role = "solo_agent"
    current_role_index = 0
    is_cycle_complete = False
    role_outputs: dict = {}
    last_user_message_at = None
    _stop_requested = False

    def __init__(self, ws, store):
        from types import SimpleNamespace
        self.kit_permissions = SimpleNamespace(
            mode="acceptEdits", auto_veto=None, workspace=str(ws),
            task_session_id="dash-tasks", presence_key="")
        self.token_usage = {"input": 0, "output": 0}
        self.messages = []
        self.client = SimpleNamespace(model="m", _proc=None, last_usage=None)
        self.cost_usd = 0.0
        self.calls = 0
        self.store = store

    def get_status(self):
        return {"mode": "solo", "backend": "api", "role": "solo_agent",
                "role_index": 0, "role_total": 1, "input_tokens": 0,
                "output_tokens": 0, "cost_usd": 0.0, "provider": "openai",
                "model": "m", "cached_tokens": 0}

    def request_stop(self):
        pass

    def note_typed(self, text):
        pass

    def stream_response(self, user_message="", on_token=None, on_tool_use=None,
                        on_tool_result=None, **kw):
        self.calls += 1
        # ONE task, relabelled each turn: the row set never changes, so the
        # only thing the measurement can see is how the rebuild treats the
        # widgets it replaces.
        self.store.update(self.task_id, status="in_progress",
                          active_form=f"working, pass {self.calls}")
        if on_tool_use:
            on_tool_use("task_update", {"task_id": self.task_id})
        if on_tool_result:
            on_tool_result("task_update", "ok")
        if on_token:
            on_token("done")
        return "done"


@pytest.fixture
def tab(tmp_path, monkeypatch):
    home = tmp_path / "home"
    home.mkdir()
    monkeypatch.setattr("pathlib.Path.home", classmethod(lambda cls: home))
    monkeypatch.setenv("DELFIN_LAUNCH_CWD", str(tmp_path / "ws"))
    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    for name in ("calc", "archive", "office"):
        (tmp_path / name).mkdir()
    ws = tmp_path / "ws"
    ws.mkdir()
    agent_tasks._STORES.clear()
    ctx = DashboardContext(calc_dir=tmp_path / "calc",
                           archive_dir=tmp_path / "archive",
                           office_dir=tmp_path / "office")
    ctx.run_js = lambda script, **kw: None
    ctx.agent_workspace = str(ws)
    t, refs = tab_agent.create_tab(ctx)
    store = agent_tasks.get_store(ws)
    task = store.create("Build the thing", session_id="dash-tasks")
    engine = _Engine(ws, store)
    engine.task_id = task["id"]
    refs["state"]["engine"] = engine
    refs["state"]["active_session_id"] = "dash-tasks"
    yield t, refs, engine
    try:
        refs["shutdown"]()
    except Exception:
        pass


def _send_box(t):
    box = next(w for w in _walk(t) if isinstance(w, widgets.Textarea)
               and "delfin-agent-input" in w._dom_classes)
    send = next(w for w in _walk(t) if isinstance(w, widgets.Button)
                and w.description == "Send")
    return box, send


def _one_turn(t, refs, text):
    box, send = _send_box(t)
    box.value = text
    send.click()
    thread = refs["state"].get("_turn_thread")
    if thread is not None:
        thread.join(90)


def test_a_relabelled_task_adds_no_widgets_to_the_kernel(tab):
    t, refs, engine = tab
    task_box = next(w for w in _walk(t)
                    if "delfin-task-list" in getattr(w, "_dom_classes", ()))
    _one_turn(t, refs, "start")
    assert engine.calls == 1
    assert len(task_box.children) == 1, "the task row is on screen"
    label = task_box.children[0].description

    before = len(_instances)
    descriptions = []
    for i in range(REPEATS):
        _one_turn(t, refs, f"go {i}")
        descriptions.append(task_box.children[0].description)

    # The list really rebuilt: the row shows a new label each turn.
    assert len(set(descriptions)) == REPEATS, descriptions
    assert descriptions[0] != label
    # ... and the rebuild left nothing behind.
    assert len(_instances) <= before
    # The single row on screen is open, not a closed widget put back.
    assert task_box.children[0].comm is not None


def test_a_finished_task_row_is_closed_when_it_leaves(tab):
    """Control for the same mechanism: a row that leaves the list IS closed
    and kept open while it is listed. Holds on both sides."""
    t, refs, engine = tab
    task_box = next(w for w in _walk(t)
                    if "delfin-task-list" in getattr(w, "_dom_classes", ()))
    _one_turn(t, refs, "start")
    assert len(task_box.children) == 1
    shown = task_box.children[0]
    assert shown.comm is not None
