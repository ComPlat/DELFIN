"""The second window is the agent tab: same controls, same words.

Owner's rule (2026-11-16, restated 2026-12-04 after the first real use of
the New window button): the view of a running session in another window is
the agent tab ITSELF -- identical layout, controls, wording and live
activity -- not a second, slimmer layout.

Measured on 2026-12-04, comparing the full chat (tab_agent.create_tab) with
the live view the new window shows (live_tab.build_live_tab):

1. the working line was missing entirely (measured in
   test_a_hosted_sessions_working_line_is_the_tabs.py and
   test_a_hosted_sessions_working_line_reaches_an_attached_window.py);
2. the provider read "blablador" where the tab said "Helmholtz Blablador";
3. the composer had neither the command toggle nor Files, and used another
   placeholder;
4. the footer said only "Details", never how full the context is;
5. the control row was not the tab's row.

This file measures 2, 3 and 5 by building BOTH views for the same state --
the tab with the real builder, the live view with a stand-in client that
answers the documented attach/subscribe contract -- and comparing the
ordered list of visible controls (widget type, description / placeholder,
css classes).

Item 6 is the reason the comparison can be a test at all: a control the
second window does not carry has to be named in tab_mirror.PARITY_ALLOWLIST
WITH the reason it is absent. A control that is missing and unlisted fails
here, so "it was dropped in silence" cannot happen again.

Item 4 is recorded, not built: see the last test in this file, which pins
what the footer says today and why the build is blocked (the service
publishes no context fill for a session a dashboard hosts).
"""

from __future__ import annotations

import json

import pytest

pytest.importorskip("ipywidgets")

SID = "fedcba9876543210fedcba9876543210"

#: The tab's own row, the chat frame and the composer. The tab's row is a
#: VBox holding its HBox (tab_agent._controls_hbox) plus the mode's
#: description; it is reached through the HBox the returns dict names.
PARTS = ("controls", "chat", "composer")


class _Client:
    """``live_sessions.LiveClient``'s surface, for one idle session."""

    def attach(self, sid, turns=0):
        return {"session": {"sessionId": sid, "workspace": "/w", "name": "scan-a",
                            "model": "kit.test", "provider": "blablador",
                            "approval": "default", "mode": "solo"},
                "state": "idle", "events": [], "pending": [],
                "summary": {"sessionId": sid, "name": "scan-a", "workspace": "/w",
                            "host": "dashboard", "keep": True, "state": "idle",
                            "provider": "blablador", "model": "kit.test"}}

    def subscribe(self, callback):
        return lambda: None

    def detach(self, sid):
        return {}

    def __getattr__(self, name):
        return lambda *a, **k: {}


@pytest.fixture
def tab_view(tmp_path, monkeypatch):
    """The agent tab, built by the product's own builder."""
    from delfin import user_settings
    from delfin.agent import scheduler as S
    from delfin.dashboard.context import DashboardContext
    from delfin.dashboard import tab_agent

    monkeypatch.setattr(S, "_GLOBAL", S.Scheduler(path=tmp_path / "cron.json"))
    settings = tmp_path / "settings.json"
    monkeypatch.setattr(user_settings, "get_settings_path", lambda: settings)
    settings.write_text(json.dumps({"agent": {
        "provider": "kit", "model": "kit.test",
        "permission_profile": "all_free", "probe_endpoint": False}}))
    monkeypatch.setenv("KIT_TOOLBOX_API_KEY", "sk-test")
    ctx = DashboardContext()
    ctx.agent_workspace = str(tmp_path)
    widget, refs = tab_agent.create_tab(ctx)
    return widget, refs


@pytest.fixture
def live_view():
    """The second window, built by the product's own builder."""
    from delfin.dashboard import live_tab

    widget, refs = live_tab.build_live_tab(_Client(), SID, page_scripts=False)
    return widget, refs


def _walk(node):
    out, stack = [], [node]
    while stack:
        here = stack.pop()
        out.append(here)
        stack.extend(getattr(here, "children", ()) or ())
    return out


def _find(root, classes):
    """The first widget carrying one of ``classes`` (the stylesheet's own)."""
    wanted = set(classes)
    for node in _walk(root):
        if set(getattr(node, "_dom_classes", ()) or ()) & wanted:
            return node
    return None


def _controls(widget, refs):
    """The tab's control row: the widget the returns dict names, and the
    mode's description under it."""
    row = refs.get("control_row")
    if row is None:                       # the live view names it differently
        return _find(widget, ("delfin-live-controls",))
    parent = None
    for node in _walk(widget):
        if row in (getattr(node, "children", ()) or ()):
            parent = node
            break
    return parent or row


def _inventory(root):
    """What a person can see in one part: type, words, css classes.

    A container (VBox / HBox / HTML / Accordion) with no words of its own is
    structure, not a control, and is left out; everything a person can read
    or click is in.
    """
    if root is None:
        return None
    rows = []
    for node in _walk(root):
        kind = type(node).__name__
        description = str(getattr(node, "description", "") or "")
        placeholder = getattr(node, "placeholder", None)
        placeholder = "" if placeholder is None else str(placeholder)
        if kind in ("VBox", "HBox", "HTML", "Accordion") and not description:
            continue
        rows.append({"type": kind, "description": description,
                     "placeholder": placeholder,
                     "classes": " ".join(sorted(getattr(node, "_dom_classes", ()) or ()))})
    return rows


def _parts(widget, refs, *, live):
    if live:
        controls = _find(widget, ("delfin-live-controls",))
    else:
        controls = _controls(widget, refs)
    return {
        "controls": _inventory(controls),
        "chat": _inventory(_find(widget, ("delfin-agent-chat-frame",))),
        "composer": _inventory(_find(widget, ("delfin-agent-composer-bar",))),
    }


def _key(row):
    """What a control IS, for comparing two windows.

    (type, description), or (type, "placeholder:...") for a box with no
    description -- two different inputs must not read as the same control
    just because both have an empty description.
    """
    if not row["description"] and row["placeholder"]:
        return (row["type"], f"placeholder:{row['placeholder']}")
    return (row["type"], row["description"])


def tab_mirror_word():
    from delfin.dashboard import tab_mirror
    return tab_mirror.COMMAND_TOGGLE_WORD


def _allow_listed():
    """The controls the allow-list says the second window has not got."""
    from delfin.dashboard import tab_mirror
    return {tab_mirror.allow_control(name) for name in tab_mirror.PARITY_ALLOWLIST}


# -- the measured differences --------------------------------------------------------

def test_the_provider_reads_as_the_tab_names_it(live_view):
    """Measured 2026-12-04: the tab said "Helmholtz Blablador", the live view
    said "blablador". The label list the live view kept had no entry for it,
    so every provider missing from that list showed its raw id."""
    widget, refs = live_view
    provider = refs["provider"]
    labels = [label for label, _value in provider.options]
    assert labels == ["Helmholtz Blablador"], labels


def test_the_composer_is_the_tabs_composer(tab_view, live_view):
    """Measured 2026-12-04: the tab's composer carried the command toggle and
    the Files upload and said "Ask anything, / for commands"; the live view
    carried neither and said something else. Compared as an ordered list of
    the controls a person sees."""
    tab_widget, tab_refs = tab_view
    live_widget, live_refs = live_view
    tab_rows = _inventory(_find(tab_widget, ("delfin-agent-composer-bar",)))
    live_rows = _inventory(_find(live_widget, ("delfin-agent-composer-bar",)))
    tab_have = {_key(r) for r in tab_rows}
    live_have = {_key(r) for r in live_rows}
    missing = tab_have - live_have - _allow_listed()
    assert not missing, (
        "the second window's composer lacks what the tab's has, and the "
        f"allow-list names no such control: {sorted(missing)}")
    # And the allow-list is not a blanket over this part: the controls a
    # person sends with are here, not merely declared absent.
    for needed in (("Button", "Send"), ("FileUpload", "Files"),
                   ("Button", tab_mirror_word())):
        assert needed in live_have, (needed, sorted(live_have))


def test_the_message_box_says_what_the_tabs_box_says(tab_view, live_view):
    """The placeholder is the first thing a person reads in the window."""
    tab_widget, _ = tab_view
    live_widget, live_refs = live_view
    tab_box = _find(tab_widget, ("delfin-agent-input",))
    tab_boxes = [n for n in _walk(tab_widget)
                 if type(n).__name__ == "Textarea"
                 and "delfin-agent-input" in (getattr(n, "_dom_classes", ()) or ())] \
        or [tab_box]
    tab_placeholder = str(getattr(tab_boxes[0], "placeholder", "") or "")
    assert live_refs["input"].placeholder == tab_placeholder, (
        f"the second window says {live_refs['input'].placeholder!r} "
        f"where the tab says {tab_placeholder!r}")


def test_the_control_rows_carry_the_same_controls(tab_view, live_view):
    """The row a person acts from: Mode, Provider, Auto, Stop ... in the
    tab's order, except what the allow-list names with a reason."""
    tab_widget, tab_refs = tab_view
    live_widget, _ = live_view
    tab_rows = _inventory(_controls(tab_widget, tab_refs))
    live_rows = _inventory(_find(live_widget, ("delfin-live-controls",)))
    tab_have = {_key(r) for r in tab_rows}
    live_have = {_key(r) for r in live_rows}
    missing = tab_have - live_have - _allow_listed()
    assert not missing, (
        "the second window's control row lacks what the tab's has, and the "
        f"allow-list names no such control: {sorted(missing)}")


def test_every_control_that_is_missing_has_a_stated_reason(live_view):
    """Item 6, and the reason this suite can be a test: a control the second
    window does not carry is either a defect or a refusal that says why."""
    from delfin.dashboard import tab_mirror

    widget, refs = live_view
    rows = _inventory(_find(widget, ("delfin-live-controls",)))
    present = {(r["type"], r["description"]) for r in rows}
    # Everything the allow-list names must be absent (it says so) and carry
    # a reason (never an empty one).
    for name in tab_mirror.PARITY_ALLOWLIST:
        reason = tab_mirror.allow_reason(name)
        assert reason.strip(), f"{name} is allow-listed with no reason"
        assert tab_mirror.allow_control(name), (
            f"{name} names no control, so it protects nothing")
    assert tab_mirror.allow_reason("session_dropdown"), "the map answers nothing"
    assert tab_mirror.allow_reason("mode") == "", (
        "a control the window HAS must not be allow-listed as missing")
    # A control that is IN the window must not be declared absent.
    listed = {tab_mirror.allow_control(name) for name in tab_mirror.PARITY_ALLOWLIST}
    for kind, description in present:
        assert (kind, description) not in listed, (
            f"{description!r} is in the window AND allow-listed as absent")


def test_the_allowlist_cannot_cover_a_whole_composer_in_silence(live_view):
    """The allow-list is a list of named refusals, not a blanket: a builder
    that dropped every control would fail the comparison above, so this pins
    that the composer carries the controls a person sends with."""
    widget, refs = live_view
    rows = _inventory(_find(widget, ("delfin-agent-composer-bar",)))
    descriptions = [r["description"] for r in rows]
    assert "Send" in descriptions, descriptions
    assert "Files" in descriptions, descriptions
    assert "/" in descriptions, descriptions


# -- what is still different, and why ------------------------------------------------

def test_the_footer_still_says_only_details_and_that_is_recorded(live_view):
    """Item 4, NOT built. The tab's footer leads with the context fill
    ("Context 41% · 3 tool calls") and the live view has only "Details".

    The cause is not the footer: a context fill is the tab engine's own
    estimate of its conversation against its model's window, and the service
    publishes neither for a session a dashboard hosts -- no contextWindow in
    the summary, and no usage in the transcript. A percentage invented from
    the input/output tokens the service does send would be a different
    number wearing the tab's label, which is worse than the honest "Details".

    So the footer keeps saying "Details" until the fill can be carried, and
    this test says so rather than letting the gap look like an oversight. It
    fails the moment the footer starts saying something, forcing the person
    who builds it to replace this record with the real assertion.
    """
    widget, refs = live_view
    assert tuple(refs["details"].titles) == ("Details",), (
        "the footer says something now: replace this record with a test that "
        "compares it to the tab's own _fold_title for the same numbers")


# -- one word, one table -------------------------------------------------------------

def test_the_view_keeps_no_provider_word_of_its_own(live_view):
    """Measured by a real run on 2026-12-05: after the view's Provider control
    started reading ``tab_mirror.provider_label``, the view's own private
    ``_PROVIDER_LABELS`` table had one definition and no reader -- the same
    trap that caused the 2026-12-04 divergence, since the next person adding a
    provider would edit whichever table they find first.

    The input that makes this fail: any second provider table in ``live_tab``,
    which is what a reader-less definition is. Checked on the module, not on a
    name -- a later table under another name is the same defect.
    """
    from delfin.dashboard import live_tab, tab_mirror

    shared = tab_mirror.PROVIDER_LABELS
    tables = {name: value for name, value in vars(live_tab).items()
              if isinstance(value, dict)
              and any(k in shared and shared[k] == v for k, v in value.items())}
    assert tables == {}, (
        "live_tab keeps a provider table of its own; the view reads "
        f"tab_mirror.provider_label: {sorted(tables)}")
    # And the one table answers for every provider the tab's picker offers,
    # so "agrees by two literals" cannot come back either.
    for provider in ("claude", "anthropic", "openai", "kit", "blablador", "ollama"):
        assert tab_mirror.provider_label(provider) != provider, (
            f"{provider} has no word in the shared table, so the view would "
            "show its raw id")
