"""The Settings tab's security-posture panel is its own module, reached
through the old path -- and a patch on the old path still bites.

``tab_settings.py`` was 5,569 lines on the base with one ~5,470-line
``create_tab()``. This extracts one contiguous section that an AST
call-graph scan of the file measured as fully cohesive and pin-clean: the
Security-posture panel (the "Check this host" button and its report). An
AST free-name scan of its source span found NO free names from the
enclosing closure's frame at all -- it reads only ``widgets``, ``html``
and a lazy ``delfin.agent.security_posture`` import -- so it moves behind
an interface of zero arguments, the pattern ``claude_access`` and
``eln_access`` already use in this same tab.

Why these assertions and not "the names exist": the moved section is reached
by ``create_tab`` calling ``posture_panel.build()`` through the name
``tab_settings.posture_panel``, which is a module global looked up at CALL
time. A test that swaps that name on the OLD path (``tab_settings``) must
see the stub inside the built tab -- that is what proves the wiring goes
through the seam, not that a copy exists somewhere. With the section inlined
in ``create_tab`` (the base), this test cannot even import the new module:
red on ``origin/main``, which is the point -- the base has no module to pin.
"""

from __future__ import annotations


def _build_tab(tmp_path):
    import ipywidgets  # noqa: F401
    from pathlib import Path

    from delfin.dashboard import tab_settings
    from delfin.dashboard.context import DashboardContext

    for name in ("calc", "archive", "office", "ws"):
        (tmp_path / name).mkdir(exist_ok=True)
    ctx = DashboardContext(
        calc_dir=Path(tmp_path / "calc"),
        archive_dir=Path(tmp_path / "archive"),
        office_dir=Path(tmp_path / "office"),
        agent_dir=Path(tmp_path / "ws"),
    )
    ctx.run_js = lambda *a, **k: None
    ctx.agent_workspace = str(tmp_path / "ws")
    tab, _refs = tab_settings.create_tab(ctx)
    return tab


def _walk(w):
    yield w
    for child in getattr(w, "children", ()) or ():
        yield from _walk(child)


def _texts(root):
    import ipywidgets as widgets

    return [w.value for w in _walk(root) if isinstance(w, widgets.HTML)]


def test_the_section_is_its_own_module():
    """Red on origin/main: there is no delfin.dashboard.posture_panel there."""
    from delfin.dashboard import posture_panel

    assert callable(posture_panel.build)


def test_the_tab_still_shows_the_real_panel(tmp_path):
    """Behaviour unchanged: the built tab holds the panel's heading and its
    report (the same strings test_the_security_posture_is_visible_where_a_
    person_looks.py presses), with nothing patched."""
    tab = _build_tab(tmp_path)
    texts = _texts(tab)
    assert any("Security posture on this host" in t for t in texts), (
        "the DELFIN Agent section lost its posture panel")
    # The probe either reports or says it could not -- never stays blank,
    # on any host. (Binding the test to the probe succeeding would make it
    # machine-dependent; the refusal path is the panel's own behaviour too.)
    assert any("delfin-agent security posture" in t
               or "Security posture unavailable" in t for t in texts), (
        "the panel must render its report or its failure line at build time")


def test_a_patch_on_the_old_path_still_bites(tmp_path, monkeypatch):
    """The control: the tab must reach the section THROUGH
    ``tab_settings.posture_panel``, so replacing that one name on the old
    module changes the built tab. An input that would make this fail: a
    ``create_tab`` that imported ``build`` into its own globals or inlined
    the panel -- then this patch lands on a name nothing reads and the real
    heading is still in the tab. That is exactly the defect
    'an import is not a caller' names."""
    import ipywidgets as widgets

    from delfin.dashboard import tab_settings

    class Stub:
        @staticmethod
        def build():
            return widgets.HTML(value="POSTURE-PANEL-STUB-4711")

    monkeypatch.setattr(tab_settings, "posture_panel", Stub)
    tab = _build_tab(tmp_path)
    texts = _texts(tab)
    assert any("POSTURE-PANEL-STUB-4711" in t for t in texts), (
        "create_tab does not reach the posture section through "
        "tab_settings.posture_panel")
    assert not any("Security posture on this host" in t for t in texts), (
        "the real panel still rendered, so the patch did not bite")


def test_the_panel_paints_the_markup_a_page_is_given():
    """The moved builder produces the markup, not just the widgets.

    The check above pins the WIRING (a patch on the old path bites). This one
    pins what the built panel hands the browser: ``widgets.HTML.value`` is the
    string voila sends over the websocket and the page inserts into its DOM, so
    a panel whose value is empty or is one unreadable blob would show a blank
    box to a person while every wiring assertion still passed.

    What is NOT claimed here: no browser-level run was made for this move, and
    none is asserted. This change moves code and does not alter the markup, so
    a page screenshot has no before/after to show; the assertion below stops at
    the string the page is given, which is the part a refactor could break.

    Driven on ``posture_panel.build()`` directly, because the claim is about
    the moved section itself; the tab-level drive is the test above.

    An input that would make this fail: a ``build()`` that returns the widgets
    without calling ``_render_posture()`` once (the report pane stays empty),
    or one that emits the rows outside a table (no ``<tr>`` per layer).

    The layer NAMES are asserted as a set, not their state: which layers hold
    is this host's, and asserting a colour would bind the test to the machine.
    """
    import ipywidgets as widgets

    from delfin.dashboard import posture_panel

    box = posture_panel.build()
    panes = [w for w in _walk(box) if isinstance(w, widgets.HTML)]
    assert len(panes) >= 2, (
        "the panel must paint a heading and a report pane; got "
        f"{len(panes)} HTML pane(s)")
    heading, report = panes[0].value, panes[-1].value

    assert "Security posture on this host" in heading, (
        "the panel's heading is not in the markup a page receives: "
        + heading[:200])
    # The tag the browser renders, not a word in a comment: a table whose rows
    # were emitted as plain text would paint as one unreadable line.
    assert "<table" in report and report.count("<tr>") >= 6, (
        "the report is not a table of layer rows: " + report[:300])
    for layer in ("filesystem cage", "command network", "MCP process isolation",
                  "credential isolation", "approval enforcement", "audit log"):
        assert layer in report, (
            f"the {layer!r} layer is missing from the painted table: "
            + report[:400])
    # Every row carries its verdict in a colour span; six rows, six spans.
    assert report.count("font-weight:600") >= 6, (
        "the layer rows carry no painted verdict: " + report[:300])

    # And it repaints when the button a person presses is pressed: the value a
    # page receives after the click must still be the real report, not a blank
    # or an error line.
    button = [w for w in _walk(box) if isinstance(w, widgets.Button)][0]
    assert button.description == "Check this host"
    panes[-1].value = "<i>sentinel</i>"
    button.click()
    assert panes[-1].value != "<i>sentinel</i>", (
        "pressing 'Check this host' did not repaint the report")
    assert "Traceback" not in panes[-1].value, panes[-1].value[:400]


def test_an_accepted_missing_layer_is_named_in_the_report(monkeypatch):
    """A gap the person's settings accept is drawn as accepted, and named.

    The panel's verdict has two halves: what refuses an unattended run, and --
    when the settings carry exceptions -- which missing layers the person has
    already accepted. The second half is a separate conditional, so dropping it
    leaves a report that reads "no layer refuses" while a layer is in fact
    missing and only excused by a setting. Nothing else in the panel would say
    so, and the refusal the product decides with is unchanged.

    An input that would make this fail: settings that accept a missing layer,
    with the accepted-exceptions line no longer drawn.
    """
    import ipywidgets as widgets

    from delfin.agent import security_posture as sp
    from delfin.dashboard import posture_panel

    # A host state the module itself can describe, so the rows stay real: the
    # fixture only decides which layer is absent and which exception is set.
    layers = [
        sp.Layer(key="credential_isolation", label="credential isolation",
                 state="unavailable", detail="no cage", required=True),
    ]
    monkeypatch.setattr(sp, "posture", lambda *a, **k: layers, raising=True)
    monkeypatch.setattr(sp, "source_of_this_process", lambda *a, **k: "",
                        raising=True)
    monkeypatch.setattr(sp, "exceptions_in_settings",
                        lambda *a, **k: ["credential_isolation"], raising=True)

    box = posture_panel.build()
    panes = [w for w in _walk(box) if isinstance(w, widgets.HTML)]
    report = panes[-1].value

    assert "credential_isolation" in report or "credential isolation" in report, (
        "the accepted layer is not named in the report\n" + report[:600])
    assert "Your settings accept" in report, (
        "the report no longer says a missing layer is EXCUSED by a setting -- a "
        "person reads a bare refusal, or a bare pass, with no sign that their "
        "own settings are what allow it\n" + report[:800])


def test_the_report_does_not_invent_an_exception_that_is_not_set(monkeypatch):
    """The control: with no exceptions set, the accepted half is not drawn."""
    import ipywidgets as widgets

    from delfin.agent import security_posture as sp
    from delfin.dashboard import posture_panel

    monkeypatch.setattr(sp, "posture", lambda *a, **k: [], raising=True)
    monkeypatch.setattr(sp, "source_of_this_process", lambda *a, **k: "",
                        raising=True)
    monkeypatch.setattr(sp, "exceptions_in_settings", lambda *a, **k: [],
                        raising=True)

    box = posture_panel.build()
    panes = [w for w in _walk(box) if isinstance(w, widgets.HTML)]
    report = panes[-1].value

    assert "Your settings accept" not in report, (
        "the report claims a setting accepts something no setting accepts\n"
        + report[:800])
