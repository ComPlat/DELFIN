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
