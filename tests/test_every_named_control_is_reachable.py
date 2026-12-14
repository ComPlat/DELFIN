"""Every control the agent may name is reachable, and no tab does work nobody sees.

Two defects from the same audit item, both about a tab doing something it does
not need to:

**A built control that no layout holds.** ``calc_recalc_btn`` was created, given
a click handler, enabled when an ``.inp`` was selected and disabled again on
reset -- and it was in no container. ``/ui`` could name it (the registry
resolves it), no reader could press it, and it was the only door into recalc
mode: ``calc_on_recalc_click`` sets ``state['recalc_active']``, which is what
makes ``calc_update_view`` reveal the Time-limit and Submit-Recalc toolbar.
Placing it in the content toolbar is what makes that toolbar reachable at all.

**Work done at build that nothing needs.** The ORCA Builder rendered its INP
preview eagerly at the end of its own build. Nothing consumes that text before
a reader looks at it: SUBMIT, CHECK INP, the MLIP half and the template apply
each treat an empty preview as "generate from the fields". The preview is now
rendered by the dashboard's tab-change handler the first time the Builder is
shown.

What is pinned here:

  calc_recalc_btn is inside a container that is on the page -> red on main
    (it is in no container: nothing reachable from the tab widget holds it),
    green on the branch.
  the ORCA Builder's preview is empty right after its build -> red on main
    (89 characters, rendered at build), green on the branch.
  selecting the Builder renders it -> green on the branch; the control case
    is that a second call leaves the text alone.
    selecting a DIFFERENT tab does not render it -> green on both, and it is
      what makes the lazy claim a claim: a render that fired on any tab change
      would pass a test that only ever selected the Builder.
    the Builder is the tab the dashboard OPENS on (a saved order that puts it
      first) and has its preview -> red with a build-time `tell` that waited
      for a selection change, green with `tell_at_build`.
"""

import pytest

from delfin.dashboard import tab_calculations_browser, tab_orca_builder
from delfin.dashboard.context import DashboardContext


def walk(widget, seen=None, depth=0):
    if seen is None:
        seen = set()
    if id(widget) in seen or depth > 60:
        return
    seen.add(id(widget))
    yield widget
    for child in getattr(widget, 'children', ()) or ():
        yield from walk(child, seen, depth + 1)


@pytest.fixture()
def ctx(tmp_path):
    pytest.importorskip('ipywidgets')
    context = DashboardContext(
        calc_dir=tmp_path / 'calc', archive_dir=tmp_path / 'archive',
        office_dir=tmp_path / 'office')
    context.run_js = lambda _script: None
    return context


def test_the_recalc_button_is_on_the_page(ctx):
    """A control in no layout is a control nobody can press.

    ``calc_recalc_btn`` was built, wired and enabled, but was in no container,
    so the tab carried a button for a door it never showed. It opens RECALC
    MODE, which is what reveals the Time-limit / Submit-Recalc toolbar, so
    without it that whole half of the tab was unreachable.
    """
    tab, refs = tab_calculations_browser.create_tab(ctx)
    button = refs['calc_recalc_btn']

    on_the_page = {id(w) for w in walk(tab)}
    assert id(button) in on_the_page, (
        'calc_recalc_btn is built and wired but sits in no layout, so neither '
        'a reader nor /ui can reach it')


def test_the_recalc_button_survives_a_selection_change(ctx):
    """The door into recalc mode must not be hidden by leaving it.

    ``calc_reset_recalc_state`` runs on every selection change and used to hide
    the content toolbar -- the toolbar this button lives in. That made the
    toolbar the button OPENS the toolbar the button DISAPPEARS with: pick a
    file, press Recalc, pick another, and the way into recalc mode was gone for
    good, because nothing else shows the content toolbar again.

    So the claim is narrow and does not depend on what a click needs from the
    selection state: whatever the reset does, it leaves the content toolbar up.
    """
    pytest.importorskip('delfin.dashboard.tab_calculations_browser')
    folder = ctx.calc_dir / 'run_a'
    folder.mkdir(parents=True, exist_ok=True)
    (folder / 'job.inp').write_text('! PBE0 def2-SVP\n* xyz 0 1\nH 0 0 0\n*\n')

    _tab, refs = tab_calculations_browser.create_tab(ctx)
    toolbar = refs['calc_content_toolbar']
    reset = refs.get('reset_recalc_state')
    assert callable(reset), (
        'the tab does not publish its recalc reset, so this test would measure '
        'nothing -- republish it rather than deleting the test')

    toolbar.layout.display = 'flex'
    reset()
    assert toolbar.layout.display != 'none', (
        'the recalc reset hid the content toolbar, which holds the button '
        'that opens recalc mode')


def test_the_orca_preview_is_not_rendered_at_build(ctx):
    """No build-time string nobody was going to look at."""
    _tab, refs = tab_orca_builder.create_tab(ctx)
    assert refs['orca_preview'].value == '', (
        'the Builder rendered its INP preview during its own build; the '
        'reader has not opened it yet')


def test_showing_the_builder_renders_the_preview_once(ctx):
    """The deferred render: it fires on first show, then takes itself away."""
    _tab, refs = tab_orca_builder.create_tab(ctx)
    preview = refs['orca_preview']
    render = refs['render_preview_when_shown']

    assert render() is True, 'the first show did not render'
    first = preview.value
    assert first.startswith('!'), first

    assert render() is False, 'a second show rendered again'
    assert preview.value == first


def test_the_tab_the_dashboard_opens_on_is_told_it_is_shown(ctx):
    """The first tab never "becomes" selected, so the observer cannot reach it.

    A ``Tab`` starts on index 0 and the first build names no tab to keep, so
    a first-show callable that only rode the ``selected_index`` observer was
    never called for the tab the dashboard opened on. Measured with the saved
    order putting the ORCA Builder first: the dashboard opened on it with a
    zero-character preview that no field change ever filled.
    """
    from delfin.dashboard import first_show

    # The Builder publishes its renderer the way create_tab does, against a
    # refs dict on the context, and reports whether it ran.
    calls = []

    class _Refs(dict):
        pass

    class _Preview:
        value = ''

    refs = _Refs()
    refs['orca_preview'] = _Preview()

    def render():
        calls.append(1)
        refs['orca_preview'].value = '! rendered'
        return True

    refs['render_preview_when_shown'] = render
    ctx.orca_builder_refs = refs

    rendered = first_show.tell_at_build(ctx, ['ORCA Builder', 'Submit Job'])
    assert rendered == ['render_preview_when_shown'], (
        'the tab the bar opens on was not told it is shown: its first-show '
        'work would wait for a selection change that already happened')
    assert refs['orca_preview'].value == '! rendered'

    # Control: a bar that opens on some other tab leaves the Builder alone --
    # otherwise this would pass by rendering on every build.
    calls.clear()
    refs['orca_preview'].value = ''
    refs['render_preview_when_shown'] = render
    assert first_show.tell_at_build(ctx, ['Submit Job', 'ORCA Builder']) == []
    assert calls == []
