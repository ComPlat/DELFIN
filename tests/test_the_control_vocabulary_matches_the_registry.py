"""The agent's control catalogue and the tab's /ui registry are one vocabulary.

The agent drives the dashboard with ``/ui <widget> <property> [value]``, and it
may only name a control that exists. Two places described those controls:

* ``delfin/api.py`` carried ``_WIDGET_CATALOG``, a hand-written literal;
* the Agent tab's ``_build_full_widget_registry()`` resolves the aliases
  against the tabs' own refs dicts.

They had drifted. Measured on the 2026-12-12 tree, over a dashboard with the
Submit Job, ORCA Builder, Calculations Browser and Agent tabs built: the
literal named 28 controls, the registry drove 98, and **70 live controls were
absent from the catalogue** -- every calc-* and remote-* control, and the
ORCA Builder's own coords/copy/numbering/save/conformer buttons. The agent's
reference named controls it could not reach and could not find the ones it
could. Nothing failed: a wrong catalogue reads exactly like a right one.

What is pinned here:

  the catalogue and the registry name the same aliases -> red on main
    (28 vs 98, 70 absent) and green on the branch.
  every alias resolves to the same ref key on both sides -> red on main
    (the literal carries aliases only and omits 70 of them), green on the
    branch. ``orca-convert-btn`` is gone: the registry mapped it to
    ``orca_convert_smiles_btn``, which no tab publishes.
  the registry reads the table rather than a copy of it: a row added to the
    table alone is offered by ``/ui list`` -> red on main (the registry kept
    its own four literals), green on the branch.
  asking for the options of a control the catalogue omitted returns its
    values instead of [] -> red on main (``calc-options`` was absent, so
    ``get_widget_options('calc-options')`` answered [] while the registry
    drove it), green on the branch.
  the tab filter still splits the catalogue the way the tool documents ->
    CONTROL: green on main and on the branch.

The registry side is read through the product's own entry point: ``/ui list``
typed into the Agent tab and sent with its own Send button, which is the
command an agent issues. The catalogue side is ``delfin.api``, which is what
the ops server serves to the agent.
"""

import re

import pytest


def _walk(widget, seen=None, depth=0):
    if seen is None:
        seen = set()
    if id(widget) in seen or depth > 60:
        return
    seen.add(id(widget))
    yield widget
    for child in getattr(widget, 'children', ()) or ():
        yield from _walk(child, seen, depth + 1)


@pytest.fixture()
def dashboard(tmp_path_factory):
    """A real dashboard: the four tabs the registry reads, built headlessly.

    Function-scoped so the suite's autouse offline model-list patch is already
    in place when the Agent tab is built: a module-scoped build ran before it
    and the tab's model-list fetch met the network tripwire."""
    pytest.importorskip('ipywidgets')
    from delfin.dashboard import (
        tab_agent,
        tab_calculations_browser,
        tab_orca_builder,
        tab_submit,
    )
    from delfin.dashboard.context import DashboardContext

    tmp = tmp_path_factory.mktemp('cvo')
    ctx = DashboardContext(
        calc_dir=tmp / 'calc', archive_dir=tmp / 'archive',
        office_dir=tmp / 'office')
    ctx.run_js = lambda _script: None

    _w, refs = tab_submit.create_tab(ctx)
    ctx.submit_refs = refs
    _w, refs = tab_orca_builder.create_tab(ctx)
    ctx.orca_builder_refs = refs
    _w, refs = tab_calculations_browser.create_tab(ctx)
    ctx.calc_browser_refs = refs
    tab, refs = tab_agent.create_tab(ctx)
    return tab, refs


@pytest.fixture()
def registry(dashboard):
    """The aliases ``/ui`` will accept, read from the product's own answer.

    ``/ui list`` is the command the agent issues to learn the vocabulary, so
    this is the registry as it is reported rather than as it is built.
    """
    import ipywidgets as widgets

    tab, refs = dashboard
    state = refs['state']
    everything = list(_walk(tab))
    textarea = next(
        w for w in everything
        if isinstance(w, widgets.Textarea)
        and 'Ask anything' in (getattr(w, 'placeholder', '') or ''))
    send = [w for w in everything
            if isinstance(w, widgets.Button)
            and (w.description or '') == 'Send'][-1]

    textarea.value = '/ui list'
    send.click()

    answer = ''
    for message in state.get('chat_messages') or []:
        content = str(message.get('content') or '')
        if 'Available widgets' in content:
            answer = content
    assert answer, 'the tab did not answer /ui list'
    # An entry is a two-space-indented alias followed by its widget type in
    # parentheses. Parsed by shape rather than by "first token of the line":
    # a Textarea's own value is echoed after "=" and may contain newlines, so
    # a continuation line ("%pal ...") would otherwise read as an alias.
    names = set()
    for line in answer.splitlines():
        match = re.match(r'^  (\S+) \((\w+)\)', line)
        if match:
            names.add(match.group(1))
    assert names, 'the tab listed no widgets'
    return names


def test_the_catalogue_names_every_control_the_registry_drives(registry):
    """The drift itself: 70 of 98 live controls were missing from the book."""
    from delfin import api

    named = {entry['name'] for entry in api.list_dashboard_widgets()}
    absent = sorted(registry - named)
    assert not absent, (
        f'{len(absent)} of {len(registry)} live controls are missing from the '
        f'catalogue the agent reads: {absent[:8]}')


def test_the_catalogue_invents_no_control_the_registry_cannot_drive(tmp_path):
    """The other direction: a name the catalogue offers must be clickable.

    Checked against the alias vocabulary the registry resolves, not against a
    built dashboard: a dashboard shows a subset of its tabs, and the Remote
    Archive tab is a second build of the Calculations Browser, so a name
    missing from a four-tab page says nothing about whether it is driveable.
    What it does catch is a dead alias -- one the registry maps to a ref key no
    tab ever publishes, which ``_build_full_widget_registry`` skips silently
    (``if w is not None``), so ``/ui`` answers "Unknown widget" for a control
    the catalogue advertises. ``orca-convert-btn`` was exactly that.
    """
    from delfin import api
    from delfin.dashboard import control_vocabulary, tab_orca_builder

    named = {entry['name'] for entry in api.list_dashboard_widgets()}
    advertised_but_dead = sorted(named - set(control_vocabulary.aliases()))
    assert not advertised_but_dead, (
        f'the catalogue offers controls the registry does not map: '
        f'{advertised_but_dead}')

    # The find above only means something if the registry really skips a key it
    # cannot resolve, so the tab that publishes the refs still has to be asked
    # for the ones it is expected to publish.
    from delfin.dashboard.context import DashboardContext

    pytest.importorskip('ipywidgets')
    ctx = DashboardContext(
        calc_dir=tmp_path / 'calc', archive_dir=tmp_path / 'archive',
        office_dir=tmp_path / 'office')
    ctx.run_js = lambda _script: None
    _tab, refs = tab_orca_builder.create_tab(ctx)
    unpublished = [ref for alias, tab, ref
                   in control_vocabulary.CONTROLS
                   if tab == 'orca' and ref not in refs]
    assert not unpublished, (
        f'the ORCA Builder does not publish {unpublished}, so /ui cannot '
        f'reach those catalogue entries')

def test_the_live_registry_is_the_vocabulary(tmp_path):
    """The registry a built dashboard reports IS the vocabulary, alias for alias.

    Both sides are asked the same question about the same tabs: `/ui list` on
    the real dashboard, and every control the table says that dashboard has. A
    name in the catalogue that the registry resolves elsewhere -- or resolves to
    no widget at all -- is caught here, whether the registry reads a literal or
    the shared table.
    """
    pytest.importorskip('ipywidgets')
    from delfin.dashboard import (
        control_vocabulary,
        tab_agent,
        tab_calculations_browser,
        tab_orca_builder,
        tab_submit,
    )
    from delfin.dashboard.context import DashboardContext

    root = tmp_path
    ctx = DashboardContext(
        calc_dir=root / 'calc', archive_dir=root / 'archive',
        office_dir=root / 'office')
    ctx.run_js = lambda _script: None
    _w, ctx.submit_refs = tab_submit.create_tab(ctx)
    _w, ctx.orca_builder_refs = tab_orca_builder.create_tab(ctx)
    _w, ctx.calc_browser_refs = tab_calculations_browser.create_tab(ctx)
    tab, refs = tab_agent.create_tab(ctx)

    import ipywidgets as widgets

    everything = list(_walk(tab))
    textarea = next(
        w for w in everything
        if isinstance(w, widgets.Textarea)
        and 'Ask anything' in (getattr(w, 'placeholder', '') or ''))
    send = [w for w in everything
            if isinstance(w, widgets.Button)
            and (w.description or '') == 'Send'][-1]
    textarea.value = '/ui list'
    send.click()

    answer = next(
        (str(m.get('content') or '') for m in (refs['state'].get('chat_messages') or [])
         if 'Available widgets' in str(m.get('content') or '')), '')
    assert answer, 'the tab did not answer /ui list'
    listed = {m.group(1) for m in
              (re.match(r'^  (\S+) \((\w+)\)', line)
               for line in answer.splitlines()) if m}

    refs_by_tab = {
        'submit': ctx.submit_refs,
        'orca': ctx.orca_builder_refs,
        'calc': ctx.calc_browser_refs,
    }
    # 1. Every name /ui lists is one the vocabulary has.
    expected = set()
    for where in refs_by_tab:
        expected |= set(control_vocabulary.aliases(where))
    expected |= set(control_vocabulary.aliases('agent'))
    assert listed <= expected, (
        f'/ui offers names the vocabulary does not have: {sorted(listed - expected)}')

    # 2. Every name /ui lists resolves through the vocabulary's OWN ref key.
    #    This is the half a stale alias fails: the registry maps an alias to a
    #    key no tab publishes, skips it silently, and /ui answers "Unknown
    #    widget" for a control the catalogue advertises.
    unresolved = [f'{where}.{alias} -> {ref_key}'
                  for alias, where, ref_key in control_vocabulary.CONTROLS
                  if alias in listed and where in refs_by_tab
                  and refs_by_tab[where].get(ref_key) is None]
    assert not unresolved, (
        f'/ui lists these but the vocabulary ref key publishes no widget: '
        f'{unresolved}')


def test_a_control_the_literal_omitted_now_answers_its_options(registry):
    """``calc-options`` was a live dropdown the catalogue never listed.

    ``get_widget_options`` is the tool the agent calls BEFORE setting a value,
    to avoid a rejected round-trip. On main this answered [] for a control the
    registry drove, so the agent had no way to learn what the dropdown takes.
    """
    from delfin import api

    assert 'calc-options' in registry
    values = api.get_widget_options('calc-options')
    assert values, 'a live dropdown answers no values'
    assert 'Smart Recalc' in values, values


def test_every_catalogued_control_carries_its_documentation():
    """A control with an alias and no DOCS entry is a hole, not a default."""
    from delfin.dashboard import control_vocabulary

    undocumented = [alias for alias, _tab, _ref in control_vocabulary.CONTROLS
                    if not (control_vocabulary.DOCS.get(alias) or {}).get('purpose')]
    assert not undocumented, (
        f'{len(undocumented)} controls have no stated purpose: {undocumented[:8]}')


def test_the_tab_filter_still_splits_the_catalogue(tmp_path):
    """CONTROL: the documented per-tab view keeps working.

    Green on main and on the branch -- it pins that making the catalogue
    derived did not drop the filter, not the drift.
    """
    from delfin import api

    everything = api.list_dashboard_widgets()
    for tab in ('submit', 'orca', 'calc', 'remote', 'agent'):
        subset = api.list_dashboard_widgets(tab)
        assert subset, f'no controls on the {tab} tab'
        assert all(entry['tab'] == tab for entry in subset)
        assert len(subset) < len(everything)
    assert api.list_dashboard_widgets('no-such-tab') == []


def test_a_row_added_to_the_table_alone_reaches_ui_list(tmp_path, monkeypatch):
    """One place: the registry is built from the table, not from a copy.

    A probe alias is added to ``control_vocabulary.CONTROLS`` only, pointing at
    a control the Calculations Browser publishes. If the registry still carried
    its own literals the probe would be absent from ``/ui list``.
    """
    pytest.importorskip('ipywidgets')
    import ipywidgets as widgets

    from delfin.dashboard import control_vocabulary, tab_agent, tab_calculations_browser
    from delfin.dashboard.context import DashboardContext

    probe = ('calc-path-probe', 'calc', 'calc_path_input')
    monkeypatch.setattr(control_vocabulary, 'CONTROLS',
                        control_vocabulary.CONTROLS + (probe,))
    ctx = DashboardContext(
        calc_dir=tmp_path / 'calc', archive_dir=tmp_path / 'archive',
        office_dir=tmp_path / 'office')
    ctx.run_js = lambda _script: None
    _w, ctx.calc_browser_refs = tab_calculations_browser.create_tab(ctx)
    assert probe[2] in ctx.calc_browser_refs, 'the probe must name a published ref'
    tab, refs = tab_agent.create_tab(ctx)

    everything = list(_walk(tab))
    textarea = next(
        w for w in everything
        if isinstance(w, widgets.Textarea)
        and 'Ask anything' in (getattr(w, 'placeholder', '') or ''))
    send = [w for w in everything
            if isinstance(w, widgets.Button)
            and (w.description or '') == 'Send'][-1]
    textarea.value = '/ui list'
    send.click()
    answer = next(
        (str(m.get('content') or '') for m in (refs['state'].get('chat_messages') or [])
         if 'Available widgets' in str(m.get('content') or '')), '')
    assert answer, 'the tab did not answer /ui list'
    assert re.search(r'^  calc-path-probe \(', answer, re.M), (
        'a row added to the control table is not offered by /ui list: the '
        'registry still reads a copy of the table')
