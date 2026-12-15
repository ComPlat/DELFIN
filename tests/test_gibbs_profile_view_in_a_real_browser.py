"""The gestures in a real browser: drag a bar, build a pathway, wheel-zoom.

Follows ``tests/test_chat_streaming_in_a_real_browser.py``: playwright
chromium headless, no dashboard, the widget's own HTML and script put into
a bare page. The page is a STAND-IN only in that no Voila shell surrounds
it -- the SVG and the script under test are the ones ProfileView produces,
and the sync element is the real hidden ``Text`` with its class.

A gesture is only real if it reaches the hidden input, so every assertion
reads the payload the page wrote there and the viewBox the page left behind.
"""
import json

import pytest

from delfin.dashboard.gibbs_profile_js import profile_js
from delfin.dashboard.gibbs_profile_view import (
    SYNC_CSS, ProfileView, _points_layout, _svg_profile)

pytestmark = pytest.mark.slow


def _profile():
    """Four computed minima ``ref, s1, s2, s3`` -- the names the tests click.

    ``make_profile`` of the gesture tests always builds three states
    (``ref, mid, TS-1-xyz``), so four energies passed to it were cut to
    three and ``s1``/``s2`` never existed on the page.
    """
    from delfin.gibbs_profile.types import (
        Kind, Profile, ProfilePoint, Route, SpeciesRecord, State)
    names = ('ref', 's1', 's2', 's3')
    dgs = (0.0, 12.5, -8.4, -15.2)
    recs = tuple(SpeciesRecord(key='rec%d' % i, path='rec%d.out' % i)
                 for i in range(len(names)))
    states = tuple(State(name=n, fragments=('rec%d' % i,))
                   for i, n in enumerate(names))
    route = Route(title='t', root='.', reference='ref', pathways=(),
                  states=states)
    points = tuple(ProfilePoint(state=s.name, kind=Kind.MINIMUM, dg_kcal=g,
                                g_total_eh=None, fragments=s.fragments)
                   for s, g in zip(states, dgs))
    return Profile(route=route, points=points, records=recs)


def _page_html():
    """The SVG plus the sync <input> the script writes into."""
    profile = _profile()
    svg = _svg_profile(profile, _points_layout(profile))
    return ('<div class="gibbs-profile-host">%s</div>'
            '<div class="gibbs-pathway-live"></div>'
            '<div class="%s"><input type="text" value=""></div>'
            % (svg, SYNC_CSS))


@pytest.fixture
def page():
    api = pytest.importorskip('playwright.sync_api')
    with api.sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        page = browser.new_page(viewport={'width': 1200, 'height': 700})
        page.set_content(_page_html())
        page.add_script_tag(content=profile_js(SYNC_CSS))
        page.wait_for_function(
            '() => document.querySelector("svg.gibbs-profile-svg")'
            ' && document.querySelector("svg.gibbs-profile-svg")'
            '.__delfinProfileBound === true')
        yield page
        browser.close()


def _sync(page):
    return page.evaluate('''() => {
        const host = document.querySelector('.%s');
        const input = host ? host.querySelector('input') : null;
        return input ? input.value : null;
    }''' % SYNC_CSS)


def _viewbox(page):
    return page.evaluate(
        '() => document.querySelector("svg.gibbs-profile-svg")'
        '.getAttribute("viewBox")')


def _bar_box(page, state):
    return page.locator(
        'svg.gibbs-profile-svg rect.gibbs-bar[data-state="%s"]' % state
    ).bounding_box()


def test_the_page_renders_the_bars(page):
    count = page.locator('svg.gibbs-profile-svg rect.gibbs-bar').count()
    assert count == 4, count


def test_wheel_zoom_changes_the_view_box(page):
    before = _viewbox(page)
    box = page.locator('svg.gibbs-profile-svg').bounding_box()
    page.mouse.move(box['x'] + box['width'] / 2, box['y'] + box['height'] / 2)
    page.mouse.wheel(0, -240)
    page.wait_for_timeout(120)
    after = _viewbox(page)
    assert after and after != before, (before, after)


def test_the_plus_button_zooms_and_reset_restores(page):
    before = _viewbox(page)
    page.evaluate('() => window.__delfinProfile.zoom(1.5)')
    page.wait_for_timeout(80)
    zoomed = _viewbox(page)
    assert zoomed != before, (before, zoomed)
    page.evaluate('() => window.__delfinProfile.reset()')
    page.wait_for_timeout(80)
    assert _viewbox(page) == before, _viewbox(page)


def test_dragging_a_bar_reports_a_new_order(page):
    """A drag must reach Python as ``order:{seq, order:[...]}``."""
    box = _bar_box(page, 'ref')
    start = (box['x'] + box['width'] / 2, box['y'] + box['height'] / 2)
    page.mouse.move(*start)
    page.mouse.down()
    page.mouse.move(start[0] + 200, start[1], steps=12)
    page.mouse.move(start[0] + 460, start[1], steps=12)
    page.mouse.up()
    page.wait_for_timeout(150)
    payload = _sync(page)
    assert payload and payload.startswith('order:'), payload
    data = json.loads(payload.split(':', 1)[1])
    assert isinstance(data.get('seq'), int), data
    assert 'ref' in data['order'], data
    # ref was dragged right, so it is no longer the leftmost column.
    assert data['order'].index('ref') > 0, data['order']


def test_a_click_outside_pathway_mode_reports_a_selection(page):
    box = _bar_box(page, 's2')
    page.mouse.click(box['x'] + box['width'] / 2,
                     box['y'] + box['height'] / 2)
    page.wait_for_timeout(150)
    payload = _sync(page)
    assert payload and payload.startswith('select:'), payload
    assert json.loads(payload.split(':', 1)[1])['state'] == 's2'


def test_pathway_mode_collects_two_states_and_commits_them(page):
    page.evaluate('() => window.__delfinProfile.setMode(true, "A")')
    for state in ('ref', 's1'):
        box = _bar_box(page, state)
        page.mouse.click(box['x'] + box['width'] / 2,
                         box['y'] + box['height'] / 2)
        page.wait_for_timeout(80)
    live = page.evaluate(
        '() => {const n = document.querySelector(".gibbs-pathway-live");'
        ' return n ? n.textContent : null;}')
    assert live and 'ref' in live and 's1' in live, live
    page.evaluate('() => window.__delfinProfile.commitPathway()')
    page.wait_for_timeout(150)
    payload = _sync(page)
    assert payload and payload.startswith('pathway:'), payload
    data = json.loads(payload.split(':', 1)[1])
    assert data['label'] == 'A', data
    assert data['states'] == ['ref', 's1'], data


def test_a_drag_on_empty_space_pans_instead_of_ordering(page):
    """A pan follows the pointer and must not report an order.

    The pan is a PIXEL delta times the viewBox at drag start. Measuring the
    pointer in user coordinates against the CURRENT viewBox instead makes
    every move cancel part of the one before it -- the box the second move
    reads is the box the first one already shifted -- so the view travels
    about half the dragged distance. Hence the distance, not just "changed".
    """
    svg = page.evaluate('''() => {
        const s = document.querySelector("svg.gibbs-profile-svg");
        const r = s.getBoundingClientRect();
        const v = s.getAttribute("viewBox").split(/\\s+/).map(parseFloat);
        return {width: r.width, height: r.height,
                x: v[0], y: v[1], w: v[2], h: v[3]};
    }''')
    dx, dy = 110.0, 60.0
    page.evaluate('() => {const h = document.querySelector(".%s");'
                  ' if (h) h.querySelector("input").value = "";}' % SYNC_CSS)
    box = page.locator('svg.gibbs-profile-svg').bounding_box()
    page.mouse.move(box['x'] + 30, box['y'] + 30)
    page.mouse.down()
    page.mouse.move(box['x'] + 30 + dx, box['y'] + 30 + dy, steps=10)
    page.mouse.up()
    page.wait_for_timeout(150)
    assert _sync(page) == '', 'a pan must not report an order'
    after = page.evaluate(
        '() => document.querySelector("svg.gibbs-profile-svg")'
        '.getAttribute("viewBox").split(/\\s+/).map(parseFloat)')
    want_x = svg['x'] - dx * svg['w'] / svg['width']
    want_y = svg['y'] - dy * svg['h'] / svg['height']
    assert after[0] == pytest.approx(want_x, abs=1.0), (after, svg, want_x)
    assert after[1] == pytest.approx(want_y, abs=1.0), (after, svg, want_y)
    # A pan moves the view; it does not zoom.
    assert after[2] == pytest.approx(svg['w'], abs=1e-6), (after, svg)
    assert after[3] == pytest.approx(svg['h'], abs=1e-6), (after, svg)


def test_the_reported_payload_is_what_the_view_parses():
    """The page's own payload string feeds ProfileView._on_sync unchanged."""
    profile = _profile()
    view = ProfileView(on_select=[].append, run_js=lambda s: None)
    view.show(profile)
    payload = 'select:' + json.dumps({'seq': 1, 'state': 's2'})
    view.sync.value = payload     # exactly what the page writes
    assert view._selected == 's2'


def test_insert_mode_reports_the_two_clicked_states_and_then_ends(page):
    """The insert gesture: two clicks -> ONE ``insert:`` payload, then done.

    The pair is taken from the fixture's minima ``ref`` and ``s1``. Whether a
    pair may be JOINED is Python's decision, not the page's: the page reports
    the two it saw.
    """
    page.evaluate('() => {const h = document.querySelector(".%s");'
                  ' if (h) h.querySelector("input").value = "";}' % SYNC_CSS)
    page.evaluate('() => window.__delfinProfile.setInsert(true)')
    for state in ('ref', 's1'):
        box = _bar_box(page, state)
        page.mouse.click(box['x'] + box['width'] / 2,
                         box['y'] + box['height'] / 2)
        page.wait_for_timeout(80)
    payload = _sync(page)
    assert payload and payload.startswith('insert:'), payload
    data = json.loads(payload.split(':', 1)[1])
    assert isinstance(data.get('seq'), int), data
    assert data['between'] == ['ref', 's1'], data
    # The pair is the whole gesture: the mode ended, so a further click is a
    # plain selection, not a third endpoint.
    still = page.evaluate('() => document.querySelector("svg.gibbs-profile-svg")'
                          '.classList.contains("gibbs-insert-mode")')
    assert still is False, still
    box = _bar_box(page, 's2')
    page.mouse.click(box['x'] + box['width'] / 2, box['y'] + box['height'] / 2)
    page.wait_for_timeout(150)
    assert _sync(page).startswith('select:'), _sync(page)


def test_a_click_after_a_redraw_still_reaches_python():
    """Every redraw sends the script again; its counter must not restart.

    ``_refresh`` replaces the SVG and re-runs ``profile_js``. A script whose
    ``seq`` restarted at 0 wrote ``select:{"seq": 1}`` after the redraw, which
    Python had already seen and dropped as a replay: after the first drag
    every click was silently ignored.
    """
    api = pytest.importorskip('playwright.sync_api')
    scripts = []
    selected = []
    view = ProfileView(on_select=selected.append, run_js=scripts.append)
    view.show(_profile())
    with api.sync_playwright() as p:
        browser = p.chromium.launch(headless=True)
        page = browser.new_page(viewport={'width': 1200, 'height': 700})

        def load():
            page.set_content(
                '<div class="gibbs-profile-host">%s</div>'
                '<div class="gibbs-pathway-live"></div>'
                '<div class="%s"><input type="text" value=""></div>'
                % (view._svg.value, SYNC_CSS))
            script = [s for s in scripts if 'gibbs-profile-svg' in s][-1]
            page.add_script_tag(content=script)

        def click(state):
            box = _bar_box(page, state)
            page.mouse.click(box['x'] + box['width'] / 2,
                             box['y'] + box['height'] / 2)
            page.wait_for_timeout(100)
            view.sync.value = _sync(page)      # what the widget forwards

        try:
            load()
            click('s1')
            click('s2')
            assert selected == ['s1', 's2'], selected
            # a reorder Python accepts -> redraw -> the script is sent again
            view.sync.value = 'order:' + json.dumps(
                {'seq': 3, 'order': ['s1', 'ref', 's2', 's3']})
            load()
            click('s3')
        finally:
            browser.close()
    assert selected[-1] == 's3', selected


def test_the_axis_label_is_inside_the_canvas(page):
    """The y label names quantity, unit, standard state and T: all of it shows.

    RED before: the rotated label started at mid-height and ran upward past
    the top of the SVG, so ``298.15 K`` was cut off.
    """
    inside = page.evaluate('''() => {
        const svg = document.querySelector("svg.gibbs-profile-svg");
        const label = svg.querySelector(".gibbs-y-label");
        const s = svg.getBoundingClientRect(), l = label.getBoundingClientRect();
        return [l.top >= s.top, l.bottom <= s.bottom, l.left >= s.left,
                l.height > 50];
    }''')
    assert inside == [True, True, True, True], inside
