"""Inserting an uncomputed TS between two clicked minima.

RED before this feature for the reason each test names: the base commit has
no ``insert`` gesture, no ``_with_inserted_profile`` and no hump placement
between neighbours, so the import, the gesture and the drawing all fail.
Green afterwards. Pure string/state assertions -- no browser, no network --
so they run on every machine.
"""
import json
import re

from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, SpeciesRecord, State)

from delfin.dashboard.gibbs_profile_view import (
    NOT_COMPUTED_LABEL, ProfileView, _adjacent_routes, _points_layout,
    _svg_profile, _unique_ts_name, _with_inserted_profile)


def make_profile(dgs=(0.0, 9.0, 4.0), pathways=(('A', ('ref', 's1', 's2')),)):
    """A three-minimum profile, one pathway A: ref -> s1 -> s2."""
    names = ['ref'] + ['s%d' % i for i in range(1, len(dgs))]
    recs = tuple(SpeciesRecord(key='r%d' % i, path='r%d.out' % i)
                 for i in range(len(dgs)))
    route = Route(title='t', root='.', reference='ref',
                  pathways=tuple(Pathway(label=lab, states=tuple(st))
                                 for lab, st in pathways),
                  states=tuple(State(name=n, fragments=('r%d' % i,))
                               for i, n in enumerate(names)))
    points = tuple(ProfilePoint(state=n, kind=Kind.TS if d is None
                                else Kind.MINIMUM, dg_kcal=d,
                                g_total_eh=None, fragments=('r%d' % i,))
                   for i, (n, d) in enumerate(zip(names, dgs)))
    return Profile(route=route, points=points, records=recs)


def make_view(profile=None, **kw):
    view = ProfileView(**kw)
    view.show(profile or make_profile())
    return view


def send(view, payload, seq=1):
    """Write the payload exactly as the script does, through the hidden Text."""
    view.sync.value = 'insert:' + json.dumps(payload)
    return view


def test_an_adjacent_pair_is_the_only_one_a_ts_may_join():
    profile = make_profile()
    paths = profile.route.pathways
    assert _adjacent_routes(paths, 'ref', 's1') == [0]
    assert _adjacent_routes(paths, 's1', 'ref') == [0], 'either way round'
    assert _adjacent_routes(paths, 'ref', 's2') == [], 'not neighbours'


def test_an_inserted_ts_carries_no_fragments_and_says_it_was_not_computed():
    profile, routes = _with_inserted_profile(
        make_profile(), 'TS(ref-s1)', 'ref', 's1',
        pathways=list(make_profile().route.pathways))
    state = [s for s in profile.route.states if s.name == 'TS(ref-s1)'][0]
    assert state.fragments == (), state.fragments
    assert state.label == NOT_COMPUTED_LABEL, state.label
    point = [p for p in profile.points if p.state == 'TS(ref-s1)'][0]
    assert point.dg_kcal is None and point.g_total_eh is None
    assert point.kind is Kind.TS
    assert ('A', ('ref', 'TS(ref-s1)', 's1', 's2')) in [
        (p.label, p.states) for p in routes], routes


def test_an_inserted_ts_goes_into_every_pathway_where_the_pair_is_adjacent():
    profile = make_profile(
        pathways=(('A', ('ref', 's1', 's2')), ('B', ('s2', 's1'))))
    new, routes = _with_inserted_profile(
        profile, 'TS(x)', 's1', 's2', pathways=list(profile.route.pathways))
    got = [(p.label, p.states) for p in routes]
    assert got == [('A', ('ref', 's1', 'TS(x)', 's2')),
                   ('B', ('s2', 'TS(x)', 's1'))], got
    assert [p.label for p in new.route.pathways] == ['A', 'B']


def test_the_default_name_is_ts_of_the_pair_and_made_unique():
    profile = make_profile()
    assert _unique_ts_name(profile, 'ref', 's1') == 'TS(ref-s1)'
    twice, _routes = _with_inserted_profile(
        profile, 'TS(ref-s1)', 'ref', 's1',
        pathways=list(profile.route.pathways))
    assert _unique_ts_name(twice, 'ref', 's1') == 'TS(ref-s1)-2'


def test_the_hump_is_drawn_between_its_neighbours_and_never_carries_a_number():
    """The spec: 'insert uncomputed TS ... adds a hump' -- a shape, no value."""
    profile = make_profile()
    new, routes = _with_inserted_profile(
        profile, 'TS(ref-s1)', 'ref', 's1',
        pathways=list(profile.route.pathways))
    points = _points_layout(new, pathways=routes)
    svg = _svg_profile(new, points, pathways=routes)
    bars = {m[0]: float(m[1]) for m in re.findall(
        r'<rect class="gibbs-bar" data-state="([^"]*)"[^>]* x="([-\d.]+)"', svg)}
    hump = re.search(r'<path class="gibbs-hump" data-state="([^"]*)" '
                     r'd="M ([-\d.]+)', svg)
    assert hump and hump.group(1) == 'TS(ref-s1)', svg[:400]
    x = float(hump.group(2))
    left, right = bars['ref'], bars['s1']
    assert left < x < right, (left, x, right)
    # One value per COMPUTED state: the hump adds none, and no invented one.
    assert len(re.findall(r'class="gibbs-dg"', svg)) == 3, svg
    assert 'TS(ref-s1)' in svg
    for value in re.findall(r'<text class="gibbs-dg"[^>]*>([^<]*)</text>', svg):
        assert 'TS(' not in value, value


def test_a_hump_without_a_pathway_gap_is_still_drawn_not_dropped():
    """An uncomputed state outside every pathway has no gap; it keeps a place.

    Dropping it left the picture with a state nobody can see (a regression
    the earlier draft of this change introduced). Its own column has no value,
    so it is still a hump and still carries no number.
    """
    profile = make_profile(dgs=(0.0, 9.0, None))
    svg = _svg_profile(profile, _points_layout(profile))
    assert 'class="gibbs-hump" data-state="s2"' in svg, svg[:400]
    assert len(re.findall(r'class="gibbs-dg"', svg)) == 2, svg


def test_a_valid_insert_message_inserts_and_calls_on_insert_ts():
    got = []
    view = make_view(on_insert_ts=lambda *a: got.append(a))
    send(view, {'seq': 1, 'between': ['ref', 's1']})
    assert got == [('TS(ref-s1)', 'ref', 's1')], got
    assert 'TS(ref-s1)' in [s.name for s in view.profile.route.states]
    assert 'TS(ref-s1)' in [p.state for p in view.profile.points]


def test_a_non_adjacent_pair_changes_nothing():
    got = []
    view = make_view(on_insert_ts=lambda *a: got.append(a))
    before = [s.name for s in view.profile.route.states]
    send(view, {'seq': 1, 'between': ['ref', 's2']})
    assert got == [], got
    assert [s.name for s in view.profile.route.states] == before


def test_a_ts_endpoint_changes_nothing():
    """A hump between two humps is not a barrier anybody computed."""
    profile = make_profile(dgs=(0.0, None, 4.0))
    got = []
    view = make_view(profile, on_insert_ts=lambda *a: got.append(a))
    before = [s.name for s in view.profile.route.states]
    send(view, {'seq': 1, 'between': ['s1', 's2']})
    assert got == [], got
    assert [s.name for s in view.profile.route.states] == before


def test_a_replayed_insert_message_changes_nothing():
    got = []
    view = make_view(on_insert_ts=lambda *a: got.append(a))
    send(view, {'seq': 3, 'between': ['ref', 's1']})
    send(view, {'seq': 3, 'between': ['s1', 's2']})   # same seq again
    assert got == [('TS(ref-s1)', 'ref', 's1')], got
    assert 'TS(s1-s2)' not in [s.name for s in view.profile.route.states]


def test_a_typed_name_that_already_exists_gets_a_unique_one():
    got = []
    view = make_view(on_insert_ts=lambda *a: got.append(a))
    view.ts_name.value = 'barrier'
    send(view, {'seq': 1, 'between': ['ref', 's1']})
    view.ts_name.value = 'barrier'
    send(view, {'seq': 2, 'between': ['s1', 's2']})
    names = [a[0] for a in got]
    assert names == ['barrier', 'barrier-2'], names
    assert len({s.name for s in view.profile.route.states}) == len(
        view.profile.route.states), 'two states share a name'


def test_a_malformed_insert_message_changes_nothing():
    got = []
    view = make_view(on_insert_ts=lambda *a: got.append(a))
    before = [s.name for s in view.profile.route.states]
    for payload in ({'seq': 1}, {'seq': 2, 'between': 'ref'},
                    {'seq': 3, 'between': ['ref']},
                    {'seq': 4, 'between': ['ref', 'ref']},
                    {'seq': 5, 'between': ['ref', 'nope']}):
        send(view, payload)
    view.sync.value = 'insert:not-json{{'
    assert got == [], got
    assert [s.name for s in view.profile.route.states] == before


def test_removing_an_inserted_ts_undoes_the_insert():
    got = []
    view = make_view(on_insert_ts=lambda *a: got.append(a))
    send(view, {'seq': 1, 'between': ['ref', 's1']})
    assert 'TS(ref-s1)' in [s.name for s in view.profile.route.states]
    view._on_remove_ts()
    assert 'TS(ref-s1)' not in [s.name for s in view.profile.route.states]
    assert [p.states for p in view._pathways] == [('ref', 's1', 's2')]
    assert got == [('TS(ref-s1)', 'ref', 's1')], 'the insert is not repeated'


def test_remove_ts_never_deletes_a_computed_state():
    """The undo button touches only what this view inserted."""
    view = make_view()
    before = [s.name for s in view.profile.route.states]
    view._on_remove_ts()
    assert [s.name for s in view.profile.route.states] == before


def test_the_new_state_is_drawn_once_as_a_hump_and_once_as_a_state():
    view = make_view()
    send(view, {'seq': 1, 'between': ['ref', 's1']})
    svg = view._svg.value
    assert svg.count('data-state="TS(ref-s1)"') == 1, svg
    assert 'class="gibbs-hump" data-state="TS(ref-s1)"' in svg
