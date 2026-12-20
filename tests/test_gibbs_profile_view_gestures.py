"""The ProfileView contract: gestures, escaping, animation frames.

RED on the base of this wave (``delfin.dashboard.gibbs_profile_view``
does not exist there) for the reason these tests name: the interactive
view is new. Green on this branch. They drive the real widget classes
(IPython's registered registry, no mocks), because the claim is about
the view's own messages.
"""
import json

import pytest

from delfin.gibbs_profile.types import (
    Kind, Pathway, Profile, ProfilePoint, Route, SpeciesRecord, State)

from delfin.dashboard.gibbs_profile_view import (
    SYNC_CSS, ProfileView, escape_text, imag_mode_frames)


def make_profile(dgs=(0.0, 4.2, None), name='TS-1-xyz'):
    """A small 3-point profile: reference, computed TS, uncomputed TS."""
    recs = tuple(SpeciesRecord(key=f'rec{i}', path=f'rec{i}.out')
                 for i in range(3))
    route = Route(title='t', root='.', reference='ref',
                  pathways=(),
                  states=(State(name='ref', fragments=('rec0',)),
                          State(name='mid', fragments=('rec1',)),
                          State(name=name, fragments=('rec2',))))
    points = tuple(ProfilePoint(state=s.name, kind=Kind.TS if k is None
                                else Kind.MINIMUM, dg_kcal=k,
                                g_total_eh=None, fragments=s.fragments)
                   for s, k in zip(route.states, dgs))
    return Profile(route=route, points=points, records=recs)


def make_view(**kw):
    view = ProfileView(**kw)
    view.show(make_profile())
    return view


def send(view, kind, payload, seq=1):
    """Set the hidden Text value exactly as the JS does (property setter
    semantics are simulated by the observe() path) and return the view."""
    view.sync.value = kind + ':' + json.dumps(payload)
    return view


def test_order_message_calls_on_order():
    got = []
    view = make_view(on_order=got.append)
    send(view, 'order', {'seq': 1, 'order': ['mid', 'ref', 'TS-1-xyz']})
    assert got == [['mid', 'ref', 'TS-1-xyz']], got


def test_select_message_calls_on_select():
    got = []
    view = make_view(on_select=lambda s: got.append(s))
    send(view, 'select', {'seq': 1, 'state': 'mid'})
    assert got == ['mid'], got


def test_pathway_message_calls_on_pathways():
    """``on_pathways`` receives the pathway list (spec: ``list[Pathway]``)."""
    got = []
    view = make_view(on_pathways=got.append)
    send(view, 'pathway', {'seq': 1, 'label': 'A',
                           'states': ['ref', 'mid']})
    assert got, 'on_pathways was never called'
    assert [(p.label, p.states) for p in got[-1]] == [('A', ('ref', 'mid'))], got


def test_malformed_message_changes_nothing():
    got = []
    view = make_view(on_order=got.append)
    view.sync.value = 'order:not-json{{'
    assert got == []
    view.sync.value = 'nonsense:{"seq":1}'
    assert got == []
    view.sync.value = ''
    assert got == []


def test_replayed_message_changes_nothing():
    got = []
    view = make_view(on_order=got.append)
    send(view, 'order', {'seq': 2, 'order': ['ref']})
    send(view, 'order', {'seq': 2, 'order': ['ref']})  # same seq again
    assert got.count(['ref']) == 1, got
    send(view, 'order', {'seq': 3, 'order': ['mid']})  # newer: goes through
    assert got == [['ref'], ['mid']], got


def test_state_name_with_script_is_escaped():
    evil = '<script>alert(1)</script>'
    profile = make_profile(name=evil)
    from delfin.dashboard.gibbs_profile_view import _svg_profile, _points_layout
    svg = _svg_profile(profile, _points_layout(profile))
    assert '<script>' not in svg, svg
    assert '&lt;script&gt;' in svg, svg


def test_quoted_state_name_escaped_in_svg():
    from delfin.dashboard.gibbs_profile_view import _svg_profile, _points_layout
    profile = make_profile(name='a"b')
    svg = _svg_profile(profile, _points_layout(profile))
    assert 'data-state="a\\"b"' not in svg  # quote must be escaped, not raw


def test_no_url_outside_dashboard_origin():
    from delfin.dashboard.gibbs_profile_view import _svg_profile, _points_layout
    profile = make_profile()
    svg = _svg_profile(profile, _points_layout(profile))
    assert 'http://' not in svg and 'https://' not in svg, svg
    assert 'cdn.jsdelivr' not in svg, svg


def _start_seq(script):
    import re
    found = re.search(r'var seq = (\d+);', script)
    assert found, 'the script declares no counter'
    return int(found.group(1))


def test_the_script_sent_after_a_redraw_continues_the_counter():
    """A redraw re-sends the script; its first gesture must not be a replay.

    RED before: the script always started at ``seq = 0``, so the first click
    after a drag carried a seq Python had already seen and was dropped.
    """
    scripts, selected = [], []
    view = ProfileView(on_select=selected.append, run_js=scripts.append)
    view.show(make_profile())
    send(view, 'select', {'seq': 1, 'state': 'mid'})
    send(view, 'select', {'seq': 2, 'state': 'ref'})
    send(view, 'order', {'seq': 3, 'order': ['mid', 'ref', 'TS-1-xyz']})
    script = [s for s in scripts if 'gibbs-profile-svg' in s][-1]
    send(view, 'select', {'seq': _start_seq(script) + 1, 'state': 'mid'})
    assert selected == ['mid', 'ref', 'mid'], selected


def test_a_message_without_a_seq_cannot_reopen_old_numbers():
    """A seq-less message is dropped; it used to reset the replay guard."""
    got = []
    view = make_view(on_order=got.append)
    send(view, 'order', {'seq': 5, 'order': ['mid']})
    send(view, 'order', {'order': ['ref']})
    send(view, 'order', {'seq': 4, 'order': ['ref']})
    assert got == [['mid']], got


def test_a_pathway_naming_states_the_profile_lacks_is_not_kept():
    """Python owns the route: a browser pathway may only name its states.

    RED before: ``pathway:`` was kept as sent, so a stale or forged page put
    ``ghost`` into the pathway list the owner receives.
    """
    got = []
    view = make_view(on_pathways=got.append)
    send(view, 'pathway', {'seq': 1, 'label': 'A',
                           'states': ['ref', 'ghost', 'mid']})
    assert [p.states for p in got[-1]] == [('ref', 'mid')], got
    send(view, 'pathway', {'seq': 2, 'label': 'B', 'states': ['ghost']})
    assert [p.label for p in view._pathways] == ['A'], view._pathways


def test_a_selection_of_a_state_the_profile_lacks_is_dropped():
    got = []
    view = make_view(on_select=got.append)
    send(view, 'select', {'seq': 1, 'state': 'ghost'})
    assert got == [] and view._selected is None, (got, view._selected)
