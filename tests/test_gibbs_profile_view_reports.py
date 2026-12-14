"""ProfileView reports gestures to Python, and Python keeps the route.

RED before this branch's rework for the reason each test names: the base
reported ``on_pathways(label, states)`` and did not keep the order or the
pathway list, so ``test_on_pathways_receives_pathway_objects`` fails with a
TypeError and the redraw tests see an unchanged SVG.
"""
import json

from delfin.gibbs_profile.types import Pathway

from delfin.dashboard.gibbs_profile_view import ProfileView


def profile():
    from tests.test_gibbs_profile_view_gestures import make_profile
    return make_profile()


def view(**kw):
    kw.setdefault('run_js', lambda script: None)
    v = ProfileView(**kw)
    v.show(profile())
    return v


def send(v, kind, payload):
    v.sync.value = kind + ':' + json.dumps(payload)


def test_on_pathways_receives_pathway_objects():
    """The callback takes the CURRENT list, not a label/states pair."""
    got = []
    v = view(on_pathways=got.append)
    send(v, 'pathway', {'seq': 1, 'label': 'A', 'states': ['ref', 'mid']})
    assert got, 'on_pathways was never called'
    assert all(isinstance(p, Pathway) for p in got[-1]), got[-1]
    assert [(p.label, p.states) for p in got[-1]] == [('A', ('ref', 'mid'))]


def test_a_second_pathway_is_added_not_replaced():
    got = []
    v = view(on_pathways=got.append)
    send(v, 'pathway', {'seq': 1, 'label': 'A', 'states': ['ref', 'mid']})
    send(v, 'pathway', {'seq': 2, 'label': 'B', 'states': ['ref', 'TS-1-xyz']})
    assert [p.label for p in got[-1]] == ['A', 'B'], got[-1]


def test_a_reused_label_replaces_that_pathway():
    got = []
    v = view(on_pathways=got.append)
    send(v, 'pathway', {'seq': 1, 'label': 'A', 'states': ['ref', 'mid']})
    send(v, 'pathway', {'seq': 2, 'label': 'A', 'states': ['ref']})
    assert [(p.label, p.states) for p in got[-1]] == [('A', ('ref',))], got[-1]


def test_the_order_redraws_the_bars_left_to_right():
    """A reported order must reach the picture, or the drag did nothing."""
    v = view()
    before = v._svg.value
    send(v, 'order', {'seq': 1, 'order': ['mid', 'ref', 'TS-1-xyz']})
    after = v._svg.value
    assert after != before, 'the SVG was not redrawn'
    x_of = {}
    import re
    for name, x in re.findall(
            r'<rect class="gibbs-bar" data-state="([^"]+)"[^>]* x="([-\d.]+)"',
            after):
        x_of[name] = float(x)
    assert x_of['mid'] < x_of['ref'], x_of


def test_an_order_naming_an_unknown_state_is_ignored():
    got = []
    v = view(on_order=got.append)
    send(v, 'order', {'seq': 1, 'order': ['ref', 'not-a-state']})
    assert got == [['ref']], got


def test_a_pathway_is_drawn_as_connectors_after_it_is_reported():
    v = view()
    assert v._svg.value.count('class="gibbs-connector') == 0
    send(v, 'pathway', {'seq': 1, 'label': 'A', 'states': ['ref', 'mid']})
    assert v._svg.value.count('class="gibbs-connector') == 1, v._svg.value


def test_select_reports_the_state_and_is_remembered():
    got = []
    v = view(on_select=got.append)
    send(v, 'select', {'seq': 1, 'state': 'mid'})
    assert got == ['mid'], got
    assert v._selected == 'mid'


def test_delete_removes_the_pathway_and_reports_the_rest():
    got = []
    v = view(on_pathways=got.append)
    send(v, 'pathway', {'seq': 1, 'label': 'A', 'states': ['ref', 'mid']})
    send(v, 'pathway', {'seq': 2, 'label': 'B', 'states': ['ref', 'TS-1-xyz']})
    v.pathway_choice.value = 'A'
    v._on_remove_pathway()
    assert [p.label for p in got[-1]] == ['B'], got[-1]
    # B is ref -> an UNCOMPUTED TS, which has no column and no value: no
    # connector can join them, so the canvas is connector-free again.
    assert v._svg.value.count('class="gibbs-connector') == 0, v._svg.value


def test_rename_keeps_the_states_and_changes_the_label():
    got = []
    v = view(on_pathways=got.append)
    send(v, 'pathway', {'seq': 1, 'label': 'A', 'states': ['ref', 'mid']})
    v.rename.value = 'slow'
    v._on_rename_pathway()
    assert [(p.label, p.states) for p in got[-1]] == [('slow', ('ref', 'mid'))]


def test_the_zoom_buttons_send_script_through_run_js():
    scripts = []
    v = view(run_js=scripts.append)
    v._on_zoom(1.25)()
    v._on_reset()
    joined = '\n'.join(scripts)
    assert '__delfinProfile' in joined
    assert 'zoom' in joined and 'reset' in joined


def test_new_pathway_and_done_flip_the_mode():
    scripts = []
    v = view(run_js=scripts.append)
    assert v.done.disabled is True
    v._on_new_pathway()
    assert v.done.disabled is False
    assert 'setMode(true' in scripts[-1], scripts[-1]
    v._on_done()
    assert v.done.disabled is True
    assert 'setMode(false' in scripts[-1], scripts[-1]


def test_show_sends_the_gesture_script_once():
    scripts = []
    view(run_js=scripts.append)
    assert any('addEventListener("wheel"' in s for s in scripts), scripts


def test_json_that_is_not_an_object_is_dropped_not_raised():
    """The docstring promises a malformed message changes nothing.

    A real-run probe found the opposite: ``order:[1,2]``, ``select:"mid"`` and
    ``pathway:null`` all reached ``data.get`` and killed the handler with
    AttributeError -- reachable from the browser, so one bad write would stop
    every later gesture from being read.
    """
    order, paths, selected = [], [], []
    v = view(on_order=order.append, on_pathways=paths.append,
             on_select=selected.append)
    for raw in ('order:[1,2]', 'select:"mid"', 'pathway:null',
                'order:123', 'select:true'):
        v._on_sync({'new': raw})
    assert order == [] and paths == [] and selected == [], (
        order, paths, selected)
    # The handler still works afterwards: a valid message is not swallowed.
    send(v, 'select', {'seq': 41, 'state': 'mid'})
    assert selected == ['mid'], selected
