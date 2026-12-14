"""The inline script's insert-TS gesture and the payload it writes.

RED before this feature for the reason each test names: the base script has
no insert mode, no ``insert:`` payload and no ``setInsert`` handle, so every
assertion below fails on it. Green afterwards. String assertions only -- no
browser, no network -- so they run on every machine.
"""
import json

from delfin.dashboard.gibbs_profile_js import (
    PROFILE_CSS, commit_insert_js, insert_mode_js, profile_js)
from delfin.dashboard.gibbs_profile_view import SYNC_CSS, ProfileView


def js():
    return profile_js(SYNC_CSS)


def test_the_script_reports_an_insert_payload_kind():
    text = js()
    assert 'push("insert"' in text, text[:200]
    assert '{ between: between }' in text


def test_two_picked_states_commit_the_pair():
    text = js()
    assert 'function commitInsert()' in text
    assert 'picked.length !== 2' in text
    assert 'picked.length === 2' in text
    assert 'commitInsert()' in text, 'a click must be able to commit'


def test_the_insert_mode_is_its_own_handle():
    text = js()
    assert 'setInsert' in text
    assert 'gibbs-insert-mode' in text
    assert 'gibbs-insert-mode' in PROFILE_CSS, 'the cursor class has a style'
    assert '__delfinProfile' in insert_mode_js(True)
    assert 'setInsert(true)' in insert_mode_js(True)
    assert 'setInsert(false)' in insert_mode_js(False)
    assert 'commitInsert()' in commit_insert_js()


def test_a_hump_cannot_be_picked_as_an_endpoint():
    """An uncomputed TS is a shape, not a state to join two others to."""
    text = js()
    assert 'function humpAt(' in text
    assert 'if (humpAt(ev.target)) { return; }' in text


def test_entering_insert_mode_leaves_pathway_mode():
    text = js()
    block = text.split('setInsert: function (on) {', 1)[1].split('},', 1)[0]
    assert 'insertMode = !!on' in block
    assert 'pathwayMode = false' in block
    assert 'gibbs-insert-mode' in block


def test_the_insert_payload_is_what_the_view_parses():
    """The exact string the script writes feeds ``ProfileView._on_sync``."""
    got = []
    view = ProfileView(on_insert_ts=lambda *a: got.append(a),
                       run_js=lambda s: None)
    view.show(_profile())
    payload = 'insert:' + json.dumps({'seq': 4,
                                      'between': ['ref', 's1']})
    view.sync.value = payload     # exactly what the page writes
    assert got == [('TS(ref-s1)', 'ref', 's1')], got


def _profile():
    from tests.test_gibbs_profile_view_insert_ts import make_profile
    return make_profile()
