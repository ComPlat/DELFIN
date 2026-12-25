"""MD's hand on the page: the atom is drawn where the dynamics has it.

While MD runs the kernel tells the page (setMdHand) that a drag is MD's hand:
the page then takes the drag as a wish (its pull hand), so the player draws
the held atom from the streamed frames and the cursor is a ghost on a dashed
line to it.  Escape takes the hand off and tells the kernel (mdescape); off
(Stop) removes the ghost and the drag and gives the old pull back.  Run in a
real browser when chromium is there.
"""
from __future__ import annotations

import re

import pytest

from delfin.dashboard import molecule_viewer as mv
from delfin.dashboard import structure_editor as se

PAGE = ('<!doctype html><html><body><div class="sc1"><div class="submit-cmd-sync">'
        '<input></div></div><script>{js}</script></body></html>')


def test_the_player_draws_a_held_atom_from_the_frames_under_a_pull_hand():
    source = open(se.__file__, encoding='utf-8').read()
    body = source[source.index('function heldSerials(){'):]
    body = body[:body.index('function followIsOn(){')]
    # Under a pull hand nothing is kept: every atom, the held one too, is
    # drawn where the frame has it.
    assert re.search(r'st&&st\.ffPull\) return \[\]', body.replace('&amp;', '&'))
    js = mv.SUBMIT_MANIP_BOOTSTRAP_JS
    assert 'setMdHand: setMdHand' in js
    begin = js[js.index('function ffBeginDrag('):]
    assert '(state.pullShare > 0) ? ffWantFrom(viewer, targets)' in begin[:900]


def test_set_md_hand_and_escape_in_a_browser():
    playwright = pytest.importorskip('playwright.sync_api')
    with playwright.sync_playwright() as engine:
        try:
            browser = engine.chromium.launch()
        except Exception as exc:                     # no browser on this box
            pytest.skip(f'chromium unavailable: {exc}')
        try:
            page = browser.new_page()
            page.set_content(PAGE.format(js=mv.submit_manip_bootstrap_js()))
            got = page.evaluate("""() => {
              const api = window.__delfinSubmitManip;
              const st = () => window._submitManipStateByScope['sc1'];
              api.setPullStrength('sc1', 0, null);      // the placing hand
              api.setMdHand('sc1', true, 0.4);
              const on = [st().mdHand, st().pullShare];
              api.setMdHand('sc1', true, 0);             // Grip 0 still a wish
              const zero = st().pullShare;
              st().ffPull = {want: []}; st().drag = {kind: 'translate'};
              window.dispatchEvent(new KeyboardEvent('keydown', {key: 'Escape'}));
              const sent = document.querySelector('.sc1 input').value;
              const after = [st().ffPull, st().drag];
              st().ffPull = {want: []};
              api.setMdHand('sc1', false, 0.4);
              return {on, zero, sent, after, off: [st().mdHand, st().pullShare,
                      st().ffPull, st().drag]};
            }""")
        finally:
            browser.close()
    assert got['on'] == [True, 0.4]
    assert got['zero'] > 0
    assert got['sent'].startswith('mdescape:') and got['sent'].endswith(':hand')
    assert got['after'] == [None, None]
    assert got['off'] == [False, 0, None, None]
