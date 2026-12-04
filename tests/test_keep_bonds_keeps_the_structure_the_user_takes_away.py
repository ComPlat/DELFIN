"""The switch guards what is on screen, and it did not guard what is kept.

``Keep bonds`` reads the bonding off what a follow step hands back and
replaces a step that made or broke one with the last step that did not.  That
half was right from the start: driven with it on, the geometry xtb relaxes
holds every bond of an ethane through a four-angstrom pull on the far methyl,
where the same drag without it breaks the C-C at the sixth message.

What it did not hold is the *coordinate box* -- which is a different structure
during a drag.  The page writes its own model there ten times a second, and
that model is where the cursor is rather than where the chemistry allowed; the
follow was to write over it.  Two ways round that:

* An **allowed** step said nothing, and the box was written only when there
  was something to say.  So a drag the wall was letting through left the
  cursor's geometry standing: measured on the ethane, the box held C-C at
  2.19, 2.52, 2.86 and 3.19 A on four consecutive allowed steps -- every one
  a broken bond -- while the wall's own kept structure was at 1.55.
* The **release** is a raw write unless a wall claims the box, and the claim
  asked only whether the budget was on.  With Keep bonds alone the last word
  on the drag was therefore the mouse's: the box held 1.521 A and seven bonds
  all through, then 5.521 A and six the moment the hand let go.

The box is not a detail.  It is what Copy and Submit read and what the next
calculation starts from, so a switch that leaves a torn molecule there has
kept nothing that matters.
"""
from __future__ import annotations

import pytest

from delfin.dashboard import climb as _climb
from delfin.dashboard import gfn_optimize as gfn

# ``have_fast_gradients`` is climb's, not gfn_optimize's.  Written against the
# wrong module this never fired here -- ``find_xtb()`` answers on this box, so
# the ``and`` short-circuited before reaching it -- and broke collection on a
# runner with no xtb, where the second half is exactly what does get read.
_needs_xtb = pytest.mark.skipif(
    gfn.find_xtb() is None and not _climb.have_fast_gradients(),
    reason='no xtb to relax with')

_ETHANE = """8
ethane
C  0.000000  0.000000  0.762900
C  0.000000  0.000000 -0.762900
H -0.505000  0.874000  1.162900
H -0.505000 -0.874000  1.162900
H  1.010000  0.000000  1.162900
H  0.505000  0.874000 -1.162900
H  0.505000 -0.874000 -1.162900
H -1.010000  0.000000 -1.162900
"""


def _drive(part, begin, helper, far=4.0, steps=2):
    """The messages a hand sends, and the box after each of them."""
    methyl = {1, 5, 6, 7}
    seen = []
    part._begin_gfn_follow()
    for n in range(1, steps + 1):
        part.submit_manip_sync.value = helper._drag_message(
            helper._shifted(begin, methyl, far * n / steps),
            'DELFIN drag-follow held=1,5,6,7')
        helper._quiet(part.state)
        seen.append(part.coords_widget.value)
    part.submit_manip_sync.value = helper._drag_message(
        helper._shifted(begin, methyl, far), 'DELFIN drag-end')
    helper._quiet(part.state)
    seen.append(part.coords_widget.value)
    return seen


@_needs_xtb
def test_the_box_still_has_the_bonds_after_the_hand_lets_go():
    """The whole of the switch, told by the structure that outlives the drag.

    Every message including the release, not only the ones the wall refused:
    the failure was that an allowed step and the release both went round the
    wall, so a test that looked at refusals alone would have passed on the
    broken behaviour.
    """
    helper = pytest.importorskip('test_the_budget_prices_a_relaxed_path')

    start = gfn.optimize_with_gfn(_ETHANE, 'gfn2', max_steps=400, timeout=300)
    assert start.get('ok'), start.get('status')
    begin = start['xyz']
    whole = len(gfn.bond_graph(begin))

    part = helper._a_part(begin)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_relax_btn.value = True
    part.submit_hand_dd.value = 'pull'
    part.submit_topology_btn.value = True
    assert part.state.get('topology_graph') is not None
    seen = _drive(part, begin, helper)

    for step, xyz in enumerate(seen):
        assert len(gfn.bond_graph(xyz)) == whole, (
            f'message {step}: the box has {len(gfn.bond_graph(xyz))} bonds '
            f'where the structure had {whole}')
    # And the release in particular, which is where the mouse used to win.
    assert helper._apart(seen[-1], 0, 1) < 2.0, helper._apart(seen[-1], 0, 1)


@_needs_xtb
def test_the_same_drag_without_the_switch_does_break_it():
    """Otherwise the test above is about a drag that was never hard enough."""
    helper = pytest.importorskip('test_the_budget_prices_a_relaxed_path')

    start = gfn.optimize_with_gfn(_ETHANE, 'gfn2', max_steps=400, timeout=300)
    begin = start['xyz']
    whole = len(gfn.bond_graph(begin))

    part = helper._a_part(begin)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_relax_btn.value = True
    part.submit_hand_dd.value = 'pull'
    part.submit_topology_btn.value = False
    seen = _drive(part, begin, helper)

    assert len(gfn.bond_graph(seen[-1])) < whole, (
        'the drag never broke anything, so keeping it whole proves nothing')


@_needs_xtb
def test_the_wall_lets_go_when_the_hand_does_and_says_that_it_held():
    """Three refusals ended the drag for the rest of the grab, silently.

    The stand-still that follows three refusals in a row reads a counter that
    is only put back to zero by an *allowed* step -- and no step can be allowed
    while the stand-still is skipping them all.  So the count could never come
    down inside one gesture: the drag stopped following and never followed
    again until the hand was let go of and put back.  Measured on this ethane
    with the rigid hand and Keep bonds on, answers 8 to 15 carried a wish with
    a C-C of 1.596 A and all seven bonds -- a geometry both walls allow -- and
    not one of them was computed.

    The budget's own stand-still has a way out (_still_spent lets the drag run
    again the moment the hand eases in) and this one now has the same one, in
    the hand's own currency: how far the wish is from the structure the wall
    kept.  Nearer than when it gave up means the user is easing off.

    And it says so.  Both of the wall's sentences were appended to a status
    row that had already been stored and shown, so neither was ever read
    again: fifteen readings across a drag with three refusals in it contained
    "bonding" 0 times, "Keep bonds" 0, "Three steps" 0.  Every one of them
    said "GFN2-xTB follows the drag" -- including the ones taken while whole
    messages were being skipped, which is a frozen drag reporting that it is
    following.
    """
    helper = pytest.importorskip('test_the_budget_prices_a_relaxed_path')

    start = gfn.optimize_with_gfn(_ETHANE, 'gfn2', max_steps=400, timeout=300)
    assert start.get('ok'), start.get('status')
    begin = start['xyz']
    methyl = {1, 5, 6, 7}

    part = helper._a_part(begin)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_relax_btn.value = True
    part.submit_hand_dd.value = 'move'          # the rigid hand, which tears
    part.submit_topology_btn.value = True
    part._begin_gfn_follow()

    ran, said, box = [], [], []

    def _reach(far):
        was = int(part.state.get('gfn_follow_steps') or 0)
        part.submit_manip_sync.value = helper._drag_message(
            helper._shifted(begin, methyl, far),
            'DELFIN drag-follow held=1,5,6,7')
        helper._quiet(part.state, seconds=300)
        ran.append(int(part.state.get('gfn_follow_steps') or 0) > was)
        said.append(str(part.state.get('gfn_last_status') or ''))
        box.append(helper._apart(part.coords_widget.value, 0, 1))

    # Out until the wall gives up -- the first message it does not compute --
    # then back in again.  How far out that is is xtb's to say, not the
    # test's: the wall gives up after three refused answers in a row, and
    # whether an answer is refused depends on where ten constrained cycles
    # land, which differs between runs of the same input when xtb has more
    # than one thread (DELFIN_GFN_CORES; four for an ethane).
    #
    # Measured 2026-10-15.  The walk used to stop at 3.9 A, and refusals
    # began anywhere from 1.5 to 3.3 A, so the third one came inside the
    # walk on some runs and not on others (with one thread and the
    # conda-forge h8876d29_4 build, never: 3 failures of 3).  What the test
    # then read as the wall giving up was mostly the standstill swallowing
    # the first message back in (test_a_hand_that_eases_off_right_after_
    # the_third_refusal_is_answered).  Walking out until the skip, over 18
    # runs (three xtb builds, one or four threads): the third refusal came
    # at 3.4 to 5.2 A and the first skipped message at 4.0 to 5.8 A.  The
    # walk goes to 7.6 A.
    gave_up = None
    for step in range(13):
        _reach(0.4 + 0.6 * step)
        if not ran[-1]:
            gave_up = len(ran) - 1
            break
    assert gave_up is not None, (
        f'the wall never gave up out to 7.6 A, so nothing is being tested: '
        f'ran={ran}')
    for far in (0.4, 0.3, 0.2, 0.1):
        _reach(far)

    # Which individual answers run is not the claim and cannot be: a loaded
    # machine coalesces wishes, so the pattern moves about while the behaviour
    # does not.  What is asserted is the behaviour -- the wall gave up, and
    # the hand coming back in brought the drag back to life.
    assert any(ran[-4:]), (
        f'the hand came back in and the drag never restarted: ran={ran}')
    assert abs(box[-1] - box[gave_up - 1]) > 0.05, (
        f'the drag restarted and the box never moved: {box}')

    spoke = sum(1 for one in said if 'bonding' in one)
    assert spoke, f'the wall held a step and never said so: {said[-1]!r}'


@_needs_xtb
def test_a_hand_that_eases_off_right_after_the_third_refusal_is_answered(monkeypatch):
    """The standstill measures the hand against the wish it gave up on.

    Input: an ethane under the rigid hand with Keep bonds on, the far methyl
    drawn out in 0.6 A steps until the wall has refused three answers in a
    row, then one message 0.6 A nearer than the last refused one.
    Output: that message is computed (gfn_follow_steps goes up).

    _still_torn recorded the yardstick -- how far the hand was when the wall
    gave up -- from the first message it was asked about AFTER the third
    refusal, and skipped that message unconditionally. A hand easing off on
    the very next mouse move was therefore not answered: the easing-off move
    became the yardstick, and only a move nearer still restarted the drag.
    Measured 2026-10-15: in 8 of 10 runs of the drag in
    test_the_wall_lets_go_when_the_hand_does_and_says_that_it_held, the
    message the standstill skipped was the first one back in (0.4 A), not
    one further out.

    The walk is deterministic only at one thread: with the core count left
    to the machine, where the ten constrained cycles land differs between
    runs and the third refusal came inside the walk on some runners and not
    on others (3 failures of 3 measured 2026-10-15; one thread, never).
    The product reads the count at gfn_optimize's cores helper, so the
    condition is pinned here rather than hoped for -- the same move as
    #978: wait on the real condition, never on how loaded the runner is.
    """
    monkeypatch.setenv('DELFIN_GFN_CORES', '1')
    helper = pytest.importorskip('test_the_budget_prices_a_relaxed_path')

    start = gfn.optimize_with_gfn(_ETHANE, 'gfn2', max_steps=400, timeout=300)
    assert start.get('ok'), start.get('status')
    begin = start['xyz']
    methyl = {1, 5, 6, 7}

    part = helper._a_part(begin)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_relax_btn.value = True
    part.submit_hand_dd.value = 'move'
    part.submit_topology_btn.value = True
    part._begin_gfn_follow()

    def _send(far):
        was = int(part.state.get('gfn_follow_steps') or 0)
        part.submit_manip_sync.value = helper._drag_message(
            helper._shifted(begin, methyl, far),
            'DELFIN drag-follow held=1,5,6,7')
        helper._quiet(part.state, seconds=300)
        return int(part.state.get('gfn_follow_steps') or 0) > was

    last = None
    for step in range(13):
        far = 0.4 + 0.6 * step
        assert _send(far), f'a message at {far:.1f} A was skipped before ' \
            f'three refusals: {part.state.get("topology_refused")}'
        if int(part.state.get('topology_refused') or 0) >= 3:
            last = far
            break
    assert last is not None, 'three refusals in a row never came'

    assert _send(last - 0.6), (
        'the hand eased off right after the third refusal and the message '
        'was not computed')


@_needs_xtb
def test_the_comeback_freezes_bonds_at_the_grab_not_at_the_stretched_top():
    """A drag the wall gave up on starts again as a new gesture.

    The lets-go standstill restarts the drag when the hand comes back in --
    and a restart is a new gesture, so what its answers are measured and
    frozen against has to be the geometry the grab began on.  ``thermal_was``
    was left at the last step the wall *allowed*, which on a tear is a
    stretched top (measured C-C 1.909 A on this ethane): every bond of the
    comeback answer was then frozen at the lengths of that top, and the
    relaxation could only satisfy them by breaking C1-H3 -- so the wall
    refused every answer of a hand that had come all the way back in, and
    the drag never restarted for good.  Measured through ``bonds_to_freeze``,
    whose input is the geometry the freeze is taken on: the comeback froze
    on a top 0.39 A from the grab where the wish was 0.1 A from it.

    The give-up state is arranged directly -- the same keys, with the same
    values, the real leave-behind has -- because whether a driven chain
    reaches three refusals is itself load-dependent; what is under test is
    what the comeback does once it is there.
    """
    helper = pytest.importorskip('test_the_budget_prices_a_relaxed_path')

    start = gfn.optimize_with_gfn(_ETHANE, 'gfn2', max_steps=400, timeout=300)
    assert start.get('ok'), start.get('status')
    begin = start['xyz']
    methyl = {1, 5, 6, 7}
    # What the last ALLOWED step of a tearing drag looks like: the kept
    # bonding, on a geometry the grab did not begin on.
    top = helper._shifted(begin, methyl, 1.2)

    froze = []
    real = gfn.bonds_to_freeze

    def _watching(xyz_text):
        froze.append(gfn.largest_shift(begin, xyz_text) or 0.0)
        return real(xyz_text)

    part = helper._a_part(begin)
    part.submit_ff_dd.value = 'gfn2'
    part.submit_relax_btn.value = True
    part.submit_hand_dd.value = 'move'          # the rigid hand, which tears
    part.submit_topology_btn.value = True
    part._begin_gfn_follow()
    # The leave-behind of a wall that has given up: three refusals, the
    # standstill's own yardstick, and the stretched top the last allowed
    # answer stood on.
    part.state['topology_refused'] = 3
    part.state['topology_stuck'] = 0.4
    part.state['thermal_was'] = top

    gfn.bonds_to_freeze = _watching
    try:
        part.submit_manip_sync.value = helper._drag_message(
            helper._shifted(begin, methyl, 0.1),
            'DELFIN drag-follow held=1,5,6,7')
        helper._quiet(part.state, seconds=300)
    finally:
        gfn.bonds_to_freeze = real

    assert froze, 'no answer ran after the hand came back in'
    # The freeze is taken on the grab geometry -- where this gesture began,
    # C-C 1.52 A -- and not on the stretched top the last allowed step stood
    # on: a wish 0.1 A from the grab cannot be a freeze 1.2 A from it.
    assert max(froze) < 0.2, (
        f'the comeback froze its bonds on a geometry {max(froze):.3f} A from '
        f'the grab, so the wall is still holding the tear: {froze}')
