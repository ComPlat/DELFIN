"""A load that deforms, and a load that only moves the molecule.

The whole method rests on one distinction: a molecule in free space has six
directions it can move in for nothing, and a load with a component along any of
them does not deform it -- it accelerates it.  E'(x) = E(x) - sum F.x is then
unbounded below, and a minimiser walks the structure off to infinity without
bending a single bond.

So the load is projected onto what is left, and the arithmetic for that is
worth driving rather than reading: it is six vectors, it is done at every level
because the rotations turn with the molecule, and getting it wrong looks like a
calculation that simply never converges.
"""

from __future__ import annotations

import numpy as np
import pytest

from delfin.dashboard import under_load as load


_WATER = np.array([[0.000, 0.000, 0.000],
                   [0.960, 0.000, 0.000],
                   [-0.240, 0.930, 0.000]])


def test_one_arrow_pulls_the_atom_and_leans_on_the_rest():
    """What a single arrow really asks for.

    Pull one atom of a water north with 10 kcal/mol/A and the load has a net
    push: left as drawn, the molecule travels north for ever and nothing bends.
    Projected, a fifth of it goes -- measured, 0.209 of the norm -- and what
    survives is the same pull with the other two atoms leaning back against it.
    That is the deformation the drawing meant, and it is the only part of it
    that has an answer.
    """
    one = np.zeros((3, 3))
    one[0] = (0.0, 10.0, 0.0)
    assert not np.allclose(one.sum(axis=0), 0.0)      # it pushes the molecule

    kept, share = load.deforming_part(one, _WATER)
    assert share == pytest.approx(0.209, abs=0.01), share

    # No net push left, and none of it turns the molecule either.
    assert np.allclose(kept.sum(axis=0), 0.0, atol=1e-9)
    torque = np.cross(_WATER - _WATER.mean(axis=0), kept).sum(axis=0)
    assert np.allclose(torque, 0.0, atol=1e-9)

    # The atom that was pulled is still pulled the way it was drawn, and the
    # other two now carry the reaction.
    assert kept[0][1] > 0.5 * one[0][1], kept
    assert kept[1][1] < 0 and kept[2][1] < 0, kept


def test_two_arrows_pulling_apart_are_all_deformation():
    """A pair of equal and opposite forces is the classic mechanochemical
    load, and there is nothing rigid in it to remove: it neither pushes the
    molecule anywhere nor spins it, it only stretches what is between."""
    pair = np.zeros((3, 3))
    pair[1] = (10.0, 0.0, 0.0)
    pair[2] = (-10.0, 0.0, 0.0)
    # Placed so the pair's line passes through the centre, or the couple has a
    # torque and part of it is a spin.
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])
    kept, share = load.deforming_part(pair, coords)
    assert share < 1e-6, share
    assert np.allclose(kept, pair, atol=1e-9)


def test_a_couple_that_spins_is_taken_out():
    """Two forces that cancel as a push but not as a turn.  Nothing moves off,
    and the molecule spins for ever instead -- which is the same failure with a
    different shape."""
    couple = np.zeros((3, 3))
    couple[1] = (0.0, 10.0, 0.0)
    couple[2] = (0.0, -10.0, 0.0)
    coords = np.array([[0.0, 0.0, 0.0], [1.0, 0.0, 0.0], [-1.0, 0.0, 0.0]])
    assert np.allclose(couple.sum(axis=0), 0.0)          # no net push
    kept, share = load.deforming_part(couple, coords)
    assert share > 0.9, share                            # all of it was a spin
    # And what survives has neither a push nor a turn left in it.
    assert np.allclose(kept.sum(axis=0), 0.0, atol=1e-9)
    torque = np.cross(coords - coords.mean(axis=0), kept).sum(axis=0)
    assert np.allclose(torque, 0.0, atol=1e-9)


def test_the_six_directions_are_six_and_orthonormal():
    ways = load.rigid_directions(_WATER)
    assert ways.shape == (6, 9)
    assert np.allclose(ways @ ways.T, np.eye(6), atol=1e-9)

    # A diatomic has five: it cannot be turned about its own axis.
    two = np.array([[0.0, 0.0, 0.0], [0.0, 0.0, 1.1]])
    assert load.rigid_directions(two).shape == (5, 6)
    # And a single atom has three.
    assert load.rigid_directions(np.zeros((1, 3))).shape == (3, 3)


def test_a_force_in_the_units_the_editor_draws_in():
    """Everything the editor shows a force in is kcal/mol/A -- the push ramps
    in them and A_BOND_HOLDS is quoted in them -- so a drawn arrow is in them
    too, and this is the one place it becomes atomic units."""
    from delfin.dashboard import climb

    assert load.FORCE_IN_KCAL_PER_ANGSTROM == pytest.approx(
        climb.HARTREE_IN_KCAL / climb.BOHR)
    # Which is 1185.8, and a bond holds against 110 of them -- so the ramp's
    # far end at 240 is comfortably past what a bond survives, and its near
    # end at 8 is a nudge.
    assert load.FORCE_IN_KCAL_PER_ANGSTROM == pytest.approx(1185.8, abs=0.1)


def test_putting_it_back_where_it_started():
    """A minimiser takes finite steps, so a long relaxation drifts a little
    even under a balanced load.  Left alone, the frames of a walk swim across
    the screen and every one of them is a different orientation of the same
    answer."""
    turned = _WATER @ np.array([[0.0, -1.0, 0.0],
                                [1.0, 0.0, 0.0],
                                [0.0, 0.0, 1.0]]) + np.array([3.0, -2.0, 1.0])
    back = load._turned_onto(turned, _WATER)
    assert np.allclose(back, _WATER, atol=1e-9)

    # And the shape itself is never touched: a structure that really has been
    # deformed comes back deformed, only oriented.
    bent = _WATER.copy()
    bent[2] += (0.0, 0.30, 0.0)
    assert not np.allclose(load._turned_onto(bent, _WATER), _WATER, atol=1e-3)


_needs_xtb = pytest.mark.skipif(
    not __import__('delfin.dashboard.climb', fromlist=['x']).have_fast_gradients()
    and __import__('delfin.dashboard.climb',
                   fromlist=['x'])._gfn.find_xtb() is None,
    reason='no xtb to take gradients from')

_ETHANE = """8
ethane
C   0.000000  0.000000  0.765000
C   0.000000  0.000000 -0.765000
H   0.000000  1.019000  1.163000
H  -0.882000 -0.510000  1.163000
H   0.882000 -0.510000  1.163000
H   0.000000 -1.019000 -1.163000
H   0.882000  0.510000 -1.163000
H  -0.882000  0.510000 -1.163000
"""


@_needs_xtb
def test_an_ethane_pulled_apart_says_which_bond_gave_and_when():
    """The whole point, end to end, and it finds a number the rest of this
    codebase measured somewhere else.

    Two arrows on the two carbons, straight apart.  Nobody says which bond to
    watch -- that is the reason for not driving a coordinate -- and the ramp
    reports what gave and between which two loads.

    Measured here under GFN2, ten levels from 8 to 240 kcal/mol/A, 0.7 s and
    113 gradients on this machine:

        force  8.0   11.7   17.0   24.9   36.3   52.9   77.2   112.7
        C-C    1.534 1.540  1.549  1.564  1.586  1.625  1.699  3.299
        E      +0.00 +0.06  +0.19  +0.49  +1.19  +2.91  +7.78  +122.4

    It holds at 77 and is broken by 113, and
    :data:`delfin.dashboard.gfn_optimize.A_BOND_HOLDS` -- 110 kcal/mol/A, put
    there from a different measurement entirely -- is what a bond withstands.
    The two agree without ever having been shown each other.
    """
    from delfin.dashboard import gfn_optimize as gfn

    got = load.walk_under_load(
        _ETHANE,
        [{'atom': 0, 'vector': (0.0, 0.0, 1.0)},
         {'atom': 1, 'vector': (0.0, 0.0, -1.0)}],
        'gfn2', steps=10)

    assert got['ok'], got['status']
    assert len(got['points']) >= 8, got['points']

    # A pair pulling straight apart is pure deformation: it neither moves the
    # molecule nor spins it, so nothing had to be taken out of it.
    assert got['rigid'] < 1e-6, got['rigid']

    # The bond stretches before it goes, and the energy rises with it.
    forces = [one['force'] for one in got['points']]
    assert forces == sorted(forces)
    rising = [one['energy'] for one in got['points'][:6]]
    assert rising == sorted(rising), rising

    gave = got['gave']
    assert gave is not None, 'nothing was reported as having given way'
    assert 'C1-C2' in gave['said'], gave
    assert 'break' in gave['said'].lower(), gave
    # And it gave where a bond gives.
    assert gave['held'] < gfn.A_BOND_HOLDS < gave['broke'], (gave,
                                                             gfn.A_BOND_HOLDS)


@_needs_xtb
def test_the_ramp_stops_once_it_has_its_answer():
    """Past the break the load is only drawing two pieces apart: every further
    level moves them by the trust region and says nothing new."""
    got = load.walk_under_load(
        _ETHANE,
        [{'atom': 0, 'vector': (0.0, 0.0, 1.0)},
         {'atom': 1, 'vector': (0.0, 0.0, -1.0)}],
        'gfn2', steps=20)
    assert got['gave'] is not None
    # One level past the break to confirm it stays broken, and then it stops --
    # well short of the twenty that were offered.
    assert len(got['points']) < 20, len(got['points'])
    broke_at = next(i for i, one in enumerate(got['points'])
                    if one['force'] >= got['gave']['broke'] - 1e-6)
    assert len(got['points']) - broke_at <= 2, (broke_at, len(got['points']))


def _an_editor():
    pytest.importorskip('ipywidgets')
    import pathlib
    import tempfile

    import ipywidgets as widgets

    from delfin.dashboard import structure_editor
    from delfin.dashboard.context import DashboardContext

    water = '3\nwater\nO 0.0 0.0 0.0\nH 0.757 0.586 0.0\nH -0.757 0.586 0.0\n'
    room = pathlib.Path(tempfile.mkdtemp())
    for name in ('calc', 'archive', 'office'):
        (room / name).mkdir()
    sent: list = []
    ctx = DashboardContext(calc_dir=room / 'calc', archive_dir=room / 'archive',
                           office_dir=room / 'office')
    ctx.run_js = sent.append
    state: dict = {}
    part = structure_editor.build(
        ctx, state=state, coords_widget=widgets.Textarea(value=water),
        viewer_height=560,
        schedule_ui_update=lambda func, *a, **k: func(*a, **k),
        update_view=lambda *a, **k: None, get_smiles_charge=lambda *a, **k: None)
    part._replace_mol_output_view(water)
    part.submit_ff_dd.value = 'gfn2'
    return part, state, sent


def test_an_arrow_is_hung_kept_listed_and_taken_off_again():
    """The load outlives the picture it was drawn on, so it is kept by atom
    number and not by anything the viewer owns: optimise, step to another
    frame, come back, and it is still the load that was set."""
    part, state, sent = _an_editor()

    part.submit_load_btn.value = True
    assert any("'load'" in one or '"load"' in one for one in sent), (
        'the page was never put into the mode')

    # The page reporting a drag, the way the gesture does.
    sent.clear()
    part.submit_cmd_sync.value = 'load:1:1,0.0,1.0,0.0'
    part.submit_cmd_sync.value = 'load:2:2,0.0,-1.0,0.0'
    assert state['loads'] == [{'atom': 1, 'vector': (0.0, 1.0, 0.0)},
                              {'atom': 2, 'vector': (0.0, -1.0, 0.0)}]
    assert 'setLoads(' in ''.join(sent), 'the page was never told'
    assert [label for label, _v in part.submit_load_dd.options] == [
        'H2  (1.00)', 'H3  (1.00)']

    # A second arrow on an atom that already has one replaces it rather than
    # adding to it: two forces on one atom are one force, and a user aiming
    # again means the new aim.
    part.submit_cmd_sync.value = 'load:4:1,1.0,0.0,0.0'
    assert len(state['loads']) == 2, state['loads']
    assert dict(state['loads'][-1])['vector'] == (1.0, 0.0, 0.0)

    # A press that went nowhere is a press, not an arrow.
    part.submit_cmd_sync.value = 'load:5:0,0.0,0.0,0.0'
    assert all(one['atom'] != 0 for one in state['loads']), state['loads']

    # And the right button takes one off.
    part.submit_cmd_sync.value = 'unload:6:1'
    assert [one['atom'] for one in state['loads']] == [2]


def test_the_scan_can_pull_instead_of_driving():
    """A load arms nothing -- there is no coordinate, which is what it is for
    -- so the press has to answer to the arrows as well as to the legs, or the
    one mode that needs no arming would be the one with no way to start."""
    part, state, _sent = _an_editor()

    assert [label for label, _v in part.submit_scan_how.options] == [
        'push with a force', 'walk the value', 'pull along the arrows']

    # Nothing armed and nothing drawn: no press.
    part.submit_scan_how.value = 'load'
    part._refresh_scan()
    assert part.submit_scan_run_btn.layout.display == 'none'

    part.submit_cmd_sync.value = 'load:1:1,0.0,1.0,0.0'
    part._refresh_scan()
    assert part.submit_scan_run_btn.layout.display == ''
    assert not part.submit_scan_run_btn.disabled

    # And pressing it without a method that can take a gradient says so
    # rather than starting something that cannot answer.
    part.submit_ff_dd.value = 'uff'
    part._pull_along_the_arrows()
    assert 'needs xtb' in part.mol_status.value, part.mol_status.value


def test_the_arrows_belong_to_the_scan_and_nothing_else_changed():
    """The mode exists inside the one press it is for.

    Offered under exactly the condition the Scan press is offered under, so a
    user who never scans never meets it -- and Select, Manipulate and Dynamik
    Opt behave as they always did.  A load without a method that can take a
    gradient is a load nothing can be done with.
    """
    part, state, _sent = _an_editor()

    # A browser force field has no gradient to pull against, and the arrows go
    # with the Scan press they belong to.
    part.submit_ff_dd.value = 'uff'
    assert part.submit_load_btn.layout.display == 'none'
    assert part.submit_scan_add_btn.layout.display == 'none'

    part.submit_ff_dd.value = 'gfn2'
    assert part.submit_load_btn.layout.display == ''
    # + Add needs something to add, and a pull picks no atoms -- so it stays
    # off the row here, where Pull is on it.  Arming is what it is for, and
    # arming with nothing picked can only answer "pick 2, 3 or 4 atoms first".
    assert part.submit_scan_add_btn.layout.display == 'none'
    state['picked'] = [0, 1]
    part._refresh_scan()
    assert part.submit_scan_add_btn.layout.display == ''
    state['picked'] = []
    part._refresh_scan()

    # And a mode cannot be left standing when the row it lives on has gone.
    part.submit_load_btn.value = True
    part.submit_ff_dd.value = 'uff'
    assert part.submit_load_btn.value is False

    # The other three modes are exactly the four-button mutex they were: one
    # at a time, and pressing one puts the others down.
    part.submit_ff_dd.value = 'gfn2'
    part.submit_manip_btn.value = True
    assert part.submit_load_btn.value is False
    part.submit_load_btn.value = True
    assert part.submit_manip_btn.value is False
    assert part.submit_select_btn.value is False
    assert part.submit_draw_btn.value is False


def test_the_first_arrow_says_what_the_scan_is_for():
    """Read as "the box already says load", the mode could never be reached:
    the box that would say it is only on the row once something is armed, and
    the only thing that could arm it is the arrow."""
    part, state, _sent = _an_editor()

    assert part.submit_scan_how.value == 'push'
    part.submit_cmd_sync.value = 'load:1:1,0.0,1.0,0.0'
    assert part.submit_scan_how.value == 'load'
    assert part.submit_scan_run_btn.layout.display == ''


def test_an_arrow_is_drawn_as_an_arrow():
    """It has to start at the atom and it has to be seen.

    addLine is one screen pixel wide whatever the zoom, and in front of a
    structure that is effectively invisible: all that could be seen was the
    marker at the far end, which says where the pull points and not which atom
    it is pulling -- and which atom is the half that matters.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    body = submit_manip_bootstrap_js()
    drawing = body[body.index('function drawLoads('):][:3400]
    assert 'viewer.addArrow(' in drawing, 'a line is not visible enough'
    assert 'viewer.addLine(' not in drawing
    # It starts at the atom, not at the tip.
    assert 'start: {x: a.x, y: a.y, z: a.z}' in drawing
    assert 'radiusRatio' in drawing, 'an arrow without a head is a stick'


def test_an_arrow_keeps_the_length_it_was_dragged():
    """Hanging a second arrow must not change the first.

    The longest was drawn at a fixed reach and the rest in proportion to it,
    so the picture showed how hard each one pulled against the others.  From
    the other side of the screen that reads as a defect and was reported as
    one: a second arrow made the first shorter with nothing having touched it.

    A vector set here is in world units -- it is the distance the cursor
    travelled through the scene -- so its own length is both the honest
    picture and the predictable one.  Only a cap is left, and it shortens the
    one arrow that reaches it.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    body = submit_manip_bootstrap_js()
    drawing = body[body.index('function drawLoads('):][:3400]
    # Nothing in the drawing may depend on the other arrows.
    assert 'if (size > most) most = size' not in drawing
    assert 'LOAD_REACH / most' not in drawing
    assert 'var scale = (size > LOAD_LONGEST) ? (LOAD_LONGEST / size) : 1;' \
        in drawing
    # Generous, so no deliberate gesture is ever clipped.
    longest = body.split('var LOAD_LONGEST = ')[1].split(';')[0]
    assert 3.0 <= float(longest) <= 6.0, longest


def test_the_pull_is_watched_while_it_pulls():
    """A ramp is a path, and a path nobody can see is a number with no picture
    behind it.

    The same writer the scan uses, and for the same reason: one frame at a
    time, named with where it sits in the walk so the player *draws* it rather
    than jumping to it, and refused if the run has moved on.  Handed to
    _stream_frames instead, every load level arrived as a path of one and the
    picture stood still until the whole ramp had finished.
    """
    from editor_source import EDITOR_SOURCE as source

    pull = source.split('def _pull_along_the_arrows')[1].split('\n    def ')[0]

    # Its own run, claimed before anything is drawn, so a frame of it can
    # never be read into some other walk's path.
    assert '_claim_the_frame_run()' in pull
    # One frame per level, through the field the player reads.
    assert '_frame_payload(' in pull
    assert "'follow': 1" in pull
    assert "'from': len(shown) - 1" in pull
    assert "setattr(submit_gfn_frame, 'value', text)" in pull
    # And refused when the run has moved on -- an edit or another press.
    assert '_frame_run_is_current(r)' in pull
    # The end is said, or the player waits for a frame that never comes.
    assert "'final': 1" in pull
    assert '_stream_frames(' not in pull


def test_the_press_says_stop_while_it_pulls():
    """One press with two names, and the pair went out of step.

    The walk restored "Run scan" with a play icon long after the button had
    become "Scan" with the chart, so every finished walk left a press wearing
    a name that no longer existed anywhere else.  And the ramp said nothing at
    all: it ran under a button still reading Scan, which looks like a press
    that would start a second one.
    """
    from editor_source import EDITOR_SOURCE as source

    # One place, or the two halves drift apart again the next time either is
    # renamed.
    assert source.count("submit_scan_run_btn.description = ") == 1
    said = source.split('def _the_scan_press_says')[1].split('\n    def ')[0]
    assert "'Stop' if running else 'Scan'" in said
    assert "'stop' if running else 'line-chart'" in said
    assert 'Run scan' not in source, 'a name nothing else uses any more'

    pull = source.split('def _pull_along_the_arrows')[1].split('\n    def ')[0]
    assert '_the_scan_press_says(True)' in pull
    assert '_the_scan_press_says(False)' in pull
    # Pressed again while it pulls, it stops rather than starting a second.
    assert "state['scan_stop'] = True" in pull


def test_a_ramp_goes_from_one_settled_structure_to_the_next():
    """"Pull is from minimum to minimum, and pull again is the next one."

    Every level of a ramp is a minimum -- of the loaded surface -- so what
    ends a ramp is the bond giving and the pieces settling after it.  Pressing
    again starting over at the gentlest load would spend the whole ramp
    arriving back where it already stands, so it carries on from the load it
    stopped at.

    "Whole profile" asks for the other thing: the whole ramp, whatever gives
    on the way, which is what you want when a second bond might go after the
    first.
    """
    from editor_source import EDITOR_SOURCE as source

    pull = source.split('def _pull_along_the_arrows')[1].split('\n    def ')[0]
    assert 'whole = bool(submit_scan_whole.value)' in pull
    assert 'whole=whole' in pull
    assert 'force_from=carried' in pull

    # Carried only for the structure it belongs to: a different one on screen
    # is a different ramp, and a load level from the last one means nothing
    # about it.
    assert "state['pull_reached']" in pull
    assert "held.get('for') == _geometry_key(xyz)" in pull
    assert "'for': _geometry_key(last['xyz'])" in pull

    ramp = __import__('delfin.dashboard.under_load',
                      fromlist=['x'])
    import inspect
    walk = inspect.getsource(ramp.walk_under_load)
    assert 'whole: bool = False' in inspect.getsource(ramp.walk_under_load) \
        or 'whole' in inspect.signature(ramp.walk_under_load).parameters
    assert 'elif gave is not None and not whole:' in walk


def test_the_ramp_can_be_looked_at_afterwards():
    """A walk nobody can look at is a sentence about a picture that is gone.

    The same three things any other walk leaves: the profile under the
    picture, the frames the point slider steps through, and the walk itself
    for the second opinion.
    """
    from editor_source import EDITOR_SOURCE as source

    pull = source.split('def _pull_along_the_arrows')[1].split('\n    def ')[0]
    assert '_keep_the_walk(' in pull
    assert '_scan_profile_html(' in pull
    assert '_show_scan_profile' in pull
    # The path is what the ramp walked: the load, what it cost, and the
    # geometry it settled at.
    assert "one['force'], one['energy'], one['xyz']" in pull


def test_a_pull_has_no_way_back_either():
    """"Walk it back" retraces the same points, which needs a grid of values.

    A push is a ramp of forces and has none, so it was already hidden there --
    and a pull is the same kind of thing with the coordinate left out
    entirely.  Offered under it, it is a switch for a second leg that cannot
    exist.
    """
    part, state, _sent = _an_editor()
    state['picked'] = [0, 1]
    part.submit_scan_way.value = 'to'
    part.submit_scan_to.value = 1.2
    part.on_submit_scan(None)
    part.submit_scan_gear.value = True

    part.submit_scan_how.value = 'hold'
    part._refresh_scan()
    assert part.submit_scan_back.layout.display == '', 'a walk can retrace'

    for way in ('push', 'load'):
        part.submit_scan_how.value = way
        part._refresh_scan()
        assert part.submit_scan_back.layout.display == 'none', way


@_needs_xtb
def test_the_load_comes_off_before_anything_is_kept():
    """Every level is a minimum of the *loaded* surface, which is a real thing
    and not one anybody wants to keep.

    Measured on an ethane pulled along its C-C under GFN2.  At 164 kcal/mol/A
    the two carbons are 4.899 A apart and the structure is 130.3 kcal/mol up,
    which reads as a broken bond and a barrier.  Released, it comes back to
    1.521 A and -0.05: two radicals held apart by a force recombine the moment
    the force stops, and all but a twentieth of a kcal/mol of that 130 was the
    strain of holding them.

    Reported without releasing, a pull says a bond broke every time it is
    pulled hard enough -- which is a claim about the load and not about the
    molecule.
    """
    import numpy as np

    got = load.walk_under_load(
        _ETHANE,
        [{'atom': 0, 'vector': (0.0, 0.0, 1.0)},
         {'atom': 1, 'vector': (0.0, 0.0, -1.0)}],
        'gfn2', steps=10)
    assert got['ok'], got['status']

    def carbons(text):
        rows = [one.split() for one in text.splitlines()[2:] if one.strip()]
        a = np.array([float(v) for v in rows[0][1:4]])
        b = np.array([float(v) for v in rows[1][1:4]])
        return float(np.linalg.norm(a - b))

    last = got['points'][-1]
    settled = got['settled']
    assert settled is not None, 'the load was never taken off'

    # The bar is the structure the walk was handed, not a number chosen to
    # sit just under the measured one.  A bare "< 1.8 A" on a continuous
    # endpoint is a threshold nothing justifies: a settle that landed at
    # 1.79 A would pass it while having kept a stretched C-C, and one that
    # landed at 1.81 A would fail having come back to a bond.  So it has to
    # come back to the length it started at, within the bond's own tolerance.
    came_from = carbons(_ETHANE)

    # Held apart under the load...
    assert carbons(last['xyz']) > 3.0, carbons(last['xyz'])
    assert last['energy'] > 50.0, last['energy']
    # ...and back together the moment it stops: the same bond it started with.
    assert carbons(settled['xyz']) == pytest.approx(came_from, abs=0.06), (
        f'settled at {carbons(settled["xyz"]):.3f} A against the '
        f'{came_from:.3f} A it started at')
    assert abs(settled['energy']) < 5.0, settled['energy']

    # Which is the answer: it gave under the load and did not survive it.
    assert 'C1-C2' in got['gave']['said']
    assert settled['said'] == '', settled['said']


def test_what_is_kept_and_what_the_slider_can_reach():
    """The settled structure is the last point of the walk, not an
    afterthought beside it.

    It is where the ramp ended and it is what the box holds, so the slider has
    to be able to reach it -- or the one geometry the user keeps is the one
    geometry the trajectory does not contain.
    """
    from editor_source import EDITOR_SOURCE as source

    pull = source.split('def _pull_along_the_arrows')[1].split('\n    def ')[0]
    # The box gets the settled one, never the loaded one.
    assert "rested = kept or last" in pull
    assert "rows = [line for line in rested['xyz']" in pull
    # And it joins the path the slider steps through.
    assert "path.append((last['force'], kept['energy'], kept['xyz']))" in pull
    assert '_refresh_the_walk_points()' in pull
    # Said as what it is: a load that broke something which came back is not
    # a reaction, and the number that goes with it is strain.
    assert 'came back together when the load came off' in pull
    assert 'was the strain of' in pull


def test_the_zero_is_the_structure_as_it_was_handed_over():
    """It used to be the first *level* -- already under the gentlest load.

    So every energy in the walk was quoted against a structure that was itself
    slightly bent, and the whole ramp was measured from somewhere nobody had
    been.  Measured: an ethane pulled and released came back at -0.05 kcal/mol
    against its own starting point, and the twentieth was the reference
    relaxing rather than the molecule doing anything.

    A single point and no relaxation, because the structure the user handed
    over is the structure they meant: moving it to make a nicer zero is
    answering about a molecule they did not ask about.  If it was not at a
    minimum the numbers say so, which is the honest way round.
    """
    import inspect

    from delfin.dashboard import under_load as ramp

    walk = inspect.getsource(ramp.walk_under_load)
    assert 'first = float(loaded.engine(here)[0])' in walk
    assert 'if first is None:\n                first = float' not in walk


def test_a_second_press_extends_the_walk_rather_than_starting_one():
    """The ramp carries on from the load it stopped at, so the walk carries on
    too: one profile from the gentlest load to wherever it got, rather than
    two that each start again at zero.

    The new half is measured from its own starting structure -- which is where
    the old half ended -- so it is lifted by that much before the two are laid
    end to end, or the profile steps back down to zero in the middle.
    """
    from editor_source import EDITOR_SOURCE as source

    pull = source.split('def _pull_along_the_arrows')[1].split('\n    def ')[0]
    assert 'if carried is not None:' in pull
    assert "(state.get('scan_walk') or {}).get('points')" in pull
    assert 'lift = float(before[-1][1])' in pull
    assert 'one[1] + lift' in pull


def test_the_arrow_is_not_a_path_and_the_button_says_so():
    """The one thing about this that can be misread.

    The atom does not travel along the arrow: under the load the structure
    relaxes to where its own gradient carries the pull, which is the way of
    least resistance and not the way the arrow points.
    """
    from editor_source import EDITOR_SOURCE as source

    said = source.split('submit_load_btn = widgets.ToggleButton(')[1][:1400]
    assert 'not a path' in said
    assert 'does not travel along it' in said
    assert 'least resistance' in said


def test_empty_space_is_handed_to_the_viewer_in_pull_mode():
    """Rotating has to keep working while the arrows are aimed.

    Handed to 3Dmol's own handler, which is how Manipulate has always done it
    a hundred lines below.  A synthetic mousedown was dispatched at whatever
    the overlay was covering instead, and a turn is not one event: 3Dmol takes
    the press and then follows the pointer, and where it binds the move and
    the release is its own business.  A press it never bound for goes nowhere,
    so aiming arrows meant losing the ability to turn the scene -- reported as
    exactly that.

    Only a press *on an atom* becomes an arrow, and only if it is dragged: a
    tap on an atom is a tap.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    body = submit_manip_bootstrap_js()
    branch = body[body.index("if (state.mode === 'load')"):][:3200]

    assert 'turn._handleMouseDown(e)' in branch
    # The pivot goes back onto the molecule first, for the reason Manipulate
    # gives: a camera turning about a point that has wandered off the
    # structure swings the molecule out of the frame.
    assert 'centreOnSystem(scopeKey, false);' in branch
    # And the mechanism that could not work is gone rather than left beside
    # the one that does.
    assert 'new window.MouseEvent' not in branch
    assert "ov.style.pointerEvents = 'none'" not in branch

    # And a press that *is* on an atom is taken, so the scene does not turn
    # underneath the arrow being drawn.
    assert 'e.preventDefault(); e.stopPropagation();' in branch
    assert "kind: 'load'" in branch
    assert 'movedEnough: false' in branch


def test_the_wheel_pressed_takes_the_marks_off():
    """In whichever mode the hand is in, and on both sides of the screen.

    It is the one button no mode had a use for, and until now a selection
    could only be dropped by picking somewhere else -- which on a crowded
    structure means picking something you did not want.

    Both sides, because a selection lives on both: the marks are the picture's
    and the measure box, Set and Hold all read the kernel's copy.  Clearing
    one and not the other leaves those three acting on atoms that are no
    longer marked anywhere.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    body = submit_manip_bootstrap_js()
    press = body[body.index("ov.addEventListener('mousedown'"):][:2000]
    assert 'if (e.button === 1) {' in press
    assert 'clearSelection(scopeKey);' in press
    assert 'pushPicksToPython(scopeKey);' in press
    # Ahead of the modes, so it is the same gesture in all of them.
    assert press.index('e.button === 1') < press.index("state.mode === 'load'")
    # And the browser's own middle-click behaviour is kept out of the way.
    assert press.index('e.preventDefault();') < press.index('clearSelection(')


def test_the_wheel_reaches_select_mode_too():
    """Select leaves the overlay passthrough unless Shift is held.

    3Dmol takes atom clicks itself there, which is what that is for -- and it
    means a middle press never reaches the overlay's own handler.  Bound on
    the viewer as well, the gesture is the same gesture in all five modes.
    """
    from delfin.dashboard.molecule_viewer import submit_manip_bootstrap_js

    body = submit_manip_bootstrap_js()
    fn = body[body.index('function bindWheelClears('):][:900]
    assert 'e.button !== 1' in fn
    assert 'clearSelection(scopeKey);' in fn
    assert 'pushPicksToPython(scopeKey);' in fn
    # Once per viewer, and it survives the overlay being deaf.
    assert '__delfinWheelClears' in fn
    # And it is wired where a viewer becomes ready.
    ready = body[body.index('function onViewerReady('):][:4200]
    assert 'bindWheelClears(scopeKey, viewerEl);' in ready


def test_past_the_minimum_tells_a_product_from_a_deformation():
    """The detector, on crafted profiles rather than on xtb: it fires only
    where the energy came down into a basin and then climbed back out.

    A monotonic climb never arms it -- its floor is the start, with nothing
    above it -- so a push climbing its first barrier is never mistaken for one
    that has left a product behind.  A basin the energy only dipped into by a
    hundredth of a kcal (a cyclohexane over-strained from its chair) is not a
    product; one it fell a kcal into after crossing a barrier (a butane pushed
    gauche to anti) is.
    """
    fell = load.PAST_A_BARRIER
    rose = load.OUT_OF_THE_BASIN

    def pm(seq):
        return load.past_the_minimum(seq, fell=fell, rose=rose)

    # Fires: a barrier crossed, a basin, and climbing out of it.
    assert pm([0, 2, 5, 1, -2, -1, 3]) == 4
    # Fires: downhill from the start into a deep basin, then out.
    assert pm([0, -1, -3, -8, -7, -6]) == 3
    # Fires: the butane gauche->anti profile measured live, product at 7.
    assert pm([-0.61, -0.57, -0.46, -0.38, -0.05, 0.16, -0.63, -0.94,
               -0.86, -0.50, -0.27, 0.57, 1.05, 3.01]) == 7
    # Silent: a monotonic climb to a bond break, no product.
    assert pm([0, 2, 5, 9, 15]) is None
    # Silent: the cyclohexane over-strain, a 0.02 kcal dip is not a basin.
    assert pm([0.57, 0.55, 1.23, 1.25, 3.00, 2.70, 10.86]) is None
    # Silent: still descending -- the floor is the last point, nothing left.
    assert pm([0, -2, -5, -9]) is None
    # Silent: a bumpy climb whose floor is the start.
    assert pm([0, 1, 0.9, 2, 1.9, 3.5]) is None


def test_a_settle_that_never_arrived_is_not_published_as_the_answer(monkeypatch):
    """A settle that ran out of iterations is a structure on its way down.

    Input: a walk whose release settle reports ``converged: False`` (the
    shape L-BFGS-B leaves behind when it stops at its iteration limit), with
    a level energy of 130 kcal/mol -- the strained, C-C-broken geometry of
    the measured ethane pull.
    Output: ``settled`` is None. The walk's own last point is kept and
    reported as what it is; nothing is published as "released, it settled".

    Measured on the base (8739066b8) through walk_under_load: ``ok`` is True
    and the settle's status -- L-BFGS-B's "STOP: TOTAL NO. OF ITERATIONS
    REACHED LIMIT" -- is carried in the dict and read by nobody, so a
    geometry still 4.87-4.90 A across its C-C with the bond broken was
    handed back as the settled structure, and the reading of the pull
    (``came back together when the load came off``) was made about a
    geometry that had not come back.
    """
    got = _replayed_walk(monkeypatch,
                         [-0.5, -0.4, -0.3, -0.2, 40.0, 90.0, 130.0, 130.0],
                         settle=130.0, converged=False)
    assert got['ok'], got['status']
    assert got['points'], 'the ramp itself was fine; only the release was not'
    assert got['settled'] is None, (
        'a settle that never arrived was published as where the structure '
        f"landed: {got['settled']}")


def test_a_release_that_ran_out_is_continued_rather_than_published(monkeypatch):
    """A release that ran out is tried again, not handed back as the answer.

    Input: a walk whose release reports ``converged: False`` -- the shape
    L-BFGS-B leaves behind when it stops at its iteration limit -- and lands
    on two different structures, one per release.
    Output: the release is asked twice (``releases`` is 2, not 1), and the
    answer published is the second one.

    Measured on the base (8739066b8) through walk_under_load: the release is
    asked once, and that one non-converged geometry is what ``settled``
    holds.  L-BFGS-B keeps an energy for where it stopped, so the walk had no
    way to tell a structure that arrived from one still on its way down --
    and the reading of the pull ("came back together when the load came off")
    was made about the latter.
    """
    got = _replayed_walk(
        monkeypatch, [-0.5, -0.4, -0.3, -0.2, 40.0, 90.0, 130.0, 130.0],
        settle=1.0, converged=False)
    assert got['ok'], got['status']
    assert got['releases'] == 2, got['releases']


def test_the_release_is_continued_from_where_it_stopped(monkeypatch):
    """The continuation starts from the geometry the first release reached.

    Input: a stand-in release that stops 1.5 A short the first time and
    arrives the second, recording the geometry it was handed.
    Output: the second release is asked from the first one's geometry, not
    from the top.

    Resuming from the top would be a second attempt, not a continuation: the
    budget spent getting there is spent again, and a walk that only just
    missed would never finish on a slow machine and always would on a fast
    one -- which is the flakiness this package is about.
    """
    from delfin.dashboard import climb as _climb

    asked = []

    class _Loaded:
        engine = None
        bohr = np.zeros((4, 3))

    def _release(loaded, bohr, forces, should_stop=None, **kw):
        here = np.asarray(bohr, dtype=float).copy()
        asked.append(here)
        if should_stop is not None and should_stop():
            # What the real relax_under_load hands back when the walk is
            # stopped: the geometry reached, ``stopped`` set, not converged.
            return {'ok': True, 'bohr': here, 'energy': -0.01, 'gradients': 1,
                    'converged': False, 'stopped': True}
        moved = here.copy()
        moved[3] = here[0] + np.array([1.5 / _climb.BOHR, 0.0, 0.0])
        arrived = len(asked) > 1
        return {'ok': True, 'bohr': moved, 'energy': -0.01, 'gradients': 3,
                'converged': arrived, 'stopped': False}

    monkeypatch.setattr(load, 'relax_under_load', _release)
    start = np.zeros((4, 3))
    got = load.settle_with_the_load_off(_Loaded(), start, should_stop=None)
    assert len(asked) == 2, asked
    assert np.allclose(asked[1], asked[0] + np.array(
        [[0, 0, 0], [0, 0, 0], [0, 0, 0], [1.5 / _climb.BOHR, 0, 0]]))
    assert got['converged'] is True

    # And a stop is handed straight back: no continuation on a walk the user
    # ended, because there the geometry reached is the answer.
    asked.clear()
    stopped = load.settle_with_the_load_off(
        _Loaded(), start, should_stop=lambda: True)
    assert len(asked) == 1, asked
    assert stopped.get('stopped') is True


def test_a_settle_with_no_answer_for_the_start_is_not_a_settled_answer(monkeypatch):
    """The walk survives a method that has no answer for the unloaded start.

    Input: engine_answers=False -- every energy call raises, the single point
    on the structure as it was handed over included -- with a walk whose
    levels settle normally.
    Output: the walk completes; each point's energy is 0.0 (there is no
    reference to be relative to) and no TypeError comes out of the release.

    Measured on the base (8739066b8): ``first`` is None there and the
    release settle computed ``float(free['energy']) - first``, so a pull
    that got as far as releasing the load raised
    ``TypeError: unsupported operand type(s) for -: 'float' and 'NoneType'``
    -- the one number the walk exists to report, lost to a subtraction.
    """
    got = _replayed_walk(monkeypatch,
                         [-0.5, -0.4, -0.3, -0.2, 40.0, 90.0, 130.0, 130.0],
                         engine_answers=False)
    assert got['ok'], got['status']
    assert [one['energy'] for one in got['points']] == [0.0] * len(got['points'])
    assert got['settled'] is not None, 'the release still happened'
    assert got['settled']['energy'] == pytest.approx(0.0)


def _replayed_walk(monkeypatch, energies, settle=None, *, converged=True,
                   engine_answers=True):
    """walk_under_load on a butane whose levels settle at *energies*.

    The engine and the per-level relaxation are replaced, so each level's
    plain energy is the next value (kcal/mol against the unloaded start) and
    nothing moves; after the levels the release settle returns *settle*
    (default: the lowest value). Eight levels from 3 to 90 kcal/mol/A, the
    ramp of test_a_push_stops_at_a_conformational_product_not_past_it.

    *converged* is what the stand-in release reports about whether it arrived
    -- a level is never asked, so only the release consumes it.  A call is a
    release when it carries a ``reach``; a level does not, it uses the
    default trust region.  ``got['releases']`` is how many the walk asked for,
    which is what tells a single published release from one that was
    continued.  *engine_answers=False* is a method with no answer at all --
    the unloaded start included, which is the case the walk has to survive
    without a reference energy to be relative to.
    """
    from delfin.dashboard import climb as _climb

    levels = iter(energies)
    rest = min(energies) if settle is None else settle
    kcal = _climb.HARTREE_IN_KCAL
    seen = {'releases': 0}

    class _Engine:
        def __call__(self, bohr):
            if not engine_answers:
                raise RuntimeError('the SCF did not converge')
            return 0.0, np.zeros_like(np.asarray(bohr, dtype=float))

    class _FakeLoaded:
        def __init__(self, symbols, numbers, angstrom, *more):
            self.bohr = np.asarray(angstrom, dtype=float) / _climb.BOHR
            self.engine = _Engine()

        def close(self):
            pass

    def _settles(loaded, bohr, forces, **kw):
        releases = 'reach' in kw
        seen['releases'] += 1 if releases else 0
        return {'ok': True, 'bohr': np.asarray(bohr, dtype=float),
                'energy': (rest if releases else next(levels, rest)) / kcal,
                'gradients': 1, 'converged': converged if releases else True,
                'stopped': False}

    monkeypatch.setattr(load, '_Loaded', _FakeLoaded)
    monkeypatch.setattr(load, 'relax_under_load', _settles)
    butane = ("4\nbutane\nC 0 0 0\nC 1.5 0 0\nC 2.0 1.4 0\n"
              "C 3.5 1.4 0.3\n")
    got = load.walk_under_load(
        butane, [{'atom': 0, 'vector': (0.0, 0.0, -6.0)},
                 {'atom': 3, 'vector': (0.0, 0.0, 6.0)}],
        'gfn2', steps=8, force_from=3.0, force_to=90.0)
    got['releases'] = seen['releases']
    return got


def test_a_walk_that_runs_downhill_from_the_start_still_stops_at_the_product(
        monkeypatch):
    """A product whose sampled barrier was low is still the product.

    Input: the level energies of a real run (kcal/mol against the unloaded
    start, 2026-10-16, GFN2, four xtb threads): -0.590, -0.385, -0.144,
    -0.920, -0.396, 1.683, 5.458, 14.682.
    Output: the walk stops at the floor (level 4 of 8, -0.920) and says so in
    ``reached``.

    The highest level before the floor, -0.144, is 0.776 kcal/mol above it:
    the eight-level ramp samples the gauche-anti barrier wherever its levels
    happen to land, and with four xtb threads that level scatters by about a
    kcal between runs of the same input.
    """
    got = _replayed_walk(monkeypatch, [-0.590297, -0.385281, -0.144176,
                                       -0.920086, -0.39622, 1.682914,
                                       5.458062, 14.681581])
    assert got['reached'] is not None, 'the ramp ran past the product minimum'
    assert got['reached']['energy'] == pytest.approx(-0.920086, abs=1e-4)
    assert len(got['points']) < 8, [p['energy'] for p in got['points']]


def test_a_product_above_the_reactant_is_still_a_product(monkeypatch):
    """The floor that matters is the one after the barrier, not the lowest.

    Input: the level energies of the run that failed
    test_a_push_stops_at_a_conformational_product_not_past_it in CI (4-vCPU
    runner, conda-forge xtb 6.7.1, after PR #278), as reproduced locally on
    4 CPUs: -0.582, -0.228, 0.118, -0.408, -0.183, 1.176, 7.075, 18.152.
    Output: the walk stops at level 4 (-0.408), the basin after the barrier
    at level 3, instead of running all eight levels.

    past_the_minimum took the lowest energy of the whole walk as the floor.
    Here that is the first level, the reactant under the gentlest load
    (-0.582), not the product: in some runs the gauche-to-anti level settles
    0.4 to 0.5 kcal/mol higher than in others, above the first level, and
    the detector then waited for the walk to climb out of a reactant basin it
    had already left. 4 of 53 walks on 4 CPUs ran past the product this way.
    """
    got = _replayed_walk(monkeypatch, [-0.582, -0.228, 0.118, -0.408, -0.183,
                                       1.176, 7.075, 18.152])
    assert got['reached'] is not None, 'the ramp ran past the product minimum'
    assert got['reached']['energy'] == pytest.approx(-0.408, abs=1e-6)
    assert len(got['points']) < 8, [p['energy'] for p in got['points']]


def test_an_unrelaxed_start_is_not_a_barrier_the_walk_came_down(monkeypatch):
    """A walk that only relaxes and then climbs has no product to stop at.

    Input: levels that fall 3 kcal/mol below the unloaded start -- the
    structure as the user handed it over, before anything relaxed it -- and
    then climb without a dip: -3.0, -3.1, -1.5, 0.5, 3.0, 6.0, 10.0, 15.0.
    Output: no ``reached``; the ramp runs on, because it has not crossed
    anything.

    Counting the start as a peak the walk came down from (the arming used
    since PR #278) declared the relaxed reactant a product as soon as the
    first barrier climb rose a kcal above it, and stopped the push before
    the reaction it was set up to drive.
    """
    got = _replayed_walk(monkeypatch, [-3.0, -3.1, -1.5, 0.5, 3.0, 6.0, 10.0,
                                       15.0], settle=-3.1)
    assert got['reached'] is None, (
        'the relaxation of the start was taken for a crossed barrier: '
        f"{got['reached']['energy']}")
    assert len(got['points']) == 8


@_needs_xtb
def test_a_push_stops_at_a_conformational_product_not_past_it():
    """A reaction that leaves the bonding alone -- a butane pushed from gauche
    over its torsion barrier to anti -- has a product minimum and no bond to
    break, so the graph watch cannot stop the ramp.  Left to run it strains
    the anti product level after level; measured live, an eighteen-level ramp
    reached anti at about 12 kcal/mol/A and then climbed 23 kcal/mol past it.

    The energy watch stops it at the product: the ramp ends a level or two
    past the minimum instead of at the far end, `reached` names where, and the
    structure released from the load is the anti product rather than the
    over-strained wreck the old ramp settled from.

    Eight levels, not eighteen: the historical measurement was taken on the
    eighteen-level ramp, but the answer it describes -- the stop at the
    product -- arrives within six (measured: 6 of 8 levels, the same
    `reached` and the same anti settle), and the eighteen-level run measured
    83 s on an idle node, which is past the 300 s SLURM ceiling once the
    suite's sixteen parallel pytest processes take their share.  The
    assertion the ramp cannot talk its way out of is unchanged: the walk
    must stop WELL SHORT of what it was offered, and settle at anti.
    """
    rdkit = pytest.importorskip('rdkit')
    from rdkit import Chem
    from rdkit.Chem import AllChem, rdMolTransforms
    from delfin.dashboard import gfn_optimize as gfn

    mol = Chem.AddHs(Chem.MolFromSmiles('CCCC'))
    AllChem.EmbedMolecule(mol, randomSeed=3)
    AllChem.MMFFOptimizeMolecule(mol)
    carbons = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() == 'C']
    conf = mol.GetConformer()
    rdMolTransforms.SetDihedralDeg(conf, *carbons, 62.0)   # gauche
    rows = [f"{a.GetSymbol()} {conf.GetAtomPosition(a.GetIdx()).x:.4f} "
            f"{conf.GetAtomPosition(a.GetIdx()).y:.4f} "
            f"{conf.GetAtomPosition(a.GetIdx()).z:.4f}" for a in mol.GetAtoms()]
    xyz = f"{len(rows)}\nbutane gauche\n" + "\n".join(rows)

    got = load.walk_under_load(
        xyz, [{'atom': carbons[0], 'vector': (0.0, 0.0, -6.0)},
              {'atom': carbons[3], 'vector': (0.0, 0.0, 6.0)}],
        'gfn2', steps=8, force_from=3.0, force_to=90.0)
    assert got['ok'], got['status']

    # No bond changed -- it is a conformational reaction.
    assert got['gave'] is None, got['gave']
    # But it reached a product minimum and stopped there, well short of the
    # levels it was offered.
    assert got['reached'] is not None, 'the ramp ran past the product minimum'
    assert len(got['points']) < 8, len(got['points'])

    # The kept structure -- released from the load -- is the anti product,
    # near 180 degrees, not a strained gauche near 62.
    settled = got['settled']
    assert settled is not None
    here = np.asarray(gfn.coordinates_of(settled['xyz'])).reshape(-1, 3)
    b0 = here[carbons[0]] - here[carbons[1]]
    b1 = here[carbons[2]] - here[carbons[1]]
    b2 = here[carbons[3]] - here[carbons[2]]
    b1n = b1 / np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1n) * b1n
    w = b2 - np.dot(b2, b1n) * b1n
    import math
    ang = abs(math.degrees(math.atan2(np.dot(np.cross(b1n, v), w),
                                      np.dot(v, w))))
    assert ang > 150.0, ('settled at %.0f deg, not anti' % ang)


@_needs_xtb
def test_the_kept_structure_does_not_depend_on_how_hard_the_ramp_ends():
    """Where the ramp stops must not decide whether a bond looks broken.

    Every level of the walk is a minimum of the *loaded* surface, and the
    settle starts from the last one.  Which basin that start belongs to is what
    decides the answer, and the ramp's last level is a property of the force it
    was asked for rather than of the molecule: measured on this ethane under
    GFN2, a ramp to 200 kcal/mol/A settles at 1.521 A and -0.2 kcal/mol, one to
    240 settles at 6.689 A and +130.2 -- the same molecule, the same arrows,
    and one of them says the bond is gone.  A range of hard ramps has to give
    one answer, or the reported structure is an artefact of where the ceiling
    was set.

    So when the loaded end settles as more than one piece, the settle is asked
    again from the last level before the bond graph changed, and a start that
    recombines wins (under_load.settle_the_load_off).
    """
    import numpy as np

    def kept(force_to):
        got = load.walk_under_load(
            _ETHANE,
            [{'atom': 0, 'vector': (0.0, 0.0, 1.0)},
             {'atom': 1, 'vector': (0.0, 0.0, -1.0)}],
            'gfn2', steps=10, whole=True, force_to=force_to)
        assert got['ok'], got['status']
        rested = got['settled']
        assert rested is not None, 'the load was never taken off'
        rows = [one.split() for one in rested['xyz'].splitlines()[2:]
                if one.strip()]
        a = np.array([float(v) for v in rows[0][1:4]])
        b = np.array([float(v) for v in rows[1][1:4]])
        return float(np.linalg.norm(a - b)), rested['energy']

    # The ceilings measured to land in the flip region on the unfixed walk:
    # over six walks each, 240 settled apart 2 times, 260 and 280 four times,
    # and 300 three times, while 200 and 220 never did.  A sweep that includes
    # only ceilings which never flip would pass on the unfixed walk.
    #
    # The two most reliable of those are kept and the other two dropped, and
    # the reason is wall clock rather than chemistry: each ceiling costs one
    # ramp plus two settles, about 30 s on the machine this was measured on,
    # and the mutation gate that judges this test gives each mutant 300 s.  At
    # four ceilings the test alone takes 125 s of that (measured), so a mutant
    # which defeats the settle -- exactly the kind this test exists to catch --
    # cannot finish inside its window, and the duty reported "not measured"
    # rather than a verdict.  Two ceilings cut the test to roughly half while
    # keeping the pair that flipped most often on the unfixed walk.
    answers = {ceil: kept(ceil) for ceil in (260, 280)}

    # One answer across the range, which is the point.
    distances = {round(d, 2) for d, _e in answers.values()}
    assert distances == {1.52}, answers
    # And it is the recombined minimum, not a strain quoted as a product.
    for force_to, (distance, energy) in answers.items():
        assert distance < 1.8, (force_to, distance)
        assert abs(energy) < 5.0, (force_to, energy)


# ---------------------------------------------------------------------------
# Which settle wins, and whether a second one is asked at all
# ---------------------------------------------------------------------------
# Above, the settle is built on a real ethane because the numbers are the
# point.  Which start wins is a question about the walk's policy, so these
# drive walk_under_load with a molecule whose energy surface is written down:
# a diatomic along z whose energy depends only on the C-C distance, and whose
# minimiser is a real descent on that surface.  Everything else the walk does
# -- the ramp, the graph watch, the settle call, the structure and energy it
# reports -- is the code in delfin/dashboard/under_load.py, unpatched.
#
# That is what makes the question answerable without xtb: a settle's answer is
# decided by the basin its start belongs to, and here that is geometry.

#: :data:`gfn_optimize.BOND_STARTS_AT` against two carbon radii: past this the
#: module's own test calls the two atoms two pieces.
_CC_APART = 1.3 * (0.76 + 0.76)


def _surface(wells, d):
    """The energy at *d* A on a surface made of parabolic wells."""
    return min(energy + k * (d - centre) ** 2
               for centre, energy, k in wells)


def _downhill(wells, start, pull=0.0):
    """Where a minimiser starting at *start* A lands, and what it lands at."""
    def biased(d):
        return _surface(wells, d) - pull * d

    step = 0.002
    here, value = float(start), biased(start)
    for _ in range(20000):
        down = biased(here - step)
        up = biased(here + step)
        if down < value and down <= up:
            here, value = here - step, down
        elif up < value:
            here, value = here + step, up
        else:
            break
    return here, _surface(wells, here)


def _walk_a_diatomic(monkeypatch, wells, *, ramp, force_from=60.0,
                     force_to=240.0, steps=6, calls=None,
                     arrives=lambda start: True, no_first_energy=False):
    """walk_under_load on the diatomic, reporting what each settle did.

    *ramp* is the C-C distance each level of the walk relaxes to, one per
    level -- the walk's own trajectory, handed over so the levels land where
    the case needs them.  What a settle does with a start is not handed over:
    every settle is a descent on *wells*, biased by the force it is given.
    *calls* is appended to, one entry per settle start asked.
    *arrives* answers, for the C-C distance a settle started from, whether
    that settle arrives -- what L-BFGS-B's ``success`` says of a real one; a
    settle that does not arrive stops halfway down, as one that ran out of
    iterations does.  *no_first_energy* makes the method refuse the unloaded
    structure, as a self-consistent field that does not converge there does.
    """
    from delfin.dashboard import climb as _climb

    asked = calls if calls is not None else []
    levels = iter(ramp)

    def _document(d):
        return _climb.xyz_document(['C', 'C'],
                                   np.array([[0.0, 0.0, 0.0],
                                             [0.0, 0.0, d]]))

    class _Engine:
        def __call__(self, bohr):
            if no_first_energy:
                raise RuntimeError('no SCF convergence')
            return 0.0, np.zeros_like(np.asarray(bohr, dtype=float))

    class _FakeLoaded:
        symbols = ['C', 'C']

        def __init__(self, symbols, numbers, angstrom, *more):
            self.bohr = np.asarray(angstrom, dtype=float) / _climb.BOHR
            self.engine = _Engine()

        def close(self):
            pass

    def _place(bohr, d):
        """*bohr* with the two atoms *d* A apart along z.

        Along the axis from the first atom, so the distance is readable off
        the document the walk hands back -- which is what the assertions
        below check, and what :func:`climb.pieces_in` judges.
        """
        out = np.asarray(bohr, dtype=float).copy()
        out[1] = out[0] + np.array([0.0, 0.0, d / _climb.BOHR])
        return out

    def _apart(bohr):
        where = np.asarray(bohr, dtype=float)
        return float(np.linalg.norm(where[1] - where[0]) * _climb.BOHR)

    def _relax(loaded, bohr, forces, *, reach=None, should_stop=None):
        landed = next(levels, None)
        if landed is None:
            landed = _apart(bohr)
        return {'ok': True, 'bohr': _place(bohr, landed),
                'energy': _surface(wells, landed) / _climb.HARTREE_IN_KCAL,
                'gradients': 1, 'converged': True}

    def _settle(loaded, start, also_from=None, *, reach=None,
                should_stop=None):
        here = _apart(start)
        asked.append(round(here, 3))
        landed, energy = _downhill(wells, here)
        arrived = bool(arrives(here))
        if not arrived:
            landed = here + 0.5 * (landed - here)
            energy = _surface(wells, landed)
        out = _place(start, landed)
        return {'ok': True, 'bohr': out,
                'energy': energy / _climb.HARTREE_IN_KCAL, 'gradients': 1,
                'converged': arrived}

    monkeypatch.setattr(load, '_Loaded', _FakeLoaded)

    def _settling(loaded, start, forces, *, reach=None, should_stop=None):
        """One descent: a load moves the geometry, no load settles it.

        The walk calls both; the settle is always the zero-force call, which
        is why one function stands in for both and the policy above it --
        which start wins, and whether a second is asked -- is the code under
        test rather than something this file re-implements.
        """
        if not np.any(forces):
            return _settle(loaded, start)
        return _relax(loaded, start, forces)

    monkeypatch.setattr(load, 'relax_under_load', _settling)
    got = load.walk_under_load(
        _document(1.52),
        [{'atom': 0, 'vector': (0.0, 0.0, 1.0)},
         {'atom': 1, 'vector': (0.0, 0.0, -1.0)}],
        'gfn2', steps=steps, force_from=force_from, force_to=force_to)
    return got, asked


def test_a_product_above_the_reactant_is_the_one_kept(monkeypatch):
    """The product loses on energy, and must still be the structure kept.

    Input: a walk whose load opens the structure to 2.20 A -- past the
    covalent criterion, so the ramp records a break -- and a surface with two
    bonded minima: the reactant at 1.40 A, and the product at 1.87 A sitting
    8 kcal/mol ABOVE it.  Both are one piece; a ring opened to a diradical
    that stays bonded is this shape, and so is an electrocyclic product.

    Output: the product, 1.87 A and +8.0 kcal/mol.

    On the base the settle kept whichever start landed lower, so the pre-break
    start won with the reactant at 1.40 A and 0.0 -- the walk's product was
    discarded and reported under the product's name.  Measured on the base:
    1.40 A and 0.0 kcal/mol.
    """
    wells = [(1.40, 0.0, 60.0), (1.87, 8.0, 60.0)]
    got, asked = _walk_a_diatomic(monkeypatch, wells,
                                  ramp=[1.45, 1.55, 1.70, 2.20, 2.35],
                                  force_to=200.0)

    assert got['ok'], got['status']
    assert got['gave'] is not None, 'the ramp never recorded the break'
    rested = got['settled']
    assert rested is not None, 'the load was never taken off'
    rows = [one.split() for one in rested['xyz'].splitlines()[2:] if one.strip()]
    apart = float(rows[1][3]) - float(rows[0][3])
    assert apart == pytest.approx(1.87, abs=0.02), apart
    assert rested['energy'] == pytest.approx(8.0, abs=0.1), rested['energy']


def test_a_settle_that_lands_on_the_shelf_is_released_from_the_near_side(
        monkeypatch):
    """The case the second start exists for, and the control for the fix.

    Input: the ethane's measured surface -- the recombined minimum at 1.52 A
    and the shelf at 6.7 A, 130 kcal/mol up, with the ridge at 4.74 -- and a
    ramp whose last level sits on the shelf.

    Output: 1.52 A.  A start that has the pieces apart cannot answer whether
    the pieces recombine, so the pre-break start is asked; it is the one that
    finds the recombined minimum.  This holds on the base as well and is here
    so the fix cannot buy the product by abandoning the second start: it is
    the behaviour that must survive.
    """
    wells = [(1.52, 0.0, 20.0), (6.7, 130.0, 20.0)]
    got, asked = _walk_a_diatomic(monkeypatch, wells,
                                  ramp=[1.60, 1.90, 2.60, 4.80, 6.50],
                                  force_to=240.0)

    assert got['ok'], got['status']
    rested = got['settled']
    assert rested is not None, 'the load was never taken off'
    rows = [one.split() for one in rested['xyz'].splitlines()[2:] if one.strip()]
    apart = float(rows[1][3]) - float(rows[0][3])
    assert apart == pytest.approx(1.52, abs=0.02), apart
    assert len(asked) == 2, asked


def test_a_walk_that_broke_nothing_is_settled_once(monkeypatch):
    """Nothing broke, so there is no second basin to ask about.

    Input: a ramp on a surface whose one minimum stays inside the covalent
    criterion -- 1.40 A stretching to 1.75 A, still bonded by the module's own
    test -- so the graph watch records nothing giving.

    Output: one settle, from the loaded end.  A ring flip or a torsion turned
    over has no pre-break level, and asking a second start there spends a
    relaxation to re-find the minimum the first one already has.  On the base
    both starts were asked regardless: measured, two settles for a walk that
    broke nothing.
    """
    wells = [(1.40, 0.0, 40.0)]
    got, asked = _walk_a_diatomic(monkeypatch, wells,
                                  ramp=[1.45, 1.50, 1.56, 1.62],
                                  force_to=120.0, steps=4)

    assert got['ok'], got['status']
    assert got['gave'] is None, got['gave']
    assert got['settled'] is not None, 'the load was never taken off'
    assert len(asked) == 1, asked


def _apart_in(rested):
    """The C-C distance of a settled diatomic, in A."""
    rows = [one.split() for one in rested['xyz'].splitlines()[2:] if one.strip()]
    return float(rows[1][3]) - float(rows[0][3])


def test_a_settle_that_did_not_arrive_is_not_published(monkeypatch):
    """A release still on its way down is not where the structure landed.

    Input: the ethane's surface (recombined at 1.52 A, shelf at 6.7 A) and a
    ramp that ends on the shelf -- but neither settle arrives: L-BFGS-B ran
    out of iterations from both starts ("STOP: TOTAL NO. OF ITERATIONS
    REACHED LIMIT", ``success`` False), the case measured on a real ethane at
    4.87-4.90 A and +130 kcal/mol, published as the settled structure.

    Output: nothing settled.  The walk keeps its loaded points and says
    nothing about where the load came off to, which is a smaller claim than
    a broken bond that was only mid-journey.  Before: the loaded end's
    unfinished geometry was published.
    """
    wells = [(1.52, 0.0, 20.0), (6.7, 130.0, 20.0)]
    got, asked = _walk_a_diatomic(monkeypatch, wells,
                                  ramp=[1.60, 1.90, 2.60, 4.80, 6.50],
                                  force_to=240.0, arrives=lambda start: False)

    assert got['ok'], got['status']
    assert got['gave'] is not None, 'the ramp never recorded the break'
    assert got['settled'] is None, got['settled']
    assert len(asked) == 2, asked


def test_a_near_side_that_arrived_wins_over_a_loaded_end_that_did_not(
        monkeypatch):
    """Only a settle that arrived is an answer, from either start.

    Input: a surface whose only minimum is the shelf at 6.7 A; the loaded
    end's settle runs out of iterations halfway down (6.6 A), the near
    side's arrives -- on the shelf too, two pieces, so the "it recombined"
    rule does not pick it.

    Output: the near side's 6.7 A, the only settle that arrived.  Before:
    the loaded end's unfinished 6.6 A was published.
    """
    got, asked = _walk_a_diatomic(monkeypatch, [(6.7, 130.0, 20.0)],
                                  ramp=[1.60, 1.90, 2.60, 4.80, 6.50],
                                  force_to=240.0,
                                  arrives=lambda start: start < 4.0)

    assert got['gave'] is not None, 'the ramp never recorded the break'
    rested = got['settled']
    assert rested is not None, 'the settle that arrived was dropped'
    assert _apart_in(rested) == pytest.approx(6.7, abs=0.02), rested['xyz']
    assert len(asked) == 2, asked


def test_a_walk_whose_start_has_no_energy_still_reports_its_settle(
        monkeypatch):
    """No energy for the unloaded structure is no zero, not a crash.

    Input: the method refuses the structure as it was handed over (a
    self-consistent field that does not converge there), so the walk has no
    zero to quote energies against; every level already reports 0.0 for
    that reason.

    Output: the walk completes and the settled structure is reported, its
    energy 0.0 like every level's.  Before: ``float(free['energy']) - first``
    with ``first`` None raised ``TypeError`` out of the walk.
    """
    got, _asked = _walk_a_diatomic(monkeypatch, [(1.40, 0.0, 40.0)],
                                   ramp=[1.45, 1.50, 1.56, 1.62],
                                   force_to=120.0, steps=4,
                                   no_first_energy=True)

    assert got['ok'], got['status']
    assert got['settled'] is not None, 'the load was never taken off'
    assert got['settled']['energy'] == 0.0, got['settled']
    assert _apart_in(got['settled']) == pytest.approx(1.40, abs=0.02)


def test_an_unreadable_shelf_keeps_the_loaded_end(monkeypatch):
    """When the pieces cannot be counted, the loaded end is not overruled.

    A control -- green on main as well, where the loaded end's is the only
    settle.  With ``climb.pieces_in`` unable to answer, ``settled_pieces``
    says 0, "cannot be said", and that is no reason to prefer the near side.

    Input: a break on a surface with the reactant at 1.40 A and a product at
    1.87 A; the loaded end settles into the product, the near side's start
    into the reactant.  Output: the loaded end's 1.87 A.
    """
    def _cannot_count(*_a, **_k):
        raise RuntimeError('no bonding table')

    monkeypatch.setattr(load._climb, 'pieces_in', _cannot_count)
    got, asked = _walk_a_diatomic(monkeypatch,
                                  [(1.40, 0.0, 60.0), (1.87, 8.0, 60.0)],
                                  ramp=[1.45, 1.55, 1.70, 2.20, 2.35],
                                  force_to=200.0)

    assert got['gave'] is not None, 'the ramp never recorded the break'
    assert got['settled'] is not None
    assert _apart_in(got['settled']) == pytest.approx(1.87, abs=0.02)


@_needs_xtb
def test_a_real_release_that_runs_out_of_iterations_is_not_published(
        monkeypatch):
    """The measured defect, on the real minimiser and the real ethane.

    Every release is held to three L-BFGS-B iterations: the budget runs out
    with the pieces still on their way back (the audit measured 4.87-4.90 A
    and +130 kcal/mol published that way).  Output: no settled structure.
    Before: the unfinished one was published.
    """
    real = load.relax_under_load

    def _short(loaded, bohr, forces, **kw):
        if not np.any(forces):
            kw['steps'] = 3
        return real(loaded, bohr, forces, **kw)

    monkeypatch.setattr(load, 'relax_under_load', _short)
    got = load.walk_under_load(
        _ETHANE, [{'atom': 0, 'vector': (0.0, 0.0, 1.0)},
                  {'atom': 1, 'vector': (0.0, 0.0, -1.0)}],
        'gfn2', steps=10, force_to=260.0)

    assert got['ok'], got['status']
    assert got['gave'] is not None, 'the ramp never broke the C-C'
    assert got['settled'] is None, got['settled']['xyz']


@_needs_xtb
def test_a_relaxation_says_whether_it_arrived():
    """``converged`` is the minimiser's success, and a stop is not one."""
    from delfin.dashboard import climb as _climb
    found = _climb._elements(_ETHANE)
    stretched = np.asarray(found['angstrom'], dtype=float).copy()
    stretched[1, 2] -= 0.6
    loaded = load._Loaded(found['symbols'], found['numbers'], stretched,
                          'gfn2', 0, 0, None, 1)
    try:
        zero = np.zeros_like(loaded.bohr)
        cut = load.relax_under_load(loaded, loaded.bohr, zero, steps=2,
                                    reach=load.SETTLE_REACH)
        whole = load.relax_under_load(loaded, loaded.bohr, zero,
                                      reach=load.SETTLE_REACH)
        stopped = load.relax_under_load(loaded, loaded.bohr, zero,
                                        reach=load.SETTLE_REACH,
                                        should_stop=lambda: True)
    finally:
        loaded.close()

    assert cut['ok'] and cut['converged'] is False, cut['status']
    assert whole['ok'] and whole['converged'] is True, whole['status']
    assert stopped['converged'] is False, stopped['status']
