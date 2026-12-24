"""A headless AFIR push must end in a *checked* saddle, not an estimate.

Red on the base for the reason each test names: ``delfin.dashboard.push_ts``
does not exist there -- the editor's push loop (structure_editor.py, the
``_push_once`` closure at 13750) was the only AFIR implementation and it
cannot be called without building the whole dashboard.  Every xtb-shaped
call here is a fake; no xtb or ORCA runs.

Geometries use the real bond rule: H-H is bonded under
:func:`gfn_optimize.bond_graph` while the distance is below
1.3 * (0.31 + 0.31) = 0.806 A, so a push apart from 0.75 A *crosses* and one
that stays below does not.

The control, which passes on the base and the branch, is
tests/test_the_push_spring_subtracted_is_the_one_measured.py.
"""

import math

import pytest

KCAL = 627.5094740630558  # delfin.common.units.HARTREE_TO_KCAL_MOL


def xyz_h2(bond=0.75):
    return f"2\n\nH 0.0 0.0 0.0\nH {bond:.6f} 0.0 0.0\n"


def bond_of(xyz):
    """The H-H distance of one of this file's two-hydrogen structures."""
    from delfin.dashboard import gfn_optimize as gfn
    rows = [l.split() for l in gfn.atom_lines(xyz)]
    return math.dist([float(x) for x in rows[0][1:4]],
                     [float(x) for x in rows[1][1:4]])


def push_ts():
    from delfin.dashboard import push_ts as m
    return m


class FakeXtb:
    """optimize_with_gfn stand-in: records every call, answers like xtb.

    It prices a pushed point the way xtb does -- the molecule's own energy
    plus the restraint spring k*d^2 in Bohr -- which is the same arithmetic
    :func:`gfn_optimize.restraint_energy` reproduces from the very
    constraints list (that agreement is pinned on the real function by the
    control test).  The bond covers *move* of the gap to the target per step.
    """

    def __init__(self, bond_energy=None, move=0.5, leap_above=None,
                 leap_to=1.2):
        self.bond_energy = bond_energy or (lambda d: -1.15 + 0.10 * d)
        self.move = move
        #: pushes with model force above this kcal/mol/A leap past a crossing
        self.leap_above = leap_above
        self.leap_to = leap_to
        self.calls = []

    def __call__(self, xyz, method, **kw):
        from delfin.dashboard import gfn_optimize as gfn
        now = bond_of(xyz)
        self.calls.append({'xyz': xyz, 'method': method, **kw})
        cons = kw.get('constraints') or ()
        single = kw.get('optimise') is False
        if single or not cons:
            return {'ok': True, 'xyz': xyz, 'energy': self.bond_energy(now)}
        entry = cons[0]
        target, k = float(entry['value']), float(entry['force'])
        if self.leap_above is not None and k > gfn.push_constant(
                self.leap_above):
            new = now + self.leap_to
        else:
            new = now + self.move * (target - now)
        gap_bohr = (target - new) / gfn.BOHR_IN_ANGSTROM
        return {'ok': True, 'xyz': xyz_h2(new),
                'energy': self.bond_energy(new) + k * gap_bohr ** 2}


def test_the_push_ramps_the_editors_geometric_force_ramp():
    """Forces, targets and call shape match the editor's loop exactly.

    The editor's numbers (structure_editor.py:13746-13762): first force
    PUSH_FORCE_FROM, growth (TO/FROM)**(1/(steps-1)), every later force the
    previous times the growth; each point a mode-'push' constraint whose
    constant is push_constant(force) and whose value is the coordinate a
    reach ahead of where it stands *now*; the call carries max_steps
    SCAN_CYCLES and timeout=None.  A mutant that ramps linearly, starts at
    TO, or holds one fixed target instead of moving it up each step fails.
    """
    m = push_ts()
    from delfin.dashboard import gfn_optimize as gfn
    fake = FakeXtb(move=0.2)          # small steps: no fall-through here
    path = m.push_path(xyz_h2(0.75), [((0, 1), 'apart')], steps=4,
                       optimize=fake)
    forces = [p['force'] for p in path[1:]]
    growth = (gfn.PUSH_FORCE_TO / gfn.PUSH_FORCE_FROM) ** (1.0 / 3.0)
    assert forces[0] == gfn.PUSH_FORCE_FROM
    assert forces[1] == pytest.approx(gfn.PUSH_FORCE_FROM * growth, rel=1e-12)
    assert forces[2] == pytest.approx(gfn.PUSH_FORCE_FROM * growth ** 2,
                                      rel=1e-12)
    assert forces[3] == pytest.approx(gfn.PUSH_FORCE_TO, rel=1e-9)
    assert path[0]['force'] == 0.0 and path[0]['restraint_energy'] == 0.0
    pushed = [c for c in fake.calls
              if (c.get('constraints') or ()) and c.get('optimise') is not False]
    assert len(pushed) == 4
    for call, force in zip(pushed, forces):
        entry = call['constraints'][0]
        assert entry['mode'] == 'push'
        assert entry['force'] == pytest.approx(gfn.push_constant(force))
        # The target sits a reach ahead of THIS step's starting bond -- a
        # stale target copied from step 1 fails here.
        assert entry['value'] == pytest.approx(
            bond_of(call['xyz']) + gfn.PUSH_REACH, rel=1e-12)
        assert call['max_steps'] == m.SCAN_CYCLES
        assert call['timeout'] is None


def test_the_highest_point_is_taken_without_the_restraint():
    """The estimate is max(energy - restraint_energy), not max(energy).

    Built so the two disagree: the fake covers only 5% of the gap per step,
    so the spring (proportional to the force, which ramps 30-fold) keeps
    growing, while the molecule's own surface peaks at bond 1.0.  The raw
    biased maximum therefore sits on the last point, the unbiased maximum on
    the true top.  A mutant that hands the raw-energy maximum to the saddle
    search fails.
    """
    m = push_ts()

    def surface(bond):        # a barrier whose top is at bond 1.0 A
        return -0.80 - 0.20 * (bond - 1.0) ** 2

    fake = FakeXtb(bond_energy=surface, move=0.05)
    path = m.push_path(xyz_h2(0.75), [((0, 1), 'apart')], steps=8,
                       optimize=fake)
    assert len(path) == 9
    bonds = [bond_of(p['xyz']) for p in path]
    unbiased = [p['energy'] - p['restraint_energy'] for p in path]
    raw_top = path.index(max(path, key=lambda p: p['energy']))
    true_top = path.index(max(path, key=lambda p: p['energy']
                              - p['restraint_energy']))
    # The premise, asserted: the two maxima really differ here, or the test
    # would prove nothing.
    assert raw_top != true_top
    # And the unbiased top is the surface's top: bond nearest 1.0.
    assert bonds[true_top] == min(bonds[1:], key=lambda b: abs(b - 1.0))

    seen = {}

    def to_saddle(start, product, method, **kw):
        seen['start'] = start
        return {'ok': True, 'xyz': product, 'imaginary': {'count': 1},
                'verdict': 'a saddle', 'path': [], 'energies': [],
                'halted': False, 'status': 'a first-order saddle'}

    def joins(saddle, start, last, method, **kw):
        return {'ok': True, 'joins': 'both', 'ends': [], 'seconds': 0.0}

    got = m.push_to_saddle(xyz_h2(0.75), [((0, 1), 'apart')], steps=8,
                           optimize=fake, to_saddle=to_saddle,
                           joins_of=joins)
    assert got['estimate'] == path[true_top]['xyz']   # unbiased top, not raw
    assert seen['start'] == path[0]['xyz']   # the band starts where the push did
    assert got['joins'] == 'both' and got['ok'] is True
    assert got['barrier'] == pytest.approx(
        (unbiased[true_top] - path[0]['energy']) * KCAL, rel=1e-9)


def test_a_push_that_never_crossed_refuses_instead_of_climbing():
    """Energy keeps rising, no bonding changes: ok False and a sentence.

    H2 compressed from 0.75 A stays bonded throughout (below the 0.806 A
    bond cutoff), so its bond graph never changes; its molecule energy
    climbs linearly on top of a growing spring, so the highest point is a
    deformation, not a reaction, and nothing may reach the saddle search --
    a mutant that climbs anyway trips the empty-call assertion.
    """
    m = push_ts()
    fake = FakeXtb(bond_energy=lambda d: -1.15 - 0.2 * d, move=0.02)
    climbed = []

    def to_saddle(start, product, method, **kw):
        climbed.append(start)
        return {'ok': True, 'xyz': start}

    def joins(*a, **k):
        raise AssertionError('must not be reached')

    got = m.push_to_saddle(xyz_h2(0.75), [((0, 1), 'together')], steps=5,
                           optimize=fake, to_saddle=to_saddle,
                           joins_of=joins)
    assert got['ok'] is False
    assert got['stage'] == 'push'
    assert 'never crossed' in got['status']
    assert not climbed
    # It did push: energy rose on a path with no bonding change.
    assert len(got['push']) > 2
    assert got['push'][-1]['energy'] > got['push'][0]['energy']


def test_the_join_verdict_passes_through_and_decides_ok():
    """connects's 'joins' is the answer's 'joins'; only 'both' is ok.

    The saddle is only the transition state if stepping down its imaginary
    mode reaches both marks -- the push's start and its last point.  The
    fakes record which three structures the check was handed.
    """
    m = push_ts()
    handed = {}
    fake = FakeXtb(bond_energy=lambda d: -1.15 + 0.1 * d, move=0.25)
    path = m.push_path(xyz_h2(0.75), [((0, 1), 'apart')], steps=3,
                       optimize=fake)   # 0.75 -> 1.50: the bond breaks

    def to_saddle(start, product, method, **kw):
        handed['band'] = product
        return {'ok': True, 'xyz': 'SADDLE-XYZ', 'imaginary': {'count': 1},
                'verdict': 'v', 'path': [], 'energies': [],
                'halted': False, 'status': 'a first-order saddle'}

    def joins(saddle, start, last, method, **kw):
        handed.update(saddle=saddle, start=start, last=last)
        return {'ok': True, 'joins': 'one', 'ends': [], 'seconds': 0.1}

    def landing(xyz, *a, **k):
        # The unconstrained minimisation of where the push ended.
        if 'level' in k and not k.get('constraints'):
            return {'ok': True, 'xyz': 'LANDED-XYZ', 'energy': -1.2}
        return fake(xyz, *a, **k)

    got = m.push_to_saddle(xyz_h2(0.75), [((0, 1), 'apart')], steps=3,
                           optimize=landing, to_saddle=to_saddle,
                           joins_of=joins)
    assert handed['band'] == 'LANDED-XYZ'
    assert got['joins'] == 'one'                      # passed through
    assert got['ok'] is False                         # 'one' is not the TS
    assert 'another step' in got['status']            # saddle_joins' sentence
    assert handed['saddle'] == 'SADDLE-XYZ'
    assert handed['start'] == path[0]['xyz']
    # The band and the check both end on the minimised landing, not on the
    # last pushed (strained) point.
    assert handed['last'] == got['product'] == handed['band']
    # Result shape: path_to_saddle's documented keys are carried.
    for key in ('ok', 'xyz', 'imaginary', 'verdict', 'path', 'energies',
                'halted', 'status', 'stage', 'estimate', 'barrier', 'push',
                'joins'):
        assert key in got


def test_a_fallen_step_is_bisected_in_the_force_from_where_it_stood():
    """A coordinate that jumps > PUSH_JUMP triggers the editor's bisection.

    steps=2 puts the two forces at 8 and 240 (growth 30).  The fake settles
    any push at or below 8 and leaps 1.2 A past the crossing for anything
    stronger.  The loop must recompute the SAME step from the SAME starting
    geometry while halving the force (structure_editor.py:14055-14069: the
    lower bound stays where the step started -- bisecting from the *new*
    geometry or moving the lower bound with the halved force are the two
    mutants this pins), spend exactly PUSH_REFINE bisections, and record the
    accepted force.
    """
    m = push_ts()
    fake = FakeXtb(move=0.15, leap_above=8.0)
    path = m.push_path(xyz_h2(0.75), [((0, 1), 'apart')], steps=2,
                       optimize=fake)
    pushed = [c for c in fake.calls
              if (c.get('constraints') or ()) and c.get('optimise') is not False]
    # 1 settled step + the second tried 1 + PUSH_REFINE times.
    assert len(pushed) == 1 + 1 + m.PUSH_REFINE
    step_two = pushed[1:]
    # Bisected from where the step started: every recompute of step two was
    # asked at the identical geometry.
    assert all(c['xyz'] == step_two[0]['xyz'] for c in step_two)
    # 8 -> 240 -> 124 -> 66 -> 37: the lower bound never left the step's
    # start, so the accepted force is exactly 37.
    assert path[-1]['force'] == pytest.approx(37.0, rel=1e-12)
    # Exactly one no-force single point ran: the starting zero.
    singles = [c for c in fake.calls if c.get('optimise') is False]
    assert len(singles) == 1


def test_the_read_back_of_a_leg_is_the_editors_own_arithmetic():
    """_value_in reads distance/angle/dihedral as structure_editor's does.

    Pinned on known geometries so a silent drift in push_ts's copy of
    _value_in -- which prices the restraint and places every push target --
    fails.
    """
    m = push_ts()
    three = "3\n\nH 0.0 0.0 0.0\nH 1.0 0.0 0.0\nH 0.0 1.0 0.0\n"
    assert m._value_in(three, {'kind': 'distance', 'atoms': [0, 1]}) == 1.0
    assert m._value_in(three, {'kind': 'angle', 'atoms': [1, 0, 2]}) \
        == pytest.approx(90.0)
    assert m._value_in(three, {'kind': 'distance', 'atoms': [0, 9]}) is None
    four = ("4\n\nC 0.0 0.0 0.0\nC 1.5 0.0 0.0\nC 1.5 1.5 0.0\n"
            "C 2.5 1.5 0.9\n")
    from delfin.dashboard import gfn_optimize as gfn
    where = gfn.coordinates_of(four)
    got = m._value_in(four, {'kind': 'dihedral', 'atoms': [0, 1, 2, 3]})
    assert got == pytest.approx(gfn._dihedral(
        [tuple(where[3 * i:3 * i + 3]) for i in range(4)], 0, 1, 2, 3))


def test_a_pair_the_structure_lacks_is_said_before_anything_runs():
    """Bad legs refuse with a sentence, not a crash deep in the ramp."""
    m = push_ts()
    with pytest.raises(ValueError, match='does not have them'):
        m.legs_for([((0, 7), 'apart')], xyz_h2())
    with pytest.raises(ValueError, match="pushed 'together' or 'apart'"):
        m.legs_for([((0, 1), 'sideways')], xyz_h2())
    # 'together' leans downwards, 'apart' upwards -- the way _push_target
    # reads direction off from/to.
    apart = m.legs_for([((0, 1), 'apart')], xyz_h2(0.75))[0]
    together = m.legs_for([((0, 1), 'together')], xyz_h2(0.75))[0]
    assert apart['to'] > apart['from'] and together['to'] < together['from']
    # A distance target respects the editor's 0.2 A floor.
    assert m._push_target(xyz_h2(0.75), together) == 0.2


def _h2(d):
    return f'2\n\nH 0.0 0.0 0.0\nH {d:.6f} 0.0 0.0\n'


def test_a_landing_that_falls_back_to_the_start_runs_no_band():
    """A band between a structure and itself made ORCA abort with raw
    'orca_main/run.cpp' text; minimised back onto the start, the push has
    no reaction to offer, and says so in words."""
    m = push_ts()
    ran = []
    got = m.band_from_push(
        _h2(0.74), _h2(1.0),
        relax=lambda *a, **k: {'ok': True, 'xyz': _h2(0.75)},
        to_saddle=lambda *a, **k: ran.append(1) or {'ok': True},
        joins_of=lambda *a, **k: ran.append(2))
    assert got['ok'] is False and not ran
    assert 'falls back to the starting structure' in got['status']


def test_a_band_that_converges_on_a_second_order_point_is_not_a_success():
    """Baker-Chan 24: the band converged at -2194 and -102 cm-1 and still
    said ok; two modes going the wrong way is not a transition state."""
    m = push_ts()
    checked = []
    got = m.band_from_push(
        _h2(0.74), _h2(2.5),
        relax=lambda *a, **k: {'ok': True, 'xyz': _h2(2.5)},
        to_saddle=lambda *a, **k: {'ok': True, 'xyz': _h2(1.2),
                                   'imaginary': {'count': 2}},
        joins_of=lambda *a, **k: checked.append(1))
    assert got['ok'] is False and not checked
    assert '2 modes going the wrong way' in got['status']
