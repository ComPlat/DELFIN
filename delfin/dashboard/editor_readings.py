"""What the structure editor reads off a geometry and says about it.

Pure helpers, moved out of :func:`delfin.dashboard.structure_editor.build`
(they use nothing of its closure): whether a form/break instruction holds,
the weakest bond orders in words, a thermochemistry line, and whether a
value sits on the same turn of a path.
"""

from __future__ import annotations

from delfin.common.units import HARTREE_TO_KCAL_MOL as _HARTREE_TO_KCAL

from . import gfn_optimize as _gfn


def _on_the_same_turn(value, path, leg):
    """A periodic coordinate brought onto the branch the walk is on.

    The profile's axis has two sources and they do not agree about where
    a turn begins.  A walk is *told* its values and counts straight on --
    -250, -268, -286 -- while a push reads its coordinate back off the
    structure, and a dihedral read off a geometry comes back in
    (-180, 180], because that is what measuring one is.

    Both are the same angle and neither is wrong.  On one axis they are a
    full turn apart.  Reported from a session where the mode was changed
    part-way through a scan: two points of fourteen sat at +93.1 and +83.3
    among neighbours running -250, -268, -286, on a curve whose energies
    were perfectly smooth across them -- +42.9 between +31.8 and +43.1,
    +39.4 between +43.1 and +33.2.  The chemistry was never in doubt; only
    the axis was.

    So a value joins the branch its predecessor is on, which is the one
    thing about a periodic coordinate a reader cannot work out for
    themselves.  Distances and angles are not periodic and are left alone.
    """
    if value is None or not path:
        return value
    if str(leg.get('kind') or '') != 'dihedral':
        return value
    before = path[-1][0]
    if before is None:
        return value
    return float(value) + 360.0 * round(
        (float(before) - float(value)) / 360.0)


def _carried_out(xyz, legs):
    """Whether every instruction holds on this one geometry.

    The stopping rule for a form/break walk, and the whole of it: read the
    bond graph off what the last force actually produced and ask whether
    every armed verb is satisfied *at the same time*.  On the same
    geometry and not each at some point along the way, because a form can
    be satisfied at one step and undone two steps later by the break
    pulling the same fragment apart -- and a walk that stopped on the
    first would report a structure that no longer has the bond it says it
    made.

    It is the geometric test -- :func:`gfn_optimize.bond_graph`, covalent
    radii, the same one ``Keep bonds`` judges against -- so the rule and
    the wall the walk runs into are one measure.  The picture is drawn
    with a near neighbour of that number rather than the number itself: a
    C-C's line goes at 1.920 A against this rule's 1.976, and on a metal
    the two are further apart still.  See :func:`gfn_optimize.bond_graph`
    for which is right for what.  It is deliberately **not** a bond order,
    and that was measured rather than assumed.

    SCINE's NT2 stops on Mayer bond orders: formed above 0.75, broken
    below 0.15.  Three measurements here, all under GFN2, reading xtb's
    own Wiberg orders.

    *Forming, and the two tests agree.*  Along the converged Diels-Alder
    band a forming C-C reads 0.000 at 2.64 A, 0.193 at 2.33, 0.524 at 2.09
    and 0.920 at 1.70, and the bond graph flips between those last two as
    well.  Same on the SN2's Cl-C, which is the harder case because the
    two radii differ: 0.000 at 2.58 A and 0.921 at 1.78, and the graph
    turns over at 2.31.

    *Breaking heterolytically, and they still agree.*  The same SN2's
    C-Br: 0.881 at 2.01 A, then 0.000 at 3.11.  The pair leaves with the
    bromide, which a restricted determinant describes perfectly well.

    *Breaking homolytically, and the order is simply wrong.*  An ethane's
    C-C stretched rigidly from its 1.5212 A equilibrium:

        1.52 A  1.030      3.00 A  0.958
        2.00 A  0.994      3.20 A  0.954
        2.50 A  0.973      3.50 A  0.913
                           4.00 A  0.264

    At 3.5 A -- two and a third times equilibrium, and a full Angstrom and
    a half past where the graph gave up on it -- the order still reads
    0.91, because a restricted single determinant cannot part an electron
    pair.  "Broken below 0.15" would not fire until about 4.5 A.

    So the rule is not "bond order is wrong"; it is that a bond order is
    right for a heterolytic break and wrong for a homolytic one -- and
    nothing here knows in advance which it has been asked for.  A test
    that is sound for one reaction and silently wrong for the next is
    worse than one that is neither, and the geometry is right in all three
    measurements above.  It also costs nothing: the graph is already
    computed for the topology wall, where an order would be another xtb
    file to read on every point.  One test for both halves, and it is the
    one the picture is drawn with.
    """
    graph = _gfn.bond_graph(xyz)
    for leg in legs:
        verb = str(leg.get('verb') or '')
        if verb not in ('form', 'break'):
            continue
        pair = tuple(sorted(int(i) for i in leg['atoms']))
        if (pair in graph) != (verb == 'form'):
            return False
    return True


def _said_thermochemistry(thermo):
    """G, H, T*S and the zero-point energy, in one line, or nothing.

    In kcal/mol, which is what the rest of this editor prices things in,
    and the entropy as T*S rather than as S so that all four numbers are
    the same quantity and can be added and subtracted by eye.  The
    temperature is named because every one of them depends on it and the
    box that set it is at the other end of a crowded row.

    The zero-point energy is said apart from the rest: it is the only one
    of the four that has nothing to do with the temperature, and a
    structure with a soft mode has a small one for a reason worth
    noticing.
    """
    if not thermo:
        return []
    warmth = float(thermo.get('kelvin') or 0.0)
    free = thermo.get('free_energy')
    heat = thermo.get('enthalpy')
    ts = thermo.get('ts')
    zpe = thermo.get('zpe')
    if free is None and heat is None:
        return []
    parts = []
    if free is not None:
        parts.append(f'G {float(free) * _HARTREE_TO_KCAL:.2f}')
    if heat is not None:
        parts.append(f'H {float(heat) * _HARTREE_TO_KCAL:.2f}')
    if ts is not None:
        parts.append(f'T*S {float(ts) * _HARTREE_TO_KCAL:.2f}')
    if zpe is not None:
        parts.append(f'ZPE {float(zpe) * _HARTREE_TO_KCAL:.2f}')
    # One line, four numbers, and the units and the temperature once at
    # the end.  The zero-point energy used to have a sentence of its own
    # explaining that no temperature takes it away, which is true and is
    # not news every time a Hessian is taken: it is in the tooltip of the
    # press instead.
    return [' · '.join(parts) + f' kcal/mol at {warmth:g} K.']


def _lowest_bond_orders_said(bonds, xyz, gap=None, most=2):
    """The lowest bond orders in this answer, named -- as a readout.

    Only the pairs xtb printed an order for, and only the ones under
    :data:`~delfin.dashboard.gfn_optimize.BOND_WORTH_SAYING`: a structure
    whose lowest order is a proper single bond has nothing to say here,
    and printing "the lowest is 0.98" on every press would train the
    reader to skip the line that matters.

    It says nothing about whether those bonds exist, and it is worth being
    explicit about why, because the opposite was built here first: a
    Wiberg order is a readout of the wavefunction, and under a closed-shell
    Hamiltonian a homolytically broken bond still reads about one -- an
    ethane at 3.03 A reads 1.000. The bond watch stays geometric. What
    this is for is the ordinary reading a chemist does: a long dative bond
    at 0.24, a partial bond in a structure being built.
    """
    if not bonds:
        return []
    rows = [line.split() for line in _gfn.atom_lines(xyz or '')]
    if not rows:
        return []
    lowest = sorted(
        (one for one in bonds if float(one[2]) < _gfn.BOND_WORTH_SAYING),
        key=lambda one: float(one[2]))[:int(most)]
    pairs = []
    for first, second, order in lowest:
        if not (0 <= first < len(rows) and 0 <= second < len(rows)):
            continue
        names = f'{rows[first][0]}{first}-{rows[second][0]}{second}'
        # The module's own clause, not a format string of my own.  It
        # knows what the bare number does not: that a force field has no
        # order to give at all, that one above 1.4 is multiple-bond
        # character, and that at a closed frontier gap the number should
        # not be read.  Cutting the paragraph above these is one thing;
        # cutting the judgement inside them would be another.
        said = _gfn.bond_order_note(order, names, gap)
        if said:
            pairs.append(said.rstrip('.'))
    if not pairs:
        return []
    # One line, and no paragraph over it.  What the paragraph said is
    # true and is not news every time: an order is not a test of whether
    # a bond is there, and under a closed shell a homolytically broken
    # bond still reads about one.  That belongs in the tooltip of the
    # press, which is where somebody asking "what am I reading" looks --
    # not in a line the same person reads after every Hessian.
    return ['Weakest bonds: ' + '; '.join(pairs) + '.']
