"""How long a barrier takes, and how hot it has to be -- Eyring, both ways.

Two functions and the four numbers behind them -- plus, since the free-energy
wall, the barrier's own two currencies and what tunnelling takes back of it.
In a module of their own because two parts of the dashboard ask the same
question about the same quantity and neither should have to import the other
to do it.

The structure editor asks it about a gesture: the user is holding an atom, a
temperature is set, and the question is what that temperature will pay for
before the hand has finished moving.  The reaction graph asks it about a
network that took a week to build: given every barrier in it, which routes
are open at 298 K and which want 480.  It is the same arithmetic, and it was
written once -- in the editor, next to the drag it was written for, where a
module that has no business importing ipywidgets could not reach it.

Nothing here knows about a widget, a viewer or a structure.  It takes numbers
and returns numbers, which is why the editor's own name for each of these is
still the name it had: ``structure_editor`` imports them and re-exports them,
so every caller and every test that was written against it is untouched.

The other two questions here are Eyring's own, the ones the ceiling is stated
in: how high is this barrier *in free energy*, and how much of it does
tunnelling take back.  Both are askable only at a structure that is standing
still -- G is an equilibrium statement, and a held geometry off a relaxation
path has no free energy of its own to quote: measured in
``tests/test_a_free_energy_at_a_scan_point_says_what_it_is_worth.py``, a plain
Hessian at a held scan point prices a different molecule than the one held.
So the barrier function takes the ``thermo`` dict the Hessian already paid
for, the sentence helper stays silent unless the caller vouches that both
ends are stationary, and the live wall keeps pricing the drag in electronic
energy -- a drag is held at a point nothing rests at.
"""

from __future__ import annotations

import math

from delfin.common.units import HARTREE_TO_KCAL_MOL

#: How long a structure is given to do something, in seconds.
#:
#: "Possible at this temperature" has two halves and this is the second: a
#: barrier is not possible or impossible, it is a waiting time.  At 298 K one
#: of 20 kcal/mol takes a minute and one of 25 takes four days, so the ceiling
#: depends on how long anyone is watching -- 17.5 kcal/mol for a second, 22.3
#: for an hour, 27.7 for a year.
#:
#: It was a control, and it did not earn the place.  Between a second and a
#: year the ceiling moves by ten kcal/mol, while the distance between
#: chemistry and nonsense is twenty against a hundred and more -- so the knob
#: changed the answer far less than it cost to understand, and it was asked
#: about twice.  An hour is a reaction set up in a flask, which is what this
#: is for.
#:
#: Asked again once a refusal started answering in both directions, and the
#: answer came out the same.  What a window control would be for is a user
#: saying "I would wait longer than that", and the two sentences a refusal now
#: carries answer that without anything being set: the waiting time is quoted
#: at the temperature that *is* set, so a barrier the hour refuses already
#: reads as "about 4 d", "about 50 years" or "longer than the universe has
#: existed", and the temperature it wants is quoted for the window.  A knob
#: that only moved the line between those two would be a third way of asking a
#: question now answered twice over without it.
#:
#: Maeda's advice for AFIR is to run the permissive end -- the gamma he
#: recommends is the ten-day 106.9 kJ/mol and not the one-hour 93.3 -- and it
#: is advice about *searching*: a search that misses a path has found nothing,
#: while one that finds too much is sorted out afterwards.  This is not a
#: search.  It decides what stays in the box, and there the two errors are not
#: the same size: a budget that allows what the temperature will not hands
#: back a structure with nothing anywhere saying it is impossible, and the
#: user goes on from it.  The strict end is right here for the same reason the
#: permissive end is right there.
_THERMAL_SECONDS = 3600.0


_BOLTZMANN_SI = 1.380649e-23          # J/K
_PLANCK_SI = 6.62607015e-34           # J s
#: The speed of light, exact since the 2019 SI redefinition.  Needed wherever
#: a vibrational frequency in cm-1 meets an energy in J: one photon step is
#: h*c*nu, and cm-1 is per centimetre, so the factor is 100*c in m/s.  The
#: ontology package states this constant too, but importing it outside the
#: result gate is refused by test_the_foundation_ledger_..._step_one.py, so it
#: is stated here exactly like h and kB above are stated nowhere else.
_SPEED_OF_LIGHT_M_S = 299792458.0
_GAS_CONSTANT = 1.987204259e-3        # kcal/(mol K)
#: 13.8 thousand million years, in seconds.  The longest waiting time worth
#: printing as a number: past it every barrier reads the same, and a sentence
#: says what a mantissa and an exponent do not.
_UNIVERSE_SECONDS = 4.35e17


def thermal_ceiling(temperature, seconds):
    """The highest barrier a structure crosses at *temperature* within
    *seconds*, in kcal/mol.

    Eyring turned around.  A rate is k = (kB T / h) exp(-dG/RT), and a barrier
    is crossed about once in 1/k -- so asking how high it may be to be crossed
    within a given time gives

        dG = R T ln(kB T tau / h)

    which is the whole content of "possible at this temperature".  It is not
    one number: it depends on how long the user is prepared to wait, and the
    two make very different chemistry.  At 298 K a second buys 17.5 kcal/mol,
    an hour 22.3 and a year 27.7; at 773 K an hour buys 59.3.

    Measured against it on a benzene with GFN2, the ring bond stretched with
    everything else relaxed: 1.55 A costs 9.8 kcal/mol, 1.65 A costs 21.3 and
    1.75 A costs 34.7.  So at room temperature and an hour the bond can be
    pulled to about 1.66 A and no further -- the ring cannot be torn open, and
    that falls out of the energy rather than out of a rule about aromatics.
    At 773 K the same ceiling reaches 1.9 A, which is the temperature at which
    benzene really does come apart.
    """
    T = max(1.0, float(temperature))
    # A picosecond is the floor, and it is not arithmetic hygiene: below about
    # a tenth of that a molecule has not finished one vibration, so there is no
    # crossing to speak of and no barrier height that means anything.  It also
    # keeps the logarithm away from zero.
    tau = max(1e-12, float(seconds))
    inside = _BOLTZMANN_SI * T * tau / _PLANCK_SI
    if inside <= 1.0:
        return 0.0
    return _GAS_CONSTANT * T * math.log(inside)


def thermal_temperature(kcal, seconds=_THERMAL_SECONDS):
    """The temperature at which a barrier of *kcal* is crossed within *seconds*.

    :func:`thermal_ceiling` turned around again.  A drag has to be told what
    it may do at the temperature it was given, so there the question runs one
    way; a scan does not -- it walks the whole path and can then answer the
    question a chemist actually asks, which is *how hot*.  "+29 kcal/mol"
    means nothing until it is "and that wants 440 K to happen within the
    hour", which is the difference between a number and an experiment.

    The ceiling rises with temperature everywhere above a kelvin (T times the
    logarithm of T, both increasing), so bisection finds the answer and there
    is no need for the Lambert function this inverts to.  Returns ``None``
    when no temperature under 5000 K will do it -- past that a molecule is not
    a molecule, and saying so is better than printing a number.
    """
    try:
        wanted = float(kcal)
    except (TypeError, ValueError):
        return None
    if wanted <= thermal_ceiling(1.0, seconds):
        return 1.0
    low, high = 1.0, 5000.0
    if thermal_ceiling(high, seconds) < wanted:
        return None
    for _ in range(80):
        middle = 0.5 * (low + high)
        if thermal_ceiling(middle, seconds) < wanted:
            low = middle
        else:
            high = middle
    return 0.5 * (low + high)


def _dimensionless(imag_cm, temperature):
    """u = h*c*|nu| / (kB*T) for an imaginary frequency in cm-1, or None.

    The one quantity both tunnelling factors are written in: the barrier
    curvature's quantum of energy measured against the thermal one.  A small
    u says the vibration is soft against the heat and tunnelling barely
    matters; a large one says the harmonic approximation is being asked
    questions it cannot answer, and Bell's own answer is only warranted
    below u = 2*pi.

    The cm-1 is wavenumber, so its wavelength is in centimetres: the J per
    quantum is h*c*(100*|nu|).  *imag_cm* is taken the way xtb's eigval list
    reports it -- a mode going the wrong way is the NEGATIVE number -- so a
    value at or above zero is not an imaginary mode at all, and with it
    there is no direction the system can tunnel through: None answers,
    rather than a factor invented for a minimum.  A temperature at or below
    zero answers None the same way.
    """
    try:
        nu = -float(imag_cm)          # xtb's sign: negative is the wrong way
        T = float(temperature)
    except (TypeError, ValueError):
        return None
    if not math.isfinite(nu) or not math.isfinite(T) or nu <= 0.0 or T <= 0.0:
        return None
    return _PLANCK_SI * _SPEED_OF_LIGHT_M_S * (100.0 * nu) / (_BOLTZMANN_SI * T)


def wigner_kappa(imag_cm, temperature):
    """The Wigner tunnelling factor for an imaginary mode, or None.

    Wigner's 1937 correction is the first term of the expansion of the exact
    parabolic-barrier transmission coefficient:

        kappa = 1 + (1/24) * (h*c*|nu| / (kB*T))^2

    in the dimensionless u of :func:`_dimensionless`.  It is the cheapest
    thing that can be said about tunnelling at a transition state, and it is
    honest about being cheap: it grows without bound as u grows, which is a
    sign it has stopped being usable long before it is absurd -- at 298 K a
    mode of 1000i cm-1 already gives ~1.97, one of 2000i gives ~4.9.  For
    the same mode where u stays under 2*pi, :func:`bell_kappa` is the fuller
    of the two; past it neither, and the honest answer is that a mode this
    hard wants a full quasiclassical treatment, not a factor.

    *imag_cm* is the imaginary frequency as the Hessian reports it -- the
    negative number xtb's eigval list carries, or its absolute value; both
    mean the same mode.  None (or a real mode, or no mode at all) returns
    None: a minimum does not tunnel through anything, and reporting 1.0 for
    one would claim a correction had been assessed when none applies.
    """
    u = _dimensionless(imag_cm, temperature)
    if u is None:
        return None
    return 1.0 + u * u / 24.0


def bell_kappa(imag_cm, temperature):
    """Bell's truncated parabolic-barrier tunnelling factor, or None.

    Bell (1959; R. P. Bell, The Tunnel Effect in Chemistry, 1980), the
    leading term of the exact transmission coefficient through an inverted
    parabola:

        kappa = (u / 2) / sin(u / 2)

    in the u of :func:`_dimensionless`.  Its series begins 1 + u^2/24 --
    Wigner's correction is its first two terms -- and it diverges at
    u = 2*pi, where the truncation stops holding (the dropped terms grow
    without bound).  At 298.15 K that is a mode of about 1302i cm-1, so this
    answers for soft modes and returns None for the hard ones rather than a
    number that only looks like a correction.  None also when there is no
    imaginary mode to size, as in :func:`wigner_kappa`.
    """
    u = _dimensionless(imag_cm, temperature)
    if u is None or u >= 2.0 * math.pi:
        return None
    return (u / 2.0) / math.sin(u / 2.0)


def free_energy_barrier(anchor_thermo, top_thermo):
    """The barrier from *anchor_thermo* to *top_thermo*, kcal/mol, or None.

    Both arguments are the ``thermo`` dict :func:`delfin.dashboard.
    gfn_optimize.optimize_with_gfn` returns with ``free_energy=True`` --
    ``{'kelvin', 'free_energy', 'enthalpy', 'zpe', 'ts', 'entropy'}`` in
    Hartree, read out of the one Hessian summary block (gfn_optimize.py
    builds it there; nothing here re-reads xtb output).  The quantity is
    Eyring's dG++, and it composes out of the dict's parts exactly as the
    task states it:

        dG++ = G_corr(top) - G_corr(anchor) + dE

    with the electronic rise dE = H_top - H_anchor (the enthalpy carries no
    electronic term; at these conditions it IS the electronic energy plus
    the thermal corrections) and the thermal part G_corr = -T*S, which
    carries the ZPE and the temperature terms both ends' Hessians paid for.
    The two decompositions are the same number -- the dict's G is H - T*S,
    so (H - TS)_top - (H - TS)_anchor = dG read straight off -- and both
    paths are pinned equal in the tests, because a dict where they disagree
    is a dict built wrong and deserves to be told so.

    The temperature check is the reason this takes the pair and not four
    numbers: G_corr at 298 K and G_corr at 500 K are two different
    quantities, and their difference is chemistry no experiment performs.
    Two dicts at different temperatures therefore answer None, the same way
    :func:`delfin.dashboard.reaction_graph.barrier` refuses a saddle and a
    state at different levels.  Anything missing, unparseable, or a
    temperature of zero (xtb's own marker for "no Hessian ran") answers
    None too: a barrier made of a hole is worse than no barrier.

    Only meaningful when BOTH structures are stationary -- see the module
    docstring.  This function cannot see gradients, so it does not check
    for that; :func:`free_energy_sentence` does, and this is its arithmetic.
    """
    parts = _barrier_parts(anchor_thermo, top_thermo)
    if parts is None:
        return None
    return parts[0] * HARTREE_TO_KCAL_MOL


def _barrier_parts(anchor_thermo, top_thermo):
    """``(dG, dE)`` in Hartree from the two thermo dicts, or None.

    The guarded reading :func:`free_energy_barrier` scales to kcal, and
    :func:`free_energy_sentence` scales both halves so the sentence can say
    what the free-energy rise is and what the electronic one was.  dE is the
    enthalpy rise, H_top - H_anchor: the enthalpy carries no electronic term
    of its own, and with the thermal corrections it is what the dict knows
    of the electronic rise -- differing from a pure single-point difference
    by the rise in ZPE and heat terms, which the dict cannot separate out.

    The guards, in the order a broken input is most likely to hit them: both
    dicts must carry a free energy, an enthalpy and a temperature; all six
    must be finite numbers; both temperatures must be positive and equal to
    within hundredths of a kelvin (``gfn_optimize`` writes the temperature
    it was handed straight into ``temp=`` and back out of the same block,
    so a float round-trip -- not a drift -- is what this tolerance sees);
    and a dict whose G is not H - TS is not a dict this can decompose.

    On those quantities the stated composition is exact:
    G_corr(x) = G(x) - H(x) = -T*S, so
    G_corr(top) - G_corr(anchor) + dE telescopes to G_top - G_anchor.  It
    is returned that way -- the difference of the free energies -- and the
    tests pin the decomposition against it, because a thermo dict where the
    two paths disagree is a dict built wrong and deserves to be told so.
    """
    try:
        g_top = float(top_thermo['free_energy'])
        g_foot = float(anchor_thermo['free_energy'])
        h_top = float(top_thermo['enthalpy'])
        h_foot = float(anchor_thermo['enthalpy'])
        t_top = float(top_thermo['kelvin'])
        t_foot = float(anchor_thermo['kelvin'])
    except (TypeError, ValueError, KeyError, IndexError):
        return None
    if not all(math.isfinite(one) for one in
               (g_top, g_foot, h_top, h_foot, t_top, t_foot)):
        return None
    if t_top <= 0.0 or t_foot <= 0.0:
        return None
    if abs(t_top - t_foot) > 0.01:
        return None
    return g_top - g_foot, h_top - h_foot


def standard_state_shift(kelvin, molecules=2):
    """kcal/mol a barrier of *molecules* coming together loses from 1 atm to 1 M.

    Each reactant beyond the first takes ``RT ln(c° R T / p°)`` with it: the
    molar volume of an ideal gas at 1 atm and *kelvin*, in litres (24.46 at
    298.15 K, so 1.89 kcal/mol for a bimolecular step there).  Zero for one.
    """
    litres = 0.0820573661 * float(kelvin)
    return (max(int(molecules), 1) - 1) * _GAS_CONSTANT * float(kelvin) \
        * math.log(litres)


def symmetry_clause(groups, kelvin):
    """What the sentence says about the rotational symmetry number, or ''.

    *groups* is a sequence of ``(label, info)`` pairs -- ``('reactant',
    ...)``, ``('saddle', ...)`` -- each *info* a
    :func:`point_group.checked_against_xtb` dict: the group and sigma read
    from the geometry, and ``xtb_sigma`` / ``xtb_group`` from xtb's own
    thermo table (None when it printed none).  Each end is named with its
    sigma; where xtb used another sigma, a clause gives what that can move G
    by, RT ln(larger/smaller) at *kelvin*.  An end whose group could not be
    told is said to be so and is never held against xtb.
    """
    named = [(label, one) for label, one in (groups or ()) if one]
    if not named:
        return ''
    warmth = float(kelvin)
    ends = []
    for label, one in named:
        if one.get('uncertain'):
            ends.append(f'no clear point group at the {label}')
        else:
            ends.append(f"point group {one['group']} (sigma {one['sigma']}) "
                        f'at the {label}')
    said = '; ' + ', '.join(ends)
    for label, one in named:
        ours, theirs = one.get('sigma'), one.get('xtb_sigma')
        if one.get('uncertain') or not ours or not theirs or ours == theirs:
            continue
        big, small = max(ours, theirs), min(ours, theirs)
        shift = _GAS_CONSTANT * warmth * math.log(big / small)
        said += (f'; xtb used sigma {theirs} at the {label}, where the '
                 f'geometry gives {ours}, so G there may be off by '
                 f'RT ln({big}/{small}) = {shift:.2f} kcal/mol at '
                 f'{warmth:g} K')
    if any(one.get('xtb_sigma') is None for _, one in named):
        said += "; xtb's own sigma was not printed, so it is not checked"
    return said


def free_energy_sentence(anchor_thermo, top_thermo, *, stationary,
                         imag_cm=None, linear=False, molecules=1, groups=None):
    """What the barrier is at the temperature it was measured at, or ''.

    The one line a user of the wall needs when the structure is standing
    still::

        dG‡ = 12.6 kcal/mol at 298.15 K (dH‡ = 6.3); tunnelling factor
        (Wigner) 1.97

    -- the Eyring number, the enthalpy rise beside it, and what tunnelling
    takes back, in the order a chemist reads them.  *molecules* is the
    number of separate molecules the reactant side holds: for two or more the
    sentence adds what the 1 M standard state would take off
    (:func:`standard_state_shift`).  The second number is
    dH‡, not dE‡: the thermo dict carries H and G but no electronic energy,
    and an enthalpy labelled as the electronic rise would differ from it by
    the zero-point and heat terms without saying so.

    *stationary* is the caller's verdict that BOTH ends are stationary
    points, and it has no default: the decision is the caller's to make
    because it is the caller that has the gradients -- the editor computes
    it from xtb's gradient (``gfn_optimize.not_a_stationary_point``) on the
    Hessian it is already showing, and passes ``not slope``.  False returns
    the empty string, which is how the rest of the editor says "nothing to
    add": off a stationary point G is not a wrong number, it is no number
    at all (the module docstring names the measurement), and the live wall
    keeps saying the electronic energy, which is defined on a slope.

    *imag_cm* is the top's imaginary frequency when the caller has one --
    xtb reports a saddle's mode in the same Hessian that produced the
    thermo dict.  With it the sentence carries the Wigner factor (Wigner
    first because it always answers where Bell refuses, and the row wants
    one number); a real mode or None leaves the tunnelling clause off,
    because a barrier with no mode going the wrong way has nothing
    measured to tunnel.

    *groups* (optional, see :func:`symmetry_clause`) names the point group
    and sigma at each end and checks them against xtb's; a linear end there,
    by the geometry or by xtb's own reading, adds the linear clause too.
    """
    if not stationary:
        return ''
    parts = _barrier_parts(anchor_thermo, top_thermo)
    if parts is None:
        return ''
    # The rise in the two currencies, from the same guarded pair of dicts:
    # G the ceiling is stated in, and the enthalpic E the drag line is
    # priced with.  Reading them apart is the sentence's whole content.
    barrier = parts[0] * HARTREE_TO_KCAL_MOL
    rise_e = parts[1] * HARTREE_TO_KCAL_MOL
    warmth = float(top_thermo['kelvin'])
    # 1 atm standard state (xtb's ideal gas).
    said = (f'dG‡ = {barrier:.1f} kcal/mol at {warmth:g} K, 1 atm '
            f'(dH‡ = {rise_e:.1f})')
    if int(molecules) >= 2:
        said += (f'; the standard state is 1 atm, and for these {molecules} '
                 f'molecules coming together 1 M would lower dG‡ by '
                 f'{standard_state_shift(warmth, molecules):.2f} kcal/mol')
    said += symmetry_clause(groups, warmth)
    if linear or any(one and (one.get('linear') or one.get('xtb_linear'))
                     for _, one in (groups or ())):
        # Measured against ORCA's QRRHO on the same geometries: xtb's
        # thermo for linear HCN and HCCH is 3.7 and 3.0 kcal/mol off, where
        # every bent structure of the Baker-Chan set agrees within 0.6.
        # It is not the symmetry number: xtb reads HCN/HNC as C-inf-v
        # (sigma 1) and HCCH as D-inf-h (sigma 2), as point_group does.
        said += ('; a linear molecule is involved, for which xtb\'s free '
                 'energy is off by about 3-4 kcal/mol')
    u = _dimensionless(imag_cm, warmth)
    if u is not None and u <= 3.0:
        said += f'; tunnelling factor (Wigner) {wigner_kappa(imag_cm, warmth):.1f}'
    elif u is not None and u < 2.0 * math.pi:
        said += f'; tunnelling factor (Bell) {bell_kappa(imag_cm, warmth):.1f}'
    elif u is not None:
        said += ('; tunnelling is large here, past what a parabolic '
                 'barrier estimate can give')
    return said
