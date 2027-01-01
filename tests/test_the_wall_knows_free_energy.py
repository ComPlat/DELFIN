"""The thermal wall knows the free-energy barrier and the tunnelling factor.

Eyring's ceiling (:func:`thermal_ceiling`) is a statement about a free energy
of activation, but the wall that prices a drag has so far been handed an
electronic rise to hold against it -- usually the right quantity, sometimes
not, and never said apart.  This file adds the two things the ceiling's own
language needs and pins them to hand-checked arithmetic:

* ``free_energy_barrier(anchor_thermo, top_thermo)`` -- dG++ in kcal/mol,
  read out of the ``thermo`` dict xtb's Hessian already pays for
  (gfn_optimize builds it; nothing here re-parses xtb output);
* ``wigner_kappa`` / ``bell_kappa`` -- what tunnelling takes back, from the
  saddle's imaginary mode;
* ``free_energy_sentence`` -- the one line for the row, which stays silent
  unless the caller vouches that both ends are stationary: G off a
  stationary point is no number at all, measured in
  ``test_a_free_energy_at_a_scan_point_says_what_it_is_worth.py``.

Red on the base (origin/agent/viewer-dynamics): every test here whose name
names one of the new functions fails there with ``ImportError: cannot import
name`` -- the names do not exist yet; the imports are inside each test for
exactly that reason.  ``test_the_ceiling_itself_still_reads_twenty_two`` is
the control: it drives the pre-existing wall and passes on base AND after.

No xtb, no ORCA: the thermo dicts are built by feeding canned xtb summary
text through gfn_optimize's OWN parser regexes, so the dict this package
reads is the dict the real Hessian path writes.
"""

from __future__ import annotations

import math

import pytest

# Exact 2019-SI constants, stated in the test on purpose: a test that
# imported DELFIN's constants to check DELFIN's constants would compare a
# value with itself.  These are the values CODATA gives as exact.
H_PLANCK = 6.62607015e-34      # J s
C_M_S = 299792458.0            # m/s, exact
K_BOLTZ = 1.380649e-23         # J/K, exact

T_ROOM = 298.15                # K


def _u(nu_cm_abs, temperature):
    """u = h*c*|nu|/(kB*T), the textbook dimensionless curvature ratio.

    Written the spectroscopist's way first, so the closed-form assertions
    below have a second path: at 298.15 K kT/hc is 207.22 cm-1 (a number
    quoted in every statistical-thermodynamics table), so u for a mode of
    1000i cm-1 is 1000/207.22 = 4.8257, and u^2/24 = 0.9703.
    """
    return H_PLANCK * C_M_S * (100.0 * nu_cm_abs) / (K_BOLTZ * temperature)


# --------------------------------------------------------------------------
# Wigner
# --------------------------------------------------------------------------


def test_wigner_at_1000i_is_the_hand_computed_value():
    """1000i at 298.15 K, by hand: u = 1000/207.22 = 4.8257, u^2/24 = 0.9703,
    kappa = 1 + 0.9703 = 1.9703.

    (kT at 298.15 K is 207.22 cm-1: kT/hc = 1.380649e-23*298.15 /
    (6.62607015e-34 * 2.99792458e10 cm/s) = 207.2246 cm-1.)
    """
    from delfin.dashboard.thermal import wigner_kappa

    u = _u(1000.0, T_ROOM)
    assert u == pytest.approx(4.8257, abs=1e-4)
    assert u * u / 24.0 == pytest.approx(0.9703, abs=1e-4)
    # xtb's eigval sign: the wrong-way mode is the negative number.
    assert wigner_kappa(-1000.0, T_ROOM) == pytest.approx(1.9703, abs=1e-4)
    assert wigner_kappa(-1000.0, T_ROOM) == pytest.approx(
        1.0 + u * u / 24.0, rel=1e-12)


def test_wigner_at_2000i_scales_as_the_square():
    """2000i doubles u, so the correction quadruples -- the one structural
    fact about the leading term: 1 + (2u)^2/24 = 1 + 4*0.9703 = 4.8812."""
    from delfin.dashboard.thermal import wigner_kappa

    u2000 = _u(2000.0, T_ROOM)
    assert u2000 == pytest.approx(9.6514, abs=1e-4)
    got = wigner_kappa(-2000.0, T_ROOM)
    assert got == pytest.approx(4.8812, abs=1e-4)
    assert got - 1.0 == pytest.approx(4.0 * (wigner_kappa(-1000.0, T_ROOM) - 1.0),
                                      rel=1e-9)


# --------------------------------------------------------------------------
# Bell
# --------------------------------------------------------------------------


def test_bell_at_1000i_and_its_agreement_with_wigner_when_soft():
    """Bell's truncated form is (u/2)/sin(u/2): at 1000i and 298.15 K,
    u = 4.82568, u/2 = 2.41284, sin = 0.66592, kappa = 3.6232 -- bigger than
    Wigner's 1.9703, its first two Taylor terms; at 100i the two agree to
    four places (1.0098 against 1.0097)."""
    from delfin.dashboard.thermal import bell_kappa, wigner_kappa

    u = _u(1000.0, T_ROOM)
    assert bell_kappa(-1000.0, T_ROOM) == pytest.approx(
        (u / 2.0) / math.sin(u / 2.0), rel=1e-12)
    assert bell_kappa(-1000.0, T_ROOM) == pytest.approx(3.6232, abs=1e-4)
    soft_w = wigner_kappa(-100.0, T_ROOM)
    soft_b = bell_kappa(-100.0, T_ROOM)
    assert soft_w == pytest.approx(1.0097, abs=1e-4)
    assert soft_b == pytest.approx(soft_w, rel=1e-4)
    assert bell_kappa(-1000.0, T_ROOM) > wigner_kappa(-1000.0, T_ROOM)


def test_bell_refuses_the_modes_its_truncation_cannot_hold():
    """The truncation is Bell's own -- it is warranted only while
    h*c*|nu| < 2*pi*kB*T, and the refusal is the point: at 298.15 K that
    boundary is 2*pi*207.22 = 1302 cm-1, so 1000i answers and 1400i does
    not, and the boundary itself sits where the spectroscopist can check
    it."""
    from delfin.dashboard.thermal import bell_kappa

    assert bell_kappa(-1000.0, T_ROOM) is not None
    assert bell_kappa(-1400.0, T_ROOM) is None
    # Straddling 2*pi*kT/hc = 1302.03 cm-1 at room temperature.
    assert bell_kappa(-1301.0, T_ROOM) is not None
    assert bell_kappa(-1303.0, T_ROOM) is None
    # The boundary scales with T: 2*pi*kT/hc at 1000 K is 6945 cm-1, so a
    # 2000i mode is Bell's to answer for there.
    assert bell_kappa(-2000.0, 1000.0) is not None
    # The boundary in cm-1 is 2*pi*(kT/hc), and kT/hc is one over the u of
    # a 1 cm-1 mode: 2*pi / 0.0048257 = 1302.0 at room temperature.
    assert 2.0 * math.pi / _u(1.0, T_ROOM) == pytest.approx(1302.0, abs=0.5)


def test_kappa_answers_none_when_there_is_no_wrong_way_mode():
    """A minimum has no direction going the wrong way, and a factor of 1.0
    would claim a correction had been assessed when none applies.  Same for
    a temperature that is not one: nothing tunnels at 0 K in this model."""
    from delfin.dashboard.thermal import bell_kappa, wigner_kappa

    assert wigner_kappa(+500.0, T_ROOM) is None     # real mode: not a saddle
    assert wigner_kappa(0.0, T_ROOM) is None
    assert wigner_kappa(None, T_ROOM) is None
    assert wigner_kappa(-1000.0, 0.0) is None
    assert bell_kappa(+500.0, T_ROOM) is None
    assert bell_kappa(-1000.0, -5.0) is None


# --------------------------------------------------------------------------
# free_energy_barrier
# --------------------------------------------------------------------------


def _thermo_from_xtb_text(text, kelvin):
    """The thermo dict, built the way gfn_optimize builds it -- its own
    regexes over xtb's own summary lines.

    This is the guard that the fake dicts below behave like the real one:
    they are not hand-written shapes, they are parsed from text in the
    shape xtb writes (the anchor's numbers are methane's, as recorded in
    test_asking_what_a_structure_is.py: H -4.127025176891, G -4.148139393228
    for 0.0211142 Eh of T*S).
    """
    from delfin.dashboard import gfn_optimize as gfn

    free = float(gfn._FREE_ENERGY_RE.search(text).group(1))
    heat = float(gfn._ENTHALPY_RE.search(text).group(1))
    zpe = float(gfn._ZPE_RE.search(text).group(1))
    ts = heat - free
    return {'kelvin': kelvin, 'free_energy': free, 'enthalpy': heat,
            'zpe': zpe, 'ts': ts, 'entropy': ts / kelvin}


METHANE_BLOCK = (
    "          | TOTAL ENERGY               -4.175075758660 Eh   |\n"
    "          | TOTAL ENTHALPY             -4.127025176891 Eh   |\n"
    "          | TOTAL FREE ENERGY          -4.148139393228 Eh   |\n"
    "         :: zero point energy           0.044243644513 Eh   ::\n")


def _top_block():
    """A saddle's block at the same temperature: +18.13 kcal/mol enthalpic
    rise, and a T*S that FALLS by 7.0 kcal (an associative transition
    state -- looser G would be a looser TS; this is the case the two
    currencies part on)."""
    h_top = -4.127025176891 + 0.028886
    g_top = -4.148139393228 + 0.040000
    return ("          | TOTAL ENTHALPY             "
            f"{h_top:17.12f} Eh   |\n"
            "          | TOTAL FREE ENERGY          "
            f"{g_top:17.12f} Eh   |\n"
            "         :: zero point energy           0.051000000000 Eh   ::\n")


def test_free_energy_barrier_is_the_eyring_difference_in_kcal():
    """dG++ = G_top - G_anchor = 0.040000 Eh on this pair, and a Hartree is
    627.509474063 kcal/mol, so the barrier is 25.1004 kcal/mol -- with the
    electronic rise (0.028886 Eh = 18.1262) seven kcal below it.  The task's
    decomposition, G_corr(top) - G_corr(anchor) + dE with G_corr = G - H,
    must give the SAME number: (-0.010000) - (-0.021114) + 0.028886 =
    0.040000 Eh; it telescopes, and the test pins it."""
    from delfin.common.units import HARTREE_TO_KCAL_MOL
    from delfin.dashboard.thermal import free_energy_barrier

    anchor = _thermo_from_xtb_text(METHANE_BLOCK, T_ROOM)
    top = _thermo_from_xtb_text(_top_block(), T_ROOM)
    got = free_energy_barrier(anchor, top)
    assert got == pytest.approx(0.040000 * HARTREE_TO_KCAL_MOL, rel=1e-9)
    assert got == pytest.approx(25.1004, abs=1e-4)
    # The decomposition the task states, by hand from the same dicts.
    d_g_corr = ((top['free_energy'] - top['enthalpy'])
                - (anchor['free_energy'] - anchor['enthalpy']))
    d_e = top['enthalpy'] - anchor['enthalpy']
    assert (d_g_corr + d_e) * HARTREE_TO_KCAL_MOL == pytest.approx(got,
                                                                   rel=1e-9)


def test_the_barrier_points_from_anchor_to_top():
    """The sign IS the chemistry: up from the anchor is positive, and the
    reverse pair is the same number negative.  (This is the row that dies
    when a mutant swaps the two terms: on base the swap returns -25.1
    here where +25.1 is required.)"""
    from delfin.dashboard.thermal import free_energy_barrier

    anchor = _thermo_from_xtb_text(METHANE_BLOCK, T_ROOM)
    top = _thermo_from_xtb_text(_top_block(), T_ROOM)
    up = free_energy_barrier(anchor, top)
    down = free_energy_barrier(top, anchor)
    assert up is not None and down is not None
    assert up > 0.0
    assert down == pytest.approx(-up, rel=1e-12)


def test_the_barrier_refuses_a_pair_it_cannot_price():
    """Every refusal is None, never a number with a hole in it:
    different temperatures (G at two temperatures is a difference no
    experiment performs), no Hessian (kelvin 0 is gfn_optimize's own
    marker), a missing key, a non-dict, a NaN."""
    from delfin.dashboard.thermal import free_energy_barrier

    anchor = _thermo_from_xtb_text(METHANE_BLOCK, T_ROOM)
    top = _thermo_from_xtb_text(_top_block(), T_ROOM)
    hot = dict(top, kelvin=350.0)
    assert free_energy_barrier(anchor, hot) is None
    assert free_energy_barrier(dict(anchor, kelvin=0.0), top) is None
    assert free_energy_barrier(anchor, dict(top, free_energy=None)) is None
    assert free_energy_barrier({'kelvin': T_ROOM}, top) is None
    assert free_energy_barrier(None, top) is None
    assert free_energy_barrier(anchor, dict(top, free_energy=float('nan'))) is None


# --------------------------------------------------------------------------
# the sentence
# --------------------------------------------------------------------------


def test_the_sentence_names_both_currencies_and_the_factor():
    """The line the row carries, word for word: dG++ (what the ceiling is
    stated in), dE++ in parentheses (what the drag line is priced with),
    the temperature, and the Wigner factor from the saddle's mode."""
    from delfin.dashboard.thermal import free_energy_sentence

    anchor = _thermo_from_xtb_text(METHANE_BLOCK, T_ROOM)
    top = _thermo_from_xtb_text(_top_block(), T_ROOM)
    said = free_energy_sentence(anchor, top, stationary=True, imag_cm=-1000.0)
    assert said == ('dG‡ = 25.1 kcal/mol at 298.15 K, 1 atm (dH‡ = 18.1); '
                    'tunnelling factor (Bell) 3.6')


def test_the_tunnelling_clause_says_which_estimate_and_where_none_holds():
    """Wigner only while u <= 3 (it is the first term of Bell's series and
    drifts past that), Bell to u = 2 pi, nothing numeric beyond; and a
    linear molecule is named, since xtb's thermo for linear HCN and HCCH
    was 3-4 kcal/mol off ORCA's on the same geometries."""
    from delfin.dashboard.thermal import free_energy_sentence
    anchor = {'kelvin': 298.15, 'free_energy': -10.0, 'enthalpy': -9.99}
    top = {'kelvin': 298.15, 'free_energy': -9.96, 'enthalpy': -9.951}
    soft = free_energy_sentence(anchor, top, stationary=True, imag_cm=-500.0)
    assert 'Wigner' in soft and 'Bell' not in soft
    hard = free_energy_sentence(anchor, top, stationary=True, imag_cm=-2000.0)
    assert 'large' in hard and 'Wigner' not in hard and 'Bell' not in hard
    assert 'linear' in free_energy_sentence(anchor, top, stationary=True,
                                            linear=True)
    assert 'linear' not in soft


def test_the_sentence_is_silent_for_a_structure_on_a_slope():
    """NOT along a drag, and NOT for a held geometry: G is undefined off a
    stationary point (measured -- a plain Hessian at a held scan point
    prices a different molecule), so the honest output is the empty string
    and the wall keeps its electronic sentence.  The perfect dict and a
    real imaginary mode must not talk the helper into answering."""
    from delfin.dashboard.thermal import free_energy_sentence

    anchor = _thermo_from_xtb_text(METHANE_BLOCK, T_ROOM)
    top = _thermo_from_xtb_text(_top_block(), T_ROOM)
    assert free_energy_sentence(anchor, top, stationary=False,
                                imag_cm=-1000.0) == ''
    # And the verdict is the caller's to hand over -- the signature has no
    # default for it, so a caller that forgets it fails at the call site
    # rather than getting a free pass to speak.
    with pytest.raises(TypeError):
        free_energy_sentence(anchor, top, imag_cm=-1000.0)


def test_the_sentence_drops_the_clause_without_a_mode():
    """A minimum's thermo line still gets its dG++ -- a resting anchor to a
    resting top is priceable -- but with no wrong-way mode reported there
    is nothing measured to tunnel, and the clause stays off rather than
    printing a factor for a direction the Hessian did not find."""
    from delfin.dashboard.thermal import free_energy_sentence

    anchor = _thermo_from_xtb_text(METHANE_BLOCK, T_ROOM)
    top = _thermo_from_xtb_text(_top_block(), T_ROOM)
    bare = free_energy_sentence(anchor, top, stationary=True)
    assert bare == 'dG‡ = 25.1 kcal/mol at 298.15 K, 1 atm (dH‡ = 18.1)'
    real_mode = free_energy_sentence(anchor, top, stationary=True,
                                     imag_cm=+500.0)
    assert 'tunnelling' not in real_mode
    # A dict that cannot be priced leaves the sentence empty, silent like
    # the refusal it reports.
    assert free_energy_sentence(anchor, dict(top, kelvin=0.0),
                                stationary=True) == ''


# --------------------------------------------------------------------------
# control: passes on the base and after -- the wall itself still reads right
# --------------------------------------------------------------------------


def test_the_ceiling_itself_still_reads_twenty_two():
    """CONTROL (green on base, green after): the pre-existing Eyring
    ceiling is untouched -- 22.3 kcal/mol at 298.15 K and the one-hour
    window, the number test_gfn_methods_in_the_viewer.py pins the drag
    line to.  If this fails, the file or the harness is broken, not the
    new names."""
    from delfin.dashboard.thermal import thermal_ceiling

    assert thermal_ceiling(T_ROOM, 3600.0) == pytest.approx(22.3, abs=0.1)
