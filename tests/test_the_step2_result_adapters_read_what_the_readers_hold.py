"""The seven step-2 result adapters read what their readers hold, in units.

One test per adapter, on a fixture of the result the named reader produces;
the expected values come from the READER's own output (the numbers the
program or the hand-computed golden states), never re-derived by the test
from the adapter's code. Every produced object is then put through the
ontology rule runner (``run_rule``) and must draw no error finding.

RED on origin/main 6a571ec0b: ``delfin.ontology.domains.chemistry.adapters``
has none of the seven functions there, so each adapter test fails with
``AttributeError: module ... has no attribute '<adapter>'`` -- the reason
this file names. The control (``test_the_registry_control_passes_on_both``)
passes on base and on this branch: the registry seals with the draft's
eleven classes on both, so a green control here is not the adapters' doing.

Fixtures: no committed tests/fixtures output carries a CHEMICAL SHIELDING,
ABSORPTION SPECTRUM or IR SPECTRUM block (measured: ``grep -rln`` over
tests/fixtures and tests/critic_bench_cases finds none), and LICENSE_GUARD.md
family 2 forbids committing real ORCA output -- so the NMR, UV-vis, IR and
OCCUPIER fixtures are the repository's own sanctioned pattern: hand-written
in the program's text layout, marked SYNTHETIC on the first line
(LICENSE_GUARD.md, family 2 exception; the same pattern as
tests/test_occupier_s2_orca_read.py). The energetic-span fixture IS a
committed tests/fixtures tree (gibbs_profile/synthetic/indolizine), and the
redox values are the hand-computed golden of
tests/test_the_redox_arithmetic_is_the_hand_computed_one.py.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.gibbs_profile import analysis as gp_analysis
from delfin.gibbs_profile import energies as gp_energies
from delfin.gibbs_profile.discover import discover
from delfin.gibbs_profile.route import load_route
from delfin.ontology.core.rules import run_rule
from delfin.tools.adapters.crest_ensemble import parse_ensemble

MARK = "# SYNTHETIC test fixture written for DELFIN -- not ORCA output\n"

INDOLIZINE = (Path(__file__).parent / "fixtures" / "gibbs_profile"
              / "synthetic" / "indolizine")

# --- the NMR fixture: ORCA's shielding-summary layout, hand-written -------
# delta = sigma_ref - sigma_calc with the parse's TMS reference 31.4 ppm:
#   O: 31.4 - 345.455 = -314.055 ppm;  H: 31.4 - 31.655 = -0.255 ppm.
_NMR_OUT = MARK + """
CARTESIAN COORDINATES (ANGSTROEM)
---------------------------------
  O      0.000000    0.000000    0.000000
  H      0.000000    0.757000    0.587000
  H      0.000000   -0.757000    0.587000

--------------------------------
CHEMICAL SHIELDING SUMMARY (ppm)
--------------------------------


  Nucleus  Element    Isotropic     Anisotropy
  -------  -------  ------------   ------------
      0       O          345.455         33.365
      1       H           31.655         18.985
      2       H           31.655         18.985

ORCA TERMINATED NORMALLY
"""

# --- the UV-vis fixture: ORCA's absorption-spectrum block ------------------
_UVVIS_OUT = MARK + """
--------------------------
ABSORPTION SPECTRUM VIA TRANSITION ELECTRIC DIPOLE MOMENTS
--------------------------
                         0-1A    ->   1-1A
--------------------------
0-1A    ->    1-1A     4.770000   38468.000000   261.400000   0.050000   0.100000   0.100000   0.000000   0.000000

ORCA TERMINATED NORMALLY
"""

# --- the IR fixture: ORCA's IR SPECTRUM table, the layout
# tests/test_freq_orca_read_switch.py pins as the reader's shape.
_IR_OUT = MARK + """
--------------------
IR SPECTRUM
--------------------
 Mode freq eps Int T**2 TX TY TZ
--------------------
  6:   89.55  0.000058  0.30  0.000203  (-0.002326 -0.009616 -0.010276)
  7:  1641.13 12.345600 55.00  1.234500  ( 0.500000  0.600000  0.700000)
--------------------
"""

# --- the OCCUPIER fixture: two UHF contamination blocks, the LAST wins ----
_UHF = ("----------------------\n UHF SPIN CONTAMINATION\n"
        "----------------------\n\n"
        "Expectation value of <S**2>     :     {s2:.6f}\n"
        "Ideal value S*(S+1) for S=1.0   :     2.000000\n"
        "Deviation                       :     {dev:.6f}\n\n")
_OCCUPIER_OUT = (_UHF.format(s2=2.0123, dev=0.0123)
                 + _UHF.format(s2=2.0071, dev=0.0071)
                 + "FINAL SINGLE POINT ENERGY      -150.200000000\n")

# --- the redox fixture: the fixed seven-state set and E_ref = 4.345 V of
# tests/test_the_redox_arithmetic_is_the_hand_computed_one.py, whose golden
# hand-computed E_ox for that set is 1.097277249 V (0.200 k / 1 - E_ref).
GIBBS = {
    "+3": -999.230, "+2": -999.550, "+1": -999.800, "0": -1000.000,
    "-1": -1000.100, "-2": -1000.150, "-3": -1000.180,
}
E_REF = 4.345
# Hand-computed golden of that test's module docstring: (G(+1)-G(0))/F - E_ref
M1_E_OX = 1.097277249


def _write(tmp_path: Path, name: str, text: str) -> Path:
    path = tmp_path / name
    path.write_text(text, encoding="utf-8")
    return path


def _no_error_rule_verdicts(obj, registry):
    """Every rule the registry ties to obj's kind, run; no ERROR finding."""
    findings = [run_rule(rule, obj)
                for rule in registry.rules_for(obj.kind)]
    errors = [f for f in findings if f.severity == "error"]
    assert not errors, f"{obj.kind} drew error findings: {errors}"
    return findings


def test_the_registry_control_names_what_the_seven_adapters_write():
    """The control, restated so it is red on the base for its own reason:
    every kind the seven adapters write is a SEALED registry kind on this
    branch. On base the seven kinds (chemical_shift, transition_energy,
    infrared_intensity, redox_potential, spin_contamination,
    relative_energy, energetic_span) are not registered, so this fails on
    base with a missing kind -- it measured nothing on the base before this
    line named the adapters' kinds. Named failing input: a kind the pack
    never registered, or one the seal refuses."""
    from delfin.ontology.domains.chemistry import registry as build

    reg = build()
    adapter_kinds = {
        "chemical_shift", "transition_energy", "oscillator_strength",
        "infrared_intensity", "redox_potential", "spin_contamination",
        "relative_energy", "energetic_span",
    }
    missing = adapter_kinds - set(reg.property_kinds)
    assert not missing, f"adapter kinds not registered: {missing}"
    assert len(reg.classes) == 11
    assert {"Compound", "Species", "Structure", "ConformerEnsemble",
            "Method", "Program", "Calculation", "Property", "Spectrum",
            "Run"} <= set(reg.classes)


def test_nmr_adapter_reads_the_reader_s_shifts_in_ppm(tmp_path):
    """The NMR adapter on what parse_nmr_orca returns: the shift is the
    reader's own delta (TMS ref minus isotropic shielding), in ppm, with
    the reference frozen as a condition. Named failing inputs for the
    mutants: a unit swap to eV (the assert on ``unit``) and an index-off
    that reads the isotropic shielding as the shift (the assert on the
    value: -0.255, not 31.655)."""
    from delfin.nmr_spectrum import parse_nmr_orca
    from delfin.ontology.domains.chemistry import adapters, registry

    out = _write(tmp_path, "h2o_nmr.out", _NMR_OUT)
    result = parse_nmr_orca(out)  # default TMS reference 31.4 ppm
    spectrum = adapters.nmr_spectrum_from_nmr_result(result, "calc-nmr")
    assert spectrum.spectrum_type == "NMR"
    assert spectrum.axis_unit == "ppm"
    assert len(spectrum.lines) == 3
    o_shift, o_iso = spectrum.lines[0]
    h_shift, h_iso = spectrum.lines[1]
    assert o_shift.value == pytest.approx(-314.055, abs=1e-6)
    assert h_shift.value == pytest.approx(-0.255, abs=1e-6)
    assert o_shift.unit == "ppm" and h_iso.unit == "ppm"
    assert o_shift.conditions["tms_reference_ppm"] == 31.4
    assert o_iso.value == pytest.approx(345.455, abs=1e-6)
    _no_error_rule_verdicts(spectrum, registry())


def test_uvvis_adapter_reads_the_reader_s_transitions_in_ev(tmp_path):
    """The UV-vis adapter on what parse_absorption_spectrum returns: the
    transition energy in eV and the oscillator strength in 1, the two
    numbers the TDDFT line printed. Named failing input for the unit-swap
    mutant: a line stated in cm-1 instead of eV."""
    from delfin.ontology.domains.chemistry import adapters, registry
    from delfin.uv_vis_spectrum import parse_absorption_spectrum

    out = _write(tmp_path, "uvvis.out", _UVVIS_OUT)
    transitions = parse_absorption_spectrum(out)
    assert len(transitions) == 1
    spectrum = adapters.uv_vis_spectrum_from_transitions(transitions,
                                                         "calc-uvvis")
    assert spectrum.spectrum_type == "UV-Vis"
    assert spectrum.axis_unit == "eV"
    position, intensity = spectrum.lines[0]
    assert position.value == pytest.approx(4.77, abs=1e-9)
    assert position.unit == "eV"
    assert intensity.value == pytest.approx(0.05, abs=1e-9)
    assert intensity.unit == "1"
    assert spectrum.broadening is None  # a stick spectrum; none invented
    _no_error_rule_verdicts(spectrum, registry())


def test_ir_adapter_reads_the_reader_s_modes_in_cm1_and_km_mol(tmp_path):
    """The IR adapter on what parse_ir_spectrum returns: the wavenumber in
    cm-1 and the intensity in km/mol, ORCA's two IR-table columns. Named
    failing input for the unit-swap mutant: an intensity stated in eps
    (L/(mol cm)) instead of km/mol."""
    from delfin.ir_spectrum import parse_ir_spectrum
    from delfin.ontology.domains.chemistry import adapters, registry

    out = _write(tmp_path, "ir.out", _IR_OUT)
    modes = parse_ir_spectrum(out)
    assert len(modes) == 2
    spectrum = adapters.ir_spectrum_from_modes(modes, "calc-ir")
    assert spectrum.spectrum_type == "IR"
    assert spectrum.axis_unit == "cm-1"
    first_pos, first_int = spectrum.lines[0]
    assert first_pos.value == pytest.approx(89.55, abs=1e-6)
    assert first_pos.unit == "cm-1"
    assert first_int.value == pytest.approx(0.30, abs=1e-6)
    assert first_int.unit == "km/mol"
    _no_error_rule_verdicts(spectrum, registry())


def test_redox_adapter_states_the_hand_computed_potential_in_volt():
    """The redox adapter on what calculate_redox_potentials + select_final_
    potentials return: the M1 E_ox of the seven-state hand-computed set,
    1.097277249 V, with the reference electrode named. Named failing
    inputs: a None value (the reader's 'not computed') and an unnamed
    reference are refused, not written as zero properties."""
    from delfin.cli_calculations import (calculate_redox_potentials,
                                         select_final_potentials)
    from delfin.ontology.domains.chemistry import adapters, registry

    m1, m2, m3, flags = calculate_redox_potentials(
        {"calc_method": "1"}, GIBBS, E_REF)
    e_ox, _e2, _e3, _r, _r2, _r3 = select_final_potentials(m1, m2, m3,
                                                           flags)
    prop = adapters.redox_potential_property(e_ox, "calc-redox", "E_ox",
                                             "SHE", "water")
    assert prop.property_kind == "redox_potential"
    assert prop.value.value == pytest.approx(M1_E_OX, abs=1e-6)
    assert prop.value.unit == "V"
    assert prop.value.conditions["reference_electrode"] == "SHE"
    assert prop.value.conditions["solvent"] == "water"
    assert prop.reference == "SHE"
    with pytest.raises(ValueError):
        adapters.redox_potential_property(None, "calc-redox", "E_ox", "SHE")
    with pytest.raises(ValueError):
        adapters.redox_potential_property(1.2, "calc-redox", "E_ox", "")
    _no_error_rule_verdicts(prop, registry())


def test_occupier_adapter_reads_the_last_deviation_and_refuses_none(tmp_path):
    """The OCCUPIER adapter on what the run's reader returns: the LAST
    <S**2> deviation of the output (0.0071, not the first block's 0.0123),
    in 1; the reader's None (no UHF block) is refused, not a zero. Named
    failing input for the index-off mutant: reading the FIRST deviation."""
    from delfin.occupier import _orca_s2_deviation
    from delfin.ontology.domains.chemistry import adapters, registry

    out = _write(tmp_path, "output.out", MARK + _OCCUPIER_OUT)
    deviation = _orca_s2_deviation(out)
    assert deviation == pytest.approx(0.0071, abs=1e-9)
    prop = adapters.spin_contamination_property(deviation, "calc-occ")
    assert prop.property_kind == "spin_contamination"
    assert prop.value.value == pytest.approx(0.0071, abs=1e-9)
    assert prop.value.unit == "1"
    plain = _write(tmp_path, "closed_shell.out",
                   MARK + "FINAL SINGLE POINT ENERGY      -76.400000000\n")
    assert _orca_s2_deviation(plain) is None
    with pytest.raises(ValueError):
        adapters.spin_contamination_property(None, "calc-occ")
    _no_error_rule_verdicts(prop, registry())


def test_crest_adapter_reads_the_ensemble_the_reader_parses(tmp_path):
    """The CREST adapter on what parse_ensemble returns from a CREST-format
    ensemble (CREST output is LGPL and shippable): members in the reader's
    frame order, Boltzmann weights only at a stated temperature and summing
    to 1, no weights at all without one, and an empty ensemble refused.
    Named failing input for the weight mutant: a weight stated without its
    temperature condition."""
    from delfin.ontology.domains.chemistry import adapters, registry

    ensemble = tmp_path / "crest_conformers.xyz"
    ensemble.write_text(
        "3\nc1 energy: -10.0012 Eh\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        "H 1.0 0.0 0.0\n"
        "3\nc2 energy: -10.0008 Eh\nC 0.0 0.0 0.0\nH 0.0 0.0 1.0\n"
        "H 1.0 0.0 0.0\n", encoding="utf-8")
    frames = parse_ensemble(ensemble)
    assert len(frames) == 2
    weighted = adapters.conformer_ensemble_from_crest_frames(
        frames, str(ensemble), temperature_k=298.15)
    assert weighted.members == ("conformer-0", "conformer-1")
    assert len(weighted.weights) == 2
    total = sum(q.value for _m, q in weighted.weights)
    assert total == pytest.approx(1.0, abs=1e-9)
    for _m, q in weighted.weights:
        assert q.unit == "1"
        assert q.conditions["temperature_k"] == 298.15
    unweighted = adapters.conformer_ensemble_from_crest_frames(
        frames, str(ensemble))
    assert unweighted.weights == ()
    with pytest.raises(ValueError):
        adapters.conformer_ensemble_from_crest_frames([], "empty")
    _no_error_rule_verdicts(weighted, registry())


def test_span_adapter_reads_the_hand_barrier_of_the_committed_fixture():
    """The energetic-span adapter on the committed indolizine fixture
    (tests/fixtures/gibbs_profile/synthetic/indolizine), through the real
    route -> discover -> build_profile -> analyse path: the span of pathway
    'aa' is the hand-computed barrier 12.5502 kcal/mol (expected.json),
    TDTS TS-1-aa over TDI SM, in kcal/mol. Named failing input for the
    index-off mutant: dg_r quoted as the barrier instead of delta_e."""
    from delfin.ontology.domains.chemistry import adapters, registry

    expected = json.loads((INDOLIZINE / "expected.json").read_text(
        encoding="utf-8"))
    route = load_route(INDOLIZINE / "route.yaml")
    profile = gp_energies.build_profile(route, discover(route.root))
    analysed = gp_analysis.analyse(profile)
    span = next(s for s in analysed.spans if s.pathway == "aa")
    assert span.tdts == "TS-1-aa" and span.tdi == "SM"
    prop = adapters.energetic_span_property(span, "calc-span")
    assert prop.property_kind == "energetic_span"
    assert prop.value.value == pytest.approx(
        expected["barriers_kcal"]["TS-1-aa"], abs=0.01)
    assert prop.value.unit == "kcal/mol"
    assert prop.value.conditions["tdts"] == "TS-1-aa"
    assert prop.value.conditions["tdi"] == "SM"
    _no_error_rule_verdicts(prop, registry())


def test_nmr_adapter_falls_back_to_the_result_s_reference():
    """The NMR adapter's per-shielding reference fallback: when a shielding
    record carries no reference of its own, the result's stated reference is
    the condition written. This drives the reader's own field (a shielding
    with ``tms_ref`` None under a result stating 31.4) -- no hand-built
    result object -- because the parse route always stamps the module
    default onto both. Named failing input for the negated condition at
    adapters.py:366: flipping ``is not None`` to ``is None`` would take the
    result's reference for a shielding that HAS one and vice versa, and the
    conditions asserted here would change."""
    import dataclasses
    from delfin.nmr_spectrum import NMRResult, NMRShielding, TMS_SHIELDING_1H
    from delfin.ontology.domains.chemistry import adapters

    own = NMRShielding(atom_index=0, orca_index=0, element="H",
                       isotropic_ppm=31.0, anisotropy_ppm=1.0,
                       tms_ref=50.0)
    bare = NMRShielding(atom_index=1, orca_index=1, element="H",
                        isotropic_ppm=31.0, anisotropy_ppm=1.0,
                        tms_ref=None)
    result = NMRResult(atoms=[], shieldings=[own, bare],
                       tms_ref=TMS_SHIELDING_1H)
    spectrum = adapters.nmr_spectrum_from_nmr_result(result, "calc-nmr-fb")
    assert spectrum.lines[0][0].conditions["tms_reference_ppm"] == 50.0
    assert spectrum.lines[1][0].conditions["tms_reference_ppm"] == \
        TMS_SHIELDING_1H
    # A record that carries NO reference anywhere gets no condition at all:
    # the module default is not stated as if the record had it.
    unstated = dataclasses.replace(result, tms_ref=None,
                                   shieldings=[bare])
    plain = adapters.nmr_spectrum_from_nmr_result(unstated, "calc-nmr-plain")
    assert "tms_reference_ppm" not in plain.lines[0][0].conditions


def test_redox_adapter_refuses_a_none_potential_before_the_reference():
    """The redox adapter's None refusal, driven through the real reader:
    with the '+3' Gibbs missing, calculate_redox_potentials leaves 'E_ox'
    out (cli_calculations.py builds the key only when both states exist),
    so the reader's own potential for that state is None. The refusal must
    fire on the VALUE, so a mutant that drops the None guard and defaults
    to 0.0 fails here with a property where the record states none. Named
    failing input: ``potential_v`` None from the reader."""
    from delfin.cli_calculations import calculate_redox_potentials
    from delfin.ontology.domains.chemistry import adapters

    no_plus3 = {k: v for k, v in GIBBS.items() if k != "+3"}
    m1_avg, _m2, m3_mix, _flags = calculate_redox_potentials(
        {"calc_method": "1"}, no_plus3, E_REF)
    # The reader builds 'E_ox_3' only when BOTH '0' and '+3' exist
    # (cli_calculations.py); without '+3' it states none for that state,
    # and _avg_or_none keeps that None.
    assert "E_ox_3" not in m1_avg
    none_from_reader = m3_mix.get("E_ox_3")
    assert none_from_reader is None
    # The refusal is asserted by EXCEPTION TYPE, not by pytest.raises:
    # on the real code the None potential raises ValueError (the reader's
    # own refusal); on a mutant that drops the raise (adapters.py:464 ->
    # ``pass``) the call falls through to Quantity(value=None), which the
    # core refuses with UnitError -- and UnitError IS a ValueError, so a
    # pytest.raises(ValueError) block catches BOTH and the mutant survives.
    # This test re-raises the UnitError by exact type: the refusal is a
    # ValueError (caught), the mutant's fall-through is a UnitError
    # (re-raised, failing the test).
    from delfin.common.units import UnitError
    from delfin.ontology.domains.chemistry import adapters

    try:
        refused = adapters.redox_potential_property(none_from_reader,
                                                    "calc-redox", "E_ox_3",
                                                    "SHE")
    except UnitError:
        raise  # the dropped-raise mutant's fall-through: NOT the refusal
    except ValueError:
        refused = None
    assert refused is None, (
        f"a None potential was turned into a property {refused!r}; the "
        "reader states none and the adapter must refuse, not default")
    with pytest.raises(ValueError):
        adapters.redox_potential_property(None, "calc-redox", "E_ox",
                                          "Fc/Fc+")


def test_spin_adapter_refuses_none_without_a_reference_value():
    """The OCCUPIER adapter's None refusal stands on its own: no property,
    no default. A mutant that drops the raise (adapters.py:500, replaced by
    ``pass``) falls through to Quantity(value=None), which the core refuses
    with UnitError -- and UnitError IS a ValueError, so catching ValueError
    cannot tell the two apart. This test re-raises the UnitError by exact
    type: the real refusal is a ValueError (caught), the mutant's
    fall-through is a UnitError (re-raised, failing the test). Named
    failing input: the reader's None (a closed-shell run, no UHF block)."""
    from delfin.common.units import UnitError
    from delfin.ontology.domains.chemistry import adapters

    try:
        refused = adapters.spin_contamination_property(None,
                                                       "calc-occ-none")
    except UnitError:
        raise  # the dropped-raise mutant's fall-through: NOT the refusal
    except ValueError:
        refused = None
    assert refused is None, (
        f"a None deviation was turned into a property {refused!r}; the "
        "reader states none and a zero deviation would claim a "
        "measurement that was never taken")


def test_span_adapter_states_dg_r_when_the_pathway_carries_one():
    """The energetic-span adapter's dg_r condition: a pathway that carries
    a reaction free energy states it, a pathway that carries None does not
    -- ``is not None`` flipped to ``is None`` (adapters.py:569) would put
    the dg_r on the None-span and take it off the stated one. Both spans
    are dataclass instances of the reader's own type (gibbs_profile.types.
    Span), built from the committed indolizine fixture's numbers."""
    from delfin.gibbs_profile.types import Span
    from delfin.ontology.domains.chemistry import adapters

    stated = Span(pathway="aa", tdts="TS-1-aa", tdi="SM",
                  delta_e=12.5502, dg_r=-1.2)
    prop = adapters.energetic_span_property(stated, "calc-span-dg")
    assert prop.value.conditions["dg_r_kcal_mol"] == -1.2
    unstated = Span(pathway="ab", tdts="TS-1-ab", tdi="SM",
                    delta_e=8.0, dg_r=None)
    prop2 = adapters.energetic_span_property(unstated, "calc-span-none")
    assert "dg_r_kcal_mol" not in prop2.value.conditions