"""The ontology's numbers are converted before they are compared or judged.

Every test here names the input that makes it fail on the base tree, and each
one is a defect that produced a number which looked reasonable and was wrong.

Imports are inside the tests so that a base tree without ``delfin.ontology``
gives each test its own verdict instead of aborting collection.
"""

from __future__ import annotations


# ---------------------------------------------------------------------------
# equal_within: convert, then subtract (item 6)
# ---------------------------------------------------------------------------

def test_equal_within_converts_before_subtracting():
    """1 Eh and 27.211386245988 eV are the same energy; the base answered False.

    It subtracted the two RAW numbers (26.2, nonsense) and converted that
    "difference" afterwards. Named failing input: ``equal_within(1 Eh,
    27.211386245988 eV, 1e-6 eV)``, and measured on the base: False.
    """
    from delfin.ontology.domains.chemistry import units as _chemistry_units  # registers
    from delfin.ontology.core.quantity import Quantity

    hartree = Quantity(1.0, "[Eh]")
    same_in_ev = Quantity(27.211386245988, "eV")
    assert hartree.equal_within(same_in_ev, Quantity(1e-6, "eV"))
    # The reverse direction must answer the same thing: equality is symmetric.
    assert same_in_ev.equal_within(hartree, Quantity(1e-6, "[Eh]"))


def test_equal_within_still_separates_quantities_that_differ():
    """Control: 1 Eh against 27.3 eV differs by 0.09 eV and must be False."""
    from delfin.ontology.domains.chemistry import units as _chemistry_units  # registers
    from delfin.ontology.core.quantity import Quantity

    assert not Quantity(1.0, "[Eh]").equal_within(
        Quantity(27.3, "eV"), Quantity(1e-6, "eV"))


def test_equal_within_refuses_a_cross_dimension_comparison():
    """An energy is not a wavelength, however equal the numbers look."""
    import pytest

    from delfin.ontology.domains.chemistry import units as _chemistry_units  # registers
    from delfin.ontology.core import units
    from delfin.ontology.core.quantity import Quantity

    with pytest.raises(units.UnitError):
        Quantity(1.0, "[Eh]").equal_within(Quantity(1.0, "nm"),
                                           Quantity(1e-6, "nm"))


# ---------------------------------------------------------------------------
# The two ambiguous spellings are refused (item 7)
# ---------------------------------------------------------------------------

def test_atomic_units_are_refused_as_a_spelling():
    """``au`` means atomic units in a result, an arbitrary detector reading in
    the lab kernel -- and the base mapped it to the Hartree. Named failing
    input: ``canonical("au")`` must raise; it answered ``[Eh]``."""
    import pytest

    from delfin.ontology.domains.chemistry import units as _chemistry_units  # registers
    from delfin.ontology.core import units

    for spelling in ("au", "a.u."):
        with pytest.raises(units.UnitError):
            units.canonical(spelling)


def test_a_bare_kcal_is_refused_because_it_is_not_a_molar_energy():
    """``kcal`` cannot say per mole or per particle; guessing loses an N_A.
    Named failing input: ``canonical("kcal")`` answered ``kcal/mol``."""
    import pytest

    from delfin.ontology.domains.chemistry import units as _chemistry_units  # registers
    from delfin.ontology.core import units

    assert units.canonical("kcal/mol") == "kcal/mol"
    with pytest.raises(units.UnitError):
        units.canonical("kcal")


def test_the_chemistry_pack_still_answers_the_spellings_a_chemist_writes():
    """Control: the unambiguous spellings must keep working."""
    from delfin.ontology.domains.chemistry import units as _chemistry_units  # registers
    from delfin.ontology.core import units

    assert units.canonical("hartree") == "[Eh]"
    assert units.canonical("eV") == "eV"
    # UCUM's angstrom code is Ao; "angstrom" resolves through the alias rows.
    assert units.canonical("angstrom") == "Ao"
    assert units.canonical("debye") == "D"
    assert units.canonical("cm^-1") == "cm-1"


# ---------------------------------------------------------------------------
# The ISC adapter reads the transition (item 8)
# ---------------------------------------------------------------------------

def _isc(rate=1.2e7, temperature=300.0, problem=None):
    from pathlib import Path

    from delfin.esd_results import ISCResult

    return ISCResult(rate=rate, temperature=temperature, delta_cm1=150.0,
                     soc=(None, None), fc_percent=None, ht_percent=None,
                     source=Path("esd.out"), problem=problem)


def test_the_isc_adapter_reads_a_triplet_to_singlet_rate_as_k_risc():
    """T1>S1 is the REVERSE crossing; the base wrote every rate as ``k_isc``
    and DELFIN's default ISCs are ``[S1>T1,T1>S1]``. Named failing input:
    ``transition="T1>S1"`` answered ``k_isc`` (measured on the base)."""
    from delfin.ontology.domains.chemistry import adapters

    prop = adapters.calculation_property_from_esd_isc(
        _isc(), calc_id="c1", transition="T1>S1")
    assert prop.property_kind == "k_risc"


def test_the_isc_adapter_reads_a_singlet_to_triplet_rate_as_k_isc():
    """The control: the forward direction keeps its kind."""
    from delfin.ontology.domains.chemistry import adapters

    prop = adapters.calculation_property_from_esd_isc(
        _isc(), calc_id="c1", transition="S1>T1")
    assert prop.property_kind == "k_isc"


def test_the_isc_adapter_refuses_a_sublevel_record():
    """``S1>T1(Ms=+1)`` is ONE sublevel's rate; the observed one is the sum
    (S->T) or mean (T->S) of the sublevels. Named failing input: a sublevel
    key was written as a property."""
    import pytest

    from delfin.ontology.domains.chemistry import adapters

    with pytest.raises(ValueError):
        adapters.calculation_property_from_esd_isc(
            _isc(), calc_id="c1", transition="S1>T1(Ms=+1)")


def test_the_isc_adapter_refuses_a_rate_the_parse_itself_rejected():
    """A ``problem`` means the rate is NOT a result; the reports say so and a
    Property would drop the marking. Named failing input: ``problem`` set with
    a rate present."""
    import pytest

    from delfin.ontology.domains.chemistry import adapters

    with pytest.raises(ValueError):
        adapters.calculation_property_from_esd_isc(
            _isc(problem="K*K is too large"), calc_id="c1", transition="S1>T1")


def test_the_isc_adapter_omits_a_temperature_it_does_not_have():
    """``temperature=None`` is 'not recorded', not "at no temperature" -- the
    base wrote ``{"temperature_k": None}``. Named failing input: temperature
    None."""
    from delfin.ontology.domains.chemistry import adapters

    prop = adapters.calculation_property_from_esd_isc(
        _isc(temperature=None), calc_id="c1", transition="S1>T1")
    assert "temperature_k" not in prop.value.conditions
    # The control: a temperature that IS there is still carried.
    kept = adapters.calculation_property_from_esd_isc(
        _isc(temperature=300.0), calc_id="c1", transition="S1>T1")
    assert kept.value.conditions["temperature_k"] == 300.0


def test_the_isc_adapter_refuses_a_transition_it_cannot_read():
    """A transition whose direction cannot be read would need its kind guessed.
    Named failing input: ``transition="S1-S0"`` (no ``>``)."""
    import pytest

    from delfin.ontology.domains.chemistry import adapters

    with pytest.raises(ValueError):
        adapters.calculation_property_from_esd_isc(
            _isc(), calc_id="c1", transition="S1-S0")


# ---------------------------------------------------------------------------
# Protonation is not the sign of the charge (item 9)
# ---------------------------------------------------------------------------

def test_protonation_state_is_not_guessed_from_the_charge_sign():
    """A pyridinium (+1) is protonated and the base called it "neutral"; the
    charge does not carry which acid lost a proton. Named failing input: a
    charge of +1 answered ``protonation_state="neutral"``."""
    from delfin.ontology.domains.chemistry import adapters
    from delfin.pka import Species as PkaSpecies

    for charge in (1, 0, -1):
        onto = adapters.species_from_pka_species(
            PkaSpecies(label=f"species-{charge}", charge=charge,
                       multiplicity=1, smiles="c1ccncc1"))
        assert onto.protonation_state == "", (charge, onto.protonation_state)
        # The charge itself IS carried, so nothing is lost.
        assert onto.charge == charge


# ---------------------------------------------------------------------------
# The two consistency rules (items 11, 12)
# ---------------------------------------------------------------------------

def _graph(methods, states):
    """A small provenance graph: a Method per entry, a Calculation per state.

    ``methods`` is the list of method dicts, one per calculation;
    ``states`` maps a calculation id to its property kinds, each with the
    calculation that produced it. Returns the ``id -> record`` context the
    rules read.
    """
    from delfin.ontology.core.quantity import Quantity
    from delfin.ontology.domains.chemistry.model import (Calculation, Method,
                                                         Property)

    context = {}
    for index, fields in enumerate(methods):
        method = Method(id=f"method-{index}", **fields)
        calculation = Calculation(id=f"calc-{index}", kind="Calculation",
                                  calculation_type="ESD",
                                  method=method.id)
        context[method.id] = method
        context[calculation.id] = calculation
    for calc_id, kinds in states.items():
        for kind, value in kinds.items():
            prop = Property(id=f"{calc_id}-{kind}", property_kind=kind,
                            value=Quantity(value, "eV"),
                            generated_by=(calc_id,))
            context[prop.id] = prop
    return context


def test_delta_e_st_from_two_calculations_is_an_error():
    """An E_ST from one run's S1 and another's T1 is two levels of theory
    wearing one number's name. Named failing input: S1 from ``calc-0``, T1
    from ``calc-1``."""
    from delfin.ontology.core.quantity import Quantity
    from delfin.ontology.domains.chemistry.model import Property
    from delfin.ontology.domains.chemistry.rules import \
        delta_e_st_from_one_calculation

    context = _graph(
        [{"functional": "PBE0", "basis": "def2-SVP"},
         {"functional": "PBE0", "basis": "def2-SVP"}],
        {"calc-0": {"s1_energy": 3.0}, "calc-1": {"t1_energy": 2.5}})
    derived = Property(
        id="delta", property_kind="delta_e_st",
        value=Quantity(0.5, "eV"), generated_by=("calc-0",),
        derived_from=("calc-0-s1_energy", "calc-1-t1_energy"))
    finding = delta_e_st_from_one_calculation(derived, context)
    assert finding.severity == "error", finding


def test_delta_e_st_from_one_calculation_passes():
    """Control: without this, a rule that always errors would pass the test
    above. The S1 and the T1 from ONE run must be ok."""
    from delfin.ontology.core.quantity import Quantity
    from delfin.ontology.domains.chemistry.model import Property
    from delfin.ontology.domains.chemistry.rules import \
        delta_e_st_from_one_calculation

    context = _graph([{"functional": "PBE0", "basis": "def2-SVP"}],
                     {"calc-0": {"s1_energy": 3.0, "t1_energy": 2.5}})
    derived = Property(
        id="delta", property_kind="delta_e_st",
        value=Quantity(0.5, "eV"), generated_by=("calc-0",),
        derived_from=("calc-0-s1_energy", "calc-0-t1_energy"))
    assert delta_e_st_from_one_calculation(derived, context).severity == "ok"


def test_a_derived_quantity_from_two_methods_is_an_error():
    """A rate derived from a gap and a SOC at two levels of theory is not one
    number. Named failing input: the sources name different method
    signatures."""
    from delfin.ontology.core.quantity import Quantity
    from delfin.ontology.domains.chemistry.model import Property
    from delfin.ontology.domains.chemistry.rules import derived_from_one_method

    context = _graph(
        [{"functional": "PBE0", "basis": "def2-SVP"},
         {"functional": "B3LYP", "basis": "def2-SVP"}],
        {"calc-0": {"delta_e_st": 0.5}, "calc-1": {"soc": 12.0}})
    derived = Property(
        id="rate", property_kind="k_risc", value=Quantity(1e7, "s^-1"),
        generated_by=("calc-0",), derived_from=("calc-0-delta_e_st",
                                                "calc-1-soc"))
    finding = derived_from_one_method(derived, context)
    assert finding.severity == "error", finding
    assert "B3LYP" in finding.reason or "calc-1-soc" in finding.reason


def test_a_derived_quantity_from_one_method_passes():
    """Control: one method for both sources must be ok, so the rule above is
    not 'always an error'."""
    from delfin.ontology.core.quantity import Quantity
    from delfin.ontology.domains.chemistry.model import Property
    from delfin.ontology.domains.chemistry.rules import derived_from_one_method

    context = _graph([{"functional": "PBE0", "basis": "def2-SVP"}],
                     {"calc-0": {"delta_e_st": 0.5, "soc": 12.0}})
    derived = Property(
        id="rate", property_kind="k_risc", value=Quantity(1e7, "s^-1"),
        generated_by=("calc-0",),
        derived_from=("calc-0-delta_e_st", "calc-0-soc"))
    assert derived_from_one_method(derived, context).severity == "ok"


def test_a_rule_that_raises_is_an_error_not_a_pass():
    """A rule that raises must not read as a pass.

    The base CODE was already fail-closed; what was missing was any test at
    all, so the branch could have returned ok on every crash unnoticed. This
    test passes on the base too, and says so rather than claiming a red it
    does not have.

    Named inputs, and why there are two: ``run_rule`` catches ``Exception``,
    so a test that raises only ``ZeroDivisionError`` still passes after the
    handler is narrowed to ``except ZeroDivisionError`` -- measured, the
    narrowed handler left such a test green. A ``TypeError`` is raised as
    well, because it is not an ``ArithmeticError``: any handler narrower than
    ``Exception`` lets it propagate out of ``run_rule`` and fails here.
    """
    from delfin.ontology.core.rules import Rule, run_rule

    def exploding(subject):
        raise ZeroDivisionError("the rule could not do its arithmetic")

    finding = run_rule(Rule(name="rule_explodes", applies_to="Property",
                            check=exploding), object())
    assert finding.severity == "error", finding
    assert "ZeroDivisionError" in finding.reason
    assert ("exception_type", "ZeroDivisionError") in finding.evidence

    def exploding_unrelatedly(subject):
        raise TypeError("the rule was handed the wrong kind of subject")

    other = run_rule(Rule(name="rule_explodes_too", applies_to="Property",
                          check=exploding_unrelatedly), object())
    assert other.severity == "error", other
    assert "TypeError" in other.reason
    assert ("exception_type", "TypeError") in other.evidence


def test_run_rule_passes_a_real_finding_through():
    """The control: a rule that returns ok is not turned into an error."""
    from delfin.ontology.core.rules import Rule, ok, run_rule

    finding = run_rule(Rule(name="rule_ok", applies_to="Property",
                            check=lambda subject: ok("rule_ok")), object())
    assert finding.severity == "ok"


def test_the_registry_carries_the_two_rules():
    """The rules are registered, not merely defined: the registry is how the
    result gate asks which rules apply to a kind."""
    from delfin.ontology.domains.chemistry import registry

    reg = registry()
    assert "rule_delta_e_st_from_one_calculation" in reg.rules
    assert "rule_derived_from_one_method" in reg.rules
    assert reg.rules_for("delta_e_st"), "no rule applies to a delta_e_st"
