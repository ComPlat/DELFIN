"""The screen: what a run refuses to pay an oracle call for.

The measured claims of :mod:`delfin.chemdarwin.screen` are tests here, not
sentences in a document: the seventeen published chromophores are a fixture,
and the statement that the shipped presets keep all of them while the
medicinal-chemistry arm keeps none is checked molecule by molecule.
"""

from __future__ import annotations

import pytest

rdkit = pytest.importorskip("rdkit")

from delfin.chemdarwin.descriptors import pi_system_sizes  # noqa: E402
from delfin.chemdarwin.molecule import mol_from_smiles  # noqa: E402
from delfin.chemdarwin.run import Run, RunConfig  # noqa: E402
from delfin.chemdarwin.screen import (  # noqa: E402
    ALERT_SETS,
    SCREENS,
    Alerts,
    Charge,
    Conjugation,
    Elements,
    PiSystem,
    PropertyWindow,
    Radicals,
    Refusal,
    Rings,
    Screen,
    Size,
    get_screen,
    register_screen,
    screen_names,
)

#: Published chromophores, by the family each one stands for. The claim the
#: presets are measured against: a screen for this domain keeps every one of
#: them. Formulas were checked against the published compositions (DANS
#: C16H16N2O2, Disperse Red 1 C16H18N4O3, 4CzIPN C56H32N6, DMAC-TRZ
#: C36H28N4, ACRSA C31H21NO2S) -- and, where a constitutional isomer has the
#: same formula, the connectivity is checked too
#: (test_the_two_isomer_prone_fixtures_are_the_named_compounds): the first
#: version of this fixture held the para-dicyano isomer of 4CzIPN and a DCM
#: isomer with the dicyanomethylene beside the pyran oxygen, and both passed
#: a formula check.
CHROMOPHORES = {
    "p-nitroaniline": "Nc1ccc([N+](=O)[O-])cc1",
    "2-methyl-4-nitroaniline": "Cc1cc([N+](=O)[O-])ccc1N",
    "DANS": "CN(C)c1ccc(/C=C/c2ccc([N+](=O)[O-])cc2)cc1",
    "disperse red 1": "CCN(CCO)c1ccc(/N=N/c2ccc([N+](=O)[O-])cc2)cc1",
    "methyl orange (acid form)":
        "CN(C)c1ccc(/N=N/c2ccc(S(=O)(=O)O)cc2)cc1",
    "DAST cation": "C[n+]1ccc(/C=C/c2ccc(N(C)C)cc2)cc1",
    "a julolidine nitrostilbene":
        "O=[N+]([O-])c1ccc(/C=C/c2cc3CCCN4CCCc(c34)c2)cc1",
    "a dicyanovinyl thiophene":
        "CN(C)c1ccc(-c2ccc(/C=C(\\C#N)C#N)s2)cc1",
    "a Brooker merocyanine": "C[n+]1ccc(/C=C/c2ccc([O-])cc2)cc1",
    "a TCF chromophore":
        "CN(C)c1ccc(/C=C/C2=C(C#N)C(C)(C)OC2=C(C#N)C#N)cc1",
    "DCM": "CC1=CC(=C(C#N)C#N)C=C(O1)/C=C/c1ccc(N(C)C)cc1",
    "4CzIPN":
        "N#Cc1c(-n2c3ccccc3c3ccccc32)c(C#N)c(-n2c3ccccc3c3ccccc32)"
        "c(-n2c3ccccc3c3ccccc32)c1-n1c2ccccc2c2ccccc21",
    "DMAC-TRZ":
        "CC1(C)c2ccccc2N(c2ccc(-c3nc(-c4ccccc4)nc(-c4ccccc4)n3)cc2)"
        "c2ccccc21",
    "a phenoxazine triazine emitter":
        "Cc1ccc(-c2nc(-c3ccccc3)nc(-c3ccc(N4c5ccccc5Oc5ccccc54)cc3)n2)cc1",
    "2CzPN": "N#Cc1ccc(-n2c3ccccc3c3ccccc32)c(-n2c3ccccc3c3ccccc32)c1C#N",
    "ACRSA":
        "O=S1(=O)c2ccccc2C2(c3ccccc31)c1ccccc1N(c1ccccc1)c1ccccc12",
    "a boron-nitrogen emitter core": "CN1c2ccccc2B(c2ccccc2)c2ccccc21",
}

DANS = CHROMOPHORES["DANS"]


def refusal_of(screen_name: str, smiles: str):
    return get_screen(screen_name).refusal(smiles)


# -- the rules -------------------------------------------------------

def test_the_element_rule_names_what_it_found():
    why = Elements().reason(mol_from_smiles("[As](c1ccccc1)(c1ccccc1)c1ccccc1"))
    assert why == "contains As"


def test_the_element_rule_passes_the_organic_set():
    assert Elements().reason(mol_from_smiles(DANS)) is None


def test_an_empty_element_set_is_refused_instead_of_refusing_everything():
    with pytest.raises(ValueError, match="refuses every molecule"):
        Elements(allowed=frozenset())


def test_the_size_rule_has_both_bounds():
    rule = Size(min_heavy=4, max_heavy=10)
    assert "below" in rule.reason(mol_from_smiles("CCO"))
    assert "above" in rule.reason(mol_from_smiles(DANS))
    assert rule.reason(mol_from_smiles("c1ccccc1")) is None


def test_a_size_window_that_cannot_be_met_is_refused_at_construction():
    with pytest.raises(ValueError, match="below"):
        Size(min_heavy=20, max_heavy=10)
    with pytest.raises(ValueError, match="at least 1"):
        Size(min_heavy=0)


def test_radicals_are_refused_and_the_bound_can_be_raised():
    artefact = mol_from_smiles("[CH2]c1ccccc1")
    assert "unpaired" in Radicals().reason(artefact)
    assert Radicals(allowed=2).reason(artefact) is None


def test_a_salt_stays_and_an_artefact_goes():
    assert Charge().reason(mol_from_smiles(CHROMOPHORES["DAST cation"])) is None
    quad = "C[N+](C)(C)CC[N+](C)(C)CC[N+](C)(C)CC[N+](C)(C)C"
    assert "net charge of +4" in Charge().reason(mol_from_smiles(quad))


def test_the_ring_rule_reports_the_largest_ring():
    why = Rings().reason(mol_from_smiles("C1=CC=CCCCCC1"))
    assert why == "has a ring of 9 atoms, above the 8 allowed"


def test_a_macrocycle_is_opened_by_raising_the_bound_not_by_dropping_the_rule():
    porphine = "c1cc2cc3ccc(cc4ccc(cc5ccc(cc1n2)[nH]5)n4)[nH]3"
    assert Rings().reason(mol_from_smiles(porphine)) is not None
    assert Rings(largest=16).reason(mol_from_smiles(porphine)) is None


def test_fused_systems_are_counted_transitively():
    # Nine rings fused in a chain: the first and the last share no atom, so
    # a pairwise count would report two and the union-find reports nine.
    acene = "c1ccc2cc3cc4cc5cc6cc7ccccc7cc6cc5cc4cc3cc2c1"
    why = Rings().reason(mol_from_smiles(acene))
    assert why is not None and "fuses" in why
    assert Rings(fused=9).reason(mol_from_smiles(acene)) is None


def test_the_carbazole_donors_of_the_tadf_family_pass_the_fused_bound():
    assert Rings().reason(mol_from_smiles(CHROMOPHORES["4CzIPN"])) is None


def test_the_pi_rule_separates_a_chromophore_from_an_alkane():
    assert PiSystem().reason(mol_from_smiles("c1ccccc1")) is None
    why = PiSystem().reason(mol_from_smiles("C1CCC2CCCCC2C1"))
    assert why is not None and "no pi system" in why


def test_the_pi_bound_is_six_because_of_the_multi_resonance_core():
    core = mol_from_smiles(CHROMOPHORES["a boron-nitrogen emitter core"])
    # The boron-nitrogen bridge is written with single bonds, so the pi
    # graph splits the core into its two rings. A bound above six would
    # refuse a published emitter core.
    assert pi_system_sizes(core)[0] == 6
    assert PiSystem().reason(core) is None
    assert PiSystem(min_atoms=7).reason(core) is not None


def test_pi_system_sizes_is_empty_for_a_molecule_with_no_pi_atom():
    assert pi_system_sizes(mol_from_smiles("CCO")) == []


def test_the_conjugation_rule_reports_the_descriptors_own_reason():
    why = Conjugation().reason(mol_from_smiles("c1ccccc1"))
    assert why is not None
    assert why.startswith("has no measurable donor-acceptor path:")


def test_the_conjugation_rule_passes_a_classical_push_pull_dye():
    assert Conjugation().reason(mol_from_smiles(DANS)) is None


def test_a_short_span_is_refused_by_its_number():
    why = Conjugation(min_span=12).reason(mol_from_smiles(DANS))
    assert why == "spans 10 pi atoms, below the 12 a conjugated system needs"


def test_the_property_window_reports_the_first_bound_it_crosses():
    why = PropertyWindow().reason(mol_from_smiles(CHROMOPHORES["4CzIPN"]))
    assert why is not None and why.startswith("weighs 788.9")


def test_an_alert_rule_needs_a_collection_and_refuses_an_invented_one():
    with pytest.raises(ValueError, match="refuses nothing"):
        Alerts()
    with pytest.raises(ValueError, match="ships no alert collection"):
        Alerts(("NOT_A_CATALOG",))


def test_every_named_alert_collection_can_be_built():
    for name in ALERT_SETS:
        assert Alerts((name,)).reason(mol_from_smiles("c1ccccc1")) is None


def test_an_alert_names_the_entry_that_matched():
    why = Alerts(("BRENK",)).reason(mol_from_smiles(DANS))
    assert why == "matches the alert nitro_group"

# -- the screen -------------------------------------------------------

def test_a_screen_asks_its_rules_in_order_and_reports_the_first():
    screen = Screen([Size(min_heavy=40), Radicals()], name="two")
    refusal = screen.refusal("[CH2]c1ccccc1")
    assert isinstance(refusal, Refusal)
    assert refusal.rule == "size"
    # The same molecule, the other order: the first rule that refuses wins,
    # so the reported reason is a property of the screen and not of luck.
    other = Screen([Radicals(), Size(min_heavy=40)], name="two")
    assert other.refusal("[CH2]c1ccccc1").rule == "radicals"


def test_a_refusal_reads_as_one_line():
    assert Refusal("size", "too small").text == "size: too small"


def test_an_empty_screen_refuses_nothing_but_still_refuses_a_non_molecule():
    screen = get_screen("off")
    assert screen.empty
    assert screen.refusal(DANS) is None
    refusal = screen.refusal("not a molecule at all")
    assert refusal is not None and refusal.rule == "parse"


def test_a_parsed_molecule_is_not_parsed_again():
    # The caller hands the mol in; a screen that ignored it would parse once
    # per rule, and the alert catalogue compiles 480 SMARTS.
    mol = mol_from_smiles(DANS)
    assert get_screen("sanity").refusal("anything at all", mol) is None


def test_two_rules_with_one_name_are_refused():
    with pytest.raises(ValueError, match="ambiguous"):
        Screen([Size(), Size(min_heavy=5)])


def test_something_that_is_not_a_rule_is_refused():
    with pytest.raises(TypeError, match="not a screen rule"):
        Screen(["elements"])


def test_the_rule_names_are_the_order_they_are_asked_in():
    assert get_screen("sanity").rule_names == (
        "elements", "size", "charge", "radicals", "rings")
    assert get_screen("chromophore").rule_names[-1] == "pi_system"
    assert get_screen("push-pull").rule_names[-1] == "conjugation"


# -- what the presets are measured against ----------------------------

@pytest.mark.parametrize("name", sorted(CHROMOPHORES))
def test_every_published_chromophore_parses(name):
    assert mol_from_smiles(CHROMOPHORES[name]) is not None


@pytest.mark.parametrize("name", sorted(CHROMOPHORES))
def test_the_sanity_screen_keeps_every_published_chromophore(name):
    assert refusal_of("sanity", CHROMOPHORES[name]) is None


@pytest.mark.parametrize("name", sorted(CHROMOPHORES))
def test_the_chromophore_screen_keeps_every_published_chromophore(name):
    assert refusal_of("chromophore", CHROMOPHORES[name]) is None


@pytest.mark.parametrize("name", sorted(CHROMOPHORES))
def test_the_medicinal_chemistry_arm_refuses_every_one_of_them(name):
    # The measurement the module docstring rests on, molecule by molecule:
    # a screen built from a property window and published alert sets throws
    # away the target of the search. Not a recommendation -- the arm that
    # makes the statement reproducible.
    refusal = refusal_of("drug-like", CHROMOPHORES[name])
    assert refusal is not None
    assert refusal.rule in ("properties", "alerts")


def test_the_alerts_refuse_the_groups_a_chromophore_is_built_from():
    # Each of these is the alert that fires FIRST on a published dye under
    # the combined PAINS and Brenk catalogue, which is the point: the donor,
    # the acceptor and the bridge are what the medicinal-chemistry lists
    # were written to remove. The donor alert fires before the acceptor one
    # on a dye that carries both (DANS matches the dialkylaniline entry
    # first and the nitro entry only when Brenk is asked alone, which
    # test_an_alert_names_the_entry_that_matched pins).
    expected = {
        "DANS": "anil_di_alk_B(251)",
        "disperse red 1": "anil_di_alk_A(478)",
        "a dicyanovinyl thiophene": "conjugated_nitrile_group",
        "a Brooker merocyanine": "quaternary_nitrogen_1",
        "a boron-nitrogen emitter core": "heavy_metal",
    }
    for name, alert in expected.items():
        refusal = refusal_of("drug-like", CHROMOPHORES[name])
        assert refusal.rule == "alerts", name
        assert refusal.reason == "matches the alert " + alert, name


def test_the_push_pull_arm_refuses_eleven_of_the_seventeen():
    # The narrowing is deliberate and its size is stated: the span
    # descriptor reads the classical dialkylamino-nitro family and not the
    # aryl-amine donors of the TADF family, the anionic donors or the
    # cationic acceptors.
    refused = [name for name, smiles in CHROMOPHORES.items()
               if refusal_of("push-pull", smiles) is not None]
    assert len(refused) == 11
    assert "4CzIPN" in refused
    assert "DANS" not in refused


def test_junk_is_refused_by_the_rule_that_should_catch_it():
    cases = {
        "CCO": "size",
        "[As](c1ccccc1)(c1ccccc1)c1ccccc1": "elements",
        "[CH2]c1ccccc1": "radicals",
        "C[N+](C)(C)CC[N+](C)(C)CC[N+](C)(C)CC[N+](C)(C)C": "charge",
        "C1=CC=CCCCCC1": "rings",
        "C1CCC2CCCCC2C1": "pi_system",
    }
    for smiles, rule in cases.items():
        refusal = refusal_of("chromophore", smiles)
        assert refusal is not None, smiles
        assert refusal.rule == rule, smiles


# -- the registry ------------------------------------------------------

def test_the_shipped_screens_are_registered_and_sorted():
    assert screen_names() == ["chromophore", "drug-like", "off",
                              "push-pull", "sanity"]


def test_every_call_builds_a_fresh_screen():
    first, second = get_screen("sanity"), get_screen("sanity")
    assert first is not second


def test_an_unknown_screen_names_what_exists():
    with pytest.raises(KeyError, match="push-pull"):
        get_screen("sanitary")


def test_a_contributed_screen_can_be_registered_once():
    try:
        register_screen("elements-only",
                        lambda: Screen([Elements()], name="elements-only"))
        assert get_screen("elements-only").rule_names == ("elements",)
        with pytest.raises(ValueError, match="already registered"):
            register_screen("elements-only", lambda: get_screen("off"))
        with pytest.raises(TypeError, match="factory"):
            register_screen("not-callable", "off")
    finally:
        SCREENS.pop("elements-only", None)
        SCREENS.pop("not-callable", None)


def test_a_factory_that_returns_something_else_is_refused():
    try:
        register_screen("wrong", lambda: "off")
        with pytest.raises(TypeError, match="not a Screen"):
            get_screen("wrong")
    finally:
        SCREENS.pop("wrong", None)

# -- the run -----------------------------------------------------------

def a_run(screen: str, *, seeds=None, budget: int = 24, seed: int = 1,
          mode: str = "ga"):
    config = RunConfig(seed=seed, budget=budget, oracle="qed",
                       seeds=list(seeds or [DANS]), population=6,
                       screen=screen, mode=mode)
    run = Run(config)
    return run, run.execute()


def test_a_run_without_a_screen_says_nothing_about_one():
    _run, record = a_run("off")
    # The default keeps every existing record byte for byte: a reader must
    # be able to tell "nobody screened" from "a screen refused nothing".
    assert "screen" not in record


def test_a_run_with_a_screen_records_the_rules_it_asked():
    _run, record = a_run("chromophore")
    assert record["screen"]["name"] == "chromophore"
    assert record["screen"]["rules"][0] == "elements"
    assert record["screen"]["rules"][-1] == "pi_system"
    assert isinstance(record["screen"]["refused"], dict)


def test_what_the_screen_refused_is_counted_per_rule():
    _run, record = a_run("chromophore", budget=40)
    refused = record["screen"]["refused"]
    assert refused, "the shipped operators produce products a screen refuses"
    assert set(refused) <= set(get_screen("chromophore").rule_names)
    assert all(isinstance(count, int) and count > 0
               for count in refused.values())


def test_an_unknown_screen_is_refused_before_anything_is_measured():
    with pytest.raises(ValueError, match="unknown screen"):
        RunConfig(seed=1, budget=8, oracle="qed", seeds=[DANS],
                  screen="sanitary")


def test_the_screen_judges_proposals_and_not_the_seeds():
    # Ethanol is below the size rule. A caller who names it as the seed
    # means it: screening the seed list would leave the run with nothing to
    # measure and a record that blames the operators.
    run, record = a_run("sanity", seeds=["CCO"], budget=12)
    assert get_screen("sanity").refusal("CCO") is not None
    assert record["budget_used"] >= 1
    assert record["best"]["smiles"] == "CCO"


def test_a_screen_that_refuses_everything_stops_the_run_without_blaming_an_operator():
    try:
        register_screen(
            "test-refuse-all",
            lambda: Screen([Size(min_heavy=200, max_heavy=300)],
                           name="test-refuse-all"))
        run, record = a_run("test-refuse-all", budget=24)
        assert record["rejected_children"] > 0
        stages = {failure["stage"] for failure in record["failures"]}
        assert "screen" in stages
        screened = [failure for failure in record["failures"]
                    if failure["stage"] == "screen"]
        assert screened[0]["reason"].startswith("size: has ")
        # Only the seed was worth measuring, so only the seed was paid for.
        assert record["budget_used"] == 1
    finally:
        SCREENS.pop("test-refuse-all", None)


def test_the_screen_runs_before_the_draw_and_not_after_it():
    # A product the screen refuses must not be able to win the draw. With
    # the screen after the draw, a refused pick would cost the generation
    # its child although a valid sibling was proposed beside it; the
    # observable consequence is that screening changes WHICH children are
    # kept, never how many draws a generation makes.
    plain, plain_record = a_run("off", budget=40)
    screened, screened_record = a_run("chromophore", budget=40)
    assert screened_record["screen"]["refused"]
    plain_molecules = {call["smiles"] for call in plain_record["oracle_calls"]}
    screened_molecules = {call["smiles"]
                          for call in screened_record["oracle_calls"]}
    assert plain_molecules != screened_molecules
    # Nothing the screen refuses was measured.
    screen = get_screen("chromophore")
    measured_after_the_seed = screened_molecules - set(screened.config.seeds)
    assert all(screen.refusal(smiles) is None
               for smiles in measured_after_the_seed)


def test_two_runs_with_one_screen_and_one_seed_agree_to_the_byte():
    _first, first_record = a_run("chromophore", budget=24, seed=7)
    _second, second_record = a_run("chromophore", budget=24, seed=7)
    assert first_record == second_record


def test_the_archive_bookkeeping_still_balances_with_a_screen():
    # Every breeding draw lands in exactly one bucket. A screened draw is a
    # new bucket, so the identity the record states would silently break if
    # it were not counted. The screen used here refuses EVERY product, so
    # the bucket is guaranteed to be non-empty -- with a shipped screen the
    # case may not arise in a short run, and a conditional assertion would
    # prove nothing.
    try:
        register_screen(
            "test-refuse-all-archive",
            lambda: Screen([Size(min_heavy=200, max_heavy=300)],
                           name="test-refuse-all-archive"))
        _run, record = a_run("test-refuse-all-archive", budget=30,
                            mode="archive")
    finally:
        SCREENS.pop("test-refuse-all-archive", None)
    assert record["rejection_counts"]["screened"] > 0
    assert record["rejection_class_doc"]["screened"]
    assert record["bookkeeping"]["draws_balanced"] is True


def test_the_screen_is_built_once_and_holds_no_count_of_its_own():
    run, _record = a_run("chromophore", budget=24)
    # The tally is the run, not the screen: a shared screen would carry one
    # run into the record of the next.
    assert not hasattr(run.screen, "screened")
    assert isinstance(run.screened, dict)
    second = Run(RunConfig(seed=1, budget=8, oracle="qed", seeds=[DANS],
                           screen="chromophore"))
    assert second.screened == {}


def test_the_command_line_reaches_the_run():
    from delfin.chemdarwin.cli import build_parser

    args = build_parser().parse_args(
        ["run", "--oracle", "qed", "--budget", "8", "--seed", "1",
         "--out", "/tmp/unused-by-this-test", "--screen", "push-pull"])
    assert args.screen == "push-pull"
    default = build_parser().parse_args(
        ["run", "--oracle", "qed", "--budget", "8", "--seed", "1",
         "--out", "/tmp/unused-by-this-test"])
    assert default.screen == "off"


def test_the_command_line_offers_exactly_the_registered_screens():
    from delfin.chemdarwin.cli import build_parser

    for action in build_parser()._subparsers._group_actions[0].choices[
            "run"]._actions:
        if action.dest == "screen":
            assert sorted(action.choices) == screen_names()
            break
    else:
        pytest.fail("the run verb has no --screen flag")

def test_the_two_isomer_prone_fixtures_are_the_named_compounds():
    # A formula check cannot see a constitutional isomer, and both of these
    # have one that a careless SMILES produces: 4CzIPN is
    # benzene-1,3-dicarbonitrile (meta), not the para isomer, and DCM is the
    # 4H-pyran-4-ylidene, not the 2-ylidene beside the ring oxygen.
    from rdkit import Chem

    four = mol_from_smiles(CHROMOPHORES["4CzIPN"])
    nitriles = [hit[0] for hit in
                four.GetSubstructMatches(Chem.MolFromSmarts("c-C#N"))]
    assert len(nitriles) == 2
    assert len(Chem.GetShortestPath(four, *nitriles)) - 1 == 2
    assert len(four.GetSubstructMatches(
        Chem.MolFromSmarts("n1c2ccccc2c2ccccc21"))) == 4
    dcm = mol_from_smiles(CHROMOPHORES["DCM"])
    oxygen = next(atom.GetIdx() for atom in dcm.GetAtoms()
                  if atom.GetSymbol() == "O")
    ylidene = dcm.GetSubstructMatch(
        Chem.MolFromSmarts("[C;R]=C(C#N)C#N"))[0]
    assert len(Chem.GetShortestPath(dcm, oxygen, ylidene)) - 1 == 3


def test_a_spiro_centre_is_not_a_fusion():
    # Two rings sharing ONE atom are joined at a point, not welded: each is a
    # ring a synthesist builds on its own. Counting the pair as a two-ring
    # system made the bound refuse spiro[4.5]decane.
    assert Rings(fused=1).reason(mol_from_smiles("C1CCC2(CC1)CCCC2")) is None


def test_a_bridged_bicycle_stays_one_system():
    # Two rings sharing a path of two or more atoms ARE fused, and norbornane
    # must not become two systems when the spiro case is excluded.
    why = Rings(fused=1).reason(mol_from_smiles("C1CC2CCC1C2"))
    assert why is not None and why.startswith("fuses 2 rings")


def test_the_ring_set_does_not_depend_on_an_earlier_ring_perception():
    # GetRingInfo returns whatever the last perception left behind: for
    # cubane the symmetrised set has six rings and the plain SSSR five, which
    # is a refusal on either side of a bound of five. The rule asks for the
    # symmetrised set itself, so the answer is a function of the molecule.
    from rdkit import Chem

    mol = mol_from_smiles("C12C3C4C1C5C2C3C45")
    before = Rings(fused=5).reason(mol)
    Chem.GetSSSR(mol)
    assert Rings(fused=5).reason(mol) == before
    assert before is not None and before.startswith("fuses 6 rings")


def test_hydrogen_counts_as_an_element():
    # Hydrogens are implicit in a parsed molecule and absent from GetAtoms(),
    # so an allowed set without H used to accept methane in both spellings.
    assert Elements({"C"}).reason(mol_from_smiles("C")) == "contains H"
    assert Elements({"C"}).reason(mol_from_smiles("[CH4]")) == "contains H"
    assert Elements({"C", "H"}).reason(mol_from_smiles("C")) is None


def test_the_property_window_checks_the_polar_surface_it_cites():
    # The Veber pair is the rotatable bond bound AND the polar surface bound;
    # a window that cites both and measures one is not that window.
    crowded = mol_from_smiles("NC(=O)NC(=O)NC(=O)NC(=O)N")
    why = PropertyWindow().reason(crowded)
    assert why is not None and why.startswith("has a polar surface of 156.4")
    assert PropertyWindow(max_tpsa=200.0).reason(crowded) is None


def test_a_named_screen_with_no_rules_still_appears_in_the_record():
    # "a screen was asked for" is the caller NAMING one, not the screen
    # holding rules: reading the rule list made a registered empty screen
    # indistinguishable from no screen at all.
    try:
        register_screen("test-empty-named", lambda: Screen((), name="test-empty-named"))
        _run, record = a_run("test-empty-named", budget=8)
    finally:
        SCREENS.pop("test-empty-named", None)
    assert record["screen"] == {"name": "test-empty-named", "rules": [],
                                "refused": {}}
    _plain, plain_record = a_run("off", budget=8)
    assert "screen" not in plain_record
