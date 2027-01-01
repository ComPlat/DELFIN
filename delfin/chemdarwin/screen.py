"""A screen on proposals: which molecules are worth measuring at all.

A source decides what it CAN make, and the gate decides what the space may
hold relative to the parent it came from
(:class:`delfin.chemdarwin.space.Gate`). Neither asks the third question an
expensive objective forces: is this product worth an oracle call. A reaction
SMARTS that fires on the wrong atom answers a molecule RDKit parses happily
-- a carbon with five bonds is refused by the parser, a nine-membered ring
carrying three cumulated double bonds is not -- and such a product costs the
same xTB or DFT call as a real candidate.

The screen is therefore ABSOLUTE where the gate is RELATIVE: it reads one
molecule, with no reference to any parent, and answers the first reason it
may not be measured, or nothing.

What this module deliberately does not do by default. The obvious screen for
junk is a published alert set: PAINS (Baell and Holloway, J. Med. Chem. 53
(2010) 2719), the Brenk list (Brenk et al., ChemMedChem 3 (2008) 435), the
NIH and ZINC sets and the ChEMBL collections -- sixteen of which RDKit ships
in ``FilterCatalog``, so they cost no new dependency. Measured against
seventeen published chromophores (the table in
``docs/design/chemdarwin.md``), PAINS and Brenk together reject twelve, and
the five they let through are the TADF emitters, which the property window
then rejects for mass or calculated logP -- seventeen of seventeen between
them. The alerts fire on the very groups that make a chromophore work: the
nitro acceptor of DANS (Brenk ``nitro_group``), the
dialkylaniline donor of nearly every push-pull dye (PAINS_A
``anil_di_alk_B``), the azo bridge of Disperse Red 1 (NIH ``azo_aryl``), the
dicyanovinyl acceptor of a TCF dye (Brenk ``conjugated_nitrile_group``), the
stilbazolium nitrogen of DAST (Brenk ``quaternary_nitrogen_1``) and the
boron of a multi-resonance TADF emitter, which Brenk reports as
``heavy_metal``. A screen built from those sets would throw away the target
of the search. They are offered by name, and they are off in every shipped
preset except ``drug-like``, which exists to make that measurement
reproducible rather than to be run.

What is left is the part that does separate a product from junk in this
domain, and it is mostly valence and topology: elements the method can treat,
a size window, unpaired electrons, an implausible net charge, ring sizes a
synthesist would recognise. Those five are the ``sanity`` preset.
``chromophore`` adds the one domain rule that can be stated without a model
and without assuming what the dye looks like: a molecule with no pi system
of at least one aromatic ring is not a chromophore
(:func:`delfin.chemdarwin.descriptors.pi_system_sizes`).

The stricter question -- where the donor and the acceptor are -- belongs to
the ``push-pull`` preset and is narrower than it sounds. Measured on the same
sixteen chromophores, the shipped span descriptor finds no donor or no
acceptor in eleven of them: an unsubstituted aniline donor, a ring-fused
alkylamine (julolidine), every aryl-amine donor of the TADF family
(carbazole, acridine, phenoxazine), an anionic phenolate donor and a
cationic pyridinium acceptor are all outside its definition. ``push-pull``
is therefore a deliberate narrowing to the classical dialkylamino-nitro
family, not a general chromophore screen.

The rules are frozen dataclasses and the screen holds no counters: a screen
may be shared between runs, and a rule that remembered anything would carry
one run into the record of the next. Counting is the caller side, in
:class:`delfin.chemdarwin.run.Run`.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass
from functools import lru_cache
from typing import Protocol, runtime_checkable

__all__ = [
    "ALERT_SETS",
    "Alerts",
    "Charge",
    "Conjugation",
    "Elements",
    "PiSystem",
    "PropertyWindow",
    "Radicals",
    "Refusal",
    "Rings",
    "SCREENS",
    "Screen",
    "ScreenRule",
    "Size",
    "get_screen",
    "register_screen",
    "screen_names",
]

#: Elements a shipped preset allows. The organic set plus the heteroatoms
#: the chromophore literature actually builds with: boron for the
#: multi-resonance emitters, silicon and phosphorus for the bridges,
#: selenium for the heavy-atom singlet-triplet work. A product outside this
#: set is not necessarily wrong -- it is outside what the shipped methods
#: and oracles were measured on, which is the claim a screen can support.
DEFAULT_ELEMENTS = frozenset(
    ("B", "Br", "C", "Cl", "F", "H", "I", "N", "O", "P", "S", "Se", "Si"))

#: Below four heavy atoms a product is a fragment, not a molecule a
#: descriptor or an oracle can say anything about.
DEFAULT_MIN_HEAVY = 4

#: Upper bound on heavy atoms. 120 is not a chemistry limit: it is the size
#: at which the shipped geometry work (ETKDGv3 plus a force field, 64
#: conformers per twist) stops being a cheap descriptor.
DEFAULT_MAX_HEAVY = 120

#: Largest ring a shipped preset accepts. Eight covers the carbocycles and
#: heterocycles of the dye literature; a macrocycle (a porphyrin, a
#: cyclophane bridge) is a deliberate design and is allowed by raising this,
#: not by turning the rule off.
DEFAULT_MAX_RING = 8

#: Rings allowed in one fused system. Six covers the fused donors of the
#: TADF literature (carbazole, acridine, phenoxazine, their benzo-fused
#: forms) and the fused acceptors; beyond that a reaction SMARTS has
#: usually welded two ring systems into one by accident.
DEFAULT_MAX_FUSED = 6

#: Net charge a shipped preset accepts, in either direction. Two, because a
#: stilbazolium dye is a cation and a bis-cationic bridge is published
#: chemistry; a product with a net charge of four is a reaction that went
#: wrong, not a salt.
DEFAULT_MAX_CHARGE = 2

#: Smallest pi system the ``chromophore`` preset accepts, in atoms. Six is
#: one aromatic ring; see :class:`PiSystem` for why it is not higher.
DEFAULT_MIN_PI = 6

#: Shortest donor-acceptor pi path the ``chromophore`` preset accepts, in pi
#: atoms including both ends. Four is one benzene ring plus its two
#: substituent attachment atoms: anything shorter is not a conjugated
#: system in the sense the hyperpolarisability oracle measures.
DEFAULT_MIN_SPAN = 4

#: The alert collections RDKit ships, by the name ``FilterCatalogParams``
#: uses. Named here so a caller can be refused at construction with the list
#: in the message, instead of at the first molecule with an AttributeError.
ALERT_SETS = (
    "BRENK",
    "CHEMBL",
    "CHEMBL_BMS",
    "CHEMBL_Dundee",
    "CHEMBL_Glaxo",
    "CHEMBL_Inpharmatica",
    "CHEMBL_LINT",
    "CHEMBL_MLSMR",
    "CHEMBL_SureChEMBL",
    "NIH",
    "PAINS",
    "PAINS_A",
    "PAINS_B",
    "PAINS_C",
    "ZINC",
)


@dataclass(frozen=True)
class Refusal:
    """Why one molecule may not be measured, and which rule said so."""

    rule: str
    reason: str

    @property
    def text(self) -> str:
        """One line for a record: the rule, then its reason."""
        return self.rule + ": " + self.reason


@runtime_checkable
class ScreenRule(Protocol):
    """One absolute check on a molecule.

    ``reason`` receives a parsed RDKit molecule -- never a string, so a
    screen of ten rules parses once -- and returns why the molecule fails,
    or ``None``. It never raises for a molecule it cannot judge: a rule that
    needs a number it could not compute says so as a reason, because a
    screen that crashed on one product would stop a run that the product
    itself should only have cost one draw.
    """

    #: The name the record counts under.
    name: str

    def reason(self, mol) -> str | None:
        """Why *mol* may not be measured, or ``None`` when it may."""

@dataclass(frozen=True)
class Elements:
    """Refuse a molecule built from an element the method cannot treat."""

    name = "elements"
    allowed: frozenset = DEFAULT_ELEMENTS

    def __post_init__(self) -> None:
        if not self.allowed:
            raise ValueError("an element rule with an empty allowed set "
                             "refuses every molecule")
        object.__setattr__(self, "allowed", frozenset(self.allowed))

    def reason(self, mol) -> str | None:
        seen = {atom.GetSymbol() for atom in mol.GetAtoms()}
        # Hydrogens are implicit in a parsed molecule and absent from
        # GetAtoms(), so an allowed set that leaves H out used to accept
        # methane. The shipped presets allow H, which is why only a
        # hand-made element set ever saw this.
        if any(atom.GetTotalNumHs() for atom in mol.GetAtoms()):
            seen.add("H")
        extra = sorted(seen - self.allowed)
        if extra:
            return "contains " + ", ".join(extra)
        return None


@dataclass(frozen=True)
class Size:
    """Refuse a fragment and refuse a molecule too large to measure."""

    name = "size"
    min_heavy: int = DEFAULT_MIN_HEAVY
    max_heavy: int = DEFAULT_MAX_HEAVY

    def __post_init__(self) -> None:
        if self.min_heavy < 1:
            raise ValueError("min_heavy must be at least 1, not "
                             + str(self.min_heavy))
        if self.max_heavy < self.min_heavy:
            raise ValueError("max_heavy " + str(self.max_heavy) + " is below "
                             "min_heavy " + str(self.min_heavy) + ", so the "
                             "rule would refuse every molecule")

    def reason(self, mol) -> str | None:
        heavy = mol.GetNumHeavyAtoms()
        if heavy < self.min_heavy:
            return ("has " + str(heavy) + " heavy atoms, below the "
                    + str(self.min_heavy) + " a descriptor needs")
        if heavy > self.max_heavy:
            return ("has " + str(heavy) + " heavy atoms, above the "
                    + str(self.max_heavy) + " the geometry work was "
                    "measured on")
        return None


@dataclass(frozen=True)
class Radicals:
    """Refuse unpaired electrons.

    Almost always the mark of a reaction SMARTS that took a bond away and
    put nothing back. The exception is real and published -- a doublet
    emitter is a deliberate radical -- so the bound is a parameter and not
    a constant: ``Radicals(allowed=1)`` keeps a mono-radical space.
    """

    name = "radicals"
    allowed: int = 0

    def __post_init__(self) -> None:
        if self.allowed < 0:
            raise ValueError("allowed must not be negative")

    def reason(self, mol) -> str | None:
        from rdkit.Chem import Descriptors

        unpaired = Descriptors.NumRadicalElectrons(mol)
        if unpaired > self.allowed:
            return "carries " + str(unpaired) + " unpaired electrons"
        return None


@dataclass(frozen=True)
class Charge:
    """Refuse an implausible net charge (the salt stays, the artefact goes)."""

    name = "charge"
    max_absolute: int = DEFAULT_MAX_CHARGE

    def __post_init__(self) -> None:
        if self.max_absolute < 0:
            raise ValueError("max_absolute must not be negative")

    def reason(self, mol) -> str | None:
        from rdkit.Chem import rdmolops

        charge = rdmolops.GetFormalCharge(mol)
        if abs(charge) > self.max_absolute:
            return ("carries a net charge of " + format(charge, "+d")
                    + ", beyond the allowed " + str(self.max_absolute))
        return None


def _fused_systems(rings: Sequence[Sequence[int]]) -> list[int]:
    """How many rings each fused system holds, largest first.

    Two rings are FUSED when they share at least two atoms, which is to say a
    bond. One shared atom is a spiro centre, not a fusion: spiro[4.5]decane
    is two rings joined at a point, each of which a synthesist builds on its
    own, and counting it as a two-ring system made the bound refuse a
    molecule that is not welded at all. A bridged bicycle shares a path of
    two or more atoms and stays one system.

    The relation is transitive -- a union-find over the ring list, not a
    pairwise count -- because three rings can be fused in a chain whose first
    and last ring share nothing.
    """
    parent = list(range(len(rings)))

    def root(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    sets = [set(ring) for ring in rings]
    for i in range(len(rings)):
        for j in range(i + 1, len(rings)):
            if len(sets[i] & sets[j]) >= 2:
                a, b = root(i), root(j)
                if a != b:
                    parent[a] = b
    sizes: dict[int, int] = {}
    for i in range(len(rings)):
        key = root(i)
        sizes[key] = sizes.get(key, 0) + 1
    return sorted(sizes.values(), reverse=True)


@dataclass(frozen=True)
class Rings:
    """Refuse a ring no synthesist would draw, and a welded ring system.

    The ring set is the SYMMETRISED smallest set of smallest rings, computed
    here rather than read off the molecule: ``GetRingInfo`` returns whatever
    the last ring perception left behind, so a caller who had asked RDKit
    for the plain SSSR got a different answer for the same graph (cubane:
    six rings from the symmetrised set, five from the plain one, which is a
    refusal either side of a bound of five). Asking for the symmetrised set
    explicitly makes the rule a function of the molecule alone.

    With that set a porphyrin is four five-membered rings and a
    sixteen-membered macrocycle, and only the macrocycle trips ``largest``.
    Raising ``largest`` is how a macrocyclic space is opened -- a porphyrin
    search registers a screen with ``Rings(largest=16)`` -- while turning
    the rule off also drops the fused-system bound, which is the one that
    catches a product welded together by accident.
    """

    name = "rings"
    largest: int = DEFAULT_MAX_RING
    fused: int = DEFAULT_MAX_FUSED

    def __post_init__(self) -> None:
        if self.largest < 3:
            raise ValueError("largest must be at least 3 (no smaller ring "
                             "exists), not " + str(self.largest))
        if self.fused < 1:
            raise ValueError("fused must be at least 1, not "
                             + str(self.fused))

    def reason(self, mol) -> str | None:
        from rdkit import Chem

        rings = [tuple(ring) for ring in Chem.GetSymmSSSR(mol)]
        if not rings:
            return None
        biggest = max(len(ring) for ring in rings)
        if biggest > self.largest:
            return ("has a ring of " + str(biggest) + " atoms, above the "
                    + str(self.largest) + " allowed")
        systems = _fused_systems(rings)
        if systems and systems[0] > self.fused:
            return ("fuses " + str(systems[0]) + " rings into one system, "
                    "above the " + str(self.fused) + " allowed")
        return None

@dataclass(frozen=True)
class PiSystem:
    """Refuse a molecule with no pi system worth calling a chromophore.

    The honest minimum for an absorption or emission search: one aromatic
    ring, or a conjugated chain of the same length. It does NOT ask where
    the donor and the acceptor are -- see :class:`Conjugation` for that, and
    the measurement in the module docstring for why that question is the
    narrower one.

    Six, because the pi definition counts only atoms RDKit marks aromatic or
    bearing a multiple bond: the boron-nitrogen core of a multi-resonance
    emitter is three systems of six atoms, not one large one, and a bound
    above six would refuse it
    (:func:`delfin.chemdarwin.descriptors.pi_system_sizes`).
    """

    name = "pi_system"
    min_atoms: int = DEFAULT_MIN_PI

    def __post_init__(self) -> None:
        if self.min_atoms < 2:
            raise ValueError("min_atoms must be at least 2 (a pi system "
                             "needs a bond), not " + str(self.min_atoms))

    def reason(self, mol) -> str | None:
        from .descriptors import pi_system_sizes

        sizes = pi_system_sizes(mol)
        biggest = sizes[0] if sizes else 0
        if biggest < self.min_atoms:
            return ("has no pi system larger than " + str(biggest)
                    + " atoms, below the " + str(self.min_atoms)
                    + " a chromophore needs")
        return None

@dataclass(frozen=True)
class Conjugation:
    """Refuse a molecule with no measurable donor-acceptor pi path.

    The one domain rule in this module, and the only one that can turn a
    valid molecule away: benzene, ethanol and every other molecule without a
    push-pull pair fails it. That is deliberate for a hyperpolarisability
    search, where a product whose span cannot be measured cannot be placed on
    the map either, and it is why the rule is in the ``chromophore`` preset
    and not in ``sanity``.

    The span is the shipped descriptor, not a second definition of
    conjugation (:func:`delfin.chemdarwin.descriptors.conjugated_span`): the
    number of pi atoms on the shortest pi path between the donor attachment
    point and the acceptor attachment point, both ends counted.
    """

    name = "conjugation"
    min_span: int = DEFAULT_MIN_SPAN

    def __post_init__(self) -> None:
        if self.min_span < 2:
            raise ValueError("min_span must be at least 2 (a path has two "
                             "ends), not " + str(self.min_span))

    def reason(self, mol) -> str | None:
        from rdkit import Chem

        from .descriptors import conjugated_span

        measured = conjugated_span(Chem.MolToSmiles(mol), mol)
        if measured.value is None:
            return "has no measurable donor-acceptor path: " + measured.reason
        if measured.value < self.min_span:
            return ("spans " + str(measured.value) + " pi atoms, below the "
                    + str(self.min_span) + " a conjugated system needs")
        return None


@dataclass(frozen=True)
class PropertyWindow:
    """The medicinal-chemistry property window, for comparison runs.

    Lipinski et al., Adv. Drug Deliv. Rev. 23 (1997) 3, plus the rotatable
    bond and polar surface bounds of Veber et al., J. Med. Chem. 45 (2002)
    2615. Measured on the sixteen published chromophores of the docs table,
    this window alone refuses seven of them -- among them every TADF emitter,
    whose donors put the calculated logP above eight. It is shipped so that
    the comparison can be run, not because a chromophore space should carry
    it.
    """

    name = "properties"
    max_weight: float = 500.0
    max_logp: float = 5.0
    max_donors: int = 5
    max_acceptors: int = 10
    max_rotatable: int = 10
    max_tpsa: float = 140.0

    def reason(self, mol) -> str | None:
        from rdkit.Chem import Descriptors, Lipinski, rdMolDescriptors

        weight = Descriptors.MolWt(mol)
        if weight > self.max_weight:
            return ("weighs " + format(weight, ".1f") + ", above "
                    + format(self.max_weight, ".1f"))
        logp = Descriptors.MolLogP(mol)
        if logp > self.max_logp:
            return ("has a calculated logP of " + format(logp, ".2f")
                    + ", above " + format(self.max_logp, ".2f"))
        donors = Lipinski.NumHDonors(mol)
        if donors > self.max_donors:
            return ("has " + str(donors) + " hydrogen-bond donors, above "
                    + str(self.max_donors))
        acceptors = Lipinski.NumHAcceptors(mol)
        if acceptors > self.max_acceptors:
            return ("has " + str(acceptors) + " hydrogen-bond acceptors, "
                    "above " + str(self.max_acceptors))
        rotatable = Lipinski.NumRotatableBonds(mol)
        if rotatable > self.max_rotatable:
            return ("has " + str(rotatable) + " rotatable bonds, above "
                    + str(self.max_rotatable))
        # The second half of the Veber pair, which the docstring named and
        # the rule did not check: a window that cites a polar surface bound
        # and then measures only rotatable bonds is not that window.
        surface = rdMolDescriptors.CalcTPSA(mol)
        if surface > self.max_tpsa:
            return ("has a polar surface of " + format(surface, ".1f")
                    + " square angstroms, above "
                    + format(self.max_tpsa, ".1f"))
        return None


@lru_cache(maxsize=32)
def _catalog(names: tuple):
    """One RDKit ``FilterCatalog`` per set of collection names.

    Cached because building the PAINS catalogue alone compiles 480 SMARTS,
    which per product would cost more than the chemistry it screens.
    """
    from rdkit.Chem import FilterCatalog
    from rdkit.Chem.FilterCatalog import FilterCatalogParams

    params = FilterCatalogParams()
    for name in names:
        params.AddCatalog(getattr(FilterCatalogParams.FilterCatalogs, name))
    return FilterCatalog.FilterCatalog(params)


@dataclass(frozen=True)
class Alerts:
    """Refuse a molecule matching a published alert collection.

    Off in every preset but ``drug-like``, for the reason the module
    docstring measures: on the published chromophores these collections
    reject the donors, the acceptors and the bridges the field is built
    from. A caller who wants one of them names it, and the record then says
    which alert refused which product, so the decision stays visible.
    """

    name = "alerts"
    catalogs: tuple = ()

    def __post_init__(self) -> None:
        if not self.catalogs:
            raise ValueError("an alert rule with no collection refuses "
                             "nothing; name at least one of "
                             + ", ".join(ALERT_SETS))
        unknown = sorted(set(self.catalogs) - set(ALERT_SETS))
        if unknown:
            raise ValueError("RDKit ships no alert collection called "
                             + ", ".join(unknown) + "; it ships "
                             + ", ".join(ALERT_SETS))
        object.__setattr__(self, "catalogs", tuple(self.catalogs))

    def reason(self, mol) -> str | None:
        entry = _catalog(self.catalogs).GetFirstMatch(mol)
        if entry is not None:
            return "matches the alert " + entry.GetDescription()
        return None

class Screen:
    """An ordered set of rules, asked in order until one refuses.

    The order is the cost order, cheapest first: the element and size rules
    read the atom list, the ring rules walk the ring info, and the alert and
    conjugation rules -- the two that cost real work -- come last, so a
    product refused for its size never compiles a SMARTS catalogue.

    Only the FIRST refusal is reported. A product refused for three reasons
    is not three times as bad as one refused for one, and a record that kept
    every reason would count one bad reaction SMARTS under several rules and
    make the per-rule tally unreadable.
    """

    __slots__ = ("name", "rules")

    def __init__(self, rules: Sequence = (), *, name: str = "custom") -> None:
        seen: list[str] = []
        for rule in rules:
            rule_name = getattr(rule, "name", "")
            if not rule_name or not callable(getattr(rule, "reason", None)):
                raise TypeError(type(rule).__name__ + " is not a screen "
                                "rule: it needs a name and a reason(mol) "
                                "method")
            if rule_name in seen:
                raise ValueError("two rules named " + repr(rule_name)
                                 + " would make the per-rule count "
                                 "ambiguous")
            seen.append(rule_name)
        self.rules = tuple(rules)
        self.name = str(name)

    def __repr__(self) -> str:
        return ("Screen(" + repr(self.name) + ", "
                + repr(list(self.rule_names)) + ")")

    @property
    def empty(self) -> bool:
        """Whether this screen refuses nothing (no rule was given)."""
        return not self.rules

    @property
    def rule_names(self) -> tuple:
        """The rule names, in the order they are asked."""
        return tuple(rule.name for rule in self.rules)

    def refusal(self, smiles: str, mol=None) -> Refusal | None:
        """Why *smiles* may not be measured, or ``None``.

        Args:
            smiles: the molecule, as the run holds it.
            mol: the parsed molecule when the caller already has one. The
                screen never mutates it.

        Returns:
            A :class:`Refusal` naming the rule and its reason, or ``None``
            when every rule passed. A molecule RDKit cannot read is refused
            under the rule name ``parse``, whatever the rules are: an
            unreadable product is the one case every screen agrees on, and
            an empty screen that let it through would hand the oracle a
            string it cannot parse either.
        """
        if mol is None:
            from .molecule import mol_from_smiles

            mol = mol_from_smiles(smiles)
        if mol is None:
            return Refusal("parse", "RDKit cannot read " + repr(smiles))
        for rule in self.rules:
            why = rule.reason(mol)
            if why:
                return Refusal(rule.name, why)
        return None


def _sanity_rules() -> list:
    """The five rules that need no domain knowledge, in cost order."""
    return [Elements(), Size(), Charge(), Radicals(), Rings()]


def _off() -> Screen:
    """No rule: every product that parses reaches the oracle."""
    return Screen((), name="off")


def _sanity() -> Screen:
    """Elements, size, charge, radicals, rings -- and nothing else.

    Measured on the sixteen published chromophores of the docs table: it
    refuses none of them.
    """
    return Screen(_sanity_rules(), name="sanity")


def _chromophore() -> Screen:
    """``sanity`` plus a pi system of at least one aromatic ring.

    For an absorption, emission or hyperpolarisability search. Measured on
    the sixteen published chromophores of the docs table: it refuses none of
    them, including the multi-resonance core whose pi system the descriptor
    splits in two.
    """
    return Screen(_sanity_rules() + [PiSystem()], name="chromophore")


def _push_pull() -> Screen:
    """``sanity`` plus a MEASURABLE donor-acceptor path.

    The narrow arm: a product the span descriptor cannot read is refused,
    which keeps a run inside the family that descriptor was written for and
    guarantees every survivor can be placed on the span axis. Measured on
    the docs table it refuses eleven of the sixteen -- every TADF emitter
    among them -- so it is the right screen for a classical push-pull NLO
    search and the wrong one for anything else.
    """
    return Screen(_sanity_rules() + [Conjugation()], name="push-pull")


def _drug_like() -> Screen:
    """``sanity`` plus the property window and two alert collections.

    The comparison arm, not a recommendation: measured on the docs table it
    refuses fourteen of the sixteen published chromophores.
    """
    return Screen(_sanity_rules()
                  + [PropertyWindow(), Alerts(("PAINS", "BRENK"))],
                  name="drug-like")


#: The shipped screens by name. A factory each, not an instance: a screen
#: holds no state, but a shared instance would still let a caller who edits
#: ``rules`` change what every later run screens with.
SCREENS: dict[str, Callable[[], Screen]] = {
    "chromophore": _chromophore,
    "drug-like": _drug_like,
    "off": _off,
    "push-pull": _push_pull,
    "sanity": _sanity,
}


def register_screen(name: str, factory: Callable[[], Screen]) -> None:
    """Add a screen under *name*; refuse a duplicate.

    The registries in :mod:`delfin.chemdarwin.registry` take a class with a
    ``name`` attribute, which a screen is not: a screen is a configuration of
    rules and its factory takes no arguments. The guarantees are the same --
    sorted iteration, a duplicate name refused rather than replaced -- so a
    run record naming a screen stays unambiguous.
    """
    if not name:
        raise ValueError("a screen needs a name")
    if name in SCREENS:
        raise ValueError("a ChemDarwin screen named " + repr(name)
                         + " is already registered; a duplicate would make "
                         "a run record ambiguous, so give it another name")
    if not callable(factory):
        raise TypeError("a screen is registered as a factory that takes no "
                        "arguments and returns a Screen")
    SCREENS[name] = factory


def screen_names() -> list:
    """Every registered screen name, sorted."""
    return sorted(SCREENS)


def get_screen(name: str) -> Screen:
    """A fresh screen by name, or ``KeyError`` naming what exists."""
    if name not in SCREENS:
        raise KeyError("no ChemDarwin screen " + repr(name)
                       + "; registered: " + repr(screen_names()))
    built = SCREENS[name]()
    if not isinstance(built, Screen):
        raise TypeError("the screen factory for " + repr(name)
                        + " returned " + type(built).__name__
                        + ", not a Screen")
    return built
