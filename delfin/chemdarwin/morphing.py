"""The reaction-SMARTS morphing engine, once, as a pure function.

This is the engine the dashboard's ChemDarwin tab grew: many reaction
SMARTS (one per line), iterations (products re-enter the next round),
per-reaction forbidden and protected patterns, and three always-on
validity guards measured against the seed — fragmentation, radicals,
runaway growth. It lived in ``delfin/dashboard/tab_chemdarwin.py``; it is
lifted here so the library's GA can drive the same loop the person in the
tab drives, and so ``tab_chemdarwin.apply_custom_reaction_iter`` became
one call into this module. There is one engine, the dashboard delegates
to it, and the GA's ``morphing:ruleset`` operator drives it — a second
implementation of the loop is the defect this module exists to remove.

Like the rest of the package this module imports no dashboard code, takes
no widgets, and prints nothing: the counters the tab used to print
(``filtered``, ``protected``, ``fragmented``, ``radical``, ``oversized``)
come back in the result's ``counters`` mapping — together with the
three reasons nothing used to count (``rings``, ``unsanitisable``,
``duplicate``), so survivors plus counters are every raw product the rules
made — and ``debug`` only marks
the result (``MorphingResult.debug``) — what is printed and when is the
caller's decision, not the engine's.

Guarantees, and why each one is there:

* **Seed-relative guards.** A GA that scores whole molecules must never be
  fed two disconnected fragments (one product is then not the parent it
  became), an open-valence radical (RDKit sanitises some of those
  happily; they are not things a synthesist could order), or a product
  that grew far past the seed (one runaway rule otherwise fills the
  budget with oligomers). All three baselines are read from the seed, so
  the guard scales with the system instead of hard-coding a size. Which
  count reads which baseline, exactly: fragments, radicals and the
  heavy-atom growth cap are ALWAYS seed-relative; the forbidden and
  protected pattern filters compare against the molecule the rule was
  applied to (the seed in round one, a product later) unless the caller
  pins them to the seed with ``filters_from_seed=True``.
* **Counting before the next round.** A filtered product is rejected
  before it can enter ``next_round``, so one bad product cannot seed a
  whole bad branch of the iteration tree.
* **One answer when nothing survives.** A caller with no products gets a
  ``ValueError`` naming every non-zero counter — "5 radicals" is a
  diagnosis, "no products" is not. The counters ride on the exception
  (``exc.counters``) so a debugging caller can still print them. Three
  reasons were uncounted before, so a call whose products were all
  dropped by the ring lock answered "Reaction SMARTS produced no
  products.", which told the person their rules had done nothing.
* **A product can name what made it.** ``origins`` maps each product to
  the rule line and the partner molecules that took part: a caller that
  writes a lineage from the parent LIST attributes transformations to
  molecules that never entered the reaction.
* **Structured order.** Products come out in a fixed traversal order —
  round, then molecule, then rule, then product set — and a product
  reached twice (by two rules, or two rounds) is kept once, at its first
  occurrence, keyed by canonical SMILES. Nothing here iterates a set.

Multi-reactant rules and ``partners``
------------------------------------
The engine walks ONE molecule through each rule per round — that is what
an iteration is — and RDKit refuses a reactant count different from the
rule's template count (measured: ``ValueError: Number of reactants
provided does not match number of reactant templates``). A two-template
rule such as the shipped biaryl crossover therefore fires only when a
second reactant is supplied. ``partners`` maps a rule line to the SMILES
to run as second reactant; the dashboard passes nothing (its behaviour is
unchanged), and the GA's operator passes the run's other selected
parents — the GA's own self-crossover semantics. Which rules need a
partner is read off the compiled reaction (``GetNumReactantTemplates``),
never off a dot count in the SMARTS text.
"""

from __future__ import annotations

import re
from dataclasses import dataclass, field
from typing import Any, Sequence

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors

__all__ = [
    "MorphingResult",
    "apply_rules",
    "check_forbidden_patterns",
    "check_protected_patterns",
    "parse_rules",
]

#: What ``_parse_forbidden_line`` reads as "no pattern on this line".
#: (``chemdarwin_draw.rule_lines`` is deliberately a second reading of the
#: same box format, pinned to agree with ``parse_rules`` by its own test;
#: it is not imported here.)
_EMPTY_TOKENS = ("-", "none", "n/a", ".", "*")

#: A label in front of a reaction on the same line ("coupling: [cH:1]>>..."):
#: letters, digits, spaces, dashes and underscores, then a colon. Brackets
#: are excluded, so an atom map is never mistaken for a label.
_INLINE_LABEL = re.compile(r"^[A-Za-z0-9 _\\-]+:")


@dataclass(frozen=True)
class MorphingResult:
    """What the engine produced: products, counters, and the debug mark.

    ``products`` is a tuple of ``(canonical_smiles, molecule)`` — the
    same pair the dashboard tab renders. ``counters`` names why products
    were dropped; it always carries all five keys, zero included, so a
    caller reads ``counters["radical"]`` without guessing a schema.
    ``debug`` is the caller's own flag echoed back: the engine never
    prints, and the tab prints from this mark at its own call site.
    """

    products: tuple[tuple[str, Any], ...] = ()
    counters: dict[str, int] = field(default_factory=dict)
    debug: bool = False
    #: Per product SMILES, what produced it: the rule line and the partner
    #: molecules that took part (empty for a one-reactant application). A
    #: caller writing a lineage needs this: attributing every partner to
    #: every product records transformations that never happened.
    origins: dict[str, tuple[str, tuple[str, ...]]] = field(
        default_factory=dict)


def _parse_forbidden_line(line: str) -> list[str]:
    line = line.strip()
    if not line or line.lower() in _EMPTY_TOKENS:
        return []
    patterns = [p.strip() for p in line.split(";") if p.strip()]
    return [p for p in patterns if p.lower() not in _EMPTY_TOKENS]


def _compile_smarts_list(smarts_list: Sequence[str]) -> list:
    """Pre-compile a list of SMARTS strings into RDKit pattern objects (once)."""
    compiled = []
    for smarts in smarts_list:
        smarts = smarts.strip()
        if not smarts:
            continue
        pattern = Chem.MolFromSmarts(smarts)
        if pattern is not None:
            compiled.append((smarts, pattern))
    return compiled


def _count_aromatic_rings(mol) -> int:
    """Count aromatic rings (replaces m5.count_aromatic_rings)."""
    ri = mol.GetRingInfo()
    return sum(
        1 for ring in ri.BondRings()
        if all(mol.GetBondWithIdx(b).GetIsAromatic() for b in ring)
    )


def check_forbidden_patterns(seed_mol, product_mol, forbidden_smarts_list,
                             debug=False, _compiled=None):
    """Whether a product stayed within the reference's forbidden-pattern counts.

    "Forbidden" means *growth*: a product carrying more matches than its
    reference crossed a line the chemist drew. Which molecule is the
    reference is the caller's decision, and the two are NOT the same by
    default: the three validity guards (fragments, radicals, growth) always
    measure against the SEED, while this filter and
    :func:`check_protected_patterns` compare against the molecule the rule
    was applied to -- the seed in the first round, a product in later
    rounds -- unless the caller passes ``filters_from_seed=True`` to
    :func:`apply_rules`, which pins the reference to the seed across
    rounds. Counting relative to the reference (instead of matching
    absolutely) lets it contain the pattern itself.
    """
    if not forbidden_smarts_list and not _compiled:
        return True
    patterns = _compiled if _compiled is not None else _compile_smarts_list(forbidden_smarts_list)
    for smarts, pattern in patterns:
        try:
            count_before = len(seed_mol.GetSubstructMatches(pattern))
        except Exception:
            count_before = 0
        try:
            count_after = len(product_mol.GetSubstructMatches(pattern))
        except Exception:
            count_after = 0
        if count_after > count_before:
            return False
    return True


def check_protected_patterns(seed_mol, product_mol, protected_smarts_list,
                             debug=False, _compiled=None):
    """Whether a product kept every protected substructure it started with.

    The mirror of the forbidden check: a protected pattern may not be
    *lost* (matches may not drop below the reference's), so a rule that also
    chews through a group the chemist is keeping is filtered out. The
    reference is the molecule the rule was applied to unless the caller
    pinned it to the seed with ``filters_from_seed=True`` — see
    :func:`check_forbidden_patterns` for which guard reads which baseline.
    """
    if not protected_smarts_list and not _compiled:
        return True
    patterns = _compiled if _compiled is not None else _compile_smarts_list(protected_smarts_list)
    for smarts, pattern in patterns:
        try:
            count_before = len(seed_mol.GetSubstructMatches(pattern))
        except Exception:
            count_before = 0
        try:
            count_after = len(product_mol.GetSubstructMatches(pattern))
        except Exception:
            count_after = 0
        if count_after < count_before:
            return False
    return True


def _parse_seed(seed_smiles: str):
    """The seed molecule, leniently: an unsanitisable parse gets the
    property-cache-only treatment so a template-metal seed still runs."""
    base = Chem.MolFromSmiles(seed_smiles)
    if base is None:
        base = Chem.MolFromSmiles(seed_smiles, sanitize=False)
        if base is not None:
            try:
                base.UpdatePropertyCache(strict=False)
                Chem.SanitizeMol(base, sanitizeOps=(
                    Chem.SanitizeFlags.SANITIZE_ALL
                    ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
                ))
            except Exception:
                try:
                    base.UpdatePropertyCache(strict=False)
                except Exception:
                    pass
    if base is None:
        raise ValueError('Invalid seed SMILES.')
    return base


def _compiles(smarts: str) -> bool:
    """Whether RDKit reads *smarts* as a reaction."""
    if ">>" not in smarts:
        return False
    from rdkit import RDLogger
    from rdkit.Chem import AllChem
    RDLogger.DisableLog("rdApp.error")
    try:
        return AllChem.ReactionFromSmarts(smarts) is not None
    except Exception:
        return False
    finally:
        RDLogger.EnableLog("rdApp.error")


def parse_rules(rxn_smarts: str) -> list[str]:
    """The rule lines a multi-line box holds, in typing order.

    Blanks and label-only lines are dropped; a ``"name:A>>B"`` line
    keeps its reaction (the label before the first colon is cut). The
    same quirks the dashboard's rule box always had — a person's
    ``"my rule: [CH3:1]>>[CH3:1]Cl"`` is the rule after the colon.
    """
    raw_lines = [s.strip() for s in rxn_smarts.splitlines() if s.strip()]
    if not raw_lines:
        raise ValueError('Could not read reaction SMARTS.')

    smarts_list = []
    for line in raw_lines:
        if '>>' not in line and ':' in line:
            line = line.split(':', 1)[1].strip()
        else:
            # An inline label, as the docstring promises: "name:A>>B" keeps
            # its reaction. The label is cut only when the part before the
            # first ">>" has a colon OUTSIDE brackets -- an atom map
            # ("[CH3:1]>>...") must never be cut. Before this, the branch
            # above could not reach a line that already had ">>", so the
            # documented labelled line went to RDKit whole and failed to
            # compile.
            head = line.split(">>", 1)[0]
            match = _INLINE_LABEL.match(head)
            # ... and only when the line does not compile as it stands:
            # a colon outside brackets is also an aromatic bond, so
            # "n:[cH:1]>>[c:1]Cl" (a CH with an aromatic nitrogen
            # neighbour) looked exactly like a label and lost its
            # nitrogen requirement -- on benzene the rule produced
            # nothing before and chlorobenzene after. A valid reaction is
            # never rewritten; a label is cut only when cutting it is
            # what makes the line a reaction at all.
            if match and not _compiles(line):
                stripped_label = line[match.end():].strip()
                if _compiles(stripped_label):
                    line = stripped_label
        if '>>' in line:
            smarts_list.append(line)
    if not smarts_list:
        raise ValueError('Reaction SMARTS must be in A>>B format (one per line).')
    return smarts_list


def _compile_filters(text, n_rules: int) -> list[list]:
    """One compiled pattern list per rule line, padded to ``n_rules``.

    The line-to-rule alignment the tab's filter boxes depend on: one
    filter line per rule line, and short input padded with empty lists
    so a filter typed ahead of the rule it is for stays put. A box that
    holds exactly ONE line is the exception: that line is used for every
    rule, because one line of forbidden patterns against many rules is
    meant for all of them.
    """
    compiled: list[list] = []
    if text:
        # split("\n"), not splitlines(): "N\n" is a filter for the FIRST
        # rule and an empty one for the second, and splitlines() dropped
        # the empty second line, so the broadcast below turned a filter
        # meant for one rule into a filter on every rule.
        for line in text.split("\n"):
            compiled.append(_compile_smarts_list(_parse_forbidden_line(line)))
    if len(compiled) == 1 and n_rules > 1:
        # ONE filter line against many rules means that line is meant for
        # all of them. Mapping it to the first rule alone left the rest
        # unfiltered, and the dashboard shipped exactly that: both default
        # forbidden patterns on one line against 18 shipped reactions, so
        # 17 of them ran with no filter at all (measured: phenol produced
        # the two motifs the defaults forbid). Two or more lines keep the
        # positional mapping, which is what a per-rule filter needs.
        compiled = compiled * n_rules
    while len(compiled) < n_rules:
        compiled.append([])
    return compiled


def _product_molecule(product_set, join_products: bool):
    """The molecule a product set stands for.

    RDKit returns one molecule per product TEMPLATE. Taking ``p[0]`` and
    dropping the rest scores an arbitrary piece of the reaction: for
    ``CCO`` with ``[C:1][OH:2]>>[C:1].[OH2:2]`` the answer was ``CC``, the
    water silently gone and no rejection counted. With *join_products* the
    whole product set becomes one molecule, so a rule that splits its
    reactant is seen by the fragmentation guard instead of being quietly
    reduced to its first half. The dashboard keeps ``p[0]`` -- its rules
    are single-product and its behaviour is unchanged.
    """
    if not join_products or len(product_set) == 1:
        return product_set[0]
    combined = product_set[0]
    for extra in product_set[1:]:
        combined = Chem.CombineMols(combined, extra)
    return Chem.RWMol(combined).GetMol()


class _CeilingReached(Exception):
    """Raised inside the morphing rounds when the product ceiling is hit.

    Private: it never leaves :func:`apply_rules`, whose own ``except``
    turns it back into a normal return. It exists because the ceiling must
    stop the work and not only trim the answer, and the work happens four
    loops deep.
    """


def apply_rules(
    seed_smiles: str, rxn_smarts: str, iterations: int = 1,
    keep_rings: bool = True, forbidden_patterns: str | None = None,
    protected_patterns: str | None = None, debug: bool = False,
    drop_fragmented: bool = True, drop_radicals: bool = True,
    max_growth_factor: float = 3.0, partners=None,
    max_products: int | None = None, isomeric: bool = False,
    join_products: bool = False, filters_from_seed: bool = False,
) -> MorphingResult:
    """Apply the rule set to a seed, ``iterations`` rounds deep.

    The single implementation of the loop: multi-SMARTS, iterative, with
    the per-reaction forbidden/protected filters and the three
    seed-relative validity guards. ``tab_chemdarwin.apply_custom_reaction_iter``
    is a thin delegation to this function, and
    :class:`~delfin.chemdarwin.operators.RuleSetMorphingOperator` drives
    it for a GA run, so a person and a run can never drift apart.

    Args:
        seed_smiles: starting molecule, and the baseline for the three
            validity guards (fragments, radicals, growth). The pattern
            filters read their counts against the molecule the rule was
            applied to, which is the seed in the first round and a product
            in later rounds, unless *filters_from_seed* is set.
        rxn_smarts: the rule box — one ``A>>B`` SMARTS per line; a
            ``"label:A>>B"`` line keeps its reaction, a label-only line
            is dropped.
        iterations: rounds; each round's surviving products re-enter the
            next. At least 1.
        keep_rings: drop products whose ring or aromatic-ring count
            differs from the seed's.
        forbidden_patterns: one line of ``;``-separated SMARTS per rule
            line, or a single line that stands for every rule
            line; a product with MORE matches than its seed is filtered.
        protected_patterns: same layout; a product with FEWER matches
            than its seed is filtered.
        debug: echoed into the result for the caller's printing; the
            engine itself never prints.
        drop_fragmented: drop products with more fragments than the seed.
        drop_radicals: drop products with any radical electron.
        max_growth_factor: product heavy atoms capped at
            ``round(seed * factor)``; 0 or ``None`` disables the cap.
        max_products: ceiling on how many surviving products one call may
            produce. The heavy-atom cap bounds how BIG a product may get,
            never how MANY there are, and every survivor of a round
            re-enters the next one: measured on the GA route without a
            ceiling, one proposal at ``iterations=3`` produced 672033 raw
            products in 253 s for two usable children, so a run with a
            budget of 50 spent its wall clock inside breeding instead of
            inside the oracle and never finished. Reaching the ceiling ends
            the call at once -- no further reaction is run -- and which
            products come back is a function of the rule order alone, so
            the run record stays reproducible. ``None`` (the dashboard's
            behaviour) keeps every product, however long it takes.
        isomeric: keep stereochemistry and isotopes in the product SMILES
            (and in the duplicate key). Off for the dashboard, which has
            always deduplicated flat; a caller that builds molecules from
            the returned strings -- the GA operator does -- must set it,
            or a product of C[C@H](O)CC comes back as CCC(C)N and the
            oracle scores a different molecule.
        join_products: treat a multi-template product set as ONE molecule
            instead of keeping its first member only (see
            :func:`_product_molecule`).
        filters_from_seed: read the forbidden/protected counts against the
            seed rather than against the molecule the rule was applied to,
            so the filter holds across rounds.
        partners: optional mapping ``{rule line: (SMILES, ...)}``. For a
            rule that needs more reactants than one molecule supplies,
            each listed partner is run as second reactant against the
            molecule being transformed (module docstring, "Multi-reactant
            rules"). ``None`` — the dashboard's behaviour — never
            completes a multi-reactant rule.

    Returns:
        A :class:`MorphingResult`: every surviving product once, keyed by
        its canonical SMILES, with the five counters.

    Raises:
        ValueError: an unreadable seed, an unreadable rule set, or a run
            whose every product was filtered (the message names each
            non-zero counter, and ``exc.counters`` carries them).
    """
    base = _parse_seed(seed_smiles)

    smarts_list = parse_rules(rxn_smarts)

    forbidden_compiled = _compile_filters(forbidden_patterns, len(smarts_list))
    protected_compiled = _compile_filters(protected_patterns, len(smarts_list))

    rxns = []
    rule_lines: list[str] = []
    for smarts in smarts_list:
        try:
            rxn = AllChem.ReactionFromSmarts(smarts)
        except Exception:
            rxn = None
        if rxn is not None:
            rxns.append(rxn)
            rule_lines.append(smarts)
    if not rxns:
        # Past the input checks (the seed reads, the box is in A>>B form)
        # but nothing compiled. A caller that prints a debug trace has to
        # tell these apart: before the lift the tab printed nothing for an
        # unreadable seed, the header alone for this, and the header with
        # the counters when the rules ran. ``stage`` is how the engine says
        # which, instead of every caller re-deriving it from the message.
        error = ValueError('Could not read reaction SMARTS.')
        error.stage = 'compile'
        raise error

    # Which compiled rule needs a second reactant, and who supplies it.
    partner_mols: dict[int, tuple] = {}
    if partners:
        for rxn_idx, line in enumerate(rule_lines):
            smis = partners.get(line)
            if not smis:
                continue
            try:
                n_templates = rxns[rxn_idx].GetNumReactantTemplates()
            except Exception:
                continue
            if n_templates <= 1:
                continue
            mols = [pm for pm in (Chem.MolFromSmiles(s) for s in smis)
                    if pm is not None]
            if mols:
                partner_mols[rxn_idx] = tuple(mols)

    try:
        input_rings = base.GetRingInfo().NumRings()
        input_aromatic = _count_aromatic_rings(base)
    except Exception:
        input_rings = 0
        input_aromatic = 0
        keep_rings = False

    # Seed baselines for the mutation validity guards (all relative to seed).
    try:
        seed_frags = len(Chem.GetMolFrags(base))
    except Exception:
        seed_frags = 1
    try:
        seed_heavy = base.GetNumHeavyAtoms()
        max_heavy = int(round(seed_heavy * max_growth_factor)) if max_growth_factor else None
    except Exception:
        max_heavy = None

    seen: set[str] = set()
    out: list[tuple[str, Any]] = []
    counters = {
        "filtered": 0,        # forbidden patterns
        "protected": 0,       # protected patterns
        "fragmented": 0,
        "radical": 0,
        "oversized": 0,
        # Three more reasons a product does not come back. They were not
        # counted at all, so "no products" was the answer even when the
        # rules HAD produced products and the ring lock removed them, and
        # a caller adding survivors to counters could not reconstruct how
        # many raw products a proposal really made.
        "rings": 0,           # ring or aromatic-ring count changed
        "unsanitisable": 0,   # RDKit could not sanitise the product
        "duplicate": 0,       # the same product, already kept
        # Product sets the engine made and never judged, because the
        # ceiling was reached inside the application that made them.
        "over_ceiling": 0,
    }
    origins: dict[str, tuple[str, tuple[str, ...]]] = {}

    cap = int(max_products) if max_products else None

    # Each molecule in flight carries the partners that went into making
    # it: a product of round 2 came from its round-1 precursor AND from
    # whatever that precursor was coupled with, and a lineage that lists
    # only the last application drops a molecule that is physically in
    # the product (measured: CCO coupled with CBr, then fluorinated,
    # recorded only the seed).
    current: list[tuple] = [(base, ())]
    try:
        for _iter_num in range(max(1, int(iterations))):
            next_round: list = []
            for mol, inherited in current:
                for rxn_idx, rxn in enumerate(rxns):
                    forb_comp = forbidden_compiled[rxn_idx] if rxn_idx < len(forbidden_compiled) else []
                    prot_comp = protected_compiled[rxn_idx] if rxn_idx < len(protected_compiled) else []
                    # Each application, with the partner molecules it used:
                    # a product must be able to name what it came from, and
                    # a caller that attributes every partner to every
                    # product writes a false lineage.
                    reactant_sets: list[tuple[tuple, tuple[str, ...]]] = [
                        ((Chem.Mol(mol),), ())]
                    reactant_sets += [
                        ((Chem.Mol(mol), Chem.Mol(pm)),
                         (Chem.MolToSmiles(pm),))
                        for pm in partner_mols.get(rxn_idx, ())]
                    for reactants, partner_smis in reactant_sets:
                        try:
                            ps = rxn.RunReactants(reactants)
                        except Exception:
                            continue
                        for product_index, p in enumerate(ps):
                            m = _product_molecule(p, join_products)
                            try:
                                Chem.SanitizeMol(m)
                            except Exception:
                                counters["unsanitisable"] += 1
                                continue
                            # Validity guards (relative to seed) – reject before
                            # the product can enter next_round and seed the
                            # following iteration.
                            if drop_fragmented:
                                try:
                                    if len(Chem.GetMolFrags(m)) > seed_frags:
                                        counters["fragmented"] += 1
                                        continue
                                except Exception:
                                    pass
                            if drop_radicals:
                                try:
                                    if Descriptors.NumRadicalElectrons(m) > 0:
                                        counters["radical"] += 1
                                        continue
                                except Exception:
                                    pass
                            if max_heavy is not None:
                                try:
                                    if m.GetNumHeavyAtoms() > max_heavy:
                                        counters["oversized"] += 1
                                        continue
                                except Exception:
                                    pass
                            # Dedup early via canonical SMILES (much faster
                            # than InchiKey). With isomeric=True the key --
                            # and the product string the caller gets back --
                            # keeps stereochemistry and isotopes, which a GA
                            # candidate is built from; the dashboard keeps
                            # the flat key it always had.
                            s = Chem.MolToSmiles(m, canonical=True,
                                                 isomericSmiles=isomeric)
                            if s in seen:
                                counters["duplicate"] += 1
                                continue
                            # Which molecule the pattern counts are read
                            # against. The dashboard compares a product
                            # with the molecule the rule was applied to,
                            # which in round two is itself a product: a
                            # forbidden group can then creep in one round
                            # at a time (measured: with rules OH->NH2 and
                            # CH3->CH2Cl over two rounds and "N"
                            # forbidden, CCO still reached NCCCl). With
                            # filters_from_seed the counts are read against
                            # the seed, which is the guarantee the
                            # docstring states and what a GA run needs.
                            reference = base if filters_from_seed else mol
                            if forb_comp:
                                if not check_forbidden_patterns(reference, m, None, debug=debug, _compiled=forb_comp):
                                    counters["filtered"] += 1
                                    continue
                            if prot_comp:
                                if not check_protected_patterns(reference, m, None, debug=debug, _compiled=prot_comp):
                                    counters["protected"] += 1
                                    continue
                            if keep_rings:
                                try:
                                    if (m.GetRingInfo().NumRings() != input_rings
                                            or _count_aromatic_rings(m) != input_aromatic):
                                        counters["rings"] += 1
                                        continue
                                except Exception:
                                    pass
                            seen.add(s)
                            used = tuple(dict.fromkeys(
                                inherited + partner_smis))
                            origins[s] = (rule_lines[rxn_idx], used)
                            out.append((s, m))
                            next_round.append((m, used))
                            # The ceiling, in the one place a product is
                            # kept. Raised, not broken out of: the four
                            # nested loops would need four breaks that all
                            # say the same thing, and three of them could
                            # be dropped without changing a single
                            # returned product -- only the work spent
                            # reaching it. One exception leaves the whole
                            # nest at once, so no further reaction runs.
                            if cap is not None and len(out) >= cap:
                                # RunReactants built every product set of
                                # this application before the first one was
                                # judged, so the ones left unjudged were
                                # made and must be counted: without this
                                # the raw total -- which the GA records as
                                # children_proposed -- read 1 for a capped
                                # call that produced six.
                                counters["over_ceiling"] += (
                                    len(ps) - product_index - 1)
                                raise _CeilingReached
            current = next_round
            if not current:
                break
    except _CeilingReached:
        pass

    if not out:
        reasons = []
        if counters["filtered"]:
            reasons.append(f"{counters['filtered']} by forbidden patterns")
        if counters["protected"]:
            reasons.append(f"{counters['protected']} by protected patterns")
        if counters["fragmented"]:
            reasons.append(f"{counters['fragmented']} fragmented")
        if counters["radical"]:
            reasons.append(f"{counters['radical']} radicals")
        if counters["oversized"]:
            reasons.append(f"{counters['oversized']} oversized")
        if counters["rings"]:
            reasons.append(f"{counters['rings']} by ring count")
        if counters["unsanitisable"]:
            reasons.append(f"{counters['unsanitisable']} unsanitisable")
        if reasons:
            exc = ValueError('All products were filtered: '
                             + ', '.join(reasons) + '.')
            exc.counters = dict(counters)
            exc.stage = 'products'
            raise exc
        exc = ValueError('Reaction SMARTS produced no products.')
        exc.counters = dict(counters)
        exc.stage = 'products'
        raise exc
    return MorphingResult(products=tuple(out), counters=counters,
                          debug=debug, origins=origins)
