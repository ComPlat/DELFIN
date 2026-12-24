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
come back in the result's ``counters`` mapping, and ``debug`` only marks
the result (``MorphingResult.debug``) — what is printed and when is the
caller's decision, not the engine's.

Guarantees, and why each one is there:

* **Seed-relative guards.** A GA that scores whole molecules must never be
  fed two disconnected fragments (one product is then not the parent it
  became), an open-valence radical (RDKit sanitises some of those
  happily; they are not things a synthesist could order), or a product
  that grew far past the seed (one runaway rule otherwise fills the
  budget with oligomers). All three baselines are read from the seed, so
  the guard scales with the system instead of hard-coding a size.
* **Counting before the next round.** A filtered product is rejected
  before it can enter ``next_round``, so one bad product cannot seed a
  whole bad branch of the iteration tree.
* **One answer when nothing survives.** A caller with no products gets a
  ``ValueError`` naming every non-zero counter — "5 radicals" is a
  diagnosis, "no products" is not. The counters ride on the exception
  (``exc.counters``) so a debugging caller can still print them.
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
    """Whether a product stayed within the seed's forbidden-pattern counts.

    "Forbidden" means *growth*: a product carrying more matches than its
    seed crossed a line the chemist drew. Counting relative to the seed
    (instead of matching absolutely) lets the seed itself contain the
    pattern.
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
    *lost* (matches may not drop below the seed's), so a rule that also
    chews through a group the chemist is keeping is filtered out.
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
        if '>>' in line:
            smarts_list.append(line)
    if not smarts_list:
        raise ValueError('Reaction SMARTS must be in A>>B format (one per line).')
    return smarts_list


def _compile_filters(text, n_rules: int) -> list[list]:
    """One compiled pattern list per rule line, padded to ``n_rules``.

    The line-to-rule alignment the tab's filter boxes depend on: one
    filter line per rule line, and short input padded with empty lists
    so a filter typed ahead of the rule it is for stays put.
    """
    compiled: list[list] = []
    if text:
        for line in text.splitlines():
            compiled.append(_compile_smarts_list(_parse_forbidden_line(line)))
    while len(compiled) < n_rules:
        compiled.append([])
    return compiled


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
    max_products: int | None = None,
) -> MorphingResult:
    """Apply the rule set to a seed, ``iterations`` rounds deep.

    The single implementation of the loop: multi-SMARTS, iterative, with
    the per-reaction forbidden/protected filters and the three
    seed-relative validity guards. ``tab_chemdarwin.apply_custom_reaction_iter``
    is a thin delegation to this function, and
    :class:`~delfin.chemdarwin.operators.RuleSetMorphingOperator` drives
    it for a GA run, so a person and a run can never drift apart.

    Args:
        seed_smiles: starting molecule; also the baseline for every
            guard and pattern filter (all counts are seed-relative).
        rxn_smarts: the rule box — one ``A>>B`` SMARTS per line; a
            ``"label:A>>B"`` line keeps its reaction, a label-only line
            is dropped.
        iterations: rounds; each round's surviving products re-enter the
            next. At least 1.
        keep_rings: drop products whose ring or aromatic-ring count
            differs from the seed's.
        forbidden_patterns: one line of ``;``-separated SMARTS per rule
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
        raise ValueError('Could not read reaction SMARTS.')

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
    }

    cap = int(max_products) if max_products else None

    current = [base]
    try:
        for _iter_num in range(max(1, int(iterations))):
            next_round: list = []
            for mol in current:
                for rxn_idx, rxn in enumerate(rxns):
                    forb_comp = forbidden_compiled[rxn_idx] if rxn_idx < len(forbidden_compiled) else []
                    prot_comp = protected_compiled[rxn_idx] if rxn_idx < len(protected_compiled) else []
                    reactant_sets = [(Chem.Mol(mol),)]
                    reactant_sets += [(Chem.Mol(mol), Chem.Mol(pm))
                                      for pm in partner_mols.get(rxn_idx, ())]
                    for reactants in reactant_sets:
                        try:
                            ps = rxn.RunReactants(reactants)
                        except Exception:
                            continue
                        for p in ps:
                            m = p[0]
                            try:
                                Chem.SanitizeMol(m)
                            except Exception:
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
                            # Dedup early via canonical SMILES (much faster than InchiKey)
                            s = Chem.MolToSmiles(m, canonical=True, isomericSmiles=False)
                            if s in seen:
                                continue
                            if forb_comp:
                                if not check_forbidden_patterns(mol, m, None, debug=debug, _compiled=forb_comp):
                                    counters["filtered"] += 1
                                    continue
                            if prot_comp:
                                if not check_protected_patterns(mol, m, None, debug=debug, _compiled=prot_comp):
                                    counters["protected"] += 1
                                    continue
                            if keep_rings:
                                try:
                                    if (m.GetRingInfo().NumRings() != input_rings
                                            or _count_aromatic_rings(m) != input_aromatic):
                                        continue
                                except Exception:
                                    pass
                            seen.add(s)
                            out.append((s, m))
                            next_round.append(m)
                            # The ceiling, in the one place a product is
                            # kept. Raised, not broken out of: the four
                            # nested loops would need four breaks that all
                            # say the same thing, and three of them could
                            # be dropped without changing a single
                            # returned product -- only the work spent
                            # reaching it. One exception leaves the whole
                            # nest at once, so no further reaction runs.
                            if cap is not None and len(out) >= cap:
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
        if reasons:
            exc = ValueError('All products were filtered: '
                             + ', '.join(reasons) + '.')
            exc.counters = dict(counters)
            raise exc
        exc = ValueError('Reaction SMARTS produced no products.')
        exc.counters = dict(counters)
        raise exc
    return MorphingResult(products=tuple(out), counters=counters, debug=debug)
