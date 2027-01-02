"""Check a reaction scheme read off a page or picture BEFORE anything is written.

Input: a scheme as a person (or a vision model reading their paper) states
it -- ``reactants``, ``reagents``, ``products``, each a list of SMILES,
plus the ``source`` the structures came from ("page 3, scheme 2").
Output: a verdict -- per structure whether RDKit can parse and sanitise
it, its canonical SMILES, molecular formula and formal charge -- and, for
the scheme as a whole, whether the reaction is chemically possible as
drawn: every product element, hydrogen included, must already be on the
left side (mass cannot appear from nothing), and the formal charge must
balance.

WHAT THIS IS FOR. The structures a model reads off a PDF page or a scheme
picture are a guess until RDKit has seen them. The one product that
consumes this (:func:`delfin.lab.eln_tools._draft`) refuses a draft whose
scheme fails, so a misread ring never reaches an ELN as an element a
person then approves on the strength of a name. A failure here is shown
as failed, with the reason per structure -- it is never rewritten into a
pass, and it never blocks the person from saying "that sulfur is
actually selenium": the verdict names what to fix.

WHAT IT DELIBERATELY DOES NOT CHECK:

* **Atom-count equality.** A drawn scheme omits byproducts, solvents and
  stoichiometry as a rule -- the K2CO3 in the reagent list has no
  counterweight on the product side, and requiring equality would refuse
  most schemes chemists actually draw. Charge and element *presence* are
  the checks that catch a misread structure without pretending to know
  the balanced equation.
* **Stoichiometry** (coefficients are not in SMILES).
* **Stereochemistry correctness** against the picture. An unparseable
  stereo label fails the parse; a parseable one is accepted as given.

RDKit is a core dependency (pyproject ``rdkit>=2023.3.1``); like every
other consumer in delfin/ (guppy_sampling, manta) this imports it inside
the functions that need it, so importing this module costs nothing on a
machine without it -- there the check reports "rdkit not available" as a
failure, which refuses the draft, which is the safe direction.
"""
from __future__ import annotations

from typing import Any, Iterable, Optional

#: The side names, in the order a scheme reads.
SIDES = ("reactants", "reagents", "products")

#: Bounds checked BEFORE RDKit sees a string. RDKit's canonicalisation is
#: about quadratic and recursive in the atom count: a 20 kB SMILES (a
#: 20k-atom chain) segfaulted the process under the default 8 MB stack,
#: which inside the long-lived delfin-ops server killed the server
#: (retrospective review of #991, measured). A reaction drawn in a paper
#: has a handful of species of at most a few hundred atoms.
MAX_SMILES_CHARS = 2000
MAX_SPECIES_PER_SIDE = 20


def _species(smiles: str) -> dict:
    """Parse and sanitise one SMILES; the per-structure verdict."""
    entry: dict = {"smiles": str(smiles)}
    try:
        from rdkit import Chem, RDLogger
        from rdkit.Chem import rdMolDescriptors
    except ImportError:
        # "never raises" includes the machine without RDKit: the check
        # fails, the draft is refused, the message says what to install.
        entry.update(ok=False,
                     error="RDKit is not installed here, so the structure "
                           "cannot be checked (install rdkit)")
        return entry
    if not str(smiles).strip():
        entry.update(ok=False, error="empty SMILES")
        return entry
    if len(str(smiles)) > MAX_SMILES_CHARS:
        entry.update(ok=False,
                     error=f"SMILES longer than {MAX_SMILES_CHARS} characters "
                           "is not checked (not a species of a drawn scheme)")
        return entry
    # RDKit's parse errors go to its own logger as noise on stderr; the
    # verdict below is the channel. (DisableLog is not a context manager
    # in every RDKit version -- 2026.3.5 returns None -- so pair the
    # calls and restore in finally.)
    RDLogger.DisableLog("rdApp.*")
    try:
        # A hydride written as an atom of its own ([H-]->[Fe+2]) keeps its
        # charge: RDKit's default parse drops it, one unit per hydride.
        from delfin.common.constructor_inputs import mol_keeping_hydride_charge
        mol = mol_keeping_hydride_charge(str(smiles))
        if mol is None:
            entry.update(ok=False,
                         error="RDKit cannot parse this SMILES")
            return entry
        try:
            Chem.SanitizeMol(mol)
        except Exception as exc:                            # noqa: BLE001
            entry.update(ok=False,
                         error=f"sanitisation failed: {exc}")
            return entry
        if any(atom.GetAtomicNum() == 0 for atom in mol.GetAtoms()):
            entry.update(ok=False,
                         error="wildcard/R-group atom: a structure read "
                               "off a page must name every atom")
            return entry
        try:
            entry["canonical_smiles"] = Chem.MolToSmiles(mol)
        except Exception:                                   # noqa: BLE001
            entry["canonical_smiles"] = str(smiles)
        # The InChIKey of the SAME parsed molecule, and the reason it is
        # here rather than in a helper of its own: an InChIKey is what a
        # notebook stores per molecule, so it is the one identifier that
        # lets a structure be looked up elsewhere (``eln_find`` by
        # structure). It is computed from the molecule RDKit already
        # sanitised above -- one parse, two identifiers -- and it fails the
        # same way, so a structure with no key is one no chemist can look
        # up and the verdict says so instead of returning a blank.
        try:
            entry["inchikey"] = Chem.MolToInchiKey(mol) or ""
        except Exception as exc:                            # noqa: BLE001
            # Not a blank: a molecule RDKit could not key is one nobody can
            # look up by structure, and the verdict has to say which it is
            # rather than let a caller read "" as "no key asked for".
            entry["inchikey"] = ""
            entry["inchikey_error"] = f"no InChIKey from RDKit: {exc}"
        entry["formula"] = rdMolDescriptors.CalcMolFormula(mol)
        entry["charge"] = Chem.GetFormalCharge(mol)
        # Hydrogen counts whether it is drawn ([H], [CH4]) or implicit (C):
        # implicit hydrogens are not atoms of the graph, so they are read
        # off each heavy atom, and both spellings give the same set.
        entry["elements"] = sorted(
            {a.GetSymbol() for a in mol.GetAtoms() if a.GetAtomicNum() > 1}
            | ({"H"} if any(a.GetAtomicNum() == 1 or a.GetTotalNumHs() > 0
                            for a in mol.GetAtoms()) else set()))
        if entry["formula"] in ("(none)", ""):
            entry.update(ok=False, error="no atoms after sanitisation")
            return entry
    finally:
        RDLogger.EnableLog("rdApp.*")
    entry["ok"] = True
    return entry


def check_scheme(scheme: dict) -> dict:
    """Judge one scheme. Never raises; a bad shape is itself a failure.

    ``scheme``: ``{"reactants": [...], "reagents": [...],
    "products": [...], "source": "page 3, scheme 2"}`` -- lists may be
    empty (a reagent-less scheme is normal), an absent list reads as
    empty, a bare string is accepted as a one-item list.
    """
    if not isinstance(scheme, dict):
        return {"ok": False,
                "reasons": ["the scheme must be an object with "
                            "reactants/reagents/products lists"],
                "species": {}, "source": ""}
    source = str(scheme.get("source") or "").strip()
    sides: dict[str, list] = {}
    reasons: list[str] = []
    species: dict[str, list] = {}
    for side in SIDES:
        raw = scheme.get(side)
        if raw is None:
            raw = []
        if isinstance(raw, str):
            raw = [raw]
        if not isinstance(raw, (list, tuple)):
            reasons.append(f"'{side}' must be a list of SMILES")
            raw = []
        if len(raw) > MAX_SPECIES_PER_SIDE:
            reasons.append(f"'{side}' lists {len(raw)} structures; at most "
                           f"{MAX_SPECIES_PER_SIDE} are checked per side")
            raw = list(raw)[:MAX_SPECIES_PER_SIDE]
        sides[side] = list(raw)
        species[side] = [_species(s) for s in sides[side]]

    for side in SIDES:
        for entry, given in zip(species[side], sides[side]):
            if not entry.get("ok"):
                reasons.append(
                    f"{side[:-1]} {given!r}: {entry.get('error', 'failed')}")

    if not species["products"]:
        reasons.append("a reaction draft needs at least one product SMILES")
    if not species["reactants"] and not species["reagents"]:
        reasons.append("a reaction draft needs at least one reactant or "
                       "reagent SMILES")

    # Element presence: mass cannot appear from nothing. (Absence the
    # other way is fine -- the scheme omits byproducts on purpose.) A
    # structure that failed to parse carries no element list, so it
    # contributes nothing either side; its failure is already a reason.
    left: set[str] = set()
    for side in ("reactants", "reagents"):
        for entry in species[side]:
            left.update(entry.get("elements") or [])
    for entry in species["products"]:
        extra = sorted(set(entry.get("elements") or []) - left)
        if extra:
            reasons.append(
                f"product {entry['smiles']!r} carries "
                f"{', '.join(extra)}, which appears on no left side: "
                "mass cannot appear from nothing")

    # Formal-charge balance across the arrow.
    q_left = sum(e.get("charge", 0) or 0
                 for side in ("reactants", "reagents")
                 for e in species[side])
    q_right = sum(e.get("charge", 0) or 0 for e in species["products"])
    if q_left != q_right:
        reasons.append(
            f"charge does not balance: left side {q_left:+d}, "
            f"products {q_right:+d}")

    return {
        "ok": not reasons,
        "reasons": reasons,
        "species": species,
        "source": source,
        "charge": {"left": q_left, "right": q_right},
        "note": ("atom counts are NOT required to balance: a drawn scheme "
                 "omits byproducts and stoichiometry. Element presence "
                 "and formal charge are checked."),
    }


def summarize(verdict: dict) -> str:
    """The verdict in one or two sentences for a person's answer."""
    if verdict.get("ok"):
        where = f" from {verdict['source']}" if verdict.get("source") else ""
        n = sum(len(verdict.get("species", {}).get(s, [])) for s in SIDES)
        return (f"{n} structures parsed and sanitised with RDKit{where}; "
                "element and charge balance hold (atom counts are not "
                "expected to, by design).")
    return ("scheme failed: " + "; ".join(verdict.get("reasons") or
                                          ["unknown reason"]))


def _public(verdict: dict) -> dict:
    """The verdict as stored in a draft body: no internal blanking."""
    out = {k: verdict.get(k) for k in
           ("ok", "reasons", "species", "source", "note")}
    out["charge"] = verdict.get("charge")
    return out
