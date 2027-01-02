"""The input form each constructor builds best from.

The Ketcher editor hands DELFIN's charge-separated form (a drawn dative bond
becomes ``[N+]`` on the donor and one minus per accepted bond on the metal,
:func:`charge_separate_dative`).  That form is what MANTA, Architector,
molSimplify, epic-MACE, MetalloGen, MeCoBi and Molassembler read; the last
four take DELFIN's split of it.  The benchmark fixed two more rules before
any result:

* rxembed builds clearly better from the dative form -- dative bonds
  donor->metal, charged anionic ligands -- with every polyhedron of its
  register for the site count, so rxembed gets its own rewrite, accepted
  only when it is strictly the same molecule (:func:`strict_key`);
* Molassembler's reader has no dative bond, so a SMILES written with arrows
  reaches it charge-separated (same molecule, checked the same way), with
  every shape combination per metal centre.

:func:`input_for` is the one rule.  ``delfin.common.external_builders.
build_frames`` applies it to every build, so the dashboard's buttons, CONTROL's
smiles_converter and the pipeline block smiles_to_xyz all hand the same input;
the Submit tab shows it.  The polyhedron and shape enumeration needs rxembed /
Molassembler themselves, so it runs inside the workers
(``delfin.cluster_bench.tool_workers.smiles_tools``): ``input_for`` only names
the worker options (``geometries='all'``, ``shapes='all'``), whose own
default ``'default'`` reproduces the old runs and the cluster batch.
"""

from __future__ import annotations

__all__ = ["input_for", "BuildError", "charge_separate_dative", "strict_key", "dative_from_spec",
           "mol_keeping_hydride_charge"]

from delfin.common.external_builders import _NON_METALS, BuildError, split_complex_smiles

AS_DRAWN = "as drawn"
DATIVE = "dative"
CHARGE_SEPARATED = "charge-separated"


def _rdkit_mol(smi):
    """Parse *smi* without dropping the hydrogens a bracket wrote."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    pp = Chem.SmilesParserParams()
    pp.removeHs = False
    return Chem.MolFromSmiles(smi, pp)


def mol_keeping_hydride_charge(smi):
    """``Chem.MolFromSmiles(smi)``, but a charged H on a metal keeps its charge.

    RDKit's default parse removes a terminal H atom and adds it to its
    neighbour's H count; for a hydride written as an atom of its own
    ([H-]->[Fe+2], [H-][Fe+2]) it drops the H's minus with it, so the complex
    reads one unit too positive and the metal one oxidation state too high.
    Here the SMILES is read with every H kept (the parse of :func:`_rdkit_mol`)
    and each charged H on a single bond or arrow to a metal is folded into
    that metal, its charge included: [H-]->[Fe+2] becomes [FeH+], the bracket
    form every DELFIN reader already reads right (H counted as hydride, the
    metal +1 per H).  The remaining hydrogens are removed as the default parse
    removes them, so the atoms keep the default order.  A SMILES without such
    a hydride, or one that cannot be read with its hydrogens kept, comes back
    as the default parse, byte for byte.  None when RDKit cannot read it.
    The second reading is silent: RDKit's log is blocked for it only, never
    switched off for the process.
    """
    from rdkit import Chem, rdBase

    default = Chem.MolFromSmiles(smi)
    if "H" not in str(smi):
        return default
    pp = Chem.SmilesParserParams()
    pp.removeHs = False
    try:
        with rdBase.BlockLogs():
            kept = Chem.MolFromSmiles(smi, pp)
    except Exception:  # noqa: BLE001 - unreadable with its H: the default reading stands
        kept = None
    if kept is None:
        return default
    fold = []
    for atom in kept.GetAtoms():
        if atom.GetAtomicNum() != 1 or atom.GetFormalCharge() == 0 or atom.GetIsotope():
            continue
        if atom.GetDegree() != 1:
            continue                                    # bridging H stays an atom, as by default
        metal = atom.GetNeighbors()[0]
        if metal.GetSymbol() in _NON_METALS:
            continue
        fold.append((atom.GetIdx(), metal.GetIdx()))
    if not fold:
        return default
    rw = Chem.RWMol(kept)
    for h, m in fold:
        metal = rw.GetAtomWithIdx(m)
        metal.SetFormalCharge(metal.GetFormalCharge() + rw.GetAtomWithIdx(h).GetFormalCharge())
        metal.SetNumExplicitHs(metal.GetNumExplicitHs() + 1)
        metal.SetNoImplicit(True)
    for h, _m in sorted(fold, reverse=True):
        rw.RemoveAtom(h)
    try:
        with rdBase.BlockLogs():
            folded = rw.GetMol()
            Chem.SanitizeMol(folded)
            return Chem.RemoveHs(folded, implicitOnly=False, updateExplicitCount=True, sanitize=True)
    except Exception:  # noqa: BLE001 - the fold must never lose a SMILES the default reads
        return default


def _rdkit_mol_any(smi):
    """Like :func:`_rdkit_mol`, else unsanitised (a hypervalent donor drawn with a plain bond)."""
    from rdkit import Chem

    m = _rdkit_mol(smi)
    if m is not None:
        return m
    pp = Chem.SmilesParserParams()
    pp.removeHs = False
    pp.sanitize = False
    m = Chem.MolFromSmiles(smi, pp)
    if m is not None:
        m.UpdatePropertyCache(strict=False)
    return m


def charge_separate_dative(mol):
    """Turn the dative bonds of *mol* into the charge-separated form, in place.

    The donor gets one plus and the acceptor one minus per bond; the donor's
    hydrogens are written down before the count is frozen, or an ammonia
    donor comes back as a bare nitrogen ([NH3]->[Pt] became [N+][Pt-]).  The
    one definition: the Ketcher editor brings a drawing into DELFIN's form with
    it, and Molassembler's input is written with it.  Returns how many bonds
    were converted.
    """
    from rdkit import Chem

    editable = Chem.RWMol(mol)
    moved = 0
    for bond in editable.GetBonds():
        if bond.GetBondType() != Chem.BondType.DATIVE:
            continue
        # The arrow points from the donor to what accepts it.
        donor = bond.GetBeginAtom()
        acceptor = bond.GetEndAtom()
        bond.SetBondType(Chem.BondType.SINGLE)
        donor.SetFormalCharge(donor.GetFormalCharge() + 1)
        acceptor.SetFormalCharge(acceptor.GetFormalCharge() - 1)
        donor.SetNumExplicitHs(donor.GetTotalNumHs())
        donor.SetNoImplicit(True)
        moved += 1
    if not moved:
        return 0
    mol.__init__(editable.GetMol())
    return moved


def dative_from_spec(spec):
    """Dative SMILES of the complex *spec* describes (DELFIN's split).

    Port of ``rx_v3_lib.dative_from_spec``: the metal with formal charge =
    oxidation state of the spec, every ligand with its own charge, every
    metal-donor bond a dative bond donor->metal (a hapto face = each face
    atom ->M, as rxembed's README writes Cp/arene; hydride ``[H-]->M``).
    Raises ``ValueError`` when the dative form cannot be written.
    """
    from rdkit import Chem

    rw = Chem.RWMol()
    metal = Chem.Atom(spec["metal"])
    metal.SetFormalCharge(int(spec["metal_ox"]))
    metal.SetNoImplicit(True)
    metal.SetNumExplicitHs(0)
    mi = rw.AddAtom(metal)
    for lig in spec["ligands"]:
        if lig["smiles"] == "[H-]":
            h = Chem.Atom(1)
            h.SetFormalCharge(-1)
            h.SetNoImplicit(True)
            hi = rw.AddAtom(h)
            rw.AddBond(hi, mi, Chem.BondType.DATIVE)
            continue
        lm = _rdkit_mol(lig["smiles"])
        if lm is None:
            raise ValueError("ligand SMILES does not parse: " + lig["smiles"])
        off = rw.GetNumAtoms()
        for a in lm.GetAtoms():
            na = Chem.Atom(a.GetAtomicNum())
            na.SetFormalCharge(a.GetFormalCharge())
            na.SetIsotope(a.GetIsotope())
            na.SetNumExplicitHs(a.GetTotalNumHs())
            na.SetNoImplicit(True)
            na.SetNumRadicalElectrons(a.GetNumRadicalElectrons())
            rw.AddAtom(na)
        for b in lm.GetBonds():
            rw.AddBond(b.GetBeginAtomIdx() + off, b.GetEndAtomIdx() + off, b.GetBondType())
        for c in lig["coordList"]:
            rw.AddBond(c + off, mi, Chem.BondType.DATIVE)  # begin atom = donor: donor->metal
    m = rw.GetMol()
    Chem.SanitizeMol(m)
    return Chem.MolToSmiles(m)


def strict_key(mol):
    """(canonical labelled skeleton, total charge, total H) of ``mol``.

    Port of ``rx_v3_lib.strict_key``: heavy-atom graph incl. metal-donor
    bonds (element + connectivity, bond orders / charges / aromaticity
    ignored) with the H count of EVERY heavy atom as atom label, plus total
    charge and total H.  Two forms of the same complex share the key -- a
    dative rewrite moves charges, never the molecule.
    """
    from rdkit import Chem

    keep, hcount = [], {}
    n_h = 0
    for a in mol.GetAtoms():
        if a.GetAtomicNum() == 1:
            n_h += 1
            if a.GetDegree() == 1 and a.GetNeighbors()[0].GetAtomicNum() != 1:
                continue  # terminal H atom: folded into its heavy atom's count
            keep.append(a.GetIdx())
            hcount[a.GetIdx()] = 0
            continue
        keep.append(a.GetIdx())
        h = a.GetTotalNumHs()  # implicit + explicit-count H
        n_h += h
        h += sum(1 for nb in a.GetNeighbors() if nb.GetAtomicNum() == 1 and nb.GetDegree() == 1)
        hcount[a.GetIdx()] = h
    pos = {old: i for i, old in enumerate(keep)}
    g = Chem.RWMol()
    for i in keep:
        at = Chem.Atom(mol.GetAtomWithIdx(i).GetAtomicNum())
        at.SetNoImplicit(True)
        at.SetIsotope(1 + hcount[i])
        g.AddAtom(at)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        if i in pos and j in pos:
            g.AddBond(pos[i], pos[j], Chem.BondType.SINGLE)
    gm = g.GetMol()
    gm.UpdatePropertyCache(strict=False)
    return (Chem.MolToSmiles(gm, canonical=True),
            int(sum(a.GetFormalCharge() for a in mol.GetAtoms())), n_h)


def _split_or_why(smiles):
    """``(spec, None)`` of DELFIN's split, or ``(None, why)``."""
    try:
        return split_complex_smiles(smiles), None
    except BuildError as exc:
        return None, str(exc)[:200]
    except Exception as exc:  # noqa: BLE001 - an input the split cannot read is a note, never a crash
        return None, "%s: %s" % (type(exc).__name__, str(exc)[:200])


def site_count(spec):
    """Coordination sites of the split: a hapto group (donors of one ligand bonded to each
    other) is one site, as rxembed, Molassembler and MetalloGen count them."""
    n = 0
    for lig in spec["ligands"]:
        donors = set(lig["coordList"])
        m = _rdkit_mol_any(lig["smiles"])
        if m is None:
            n += len(donors)
            continue
        seen = set()
        for d in sorted(donors):
            if d in seen:
                continue
            n += 1
            seen.add(d)
            stack = [d]
            while stack:
                for nb in m.GetAtomWithIdx(stack.pop()).GetNeighbors():
                    if nb.GetIdx() in donors and nb.GetIdx() not in seen:
                        seen.add(nb.GetIdx())
                        stack.append(nb.GetIdx())
    return n


def _sites_text(spec):
    return "" if spec is None else " (%d sites)" % site_count(spec)


def _rule_answer(smiles, form, geometries, note, options=None, polyhedra=""):
    return {"smiles": smiles, "form": form, "geometries": geometries,
            "options": dict(options or {}), "polyhedra": polyhedra, "note": note}


def _rxembed(smiles, geometries):
    """Best input for rxembed: the dative form of DELFIN's split, every polyhedron."""
    options = {"geometries": geometries or "all"}
    if not geometries or geometries == "all":
        polyhedra = "every polyhedron of rxembed's register for the site count it reads"
    elif geometries == "default":
        polyhedra = "rxembed's default polyhedron for the site count it reads"
    else:
        polyhedra = ", ".join(str(g) for g in geometries)
    spec, why = _split_or_why(smiles)
    if spec is None:
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "rxembed gets the SMILES as written: DELFIN's split refuses it (%s)" % why,
                       options, polyhedra)
    if not geometries or isinstance(geometries, str):
        polyhedra += _sites_text(spec)
    try:
        dative = dative_from_spec(spec)
    except Exception as exc:  # noqa: BLE001 - RDKit raises several kinds here
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "rxembed gets the SMILES as written: the dative form cannot be "
                       "written (%s)" % str(exc)[:200], options, polyhedra)
    m_in = _rdkit_mol_any(smiles)
    m_out = _rdkit_mol_any(dative)
    if m_in is None or m_out is None or strict_key(m_out) != strict_key(m_in):
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "rxembed gets the SMILES as written: the dative form is not the "
                       "same molecule as the input (strict_key differs)", options, polyhedra)
    # The worker builds the SMILES as written when rxembed cannot read the dative form.
    options["as_drawn"] = smiles
    return _rule_answer(dative, DATIVE, geometries,
                   "rxembed gets the dative form of DELFIN's split (strictly the same molecule "
                   "as the input); the SMILES as written if rxembed cannot read it",
                   options, polyhedra)


def _molassembler(smiles, geometries):
    """Best input for Molassembler: the charge-separated form, every shape combination."""
    options = {"shapes": geometries or "all"}
    spec, _why = _split_or_why(smiles)
    polyhedra = ("the shape Molassembler infers per metal centre" if geometries == "default"
                 else "every shape combination of Molassembler's register per metal centre")
    polyhedra += _sites_text(spec)
    if "->" not in smiles and "<-" not in smiles:
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "Molassembler reads the charge-separated form, which the SMILES is",
                       options, polyhedra)
    m_in = _rdkit_mol_any(smiles)
    out = None
    if m_in is not None:
        from rdkit import Chem

        m = Chem.Mol(m_in)
        charge_separate_dative(m)
        out = Chem.MolToSmiles(m)
        m_out = _rdkit_mol_any(out)
        if m_out is None or strict_key(m_out) != strict_key(m_in) or "->" in out or "<-" in out:
            out = None
    if out is None:
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "Molassembler's reader has no dative bond and the charge-separated form "
                       "could not be written as the same molecule; Molassembler refuses the "
                       "arrows", options, polyhedra)
    return _rule_answer(out, CHARGE_SEPARATED, geometries,
                   "Molassembler's reader has no dative bond: the arrows are written "
                   "charge-separated (strictly the same molecule as the input)",
                   options, polyhedra)


def _from_split_or_why(tool, smiles, geometries):
    """MetalloGen, MeCoBi, epic-MACE, Architector and molSimplify: DELFIN's split of the SMILES."""
    spec, why = _split_or_why(smiles)
    if spec is None:
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "%s builds from DELFIN's split, which refuses this SMILES (%s)" % (tool, why))
    n = site_count(spec)
    head = "%s builds from DELFIN's split: %s(%+d), %d donor atoms" % (
        tool, spec["metal"], int(spec["metal_ox"]), sum(len(l["coordList"]) for l in spec["ligands"]))
    if tool == "mecobi":
        from delfin.cluster_bench.tool_workers.smiles_tools import mecobi_notation

        return _rule_answer(smiles, AS_DRAWN, geometries,
                       head + ", MeCoBi notation " + mecobi_notation(spec),
                       polyhedra="every geometry MeCoBi offers for CN %d, its default first; "
                                 "relaxed with its own GFN2-xTB as shipped" % int(spec["cn"]))
    if tool == "metallogen":
        from delfin.cluster_bench.tool_workers.smiles_tools import METALLOGEN_GEOMS

        geoms = METALLOGEN_GEOMS["common"].get(n) or []
        return _rule_answer(smiles, AS_DRAWN, geometries, head,
                       polyhedra="every arrangement on " + (", ".join(geoms) or "no geometry")
                                 + " (%d sites), relaxed with GFN2-xTB through ORCA" % n)
    if tool == "mace":
        from delfin.common.external_builders import MACE_DEFAULTS, MACE_GEOMS

        geoms = MACE_GEOMS.get(MACE_DEFAULTS["geometries"], {}).get(n) or []
        return _rule_answer(smiles, AS_DRAWN, geometries, head,
                       polyhedra=(", ".join(geoms) or "epic-MACE's geometry") + " (%d sites)" % n)
    if tool == "architector":
        return _rule_answer(smiles, AS_DRAWN, geometries, head,
                       polyhedra="every core geometry Architector knows for CN %d, every isomer"
                                 % int(spec["cn"]))
    if tool == "molsimplify":
        from delfin.common.external_builders import MS_GEOMS

        return _rule_answer(smiles, AS_DRAWN, geometries, head,
                       polyhedra=", ".join(MS_GEOMS.get(int(spec["cn"]), [])) or "")
    return _rule_answer(smiles, AS_DRAWN, geometries, head)


#: The constructors that build through DELFIN's split (delfin.common.external_builders.TOOLS).
_SPLIT_TOOLS = ("architector", "molsimplify", "mace", "metallogen", "mecobi")


def input_for(tool, smiles, geometries=None):
    """The input *tool* builds best from, whatever form the user drew.

    ``tool`` is a converter mode or builder name in any case (rxembed, MOLASSEMBLER, manta,
    ...).  Returns ``{'smiles': the SMILES handed to the tool, 'form': 'as drawn' | 'dative' |
    'charge-separated', 'geometries': what the caller passed, 'options': the worker options the
    rule asks for, 'polyhedra': what will be built (text, may be empty), 'note': why}``.
    ``geometries`` overrides the polyhedra rule for rxembed (a list of codes, or ``'default'``)
    and Molassembler (``'default'``).  Only rxembed's and an arrow-written Molassembler input
    are rewritten; everyone else builds from the SMILES as written.  Never raises for a SMILES
    the rules cannot read: the answer is the SMILES as written, with the reason in the note.
    """
    key = str(tool or "").strip().lower()
    smiles = str(smiles or "").strip()
    try:
        return _input_for(key, smiles, geometries)
    except Exception as exc:  # noqa: BLE001 - the rule never stops a build; the tool gets the input as written
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "%s gets the SMILES as written: the input rule failed (%s: %s)"
                       % (key or "the tool", type(exc).__name__, str(exc)[:160]))


def _input_for(key, smiles, geometries):
    if key == "rxembed":
        return _rxembed(smiles, geometries)
    if key == "molassembler":
        return _molassembler(smiles, geometries)
    if key in _SPLIT_TOOLS:
        return _from_split_or_why(key, smiles, geometries)
    if key in ("manta", "guppy"):
        return _rule_answer(smiles, AS_DRAWN, geometries,
                       "MANTA builds from the SMILES as written (DELFIN's charge-separated form)")
    return _rule_answer(smiles, AS_DRAWN, geometries,
                   "%s builds from the SMILES as written" % (key or "the tool"))
