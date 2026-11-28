"""The input form each constructor builds best from.

The Ketcher editor hands DELFIN's charge-separated form (a drawn dative bond
becomes ``[N+]`` on the donor and one minus per accepted bond on the metal,
``delfin.dashboard.ketcher._charge_separate_dative``).  That form is what
MANTA, Architector, molSimplify, epic-MACE, MetalloGen and Molassembler read.
The benchmark found rxembed clearly better from the dative form -- dative
bonds donor->metal, charged anionic ligands -- with every polyhedron of its
register for the coordination number, so rxembed gets its own rewrite;
Molassembler keeps the charge-separated form as written.

:func:`input_for` is the one rule: the dashboard and the pipeline call it once
per build, so every entry point hands the same input.  The polyhedron and
shape enumeration needs rxembed / Molassembler themselves, so it runs inside
the workers (``delfin.cluster_bench.tool_workers.smiles_tools``), not here:
``run_rxembed`` with ``options['geometries'] == 'all'`` builds every polyhedron
of rxembed's register for the site count, ``run_molassembler`` with
``options['shapes'] == 'all'`` every shape combination per metal centre.
``'default'`` as the option reproduces the old runs.
"""

from __future__ import annotations

__all__ = ["input_for", "BuildError"]

from delfin.common.external_builders import BuildError, split_complex_smiles

AS_DRAWN = "as drawn"
DATIVE = "dative"


def _rdkit_mol(smi):
    """Parse *smi* without dropping the hydrogens a bracket wrote."""
    from rdkit import Chem, RDLogger

    RDLogger.DisableLog("rdApp.*")
    pp = Chem.SmilesParserParams()
    pp.removeHs = False
    return Chem.MolFromSmiles(smi, pp)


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


def _rxembed_reads(dative_smiles):
    """``(readable, detail)`` -- can rxembed read the dative form?

    rxembed runs in an environment of its own; where it imports (the worker),
    the check is real ``rx.isomers``.  Where it does not (DELFIN's
    interpreter), the form itself is what the benchmark ran, and the worker
    confirms: ``run_rxembed`` raises ``NotExpressible`` with rxembed's own
    message when it refuses a SMILES.
    """
    try:
        import rxembed
    except ImportError:
        return None, None
    try:
        rxembed.isomers(dative_smiles)
    except Exception as exc:  # noqa: BLE001 - rxembed raises plain ValueError/RuntimeError
        return False, str(exc)
    return True, None


def _rxembed(smiles, geometries):
    """Best input for rxembed: the dative form of DELFIN's split."""
    try:
        spec = split_complex_smiles(smiles)
    except BuildError as exc:
        return {"smiles": smiles, "form": AS_DRAWN, "geometries": geometries,
                "note": "rxembed gets the SMILES as written: DELFIN's split refuses it (%s)"
                        % str(exc)[:200]}
    try:
        dative = dative_from_spec(spec)
    except ValueError as exc:
        return {"smiles": smiles, "form": AS_DRAWN, "geometries": geometries,
                "note": "rxembed gets the SMILES as written: the dative form cannot be "
                        "written (%s)" % str(exc)[:200]}
    m_in = _rdkit_mol(smiles)
    m_out = _rdkit_mol(dative)
    if m_in is None or m_out is None or strict_key(m_out) != strict_key(m_in):
        return {"smiles": smiles, "form": AS_DRAWN, "geometries": geometries,
                "note": "rxembed gets the SMILES as written: the dative form is not the "
                        "same molecule as the input (strict_key differs)"}
    readable, detail = _rxembed_reads(dative)
    if readable is False:
        return {"smiles": smiles, "form": AS_DRAWN, "geometries": geometries,
                "note": "rxembed gets the SMILES as written: rxembed cannot read the "
                        "dative form (%s)" % str(detail)[:200]}
    note = ("rxembed gets the dative form of DELFIN's split (same molecule as the input, "
            "strict_key); run_rxembed builds every polyhedron of rxembed's register for "
            "the site count when the geometries option is 'all'")
    if readable is None:
        note += " -- rxembed confirms it can read the form when the worker runs"
    return {"smiles": dative, "form": DATIVE, "geometries": geometries, "note": note}


def _molassembler(smiles, geometries):
    """Best input for Molassembler: the charge-separated form, as written."""
    if "->" in smiles or "<-" in smiles:
        return {"smiles": smiles, "form": AS_DRAWN, "geometries": geometries,
                "note": "Molassembler's SMILES reader has no dative bond; the arrows are "
                        "the caller's error, as run_molassembler raises"}
    return {"smiles": smiles, "form": AS_DRAWN, "geometries": geometries,
            "note": "Molassembler reads the charge-separated form (its reader has no "
                    "dative bond); run_molassembler builds every shape combination per "
                    "metal centre when the shapes option is 'all'"}


def input_for(tool, smiles, geometries=None):
    """The input *tool* builds best from, whatever form the user drew.

    ``tool`` is a builder name ``delfin.common.external_builders.TOOLS`` knows
    (rxembed, molassembler, metallogen, ...).  Returns
    ``{'smiles': the SMILES handed to the tool, 'form': 'as drawn' | 'dative',
    'geometries': list or None, 'note': why}``.  ``geometries`` is what the
    caller passes as the worker's ``geometries`` option; ``None`` lets the
    worker apply its default (rxembed: every polyhedron of its register for
    the site count; Molassembler: every shape combination per centre).  Only
    rxembed's input is rewritten; everyone else builds from the SMILES as
    written.
    """
    key = str(tool or "").strip().lower()
    if key == "rxembed":
        return _rxembed(smiles, geometries)
    if key == "molassembler":
        return _molassembler(smiles, geometries)
    return {"smiles": smiles, "form": AS_DRAWN, "geometries": geometries,
            "note": "%s builds from the SMILES as written" % (key or "the tool")}
