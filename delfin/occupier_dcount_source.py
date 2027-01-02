"""Where OCCUPIER_candidates=dcount gets the parent d count, and how its candidates are kept.

OCCUPIER_candidates=auto or custom (auto is the default) never reaches this module: every
caller asks :func:`dcount_mode` first, so a run without the key writes the same
inputs, names and OCCUPIER.txt as before.

The parent d count is read once per run, from the SMILES only -- the CONTROL
``SMILES=`` or a SMILES in the input file -- by DELFIN's bond cut
(``delfin/manta/_oxidation_state._ox_cut_full``) on the SMILES as written, or
from ``metal_oxidation_state`` when the user states it.  A CONTROL charge
other than the SMILES charge is taken as that many more redox steps of the
SMILES species (``charge_shift``), metal- and ligand-centred alike, never all
on the metal (user decision 29.12.2026).  A lone alkali or alkaline-earth
cation (K+, Ca2+ as its own fragment) is a counter-ion, not a second metal;
written neutral or negative, or bound, it still counts.  Start coordinates
alone never give a d count: DELFIN's xyz-to-SMILES
assigned the ligand charges so that the d count from coordinates agreed with
the SMILES in 57 of 158 archived runs.  With a stated oxidation state and no
SMILES the metal is taken from the start geometry's element list.  The result
is recorded in the run folder (``.delfin_occ_dcount_parent.json``) together
with what it was read from (SMILES, charge, stated oxidation state) and the
folder it belongs to: a stage uses it only in that run and only while its
CONTROL still says the same; a caller whose record cannot be written keeps
the fixed sequence (and never removes a record another stage wrote).

Every way this can fail ends in today's fixed sequence with the reason in the
log and in OCCUPIER.txt: no SMILES, several metals, a bond cut that cannot
read the SMILES, a donor writing the cut would misread (a pyridine-type
aromatic N or an N/P/As/O/S/Se donor with implicit hydrogens on a plain bond,
a C donor with implicit hydrogens), an oxidation state outside the window of
``PLAUSIBLE_OXIDATION_STATES``, a high oxidation state with no oxo, imido, nitrido or
fluoride donor (``HIGH_OXIDATION_STATE_NEEDS_HARD_DONOR``), an electron parity the d
count cannot give.

Smart recalc: d-count candidates carry indices that name the configuration
(``candidate_index``), so their files never shift and never meet the fixed
sequence's ``input<1..99>``.  :func:`adopt_finished_candidate` takes over a
calculation the fixed sequence already finished when its input says the same
(by copying it -- never a hard link ORCA could truncate through),
and :func:`keep_output_aside` moves a finished output out of the way before a
configuration is computed again, so nothing finished is overwritten.
"""
from __future__ import annotations

import functools
import json
import logging
import os
import re
import shutil
import threading
import uuid
from pathlib import Path
from typing import Any, Dict, List, Optional, Tuple

from delfin.occupier_dcount import (
    DCOUNT_INDEX_MIN,
    dcount_candidates,
    is_dcount_sequence,
    parse_oxidation_state,
    plausible_oxidation_state,
)

logger = logging.getLogger(__name__)

SOURCE_KEY = "OCCUPIER_candidates"
OXIDATION_STATE_KEY = "metal_oxidation_state"
RECORD_NAME = ".delfin_occ_dcount_parent.json"
#: 3: the record also holds the redox-active ligands (redox_ligands); 4: counted per
#: redox-active unit, porphyrins and azolylpyridines included; 5: with the direction of
#: each unit (redox_directions) and the narrowed classes; an older
#: record is read again when the run starts (ensure_parent_record).
RECORD_VERSION = 5
_CONFIG_KEY = "_occupier_dcount_parent"
_ROMAN = ["0", "I", "II", "III", "IV", "V", "VI", "VII", "VIII"]
#: (run root, charge, note) already logged: once per run, not once per process (a
#: long-lived process such as the dashboard runs several jobs; review K2)
_NOTED: set = set()


def dcount_mode(config: Optional[Dict[str, Any]]) -> bool:
    """Whether the CONTROL asks for d-count candidates (OCCUPIER_candidates=dcount or dcount_all)."""
    return bool(dcount_submode(config))


def dcount_submode(config: Optional[Dict[str, Any]]) -> str:
    """The d-count sub-mode: dcount (redox steps from the preceding winner), dcount_all (full list), or empty."""
    if not config:
        return ""
    from delfin.common.control_validator import DCOUNT_CANDIDATES, resolve_occupier_candidates
    value = resolve_occupier_candidates(config)
    return value if value in DCOUNT_CANDIDATES else ""


# ----------------------------------------------------------------- the parent

def _one_smiles_in_file(path: Path) -> str:
    """The SMILES a geometry input file holds (one token on one line), else ""."""
    try:
        text = path.read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return ""
    lines = [x.strip() for x in text.splitlines() if x.strip() and not x.strip().startswith("#")]
    if len(lines) != 1 or len(lines[0].split()) != 1 or len(lines[0]) < 2:
        return ""
    return lines[0]


def parent_smiles(config: Dict[str, Any], root: Optional[Path] = None) -> Tuple[str, str]:
    """(SMILES, where it came from) of the parent structure, or ("", "")."""
    smiles = str(config.get("SMILES") or "").strip()
    if smiles and not (smiles.startswith("[") and smiles.endswith("]") and "|" in smiles):
        return smiles, "CONTROL SMILES"
    for key in ("input_file_original", "input_file"):
        entry = str(config.get(key) or "").strip()
        if not entry:
            continue
        path = Path(entry)
        if not path.is_absolute() and root is not None:
            path = Path(root) / path
        found = _one_smiles_in_file(path)
        if found:
            return found, "SMILES in the input file"
    return "", ""


def _parent_mol(smiles: str):
    """(mol, sanitised) of the parent SMILES; a mol read only unsanitised is not trusted for the cut.

    A hydride written as an atom of its own ([H-]->[Fe+2]) keeps its charge
    (it is read as [FeH+]): RDKit's default parse drops it, and the cut then
    read the metal one oxidation state too high.
    """
    from rdkit import Chem, RDLogger
    from delfin.common.constructor_inputs import mol_keeping_hydride_charge
    RDLogger.DisableLog("rdApp.*")
    mol = mol_keeping_hydride_charge(smiles)
    if mol is not None:
        return mol, True
    mol = Chem.MolFromSmiles(smiles, sanitize=False)
    if mol is not None:
        try:
            Chem.SanitizeMol(mol, Chem.SanitizeFlags.SANITIZE_ALL ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        except Exception:  # noqa: BLE001 - kept for the metal count only
            pass
    return mol, False


# Every metal of the periodic table (alkali, alkaline earth, d and f block, and
# the p-block metals Al, Ga, In, Sn, Tl, Pb, Bi, Po); the metalloids are left
# out.  A second metal of any kind makes the complex multinuclear for the d
# count: an f-block or main-group partner is no spectator to the spin states.
_METAL_Z = frozenset({3, 4, 11, 12, 13} | set(range(19, 32)) | set(range(37, 51))
                     | set(range(55, 85)) | set(range(87, 119)))


def _is_metal(symbol: str) -> bool:
    from rdkit import Chem
    try:
        return Chem.GetPeriodicTable().GetAtomicNumber(str(symbol)) in _METAL_Z
    except Exception:  # noqa: BLE001 - not an element symbol
        return False


# Alkali and alkaline-earth metals (groups 1 and 2).
_S_BLOCK_Z = frozenset({3, 11, 19, 37, 55, 87, 4, 12, 20, 38, 56, 88})


def _is_counter_ion(atom) -> bool:
    """A lone alkali / alkaline-earth cation with no bond (K+, Na+, Ca2+ as their own SMILES fragment).

    Such a counter-ion is no second spin centre: it does not make the complex
    multinuclear (user decision 29.12.2026).  An s-block metal bound to the
    complex still counts as a metal, and so does a lone one written neutral
    or negative ([K], [Mg], [Na-]): it is no counter-ion of the complex, and
    dropping it would also make the SMILES charge, and with it the redox
    shift against the CONTROL charge, wrong ([K].[K].[K] with ferricyanide).
    """
    return atom.GetAtomicNum() in _S_BLOCK_Z and atom.GetDegree() == 0 and atom.GetFormalCharge() > 0


def _metal_census(symbols: List[str]) -> Tuple[List[str], List[str]]:
    """(d-block metals, other metals) among the element symbols."""
    from delfin.manta._oxidation_state import _OX_GROUP
    d_metals = [s for s in symbols if s in _OX_GROUP]
    others = [s for s in symbols if s not in _OX_GROUP and _is_metal(s)]
    return d_metals, others


# Donor atoms with a neutral (L-type) form: written with implicit hydrogens on
# a plain bond to the metal (N[Cr], O[Fe], P(C)(C)(C)[Ni]) the SMILES reads as
# the anion (amide, hydroxide, P-H phosphide), which is rarely what was meant.
_L_CAPABLE_DONORS = frozenset({"N", "P", "As", "O", "S", "Se"})


def _donor_reading_problem(mol, metal_idx: int, smiles: str = "") -> str:
    """Why the bond cut cannot be trusted for this SMILES, or "".

    Two writings the cut misreads by two electrons without noticing: an
    aromatic donor on a plain bond (pyridine, bpy, phen written lower-case,
    read as an amide; Mn(II)(phen)Cl2 would come out Mn(IV)), and a
    heteroatom donor whose implicit hydrogens turn a neutral ligand into an
    anion (Cr(III)Cl3(NH3)3 written N[Cr] would come out Cr(VI)).  The
    charge-separated ([n+], [NH3+]) and dative (->) writings are read right.
    """
    from rdkit import Chem
    metal = mol.GetAtomWithIdx(int(metal_idx))
    # aromatic as WRITTEN: sanitising can re-perceive a lower-case donor ring
    # as non-aromatic and still leave the amide reading behind
    written = Chem.MolFromSmiles(smiles, sanitize=False) if smiles else None
    if written is not None and written.GetNumAtoms() != mol.GetNumAtoms():
        written = None
    for bond in metal.GetBonds():
        donor = bond.GetOtherAtom(metal)
        if bond.GetBondType() == Chem.BondType.DATIVE:
            continue
        # pyridine-type: a neutral ring N whose lone pair is not part of the
        # ring (six-membered aromatic ring), or one written aromatic that the
        # sanitised molecule no longer is.  A pyrrole-type N (porphyrin,
        # pyrrolide, pyrazolate) stays aromatic with the metal bond and is
        # read right as an anion.
        written_aromatic = written is not None and written.GetAtomWithIdx(donor.GetIdx()).GetIsAromatic()
        ring_info = mol.GetRingInfo()
        in_six = any(len(r) == 6 and donor.GetIdx() in r and int(metal_idx) not in r
                     and all(mol.GetAtomWithIdx(k).GetIsAromatic() for k in r) for r in ring_info.AtomRings())
        aromatic = (written_aromatic and not donor.GetIsAromatic()) or (donor.GetIsAromatic() and in_six)
        if aromatic and donor.GetFormalCharge() == 0 and donor.GetSymbol() in _L_CAPABLE_DONORS:
            return (f"an aromatic donor ({donor.GetSymbol().lower()}) is bound to the metal by a plain bond, "
                    "which reads as an anion; write it charge-separated ([n+]) or dative (->), or set "
                    f"{OXIDATION_STATE_KEY}")
        if (donor.GetSymbol() in _L_CAPABLE_DONORS and donor.GetFormalCharge() == 0
                and donor.GetNumImplicitHs() > 0):
            return (f"a {donor.GetSymbol()} donor with implicit hydrogens is bound to the metal by a plain bond, "
                    "which reads as an anion (amide, hydroxide, phosphide); write it charge-separated "
                    f"([NH3+]) or dative (->), or set {OXIDATION_STATE_KEY}")
        # A carbon donor with implicit hydrogens on a non-dative bond (single,
        # or double as in M=CH2): an NHC or another carbene drawn as an sp3
        # carbon reads as an alkyl anion and moves the oxidation state by one
        # per such donor, unseen.  A real alkyl (CH3-) or alkylidene (CH2=) is
        # read right, but the SMILES cannot tell them apart, so the d count is
        # not trusted (user decision 29.12.2026); the reason names the bond
        # order it saw.  A bracket [CH] is read as drawn (explicit hydrogens).
        if (donor.GetSymbol() == "C" and donor.GetFormalCharge() == 0
                and donor.GetNumImplicitHs() > 0):
            order = str(bond.GetBondType()).lower()
            return (f"a C donor with implicit hydrogens is bound to the metal by a {order} bond; the bond cut "
                    "reads such a carbon as an anion (alkyl, alkylidene), which a carbene (NHC) written that way "
                    "is not, so the oxidation state is not trusted; write the carbene dative (->), "
                    f"charge-separated or as [C], or set {OXIDATION_STATE_KEY}")
    return ""

# Redox-active (non-innocent) ligand units, the one place they are recognised
# (user decisions 29.12.2026).  Atoms mapped :1 are the donors, and every one
# of them must be bound to the metal.  Each UNIT counts once: matches that
# share a donor atom are one unit (terpy, a porphyrin), two units linked in
# one molecule count twice (a bridged bis-phenanthroline); a unit is named by
# the first class below it matches.  Written in any oxidation level: the bond
# orders inside the chelate are left open (~), so the closed-shell drawing
# (catecholate, amidophenolate, diamide, dithiolate, neutral diimine,
# porphyrin dianion) is found as well as the quinone one.  Matched without
# the metal, so ring sizes and donor degrees are those of the ligand.  An O
# or S donor has no other heavy neighbour (O-, OH, =O; S-, SH, =S: never an
# ether or thioether); an exocyclic N donor has at most an aryl besides its
# ring carbon (NH, NH-, =NH, N-aryl: never a tertiary amine, never the
# imine N of a salicylidene); a diimine N is double or aromatic towards its
# own backbone carbon (not salophen) and carries no O (not an oxime such as
# dimethylglyoxime); the dioxolene ring is carbocyclic (not maltolate,
# deferiprone or kojate).
# Kaim and Schwederski, Coord. Chem. Rev. 2010, 254, 1580; Chirik and
# Wieghardt, Science 2010, 327, 794; Chaudhuri et al., J. Am. Chem. Soc.
# 2001, 123, 2213 (iminosemiquinones); Travieso-Puente et al., J. Am. Chem.
# Soc. 2016, 138, 5503 (formazanate); Roemelt et al., Inorg. Chem. 2017, 56,
# 4745 and Tarrago et al., Inorg. Chem. 2021, 60, 4966 (iron porphyrins);
# Ghosh, Chem. Rev. 2017, 117, 3798 (corroles); Lever, J. Porphyrins
# Phthalocyanines 1999, 3, 488 (phthalocyanines).
_O_OR_S = "$([#8,#16;D1])"
_EXO_N = "!R;$([#7;D1]),$([#7;D2](~[R])~[a])"
_DIIMINE_N = "!$([#7]~[#8])"
REDOX_ACTIVE_LIGANDS: Tuple[Tuple[str, str], ...] = (
    # corrole: two pyrrole N joined by the direct Ca-Ca bond; both Ca also lie
    # in the macrocycle ring (in more than one ring), which a 2,2'-biazole has not
    ("corrole", "[#7;r5:1]~[#6;r5;!R1]~[#6;r5;!R1]~[#7;r5:1]"),
    # porphyrin: two pyrrole N joined through a meso carbon of the macrocycle
    # (N-Ca-Cmeso-Ca-N; the meso C lies in the macrocycle ring, not in a 5-ring,
    # which the open-chain meso carbon of a dipyrrin does not)
    ("porphyrin", "[#7;r5:1]~[#6;r5]~[#6X3;R;!r5]~[#6;r5]~[#7;r5:1]"),
    # phthalocyanine / tetraazaporphyrin: the same through a meso aza N
    ("phthalocyanine", "[#7;r5:1]~[#6;r5]~[#7X2;R;!r5]~[#6;r5]~[#7;r5:1]"),
    # Ar-N=N-C(R)=N-N-Ar, bound by the two terminal N (formazanate / verdazyl level)
    ("formazanate", "[#7:1]~[#7]~[#6X3]~[#7]~[#7:1]"),
    # o-dioxolene on a carbocyclic six-membered ring: catecholate, semiquinone, o-quinone
    ("dioxolene", f"[#8;{_O_OR_S}:1]~[#6X3;r6;$([#6]1~[#6]~[#6]~[#6]~[#6]~[#6]1)]"
                  f"~[#6X3;r6;$([#6]1~[#6]~[#6]~[#6]~[#6]~[#6]1)]~[#8;{_O_OR_S}:1]"),
    # o-aminophenolate / iminosemiquinone / iminoquinone
    ("iminosemiquinone", f"[#8;{_O_OR_S}:1]~[#6X3;r6]~[#6X3;r6]~[#7;{_EXO_N}:1]"),
    # o-phenylenediamide / diiminosemiquinone / diiminoquinone (exocyclic N)
    ("phenylenediamide", f"[#7;{_EXO_N}:1]~[#6X3;r6]~[#6X3;r6]~[#7;{_EXO_N}:1]"),
    # dithiolene and benzene-1,2-dithiolate (ene-1,2-dithiolate, thioketone level)
    ("dithiolene", f"[#16;{_O_OR_S}:1]~[#6X3]~[#6X3]~[#16;{_O_OR_S}:1]"),
    # alpha-diimine N=C-C=N, each N double or aromatic towards its backbone carbon:
    # diazabutadiene, pyridyl-imine, bpy, phen, terpy, 2,2'-bipyrimidine, C-linked
    # pyridyl-triazole and pyridyl-azole, N-heteroaryl-aryl chelates in general
    ("diimine", f"[#7;{_DIIMINE_N}:1]=,:[#6X3]~[#6X3]=,:[#7;{_DIIMINE_N}:1]"),
    # N-linked azolyl-pyridine: a heteroaromatic N, its ring carbon, the N1 of an
    # azole and the azole's N2 (pyrazol-1-yl-, 1,2,4-triazol-1-yl-pyridine)
    ("azolylpyridine", "[#7;a:1]~[#6;a]~[#7X3;a]~[#7;a:1]"),
)

# Which way a unit's hidden ligand radicals go (user decision 29.12.2026, C5):
# an acceptor only takes electrons (radical anions), a donor only gives them
# (radical cations), "both" does either.  The alpha-diimines and N-heteroaryl
# diimines are pi acceptors, bpy -> bpy*- (Scarborough et al., Inorg. Chem.
# 2011, 50, 12446; Chirik and Wieghardt 2010).  Porphyrins and phthalocyanines
# go both ways: ring reductions (Roemelt et al. 2017; Lever 1999) and the
# porphyrin pi radical cation of P450 compound I, Fe(IV)=O(por*+) (Rittle and
# Green, Science 2010, 330, 933), and Pc ring oxidations (Lever 1999).
# Corroles are non-innocent as the oxidised corrole*2- on a
# M(III) centre (Ghosh, Chem. Rev. 2017, 117, 3798): donors.  Formazanate
# (Gilroy and Otten, Chem. Soc. Rev. 2020, 49, 85) and dithiolene (Eisenberg
# and Gray, Inorg. Chem. 2011, 50, 9741) go both ways.  The dioxolene,
# iminosemiquinone and phenylenediamide series (cat2- / SQ*- / Q; Pierpont,
# Coord. Chem. Rev. 2001, 219-221, 415; Chaudhuri et al. 2001) go from the
# level they are DRAWN at towards the semiquinone: a catecholate,
# amidophenolate or diamide gives an electron (radical cation), a quinone,
# iminoquinone or diiminoquinone takes one (radical anion), so Fe(I)(IBQ)2Cl
# still reaches Fe(III)(ISQ)2Cl.  "level": read from the donor-carbon bonds.
# A diimine is never a radical cation, so a bis-diimine complex gets no
# anion-plus-cation pair on the same d^n (one archived BrokenSym 5,2 winner
# of a bridged bis-diimine Fe(III) is given up for that, user decision 29.12.2026).
REDOX_DIRECTION: Dict[str, str] = {
    "diimine": "anion", "azolylpyridine": "anion", "porphyrin": "both", "phthalocyanine": "both",
    "corrole": "cation", "formazanate": "both", "dithiolene": "both",
    "dioxolene": "level", "iminosemiquinone": "level", "phenylenediamide": "level",
}


@functools.lru_cache(maxsize=1)
def _redox_patterns() -> Tuple[Tuple[str, Any, Tuple[int, ...]], ...]:
    from rdkit import Chem
    patterns = []
    for name, smarts in REDOX_ACTIVE_LIGANDS:
        query = Chem.MolFromSmarts(smarts)
        donors = tuple(a.GetIdx() for a in query.GetAtoms() if a.GetAtomMapNum() == 1)
        patterns.append((name, query, donors))
    return tuple(patterns)


def _drawn_level_direction(ligands, query, match, donors) -> str:
    """'cation' (all donor-carbon bonds single: reduced end), 'anion' (all double: quinone end), else 'both'."""
    from rdkit import Chem
    orders = []
    for d in donors:
        for bond in query.GetAtomWithIdx(d).GetBonds():
            other = bond.GetOtherAtomIdx(d)
            real = ligands.GetBondBetweenAtoms(match[d], match[other])
            orders.append(real is not None and real.GetBondType() == Chem.BondType.DOUBLE)
    if all(orders):
        return "anion"
    return "cation" if not any(orders) else "both"


def redox_active_units(mol, metal_idx: int) -> List[Tuple[str, str]]:
    """(class, direction) of every redox-active ligand unit on the metal, one entry per unit.

    A unit is a set of donor atoms bound to the metal that one of
    :data:`REDOX_ACTIVE_LIGANDS` matches; matches sharing a donor atom are one
    unit (terpy, the four N of a porphyrin), so a molecule with two separate
    chelating units (a bridged bis-phenanthroline) gives two entries (user
    decision 29.12.2026: count per redox-active unit).  An unbound or
    monodentate fragment does not count.  The direction is
    :data:`REDOX_DIRECTION` of the unit's class, read from the drawn level
    where it says "level".
    """
    from rdkit import Chem
    metal_idx = int(metal_idx)
    # matched without the metal: its chelate rings would hide the six-membered
    # ring of a catecholate (r6) behind the five-membered M-O-C-C-O ring
    bound = {n.GetIdx() - (1 if n.GetIdx() > metal_idx else 0)
             for n in mol.GetAtomWithIdx(metal_idx).GetNeighbors()}
    rw = Chem.RWMol(mol)
    rw.RemoveAtom(metal_idx)
    ligands = rw.GetMol()
    ligands.UpdatePropertyCache(strict=False)
    Chem.GetSymmSSSR(ligands)
    parent: Dict[int, int] = {}

    def _root(a: int) -> int:
        while parent.setdefault(a, a) != a:
            parent[a] = parent[parent[a]]
            a = parent[a]
        return a

    named: List[Tuple[int, str, Tuple[int, ...], str]] = []
    for rank, (name, query, donors) in enumerate(_redox_patterns()):
        for match in ligands.GetSubstructMatches(query, uniquify=True, useChirality=False):
            atoms = tuple(match[i] for i in donors)
            if not all(a in bound for a in atoms):
                continue
            for a in atoms[1:]:
                parent[_root(a)] = _root(atoms[0])
            direction = REDOX_DIRECTION[name]
            if direction == "level":
                direction = _drawn_level_direction(ligands, query, match, donors)
            named.append((rank, name, atoms, direction))
    # root -> [best rank, its name, lowest donor index, directions of the best class]
    units: Dict[int, List[Any]] = {}
    for rank, name, atoms, direction in named:
        root = _root(atoms[0])
        unit = units.setdefault(root, [rank, name, min(atoms), set()])
        if rank < unit[0]:
            unit[0], unit[1], unit[3] = rank, name, set()
        unit[2] = min(unit[2], min(atoms))
        if rank == unit[0]:
            unit[3].add(direction)
    out = []
    for _rank, name, _first, directions in sorted(units.values(), key=lambda u: u[2]):
        out.append((name, directions.pop() if len(directions) == 1 else "both"))
    return out


def redox_active_ligands(mol, metal_idx: int) -> List[str]:
    """The class of every redox-active ligand unit on the metal, one entry per unit (:func:`redox_active_units`)."""
    return [name for name, _direction in redox_active_units(mol, metal_idx)]


def redox_ligand_summary(names: List[str]) -> str:
    """'iminosemiquinone x2, diimine' -- the classes with their counts, for the log."""
    counts: Dict[str, int] = {}
    for name in names:
        counts[name] = counts.get(name, 0) + 1
    return ", ".join(f"{n} x{c}" if c > 1 else n for n, c in counts.items())


# The lowest oxidation state read from a SMILES that needs a hard pi-donor on
# the metal (user decision 29.12.2026, Fable finding 2).  High-valent late 3d
# metals are stabilised by oxo, imido, nitrido or fluoride ligands (Riedel and
# Kaupp, Coord. Chem. Rev. 2009, 253, 606, doi:10.1016/j.ccr.2008.07.014;
# Winkler and Gray, Struct. Bond. 2011, 17, doi:10.1007/430_2011_55); without
# one, a reading such as Mn(V) d2 is more likely a closed-shell drawing of
# radical ligands, which the electron parity cannot catch (it moves the d
# count by two).  A stated metal_oxidation_state is not gated.  The 4d/5d thresholds are
# set conservatively one step higher than the late-3d pattern, where Ru(IV),
# Os(IV/V), Ir(IV), Pt(IV) and Pd(IV) complexes without such a donor are
# common; Ti, V, Nb, Ta, Mo, W, Tc and Re are not gated (d0/d1 halides,
# alkyls and hydrides).  The gate decides before the plausibility window
# (PLAUSIBLE_OXIDATION_STATES): with a hard donor a state above the window is
# accepted (review C1, 29.12.2026), without one it falls back with this reason.
HIGH_OXIDATION_STATE_NEEDS_HARD_DONOR: Dict[str, int] = {
    "Cr": 5, "Mn": 5, "Fe": 4, "Co": 4, "Ni": 4, "Cu": 4,
    "Ru": 6, "Os": 6, "Rh": 5, "Ir": 5, "Pd": 5, "Pt": 5, "Ag": 4, "Au": 4,
}

# The highest oxidation state each gated metal is known to reach in isolated
# compounds (Riedel and Kaupp 2009, above): the hard-donor gate opens the
# plausibility window up to here and no further, so a radical-oxygen drawing
# read as Fe(VII) stays implausible while ferrate(VI), [NiF6]2-, [PtF6]- and
# [AuF6]- are read.  Never above the group number; gas-phase-only species
# (IrO4+, FeO4) are left out.
HIGHEST_OXIDATION_STATE: Dict[str, int] = {
    "Cr": 6, "Mn": 7, "Fe": 6, "Co": 5, "Ni": 4, "Cu": 4,
    "Ru": 8, "Os": 8, "Rh": 6, "Ir": 6, "Pd": 4, "Pt": 6, "Ag": 3, "Au": 5,
}


def _hard_pi_donor(metal, bond) -> bool:
    """Oxo (terminal O, no H), nitrido (terminal N, no H), imido (N double/triple to the metal), fluoride."""
    from rdkit import Chem
    donor = bond.GetOtherAtom(metal)
    symbol = donor.GetSymbol()
    terminal = donor.GetDegree() == 1 and donor.GetTotalNumHs() == 0
    if symbol == "F":
        return True
    if symbol == "O":
        return terminal
    if symbol == "N":
        return terminal or (bond.GetBondType() in (Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
                            and donor.GetDegree() <= 2)
    return False


def high_oxidation_state_supported(mol, metal_idx: int, oxidation_state: int) -> bool:
    """False when the oxidation state read is high (HIGH_OXIDATION_STATE_NEEDS_HARD_DONOR) with no hard pi-donor."""
    metal = mol.GetAtomWithIdx(int(metal_idx))
    threshold = HIGH_OXIDATION_STATE_NEEDS_HARD_DONOR.get(metal.GetSymbol())
    if threshold is None or int(oxidation_state) < threshold:
        return True
    return any(_hard_pi_donor(metal, bond) for bond in metal.GetBonds())


_XYZ_ATOM = re.compile(r"^\s*([A-Z][a-z]?)\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?"
                       r"\s+[-+]?\d*\.?\d+(?:[eE][-+]?\d+)?\s*$")


def start_geometry_elements(config: Dict[str, Any], root: Optional[Path] = None) -> List[str]:
    """The element symbols of the start geometry (xyz lines of the input file), or []."""
    names = [str(config.get(k) or "").strip() for k in ("input_file", "input_file_original")]
    for entry in [n for n in names if n] + ["start.txt", "input.txt"]:
        path = Path(entry)
        if not path.is_absolute() and root is not None:
            path = Path(root) / path
        try:
            text = path.read_text(encoding="utf-8", errors="ignore")
        except OSError:
            continue
        elements = [m.group(1) for m in map(_XYZ_ATOM.match, text.splitlines()) if m]
        if elements:
            return elements
    return []


def parent_from_smiles(smiles: str, charge: Optional[int], oxidation_state: Any = None,
                       smiles_source: str = "SMILES",
                       xyz_elements: Optional[List[str]] = None) -> Dict[str, Any]:
    """The parent metal, its oxidation state and d count, or a status saying why not.

    ``oxidation_state`` (metal_oxidation_state) replaces the bond cut
    and is not filtered by the plausibility window.  Without a SMILES the
    start geometry's elements (``xyz_elements``) give the metal, and only
    with a stated oxidation state: the d count is never read from coordinates.
    """
    from delfin.manta._oxidation_state import _OX_GROUP, _ox_cut_full

    def _no(status: str, reason: str, **extra) -> Dict[str, Any]:
        return {"status": status, "reason": reason, **extra}

    try:
        stated = parse_oxidation_state(oxidation_state)
    except ValueError as exc:
        return _no("override_invalid", f"{OXIDATION_STATE_KEY}={oxidation_state!r} is not {exc}")
    if not smiles:
        if stated is None:
            return _no("no_smiles", "no SMILES (CONTROL SMILES= or a SMILES in the input file) and no "
                                    f"{OXIDATION_STATE_KEY}; the d count is not read from coordinates")
        metals, other_metals = _metal_census(list(xyz_elements or []))
        if not xyz_elements:
            return _no("no_structure", "no SMILES and no start geometry to take the metal from")
        if not metals:
            return _no("no_d_metal", "no d-block metal in the start geometry")
        if len(metals) + len(other_metals) > 1:
            return _no("multinuclear", f"{len(metals) + len(other_metals)} metals in the start geometry "
                                       f"({', '.join(metals + other_metals)}): multinuclear or f-block "
                                       "complexes keep the fixed sequence", metal=metals[0],
                       n_metals=len(metals) + len(other_metals))
        metal = metals[0]
        d = _OX_GROUP[metal] - stated
        if not 0 <= d <= 10:
            return _no("override_invalid", f"{metal}({_ROMAN[stated]}) gives d{d}", metal=metal, n_metals=1)
        return {"status": "ok", "reason": "", "metal": metal, "n_metals": 1, "os": stated, "d": d,
                "source": f"{OXIDATION_STATE_KEY} (metal from the start geometry)"}
    try:
        mol, sanitised = _parent_mol(smiles)
    except Exception:  # noqa: BLE001
        mol, sanitised = None, False
    if mol is None:
        return _no("smiles_unreadable", "the SMILES could not be read")
    metals_idx = [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in _OX_GROUP]
    _d, other_metals = _metal_census([a.GetSymbol() for a in mol.GetAtoms() if not _is_counter_ion(a)])
    if not metals_idx:
        return _no("no_d_metal", "no d-block metal in the SMILES")
    metal = mol.GetAtomWithIdx(metals_idx[0]).GetSymbol()
    if len(metals_idx) + len(other_metals) > 1:
        names = [mol.GetAtomWithIdx(i).GetSymbol() for i in metals_idx] + other_metals
        return _no("multinuclear", f"{len(names)} metals ({', '.join(names)}): multinuclear or f-block "
                                   "complexes keep the fixed sequence", metal=metal, n_metals=len(names))
    group = _OX_GROUP[metal]
    try:
        units = redox_active_units(mol, metals_idx[0]) if sanitised else None
    except Exception:  # noqa: BLE001 - unknown, as without a SMILES
        units = None
    ligands: Optional[List[str]] = None if units is None else [name for name, _d in units]
    directions: Optional[List[str]] = None if units is None else [d for _n, d in units]
    if stated is not None:
        d = group - stated
        if not 0 <= d <= 10:
            return _no("override_invalid", f"{metal}({_ROMAN[stated]}) gives d{d}", metal=metal, n_metals=1)
        return {"status": "ok", "reason": "", "metal": metal, "n_metals": 1, "os": stated, "d": d,
                "source": OXIDATION_STATE_KEY, "redox_ligands": ligands,
                "redox_directions": directions}
    if not sanitised:
        return _no("smiles_unsanitisable", "RDKit could not sanitise the SMILES, so its bond cut is not "
                                             f"trusted; set {OXIDATION_STATE_KEY}", metal=metal, n_metals=1)
    problem = _donor_reading_problem(mol, metals_idx[0], smiles)
    if problem:
        return _no("donor_unreadable", problem, metal=metal, n_metals=1)
    try:
        cut = _ox_cut_full(mol, metals_idx[0])
    except Exception:  # noqa: BLE001
        cut = None
    if cut is None:
        return _no("cut_none", f"the oxidation state of {metal} cannot be read from the SMILES "
                               "(hapto, nitrosyl or an unreadable valence)", metal=metal, n_metals=1)
    total = int(sum(a.GetFormalCharge() for a in mol.GetAtoms()))
    # A CONTROL charge other than the SMILES charge is a redox step of the SMILES
    # species whose locus is unknown: the d count stays the SMILES reading and the
    # difference is added to every stage's delta, so metal- and ligand-centred
    # candidates are both offered (user decision 29.12.2026), never all on the metal.
    os_ = int(cut[0])
    shift = (int(charge) - total) if charge is not None else 0
    d = group - os_
    if not 0 <= os_ <= 8 or not 0 <= d <= 10:
        return _no("os_out_of_range", f"{metal} at oxidation state {os_:+d} is impossible",
                   metal=metal, n_metals=1)
    # The hard-donor gate comes first (user decision 29.12.2026, review C1): a
    # high state of a gated metal needs an oxo/imido/nitrido/fluoride donor,
    # and with one it is accepted above the plausibility window too ([NiF6]2-,
    # [PtF6]-, [AuF6]-, Fe(V) nitrido, ferrate(VI)), up to the highest state the
    # metal is known to reach (HIGHEST_OXIDATION_STATE), never above the group
    # number.
    gated = os_ >= HIGH_OXIDATION_STATE_NEEDS_HARD_DONOR.get(metal, 99)
    if gated and not high_oxidation_state_supported(mol, metals_idx[0], os_):
        return _no("high_os_without_hard_donor",
                   f"oxidation state {_ROMAN[os_]} of {metal} read from the SMILES without an "
                   "oxo/imido/nitrido/fluoride donor; likely a closed-shell drawing of radical ligands; "
                   f"fixed sequence used (set {OXIDATION_STATE_KEY} if it is meant)",
                   metal=metal, n_metals=1, os=os_, d=d, charge_shift=shift, redox_ligands=ligands,
                   redox_directions=directions)
    window_ok = plausible_oxidation_state(metal, os_) or (gated and os_ <= HIGHEST_OXIDATION_STATE.get(metal, -1))
    if not window_ok:
        return _no("implausible", f"{metal}({_ROMAN[os_]}) d{d} read from the {smiles_source} lies outside "
                                  f"the plausible window; set {OXIDATION_STATE_KEY} if it is meant",
                   metal=metal, n_metals=1, os=os_, d=d)
    return {"status": "ok", "reason": "", "metal": metal, "n_metals": 1, "os": os_, "d": d,
            "source": smiles_source, "charge_shift": shift, "redox_ligands": ligands,
            "redox_directions": directions}


def _control_charge(config: Dict[str, Any]) -> Optional[int]:
    try:
        return int(str(config.get("charge", 0)).strip() or 0)
    except ValueError:
        return None


def _control_smiles(config: Dict[str, Any]) -> str:
    smiles = str(config.get("SMILES") or "").strip()
    return "" if (smiles.startswith("[") and smiles.endswith("]") and "|" in smiles) else smiles


def record_parent(config: Dict[str, Any], root: Path) -> Optional[Dict[str, Any]]:
    """Read the parent d count of this run and record it in the run folder (dcount mode only).

    The record holds what it was read from -- the SMILES, the CONTROL charge,
    the stated oxidation state -- and the run folder it belongs to; a stage
    uses it only while its own CONTROL says the same (:func:`load_parent`).
    When it cannot be written, this caller keeps the fixed sequence with that
    reason; a record another writer put there is left alone.
    """
    if not dcount_mode(config):
        return None
    root = Path(root)
    smiles, where = parent_smiles(config, root)
    charge = _control_charge(config)
    override = str(config.get(OXIDATION_STATE_KEY) or "").strip()
    try:
        elements = [] if smiles else start_geometry_elements(config, root)
        info = parent_from_smiles(smiles, charge, override, where or "SMILES", elements)
    except Exception as exc:  # noqa: BLE001 - RDKit missing or broken: the fixed sequence
        info = {"status": "error", "reason": f"the d count could not be read ({exc})"}
    record = {**info, "record_version": RECORD_VERSION, "root": str(root.resolve()), "smiles": smiles,
              "smiles_source": where, "charge": charge, "override": override}
    target = root / RECORD_NAME
    # A name of its own per writer (stages set up in parallel record at once);
    # on failure only this caller keeps the fixed sequence -- the record
    # another writer put there is never removed.
    tmp = target.with_name(f"{target.name}.{os.getpid()}.{threading.get_ident()}.{uuid.uuid4().hex}.tmp")
    try:
        tmp.write_text(json.dumps(record, sort_keys=True, indent=1) + "\n", encoding="utf-8")
        os.replace(tmp, target)
    except OSError as exc:
        record = {**record, "status": "record_failed",
                  "reason": f"the parent record could not be written in the run folder ({exc})"}
        try:
            tmp.unlink()
        except OSError:
            pass
    config[_CONFIG_KEY] = record
    if record.get("status") == "ok":
        stated = str(record.get("source", "")).startswith(OXIDATION_STATE_KEY)
        logger.log(logging.INFO if stated else logging.WARNING,
                   "OCCUPIER_candidates=dcount: the metal is %s(%s) d%s, %s the %s%s", record["metal"],
                   _ROMAN[record["os"]], record["d"], "as stated in" if stated else "read from",
                   record["source"], ("" if stated else f"; if that is wrong, set {OXIDATION_STATE_KEY}")
                   + (f"; the CONTROL charge differs from the SMILES charge by {charge_shift(record):+d}, "
                      "taken as redox steps of the SMILES species (metal- and ligand-centred)"
                      if charge_shift(record) else ""))
    else:
        logger.warning("OCCUPIER sequence source dcount: fixed sequence for every stage: %s", record.get("reason"))
    return record


def ensure_parent_record(config: Dict[str, Any], root: Path) -> None:
    """Record the parent unless the run folder holds a record that still matches its CONTROL."""
    if not dcount_mode(config):
        return
    found, _why = _record_at(Path(root), config, None)
    if found is None:
        record_parent(config, root)
    else:
        config[_CONFIG_KEY] = found


def _record_mismatch(record: Dict[str, Any], config: Dict[str, Any], delta: Optional[int]) -> str:
    """Why the record does not belong to this CONTROL, or "" when it does."""
    smiles = _control_smiles(config)
    if record.get("smiles_source") == "CONTROL SMILES":
        if smiles != record.get("smiles", ""):
            return "the CONTROL SMILES is not the one the parent d count was read from"
    elif smiles and smiles != record.get("smiles", ""):
        return "the CONTROL SMILES is not the one the parent d count was read from"
    if str(config.get(OXIDATION_STATE_KEY) or "").strip() != str(record.get("override") or ""):
        return f"{OXIDATION_STATE_KEY} changed since the parent d count was read"
    rec_charge = record.get("charge")
    if "charge" in config and rec_charge is not None:
        charge = _control_charge(config)
        allowed = {int(rec_charge)} | ({int(rec_charge) + int(delta)} if delta is not None else set())
        if charge not in allowed:
            return "the CONTROL charge does not fit the charge the parent d count was read with"
    return ""


def _record_at(place: Path, config: Dict[str, Any], delta: Optional[int]) -> Tuple[Optional[Dict[str, Any]], str]:
    """The record in ``place`` if it is that run folder's and fits the CONTROL, else (None, why)."""
    path = place / RECORD_NAME
    if not path.is_file():
        return None, ""
    try:
        record = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None, "the parent record could not be read"
    try:
        own = record.get("root") == str(place.resolve())
    except OSError:
        own = False
    if not own:
        return None, "the parent record belongs to another run folder"
    if int(record.get("record_version") or 0) < RECORD_VERSION:
        return None, "the parent record is older than this DELFIN (older redox-active ligand count)"
    why = _record_mismatch(record, config, delta)
    return (None, why) if why else (record, "")


def attach_parent_record(config: Dict[str, Any], folder: Path) -> None:
    """Give a stage's config the record of its run folder (the folder itself or the one above)."""
    if not dcount_mode(config) or isinstance(config.get(_CONFIG_KEY), dict):
        return
    for place in (Path(folder), Path(folder).parent):
        path = place / RECORD_NAME
        if not path.is_file():
            continue
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return
        if record.get("root") == str(place.resolve()):
            config[_CONFIG_KEY] = record
        return


def load_parent(config: Dict[str, Any], delta: Optional[int] = None) -> Tuple[Optional[Dict[str, Any]], str]:
    """(record, "") for this run, or (None, why not).

    From the run's config first, else from the record of the run folder
    (DELFIN_OCC_ROOT, this folder, the one above).  A record is used only in
    the folder it was written for and only while the CONTROL still has its
    SMILES, oxidation state and charge (the stage's charge is the parent's
    plus ``delta``).
    """
    info = config.get(_CONFIG_KEY)
    if isinstance(info, dict):
        why = _record_mismatch(info, config, delta)
        return (None, why) if why else (info, "")
    places: List[Path] = [Path.cwd(), Path.cwd().parent]
    from delfin.occupier_auto import advertised_run_root
    root = advertised_run_root()
    if root:
        places.insert(0, Path(root))
    first_why = ""
    for place in places:
        found, why = _record_at(place, config, delta)
        if found is not None:
            return found, ""
        first_why = first_why or why
    return None, first_why or "the parent d count was not recorded (OCCUPIER started outside the pipeline)"


# ---------------------------------------------------------------- the sequence

def dcount_resolution(config: Dict[str, Any], delta: int,
                      parity_hint: Optional[str] = None) -> Tuple[Optional[List[Dict[str, Any]]], str]:
    """(d-count sequence, note) for the stage ``delta`` electrons from the parent, or (None, reason)."""
    info, why = load_parent(config, delta)
    if info is None:
        return None, why
    if info.get("status") != "ok":
        return None, str(info.get("reason") or info.get("status"))
    electrons_even = None
    if parity_hint:
        electrons_even = str(parity_hint).lower().startswith("even")
    shift = charge_shift(info)
    n_parent, initial = initial_ligand_radicals(config, info)
    # The hidden radicals follow the units' directions (review C5,
    # REDOX_DIRECTION); OCCUPIER_initial_bs=yes lifts the limit at the parent.
    units = info.get("redox_ligands")
    directions = info.get("redox_directions")
    if directions is not None and (units is None or len(directions) != len(units)):
        directions = None
    from delfin.common.control_validator import _as_occupier_initial_bs
    if int(delta) + shift == 0 and _as_occupier_initial_bs(config.get(INITIAL_BS_KEY)) == "yes":
        directions = None
    result = dcount_candidates(d_parent=int(info["d"]), delta=int(delta) + shift, metal=str(info["metal"]),
                               n_metals=int(info.get("n_metals", 1)), electrons_even=electrons_even,
                               ligand_radical_pairs=True, ligand_radical_triples=True,
                               parent_ligand_radical=n_parent > 0, parent_ligand_radicals=n_parent,
                               redox_ligand_radicals=redox_ligand_radicals(info),
                               ligand_unit_directions=directions)
    if result.sequence is None:
        return None, result.reason
    initial_note = initial if int(delta) + shift == 0 else ""
    read = "" if str(info.get("source", "")).startswith(OXIDATION_STATE_KEY) else \
        f" (read, not stated: set {OXIDATION_STATE_KEY} if it is wrong)"
    shifted = "" if not shift else (
        f"; the CONTROL charge differs from the SMILES charge by {shift:+d}, taken as {abs(shift)} more "
        f"redox step(s) of the SMILES species")
    sequence = result.sequence
    submode = dcount_submode(config) or "dcount"
    if int(delta) == 0:
        how = "the full list at the start"
    elif submode == "dcount_all":
        how = "the full list"
    else:
        sequence, how = _near_the_preceding_winner(config, int(delta), result)
    note = (f"d count: {'SMILES species' if shift else 'parent'} {info['metal']}({_ROMAN[int(info['os'])]}) "
            f"d{info['d']} from the {info['source']}{read}{shifted}; charge {int(delta):+d}; "
            f"{len(sequence)} candidates, metal- and ligand-centred"
            + (f"; {initial_note}" if initial_note else "")
            + f"; OCCUPIER_candidates={submode}: {how}")
    return sequence, note


#: Origins of the ligand radicals a closed-shell drawing hides (review C2): kept
#: by OCCUPIER_candidates=dcount whatever the preceding winner was.
_HIDDEN_ORIGINS = ("redox-ligand-", "parent-ligand-")
#: Origin of a metal spin coupled antiferromagnetically to the one ligand radical
#: the step itself makes (BrokenSym 2S_M,1): kept by dcount at every reduction,
#: and at an oxidation after an open-shell winner (user decision 30.12.2026).
_RADICAL_BS_ORIGIN = "ligand-radical-bs:"


def _open_shell(configuration: Dict[str, Any]) -> bool:
    """Whether a recorded configuration has unpaired electrons (m > 1, or broken symmetry)."""
    try:
        return int(configuration.get("m") or 1) > 1 or bool(str(configuration.get("BS") or "").strip())
    except (TypeError, ValueError):
        return False


def keep_near_the_winner(full: List[Dict[str, Any]], origins, near: List[Dict[str, Any]], *,
                         radical_bs: bool = True) -> Tuple[List[Dict[str, Any]], List[Dict[str, Any]]]:
    """(kept, left out) of the d-count list at a dcount redox step (user decision 30.12.2026).

    Kept: every pure m of the list (a spin change of five in m, Fe(II) low spin
    m 1 to Fe(III) high spin m 6, lies outside any window); every broken
    symmetry the winner rules in ``near`` name, matched on its NA,NB label (the
    rules carry some labels at another m, review I1); the ligand radicals a
    closed-shell drawing hides; and with ``radical_bs`` every metal spin
    coupled antiferromagnetically to the one ligand radical the step makes
    (Fe(III)-phenoxyl BS 5,1, Cu(II)-phenoxyl BS 1,1, Co(II) low spin with a
    radical anion BS 3,1).  Every other broken symmetry (two or three ligand
    radicals) only where the rules name it.  The order of ``full`` is kept and
    "from" is pointed again (:func:`_repoint_sources`).
    """
    labels = {str(e.get("BS") or "") for e in near if e.get("BS")}
    kept: List[Dict[str, Any]] = []
    left: List[Dict[str, Any]] = []
    for entry, origin in zip(full, origins):
        bs = str(entry.get("BS") or "")
        if (not bs or bs in labels
                or any(str(o).startswith(_HIDDEN_ORIGINS) for o in origin)
                or (radical_bs and any(str(o).startswith(_RADICAL_BS_ORIGIN) for o in origin))):
            kept.append(dict(entry))
        else:
            left.append(dict(entry))
    _repoint_sources(kept)
    return kept, left


def _dcount_candidate_label(entry: Dict[str, Any]) -> str:
    return f"BS {entry['BS']}" if entry.get("BS") else f"m {entry['m']}"


def _near_the_preceding_winner(config: Dict[str, Any], delta: int, result) -> Tuple[List[Dict[str, Any]], str]:
    """OCCUPIER_candidates=dcount at a redox step: (kept candidates, how they were chosen).

    :func:`keep_near_the_winner` with the broken-symmetry states the auto rules
    give for the preceding step's winner (occupier_auto.winner_rule_neighbourhood:
    its broken-symmetry rules, every thermally populated configuration, the
    CONTROL's OWN_TREE_PURE_WINDOW and OWN_BS_IN_OXIDATION, which shape only
    this part; the rules' top m is the d-count list's own, review N6).  At an
    oxidation the one-ligand-radical broken symmetry comes only after an
    open-shell winner (m > 1 or broken symmetry, in any populated
    configuration): a closed-shell metal with one ligand radical is a plain
    doublet (user decision 30.12.2026).  The full list where no winner of the
    preceding step is recorded (first step, failed step, recalc without a
    record), where the winner rules have no baseline ladder, or where the
    state cannot be read; the note says which.
    """
    from delfin.occupier_auto import populated_parents, winner_rule_neighbourhood
    from delfin.occupier_sequences import _get_custom_baseline_sequences
    full = result.sequence
    parity = "even" if int(full[0]["m"]) % 2 == 1 else "odd"
    top = max(int(e["m"]) for e in full if not e.get("BS"))
    try:
        baseline = _get_custom_baseline_sequences(config)
        if not baseline:
            return full, "no baseline ladder for the winner rules, so the full list"
        found = winner_rule_neighbourhood(delta, baseline, parity, config=config, max_m=top)
    except Exception as exc:  # noqa: BLE001 - a damaged state: the full list, said so
        logger.warning("dcount: the preceding winner could not be read: %s", exc)
        return full, f"the preceding winner could not be read ({type(exc).__name__}), so the full list"
    if found is None:
        return full, "no winner of the preceding step recorded, so the full list"
    near, winner = found
    radical_bs = int(delta) < 0 or any(_open_shell(p) for p in populated_parents(winner))
    kept, left = keep_near_the_winner(full, result.origins, near, radical_bs=radical_bs)
    if not kept:
        return full, "nothing near the preceding winner, so the full list"
    bs = f" BrokenSym {winner['BS']}" if winner.get("BS") else ""
    out = ", ".join(_dcount_candidate_label(e) for e in left) if left else "nothing"
    return kept, (f"near the preceding winner (m {winner['m']}{bs}), {len(kept)} of {len(full)} "
                  f"d-count candidates; left out (dcount_all would add): {out}")


def _repoint_sources(sequence: List[Dict[str, Any]]) -> None:
    """Point every "from" at an earlier candidate still in ``sequence`` (as dcount_candidates does), else 0.

    A pure m starts from the kept pure m - 2, else from the kept pure state
    before it.  A broken symmetry NA,NB starts from its high-spin partner
    m = NA + NB + 1; where that is not kept, from the kept pure state nearest
    to it (the higher on a tie), else 0 (review N9).  In dcount every pure m is
    kept, so the partner always is.  The pure states precede the broken
    symmetry in the list, so "from" never points at itself or a later entry.
    """
    plain = {int(e["m"]): int(e["index"]) for e in sequence if not e.get("BS")}
    previous = 0
    for entry in sequence:
        if entry.get("BS"):
            na, nb = (int(x) for x in str(entry["BS"]).split(","))
            target = na + nb + 1
            if target in plain:
                entry["from"] = plain[target]
            elif plain:
                entry["from"] = plain[min(plain, key=lambda m: (abs(m - target), -m))]
            else:
                entry["from"] = 0
        else:
            m = int(entry["m"])
            entry["from"] = plain.get(m - 2, previous)
            previous = int(entry["index"])


INITIAL_BS_KEY = "OCCUPIER_initial_bs"
_WHAT = {0: "metal spins only", 1: "metal spins + one ligand radical",
         2: "metal spins + ligand radicals and ligand-radical pairs",
         3: "metal spins + ligand radicals, pairs and triples"}


def initial_ligand_radicals(config: Dict[str, Any], info: Dict[str, Any]) -> Tuple[int, str]:
    """(most ligand radicals the parent is offered, one line saying why) at delta 0.

    OCCUPIER_initial_bs (expert key, user decision 29.12.2026): ``no`` gives
    the metal spins only, ``yes`` one, two and three ligand radicals for every
    complex.  ``auto`` (default) spends candidates only where the chemistry
    asks for them: one ligand radical per redox-active ligand unit on the metal
    (:data:`REDOX_ACTIVE_LIGANDS`), three at most; a complex without one gets
    its metal spins only.  Ligands not read (no sanitisable SMILES, start
    geometry with a stated oxidation state): one ligand radical (decision 1).
    The ligand-to-ligand states (a radical anion and a radical cation on the
    same d^n, three radicals on d^(n+-1)) come with the pairs and triples, so
    under auto only with at least two (three) units (user decision 29.12.2026).
    """
    from delfin.common.control_validator import _as_occupier_initial_bs
    mode = _as_occupier_initial_bs(config.get(INITIAL_BS_KEY))
    if mode == "no":
        return 0, f"initial: {INITIAL_BS_KEY}=no -> {_WHAT[0]}"
    if mode == "yes":
        return 3, f"initial: {INITIAL_BS_KEY}=yes -> {_WHAT[3]}"
    ligands = info.get("redox_ligands")
    if ligands is None:
        return 1, f"initial: ligands not read -> {_WHAT[1]}"
    if not ligands:
        return 0, f"initial: no redox-active ligand unit -> {_WHAT[0]}"
    n = min(len(ligands), 3)
    word = "unit" if len(ligands) == 1 else "units"
    summary = redox_ligand_summary(ligands)
    return n, f"initial: {len(ligands)} redox-active ligand {word} ({summary}) -> {_WHAT[n]}"


def redox_ligand_radicals(info: Dict[str, Any]) -> int:
    """Most hidden ligand radicals a redox step is offered: min(units, 3), 0 when the ligands were not read.

    The same cap as the parent under auto (review C2, user decision
    29.12.2026), applied to the metal-centred d count of the step; the
    electrons the step itself moves are offered on the metal and on the
    ligands as before, whatever the ligands.  OCCUPIER_initial_bs touches the
    parent only.
    """
    units = info.get("redox_ligands")
    return min(len(units), 3) if units else 0


def charge_shift(info: Dict[str, Any]) -> int:
    """CONTROL charge minus the SMILES charge recorded for the parent (0 when stated or not recorded)."""
    try:
        return int(info.get("charge_shift") or 0)
    except (TypeError, ValueError):
        return 0


def _run_key(config: Dict[str, Any]) -> str:
    """The run a log line belongs to: the recorded run root, else DELFIN_OCC_ROOT, else this folder."""
    info = config.get(_CONFIG_KEY)
    if isinstance(info, dict) and info.get("root"):
        return str(info["root"])
    from delfin.occupier_auto import advertised_run_root
    return advertised_run_root() or str(Path.cwd())


def dcount_bundle(config: Dict[str, Any], delta: int, fixed_bundle: Dict[str, Any],
                  parity_hint: Optional[str] = None) -> Tuple[Optional[Dict[str, Any]], str]:
    """The fixed bundle with the d-count sequence in place of its parity's list, or (None, reason)."""
    sequence, note = dcount_resolution(config, delta, parity_hint)
    if sequence is None:
        key = (_run_key(config), delta, note)
        if key not in _NOTED:
            _NOTED.add(key)
            logger.warning("OCCUPIER sequence source dcount, charge %+d: fixed sequence (%s)", delta, note)
        return None, note
    initial = next((part for part in note.split("; ") if part.startswith("initial: ")), "")
    if initial and (_run_key(config), delta, initial) not in _NOTED:
        _NOTED.add((_run_key(config), delta, initial))
        logger.info("OCCUPIER sequence source dcount: %s", initial)
    if parity_hint:
        seq_key = "even_seq" if str(parity_hint).lower().startswith("even") else "odd_seq"
    else:
        info = load_parent(config, delta)[0] or {}
        seq_key = "even_seq" if (int(info.get("d", 0)) + int(delta) + charge_shift(info)) % 2 == 0 else "odd_seq"
    bundle = {k: v for k, v in (fixed_bundle or {}).items() if k != "initial_sequence"}
    bundle[seq_key] = sequence
    return bundle, note


def _builtin_ladder(config: Dict[str, Any]) -> bool:
    """Whether the fixed list is the CONTROL template's ladder (the CONTROL wrote none of its own)."""
    blocks = config.get("_occupier_sequence_blocks")
    if not blocks:
        return True
    from delfin.config import _load_template_defaults
    return blocks == _load_template_defaults().get("_occupier_sequence_blocks")


def sequence_note(config: Dict[str, Any], delta: int, sequence, is_even: Optional[bool]) -> str:
    """The OCCUPIER.txt line naming the sequence source; "" outside dcount mode."""
    if not dcount_mode(config):
        return ""
    parity = None if is_even is None else ("even" if is_even else "odd")
    found, text = dcount_resolution(config, delta, parity)
    if is_dcount_sequence(sequence) and found is not None:
        return f"Sequence source: {text}"
    ladder = "; built-in ladder of the CONTROL template" if _builtin_ladder(config) else ""
    return (f"Sequence source: fixed sequence (OCCUPIER_candidates={dcount_submode(config)} fell back: "
            f"{text}{ladder})")


# --------------------------------------------------------------- smart recalc

def _candidate_files(idx: int) -> Tuple[str, str, str, str]:
    stem = "input" if idx == 1 else f"input{idx}"
    return f"{stem}.inp", ("output.out" if idx == 1 else f"output{idx}.out"), f"{stem}.xyz", f"{stem}.gbw"


#: The orbital file a FoB input names (%moinp "input<j>.gbw", the source
#: candidate's orbitals with pass_wavefunction).  Masked when two inputs are
#: compared: the same calculation read from a fixed-list index and from a
#: d-count index names its source by a different number.
_GBW_NAME = re.compile(r"input\d*\.gbw")


def _input_as_compared(inp: Path) -> Optional[List[str]]:
    """The job text of an input without cores, memory and the orbital file's own name."""
    from delfin.smart_recalc import _job_text
    try:
        text = inp.read_text(encoding="utf-8", errors="replace")
    except OSError:
        return None
    return [_GBW_NAME.sub("input<i>.gbw", line) for line in _job_text(text)]


def keep_output_aside(inp_path: Path, out_path: Path) -> Optional[Path]:
    """Make the output path safe for ORCA's "w" before a d-count configuration runs again.

    An output whose file has more than one name (a hard link -- to another
    candidate's output, or from a backup made with cp -al / rsync
    --link-dest) is renamed to a reserved ``<out>.before-rerun[-n]`` first:
    the file and every other name keep their data, and ORCA truncating a
    shared inode cannot reach them.  Otherwise a finished output is moved
    aside the same way; an unfinished one is left for ORCA to replace.
    """
    from delfin.cli_recalc import _keep_output_before_rerun, _reserve_kept_path
    out_path = Path(out_path)
    try:
        shared = out_path.is_file() and out_path.stat().st_nlink > 1
    except OSError:
        shared = False
    if shared:
        kept = _reserve_kept_path(out_path)
        if kept is not None:
            try:
                os.replace(out_path, kept)
                logger.info("[%s] %s shares its file with another name; kept as %s before the rerun",
                            out_path.parent.name, out_path.name, kept.name)
                return kept
            except OSError:
                try:
                    kept.unlink()
                except OSError:
                    pass
        # no free name: give the path a file of its own, so ORCA's "w" cannot
        # truncate the shared one
        tmp = out_path.with_name(f"{out_path.name}.{uuid.uuid4().hex}.unshare")
        try:
            shutil.copy2(out_path, tmp)
            os.replace(tmp, out_path)
        except OSError:
            logger.warning("[%s] %s shares its file with another name and could not be separated",
                           out_path.parent.name, out_path.name)
    return _keep_output_before_rerun(Path(inp_path), out_path, None)


def _keep_aside_before_adopt(dst: Path) -> bool:
    """Move a file left by an unfinished attempt to a free ``<name>.before-adopt[-n]``; False if it cannot."""
    from delfin.cli_recalc import _reserve_kept_path
    kept = _reserve_kept_path(dst, suffix=".before-adopt")
    if kept is None:
        return False
    try:
        os.replace(dst, kept)
    except OSError:
        try:
            kept.unlink()
        except OSError:
            pass
        return False
    return True


def adopt_finished_candidate(folder: Path, idx: int) -> Optional[int]:
    """Take over a finished calculation of the same input that another index already holds.

    ``input<idx>.inp`` has just been written for d-count candidate ``idx``.
    Another finished ``input<j>.inp`` (the fixed sequence's, typically) whose
    output was produced by it and whose input says the same (cores, memory and
    the orbital file's name aside) is the same calculation: its output,
    geometry and orbitals are COPIED to the names of ``idx`` and the
    fingerprint is written.  Never linked: ORCA opens its output with "w", so
    a later rerun of ``idx`` on a shared inode would truncate ``j``'s output.
    Nothing of ``j`` is changed.  Returns ``j``, or None when no calculation
    matches.
    """
    from delfin import smart_recalc

    folder = Path(folder)
    inp_name, out_name, xyz_name, gbw_name = _candidate_files(idx)
    inp = folder / inp_name
    wanted = _input_as_compared(inp)
    if not wanted:
        return None
    out = folder / out_name
    if smart_recalc.outputs_complete(inp, out):
        return None  # its own finished output; the fingerprint decides
    for other in sorted(folder.glob("input*.inp")):
        match = re.fullmatch(r"input(\d*)\.inp", other.name)
        if not match:
            continue
        j = int(match.group(1) or 1)
        if j == idx:
            continue
        o_inp, o_out, o_xyz, o_gbw = (folder / n for n in _candidate_files(j))
        if not smart_recalc.outputs_complete(o_inp, o_out):
            continue
        if smart_recalc.output_matches_input(o_inp, o_out) is False:
            continue
        if _input_as_compared(o_inp) != wanted:
            continue
        pairs = [(s, d) for s, d in ((o_out, out), (o_xyz, folder / xyz_name), (o_gbw, folder / gbw_name))
                 if s.exists()]
        # left by an unfinished attempt of this candidate: kept, never overwritten
        if not all(_keep_aside_before_adopt(d) for _s, d in pairs if d.exists() or d.is_symlink()):
            logger.warning("[%s] d-count candidate %d: could not keep its earlier files; computed instead",
                           folder.name, idx)
            return None
        try:
            for src, dst in pairs:
                tmp = dst.with_name(dst.name + ".adopting")
                shutil.copy2(src, tmp)
                os.replace(tmp, dst)
        except OSError as exc:
            logger.warning("[%s] d-count candidate %d: taking over %s failed (%s); computed instead",
                           folder.name, idx, o_inp.name, exc)
            return None
        smart_recalc.store_fingerprint(inp)
        logger.info("[%s] d-count candidate %d: the finished calculation %s says the same; taken over",
                    folder.name, idx, o_inp.name)
        return j
    return None


__all__ = [
    "DCOUNT_INDEX_MIN", "OXIDATION_STATE_KEY", "RECORD_NAME", "SOURCE_KEY", "adopt_finished_candidate",
    "attach_parent_record", "dcount_bundle", "dcount_mode", "dcount_resolution", "ensure_parent_record",
    "keep_near_the_winner", "keep_output_aside", "load_parent", "start_geometry_elements",
    "parent_from_smiles", "parent_smiles", "record_parent", "sequence_note",
]
