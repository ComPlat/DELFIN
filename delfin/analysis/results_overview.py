"""Results Overview: extract comparable quantities from finished calculations.

Reads only files that already exist on disk (archive/ or calc/ folders);
it never runs a program.  Every extractor returns ``None`` for a quantity
that is not present, so the table can show "not computed" instead of a
made-up value.

Data sources (verified against archive/403-429_403):
* ``DELFIN_Data.json`` — metadata, state optimizations (charge/multiplicity/
  hartree/converged), thermochemistry (Gibbs), orbitals (HOMO/LUMO/gap),
  ``computed.redox_potentials`` (E_ref, m1/m2/m3/final, gibbs per charge).
* ``CO2_coordination/relaxed_surface_scan/scan.relaxscanact.dat`` — two
  columns: distance (Angstrom), energy (hartree).  Used for the
  endergonic/exergonic comparison between the CO2-bound minimum and 4 A.
  Those energies are ELECTRONIC: the comparison is a dE, not a dG.
* PNGs under ``CO2_coordination/relaxed_surface_scan/*.png`` — collected
  with paths relative to the calculation folder.
"""

from __future__ import annotations

import glob
import json as _json
import logging
import os
import re
import numpy as _np
from typing import Any, Dict, List, Optional, Tuple

from delfin.atom_mapping import (
    atomic_mass, cov_radius, is_element_symbol, metal_symbols)
from delfin.common.units import HARTREE_TO_KJ_MOL

_LOG = logging.getLogger(__name__)

# Hartree -> kJ/mol. One value for the whole tree: the local 2625.499638 here
# and the 2625.499639479947 further down were two answers to one question, a
# 5e-7 relative difference that reads as a chemical result when two columns
# are subtracted. The source is delfin.common.units (CODATA 2018).
HARTREE_KJ_MOL = HARTREE_TO_KJ_MOL

DELFIN_DATA_NAME = "DELFIN_Data.json"
RSS_DIR = os.path.join("CO2_coordination", "relaxed_surface_scan")
RSS_DAT = os.path.join(RSS_DIR, "scan.relaxscanact.dat")

# The CO2-bound minimum lies around 2.0-2.1 A; the unbound reference is
# 3.5 A (4.0 A sits too close to the plain minimum and mislabels cases where
# binding costs electronic energy, per user guidance 2026-10-30).
# Window around the CO2-bound minimum used for the legacy global-minimum
# column and the shape (saddle vs minimum) judgement.
RSS_MIN_WINDOW = (1.9, 2.3)
# RSS energetics: reference point (CO2 unbound side) vs CO2-bound point.
RSS_REF_DISTANCE = 3.5
RSS_BOUND_DISTANCE = 2.0
# Neighbourhood inspected to judge saddle vs true minimum around 2.0 A.
RSS_SHAPE_DISTANCES = (1.7, 1.8, 1.9, 2.1, 2.2, 2.3)

# Metric ids offered in the dashboard tab.  Values are extracted lazily.
# The stored potentials are already referenced: cli_calculations subtracts
# E_ref (the solvent's absolute Fc+/Fc potential, config.get_E_ref) from
# every E_ox/E_red, and the CLI report and the docx report print them as
# "vs. Fc+/Fc".  The headers here name the same reference.
METRICS: List[Dict[str, str]] = [
    {"id": "redox_E_ox", "label": "Oxidation potential E_ox (V vs Fc+/Fc)"},
    {"id": "redox_E_ox_2", "label": "Oxidation potential E_ox2 (V vs Fc+/Fc)"},
    {"id": "redox_E_ox_3", "label": "Oxidation potential E_ox3 (V vs Fc+/Fc)"},
    {"id": "redox_E_red", "label": "Reduction potential E_red (V vs Fc+/Fc)"},
    {"id": "redox_E_red_2", "label": "Reduction potential E_red2 (V vs Fc+/Fc)"},
    {"id": "redox_E_red_3", "label": "Reduction potential E_red3 (V vs Fc+/Fc)"},
    {"id": "redox_E_ref",
     "label": "Reference potential E_ref (V, absolute)"},
    {"id": "redox_method", "label": "Redox method (m1/m2/m3 flags)"},
    {"id": "mult_ground", "label": "Multiplicity ground state (charge/mult bs)"},
    {"id": "mult_oxidized", "label": "Multiplicity oxidized (charge/mult bs)"},
    {"id": "mult_reduced", "label": "Multiplicity reduced (charge/mult bs)"},
    {"id": "mult_reduced2", "label": "Multiplicity 2x reduced (charge/mult bs)"},
    {"id": "rss_delta_kj", "label": "RSS: E(2.0 A) - E(3.5 A) (kJ/mol)"},
    {"id": "rss_direction", "label":
     "RSS: bound lower/higher in E_el (2.0 vs 3.5 A; dE, not dG)"},
    {"id": "rss_shape", "label": "RSS: minimum type (global/local/none)"},
    {"id": "rss_min_distance", "label": "RSS: distance at sweep minimum (A)"},
    {"id": "rss_min_delta_kj", "label": "RSS: E(min) - E(3.5 A) (kJ/mol)"},
    {"id": "rss_tight_min_distance", "label": "RSS: min in 1.9-2.3 A window (A)"},
    {"id": "rss_tight_delta_kj", "label": "RSS: E(tight min) - E(3.5 A) (kJ/mol)"},
    {"id": "gibbs_ground", "label": "Gibbs energy ground state (hartree)"},
    {"id": "gap_ground", "label": "HOMO-LUMO gap ground state (eV)"},
    {"id": "gap_ground_alpha",
     "label": "HOMO-LUMO gap ground state, alpha channel (eV, open shell)"},
    {"id": "gap_ground_beta",
     "label": "HOMO-LUMO gap ground state, beta channel (eV, open shell)"},
    {"id": "converged_flags", "label": "Convergence of all state optimizations"},
    {"id": "method", "label": "Method (functional/basis/solvent/charge)"},
]


def list_calculations(roots: List[str]) -> List[Dict[str, str]]:
    """Find calculation folders containing DELFIN_Data.json under *roots*.

    Returns entries with ``path`` (absolute), ``label`` and ``root``.  Both
    flat calc folders and archive ``<range>_<name>`` folders are handled.
    """
    found: Dict[str, Dict[str, str]] = {}
    for root in roots:
        root = os.path.abspath(root)
        if not os.path.isdir(root):
            continue
        for dirpath, _dirnames, filenames in os.walk(root):
            if DELFIN_DATA_NAME in filenames and os.path.join(
                dirpath, RSS_DIR
            ) != dirpath:
                rel = os.path.relpath(dirpath, root)
                label = os.path.basename(dirpath)
                found.setdefault(dirpath, {
                    "path": dirpath,
                    "label": label,
                    "rel": rel,
                    "root": root,
                })
    # Walk order is arbitrary; sort by label for a stable table.
    return sorted(found.values(), key=lambda e: (e["rel"], e["label"]))


def _load_delfin_data(calc_dir: str) -> Optional[dict]:
    path = os.path.join(calc_dir, DELFIN_DATA_NAME)
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            return _json.load(fh)
    except (OSError, _json.JSONDecodeError):
        return None


def _state_opt(data: dict, *keys: str) -> Optional[dict]:
    node: Any = data
    for key in keys:
        if not isinstance(node, dict):
            return None
        node = node.get(key)
    if isinstance(node, dict):
        opt = node.get("optimization")
        if isinstance(opt, dict):
            return opt
    return None


def _format_mult(opt: Optional[dict], broken_sym: Optional[str] = None
                 ) -> Optional[str]:
    if not opt:
        return None
    charge = opt.get("charge")
    mult = opt.get("multiplicity")
    if charge is None or mult is None:
        return None
    text = f"{charge}/{mult}"
    if broken_sym:
        # Compact suffix per user request: "2/3 bs 1,1" — only the values,
        # no state prefix (the state is the column).
        m = re.search(r"brokensym\s+(-?\d+(?:\s*,\s*-?\d+)*)",
                      broken_sym, re.IGNORECASE)
        if m and m.group(1).strip():
            text += f" bs {m.group(1).strip()}"
    return text


def _redox(data: dict) -> Optional[dict]:
    computed = data.get("computed") if isinstance(data, dict) else None
    if isinstance(computed, dict):
        rp = computed.get("redox_potentials")
        if isinstance(rp, dict):
            return rp
    return None


def parse_rss_dat(calc_dir: str) -> List[tuple]:
    """Parse ``scan.relaxscanact.dat`` into [(distance_A, energy_hartree)]."""
    path = os.path.join(calc_dir, RSS_DAT)
    points: List[tuple] = []
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            for line in fh:
                parts = line.split()
                if len(parts) < 2:
                    continue
                try:
                    dist = float(parts[0])
                    energy = float(parts[1])
                except ValueError:
                    continue
                points.append((dist, energy))
    except OSError:
        return []
    return points


def _smiles_from_3d(calc_dir: str, charge: Optional[int] = None):
    """Derive a SMILES from initial.xyz.

    Fallback for older calcs whose DELFIN_Data.json carries no
    input.smiles (46 of 115 do).  The atom list is handed to
    :func:`_smiles_from_atoms`; ``charge`` is the structure's known total
    charge (DELFIN_Data.json ``metadata.charge`` for initial.xyz), which
    makes the SMILES net charge equal to it.  None if RDKit is absent or
    no bond-order assignment is valid.
    """
    atoms = _parse_xyz(calc_dir)
    if not atoms:
        return None
    return _smiles_from_atoms(atoms, charge=charge)


def _known_charge(value) -> Optional[int]:
    """``value`` as a whole-number charge, or None (absent, bool, non-integer)."""
    if isinstance(value, bool):
        return None
    if isinstance(value, int):
        return value
    if isinstance(value, float) and value.is_integer():
        return int(value)
    if isinstance(value, str):
        try:
            return int(value.strip())
        except ValueError:
            return None
    return None


def _metadata_charge(data: Optional[dict]) -> Optional[int]:
    """Total charge of the initial structure from DELFIN_Data.json metadata."""
    meta = (data or {}).get("metadata") if isinstance(data, dict) else None
    if not isinstance(meta, dict):
        return None
    return _known_charge(meta.get("charge"))


def _neighbour_map(sym, pos):
    """Distance neighbours: ``d(i, j) <= 1.25 * (r_i + r_j)`` (covalent r).

    One definition for the three SMILES derivations below, which each
    carried their own copy of the loop.
    """
    cov = [_xyz_cov(s) for s in sym]
    nb: Dict[int, List[int]] = {}
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            d = float(_np.linalg.norm(pos[i] - pos[j]))
            if d <= 1.25 * (cov[i] + cov[j]):
                nb.setdefault(i, []).append(j)
                nb.setdefault(j, []).append(i)
    return nb


def _set_metal_charges(mol, metal_idx, total: int) -> None:
    """Spread ``total`` over the atoms ``metal_idx`` as formal charges.

    Integer split; the first metals take the remainder, so the charges sum
    to ``total`` exactly.  This is how a SMILES built from a ligand
    assignment reaches the complex's known net charge: the ligand atoms
    carry their own charges and the metal centres carry the rest.
    """
    if not metal_idx:
        return
    base, extra = divmod(int(total), len(metal_idx))
    for k, idx in enumerate(metal_idx):
        mol.GetAtomWithIdx(idx).SetFormalCharge(base + (1 if k < extra else 0))


def _metal_free_smiles(sym, pos, charge: Optional[int] = None):
    """SMILES with real bond orders for a metal-free atom list.

    Connectivity and bond orders both come from ``rdDetermineBonds``; the
    explicit hydrogens are folded into their heavy atoms afterwards.
    Connectivity alone (the metal-kept fallback below) leaves every atom
    under-valent, which RDKit writes as radicals: CO2 came out as
    ``[O][C][O]`` and benzene as ``[H][C]1[C]([H])...``.

    ``charge`` None: the first charge of 0, +1, -1, ... that admits a
    valid assignment.  ``charge`` known: exactly that charge.  A radical
    ion (an odd electron count, e.g. any ox/red stage of a closed-shell
    molecule) has no closed-shell assignment at its own charge
    (``DetermineBondOrders`` refuses it), so the closed-shell parent one
    electron away (``charge + 1`` or ``charge - 1``) is assigned and one
    of its multiple bonds is opened: one end becomes the radical, the
    other carries the added (-1) or removed (+1) electron.  Benzene at
    charge -1 is ``[CH]1C=CC=C[CH-]1``, CO2 at -1 is ``O=[C][O-]``.  Of
    all openings the one whose text re-reads with exactly one unpaired
    electron and the fewest bracket atoms is taken (then the shortest,
    then the alphabetically first, so the choice is reproducible).  None when no assignment matches the known charge.
    """
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds

    base = Chem.RWMol()
    for s in sym:
        base.AddAtom(Chem.Atom(s))
    conf = Chem.Conformer(len(sym))
    for i, p in enumerate(pos):
        conf.SetAtomPosition(i, (float(p[0]), float(p[1]), float(p[2])))
    base.AddConformer(conf)
    rdDetermineBonds.DetermineConnectivity(base)
    # Nitro N: three neighbours, two of them terminal O.  The assignment
    # misses its N+ on push-pull chromophores (p-nitroaniline failed at
    # every charge, off by one each time, measured on the archive's
    # JOSA-2016 set); seeded with N+ it finds Nc1ccc([N+](=O)[O-])cc1.
    nitro = [
        a.GetIdx() for a in base.GetAtoms()
        if a.GetSymbol() == "N" and a.GetDegree() == 3
        and sum(1 for n in a.GetNeighbors()
                if n.GetSymbol() == "O" and n.GetDegree() == 1) == 2]

    def _assign(q):
        trial = Chem.RWMol(base)
        try:
            rdDetermineBonds.DetermineBondOrders(trial, charge=q)
            return trial
        except Exception:  # noqa: BLE001 - retried with the nitro seed
            if not nitro:
                raise
        trial = Chem.RWMol(base)
        for idx in nitro:
            trial.GetAtomWithIdx(idx).SetFormalCharge(1)
        rdDetermineBonds.DetermineBondOrders(trial, charge=q)
        return trial

    def _text(mol):
        return Chem.MolToSmiles(Chem.RemoveHs(mol))

    charges = ((0, 1, -1, 2, -2, 3, -3, 4, -4) if charge is None
               else (charge,))
    for q in charges:
        try:
            return _text(_assign(q))
        except Exception as exc:  # noqa: BLE001 - charge probe
            _LOG.debug("DetermineBondOrders charge=%s failed: %s", q, exc)
    if charge is None:
        return None
    best = None
    for parent_q in (charge + 1, charge - 1):
        try:
            parent = _assign(parent_q)
            Chem.Kekulize(parent, clearAromaticFlags=True)
        except Exception:  # noqa: BLE001 - charge probe
            continue
        step = charge - parent_q  # -1: one electron added, +1: removed
        for bond in parent.GetBonds():
            lower = {Chem.BondType.DOUBLE: Chem.BondType.SINGLE,
                     Chem.BondType.TRIPLE: Chem.BondType.DOUBLE}.get(
                         bond.GetBondType())
            if lower is None:
                continue
            ends = (bond.GetBeginAtomIdx(), bond.GetEndAtomIdx())
            for rad, chg in (ends, ends[::-1]):
                cand = Chem.RWMol(parent)
                cand.GetBondBetweenAtoms(rad, chg).SetBondType(lower)
                r_atom = cand.GetAtomWithIdx(rad)
                r_atom.SetNumRadicalElectrons(
                    r_atom.GetNumRadicalElectrons() + 1)
                r_atom.SetNoImplicit(True)
                c_atom = cand.GetAtomWithIdx(chg)
                c_atom.SetFormalCharge(c_atom.GetFormalCharge() + step)
                c_atom.SetNoImplicit(True)
                try:
                    Chem.SanitizeMol(cand)
                    text = _text(cand)
                except Exception:  # noqa: BLE001 - invalid valence
                    continue
                # A SMILES is read back with RDKit's default valences, so
                # an opening whose text re-reads with more than the one
                # unpaired electron (``[O+]`` on a single bond reads as
                # three) is ranked behind every one that re-reads right.
                back = Chem.MolFromSmiles(text)
                unpaired = (sum(a.GetNumRadicalElectrons()
                                for a in back.GetAtoms())
                            if back is not None else 99)
                score = (abs(unpaired - 1), text.count("["), len(text),
                         text)
                if best is None or score < best[0]:
                    best = (score, text)
    if best is not None:
        return best[1]
    return None


def _smiles_from_atoms(atoms, charge: Optional[int] = None):
    """SMILES for one atom list [(symbol, x, y, z), ...].

    The body of :func:`_smiles_from_3d`, split out so a redox stage read
    from its own ``<stage>.inp`` can be derived the same way as
    initial.xyz.  ``None`` when RDKit is absent or no derivation works.

    ``charge`` is the structure's known total charge (the ``* xyz q m``
    line of the stage's ORCA input, DELFIN_Data.json metadata for
    initial.xyz).  With it the SMILES net charge equals the complex
    charge: the ligand atoms keep the charges of their bond-order
    assignment and the metal centres carry the difference
    (neutral Fe(py)2Cl2 is ``[Cl-]->[Fe+2]<-[Cl-]...``, not a net -2).
    Without it the derivation is the charge-free one, and the net charge
    is whatever the ligand assignment gives.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
    except ImportError:
        return None
    if not atoms:
        return None
    charge = _known_charge(charge)
    sym = [a[0] for a in atoms]
    pos = _np.array([[a[1], a[2], a[3]] for a in atoms], dtype=float)
    metals = metal_symbols()
    _metals = [i for i, s in enumerate(sym) if s in metals]
    if not _metals:
        # Metal-free: no coordination bond to protect, so the plain
        # bond-order assignment applies to the whole molecule.
        try:
            return _metal_free_smiles(sym, pos, charge)
        except Exception:  # noqa: BLE001 - RDKit refuses the geometry
            return None
    _nb = _neighbour_map(sym, pos)
    # --- metal-start derivation (preferred, readable SMILES) --------------
    # Metal KEPT, but the bond ORDERS are determined on the ligand graph
    # WITHOUT the Hs first and the H are stripped afterwards.  Doing it
    # with the explicit H atoms in place makes every carbon write as
    # [C]([H]) -- 33 bracketed atoms on 106-138_112 -- because the
    # dative-bonded metal blocks the sanitizer that would give the ring
    # atoms their implicit hydrogens.  Measured on the same calc:
    # 33 -> 6 brackets, aromatic rings (c1ccnc...) intact, metal drawn.
    try:
        # ligand graph: heavy atoms + H, no metal
        _keep = [i for i in range(len(sym)) if i not in _metals]
        _rw = Chem.RWMol()
        for _i in _keep:
            _rw.AddAtom(Chem.Atom(sym[_i]))
        _conf = Chem.Conformer(len(_keep))
        for _k, _i in enumerate(_keep):
            _conf.SetAtomPosition(
                _k, (float(pos[_i][0]), float(pos[_i][1]),
                     float(pos[_i][2])))
        _rw.AddConformer(_conf)
        _lig = None
        _lig_q = 0
        _lig_score = None
        for _ch in (0, -2, -1, 1, -3, 2, 3, -4, 4):
            _t = Chem.RWMol(_rw)
            try:
                rdDetermineBonds.DetermineConnectivity(_t)
                rdDetermineBonds.DetermineBondOrders(_t, charge=_ch)
            except Exception:  # noqa: BLE001 - charge probe
                continue
            # Score, do not take the first valid charge: the first
            # one that parses is often chemically wrong (measured on
            # 106-138_116: charge -2 gives [CH+][CH+][C+]..., 32
            # bracketed atoms, while charge 0 gives the aromatic
            # ligand, 0 brackets).  Fewer brackets = more implicit
            # H = the reading a chemist expects.
            try:
                _cand = Chem.RemoveHs(_t)
                _txt = Chem.MolToSmiles(_cand)
            except Exception:  # noqa: BLE001
                continue
            _score = (_txt.count("["), -len(_txt))
            if _lig_score is None or _score < _lig_score:
                _lig, _lig_q, _lig_score = _t, _ch, _score
            if _score[0] == 0:
                break  # nothing can beat a bracket-free ligand
        if _lig is not None:
            _lig = Chem.RemoveHs(_lig)
            _comb = Chem.RWMol(_lig)
            _heavy = [_i for _i in _keep if sym[_i] != "H"]
            # EVERY metal, not only the first. The ligand graph above
            # excludes all of them, so adding just `_metals[0]` back
            # silently dropped the rest: a complex with two Zn centres
            # came out with one metal and an orphaned ring, which is a
            # different molecule rather than a cosmetic slip. Each metal
            # is added with NoImplicit and its own coordination bonds as
            # DATIVE, in the original atom order so the drawing is stable.
            _added = []
            for _m in _metals:
                _mi = _comb.AddAtom(Chem.Atom(sym[_m]))
                _added.append(_mi)
                _comb.GetAtomWithIdx(_mi).SetNoImplicit(True)
                for _j in _nb.get(_m, ()):
                    if sym[_j] == "H":
                        continue
                    try:
                        _tgt = _heavy.index(_j)
                    except ValueError:
                        continue  # ligand on a metal this graph dropped
                    _comb.AddBond(_mi, _tgt, Chem.BondType.DATIVE)
            if charge is not None:
                _set_metal_charges(_comb, _added, charge - _lig_q)
            return Chem.MolToSmiles(_comb.GetMol())
    except Exception:
        pass  # exotic metal cases: fall through to the old variants
    # --- metal-KEPT derivation (legacy, bracketed style) ------------------
    # Metals are real atoms of the complex; stripping them (the old
    # behaviour) drew a 2D skeleton without the coordination metal and
    # produced floating chloride fragments.  The metal is added with
    # NoImplicit, its coordination bonds as DATIVE, then connectivity
    # detection runs on the whole graph.  Kept as a fallback because it
    # accepts graphs where the ligand-only bond-order assignment fails.
    # Every non-metal atom is neutral here, so a known charge sits on
    # the metal centres.
    try:
        rw_m = Chem.RWMol()
        for s in sym:
            atom_m = Chem.Atom(s)
            if s in metals:
                atom_m.SetNoImplicit(True)
            rw_m.AddAtom(atom_m)
        conf_m = Chem.Conformer(len(sym))
        for i, p in enumerate(pos):
            conf_m.SetAtomPosition(i, (float(p[0]), float(p[1]), float(p[2])))
        rw_m.AddConformer(conf_m)
        for mi in _metals:
            for j in _nb.get(mi, ()):
                if sym[j] != "H":
                    rw_m.AddBond(mi, j, Chem.BondType.DATIVE)
        if charge is not None:
            _set_metal_charges(rw_m, _metals, charge)
        rdDetermineBonds.DetermineConnectivity(rw_m, useHueckel=False)
        Chem.SanitizeMol(
            rw_m,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES)
        return Chem.MolToSmiles(rw_m, kekuleSmiles=True)
    except Exception:
        pass  # exotic metal cases: fall through to the stripped variant
    # --- metal-stripped derivation (fallback) -----------------------------
    keep = [i for i, s in enumerate(sym) if s not in metals]
    if not keep:
        return None
    # Metal-bound O/N/S donors (thiolate, carboxylate O-, phenolate,
    # iminolate): give the stripped fragment the real anionic form up
    # front.  Without it RDKit's charge sweep settles on a first-valid
    # charge that paints the donor as a quinoid C=O / C=S / C=N and the
    # negative charge elsewhere (measured on 11-14_11 and 139-193_140:
    # with the seed, the lone pair stays on the donor).  A metal-bound
    # O/N counts only when it is NOT water (2 H) and not a plain amine
    # (H on the donor): those are neutral ligands.
    nb3d = _nb

    def _is_chelate_donor(i):
        if sym[i] not in ("O", "S", "N"):
            return False
        nbs = nb3d.get(i, ())
        if not any(sym[x] in metals for x in nbs):
            return False
        n_h = sum(1 for x in nbs if sym[x] == "H")
        if n_h:
            return False  # water / amine / thiol: neutral ligands
        n_c = sum(1 for x in nbs if sym[x] == "C")
        if sym[i] == "N":
            # A coordinated imine N (M + 2 C, no H) is a NEUTRAL donor
            # via its lone pair - seeding N- would break the mapping.
            # Only an iminolate (M + 1 C + 1 other heavy) is anionic.
            return n_c == 1 and len(nbs) == 2
        if sym[i] == "O":
            # carboxylate/phenolate: M + C (+ optionally one more heavy)
            return n_c >= 1
        return True  # thiolate S

    n_thiolate = sum(1 for n, i in enumerate(keep) if _is_chelate_donor(i))
    rw = Chem.RWMol()
    for n, i in enumerate(keep):
        atom = Chem.Atom(sym[i])
        if _is_chelate_donor(i):
            atom.SetFormalCharge(-1)
        rw.AddAtom(atom)
    mol = rw.GetMol()
    conf = Chem.Conformer(len(keep))
    for n, i in enumerate(keep):
        conf.SetAtomPosition(n, (float(atoms[i][1]), float(atoms[i][2]),
                                 float(atoms[i][3])))
    mol.AddConformer(conf)
    base = -n_thiolate
    for frag_q in [base + d for d in (0, 1, -1, 2, -2, 3, -3, 4, -4)]:
        try:
            trial = Chem.RWMol(mol)
            rdDetermineBonds.DetermineConnectivity(trial)
            rdDetermineBonds.DetermineBondOrders(trial, charge=frag_q)
        except Exception as exc:  # noqa: BLE001
            _LOG.debug("DetermineBondOrders charge=%s failed: %s",
                       frag_q, exc)
            continue
        if charge is not None:
            # The stripped fragment is the ligand set alone; with a known
            # charge the metals come back as separate ions carrying the
            # difference, so the SMILES still names the whole complex.
            ions = [trial.AddAtom(Chem.Atom(sym[m])) for m in _metals]
            for idx in ions:
                trial.GetAtomWithIdx(idx).SetNoImplicit(True)
            _set_metal_charges(trial, ions, charge - frag_q)
        return Chem.MolToSmiles(trial, kekuleSmiles=True)
    _LOG.warning("_smiles_from_3d: all charge attempts failed for a "
                 "fragment; returning None")
    return None


def get_smiles(calc_dir: str):
    """SMILES for a calc: DELFIN_Data.json ``input.smiles`` first, then
    derived from the 3D structure at the metadata charge (None only if
    neither works)."""
    data = _load_delfin_data(calc_dir)
    if not isinstance(data, dict):
        data = None
    value = ((data or {}).get("input") or {}).get("smiles")
    if value:
        return str(value)
    return _smiles_from_3d(calc_dir, charge=_metadata_charge(data))


def _parse_smiles_keep_metals(smiles: str):
    """Parse a SMILES keeping metal atoms even when sanitizing fails.

    Plain ``MolFromSmiles`` returns None for exotic metal complexes
    ([Fe](C)(C)(pyridine) etc.); the fallback parses without
    sanitizing and then applies the sanitization steps a depiction
    needs, without the kekulization/aromaticity pass that rejects
    open-shell metal graphs.  The one parser for structure drawings:
    the agent-chat cards (``tab_agent``) import it from here.  None
    only when even the raw graph cannot be read.
    """
    try:
        from rdkit import Chem, RDLogger
    except ImportError:
        return None
    try:
        mol = Chem.MolFromSmiles(smiles)
        if mol is not None:
            return mol
        raw = Chem.MolFromSmiles(smiles, sanitize=False)
    except Exception:  # noqa: BLE001 - a non-string or a parser crash
        return None
    if raw is None:
        return None
    RDLogger.DisableLog("rdApp.warning")
    try:
        Chem.SanitizeMol(
            raw,
            sanitizeOps=(Chem.SanitizeFlags.SANITIZE_ALL
                         ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE
                         ^ Chem.SanitizeFlags.SANITIZE_SETAROMATICITY
                         ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES))
    except Exception:  # noqa: BLE001
        pass  # depiction tolerates an unsanitized graph
    finally:
        RDLogger.EnableLog("rdApp.warning")
    return raw


def smiles_svg_bytes(smiles: str, size: int = 260):
    """Column-2 drawing as VECTOR SVG, drawn exactly like the calc's
    SMILES.png (delfin_docx_report.py: RemoveHs, Normalizer, CoordGen
    with scaling 1.5, bondLineWidth 3, multipleBondOffset 0.15,
    stereo annotations, kekulize).  None on failure.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError:
        return None
    try:
        from rdkit.Chem import rdCoordGen
    except ImportError:
        rdCoordGen = None
    mol = _parse_smiles_keep_metals(smiles)
    if mol is None:
        return None
    try:
        # RemoveHs/Normalizer need a fully sanitized mol; a raw metal
        # graph (sanitized without kekulize) must skip them instead of
        # killing the whole draw.
        try:
            mol = Chem.RemoveHs(mol, updateExplicitCount=True)
        except Exception:
            pass
        try:
            from rdkit.Chem.MolStandardize import rdMolStandardize
            mol = rdMolStandardize.Normalizer().normalize(mol)
        except Exception:
            pass
        done = False
        if rdCoordGen is not None:
            try:
                params = rdCoordGen.CoordGenParams()
                params.SetCoordgenScaling(1.5)
                params.SetMinimizerPrecision(1e-4)
                done = rdCoordGen.AddCoords(mol, params)
            except Exception:
                done = False
        if not done:
            AllChem.Compute2DCoords(
                mol, canonOrient=True, clearConfs=True, coordMap={},
                nFlipsPerSample=3, nSample=100, sampleSeed=42,
                permuteDeg4Nodes=True, bondLength=1.5)
            try:
                from rdkit.Chem import rdDepictor
                rdDepictor.StraightenDepiction(mol)
            except Exception:
                pass
        drawer = rdMolDraw2D.MolDraw2DSVG(size, size)
        opts = drawer.drawOptions()
        opts.clearBackground = True
        opts.bondLineWidth = 3
        opts.multipleBondOffset = 0.15
        opts.addStereoAnnotation = True
        opts.addAtomIndices = False
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol, kekulize=True)
        drawer.FinishDrawing()
        return drawer.GetDrawingText().encode("utf-8")
    except Exception:
        return None


def smiles_png_bytes(smiles: str, size: int = 260, fmt: str = "png"):
    """2D structure image via RDKit (PNG or vector PDF bytes); None if
    RDKit is absent or the SMILES cannot be parsed."""
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError:
        return None
    mol = _parse_smiles_keep_metals(smiles)
    if mol is None:
        return None
    if fmt == "png":
        # Plain RDKit drawing, the standard the calculators browser
        # uses (tab_calculations_browser.py: Compute2DCoords + draw).
        try:
            from rdkit.Chem import rdDepictor
            rdDepictor.Compute2DCoords(mol)
        except Exception:
            pass
        drawer = rdMolDraw2D.MolDraw2DCairo(size, size)
        rdMolDraw2D.PrepareAndDrawMolecule(drawer, mol)
        drawer.FinishDrawing()
        return drawer.GetDrawingText()
    import numpy
    # Vector path: EXACTLY the SMILES.png pipeline of
    # delfin_docx_report.py (RemoveHs -> Normalizer -> CoordGen 1.5 /
    # 1e-4, fallback Compute2DCoords + StraightenDepiction), only the
    # RENDERER differs: the same coordinates go into the colored
    # matplotlib vector renderer (SVG-style look, vector PDF bytes).
    try:
        mol = Chem.RemoveHs(mol, updateExplicitCount=True)
    except Exception:
        # A metal-kept SMILES can carry an over-valent N (dative bonds
        # count as ordinary valence); RemoveHs refuses. Keep the Hs
        # rather than losing the whole picture.
        pass
    try:
        from rdkit.Chem.MolStandardize import rdMolStandardize
        mol = rdMolStandardize.Normalizer().normalize(mol)
    except Exception:
        pass
    coordgen_done = False
    try:
        from rdkit.Chem import rdCoordGen
        params = rdCoordGen.CoordGenParams()
        params.SetCoordgenScaling(1.5)
        params.SetMinimizerPrecision(1e-4)
        coordgen_done = rdCoordGen.AddCoords(mol, params)
    except Exception:
        coordgen_done = False
    if not coordgen_done:
        try:
            AllChem.Compute2DCoords(
                mol, canonOrient=True, clearConfs=True, coordMap={},
                nFlipsPerSample=3, nSample=100, sampleSeed=42,
                permuteDeg4Nodes=True, bondLength=1.5)
        except Exception:
            # CoordGen AND the sample-based embedder can both reject a
            # molecule (IndexError map::at on exotic metal SMILES,
            # reproduced on real calcs 2026-11-22); a last plain call
            # without the sampling options usually still depicts it.
            try:
                AllChem.Compute2DCoords(mol)
            except Exception:
                return None
        try:
            from rdkit.Chem import rdDepictor
            rdDepictor.StraightenDepiction(mol)
        except Exception:
            pass
    # SMILES.png kekulizes (Draw.MolToImage(..., kekulize=True)): the
    # alternating double bonds of the aromatic rings must appear.
    try:
        Chem.Kekulize(mol, clearAromaticFlags=True)
    except Exception:
        pass
    conf = mol.GetConformer()
    pos = numpy.array([[conf.GetAtomPosition(i).x,
                        conf.GetAtomPosition(i).y]
                       for i in range(mol.GetNumAtoms())])
    sym = [a.GetSymbol() for a in mol.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx(),
              int(b.GetBondTypeAsDouble())) for b in mol.GetBonds()]
    orders = {(i, j): o for i, j, o in bonds if o >= 2}
    pairs = [(i, j) for i, j, _ in bonds]
    return _render_skeleton(sym, pos, pairs, size,
                            bond_orders=orders, fmt=fmt, colored=True)




# Covalent radii (Angstrom, Cordero 2008) for bond detection.
_XYZ_COVALENT = {
    "H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "P": 1.07,
    "S": 1.05, "Cl": 1.02, "B": 0.84, "Si": 1.11, "Br": 1.20, "I": 1.39,
    "Na": 1.66, "K": 2.03, "Li": 1.28, "Mg": 1.41, "Ca": 1.76,
    "Ti": 1.60, "V": 1.53, "Cr": 1.39, "Mn": 1.39, "Fe": 1.32,
    "Co": 1.26, "Ni": 1.24, "Cu": 1.32, "Zn": 1.22, "Mo": 1.54,
    "Pd": 1.39, "Ag": 1.45, "Sn": 1.39, "Pt": 1.36, "Au": 1.36,
    "Hg": 1.32, "Pb": 1.46,
}


def _xyz_cov(symbol: str) -> float:
    """Covalent radius for bond detection: the table above, else the
    periodic table's (``atom_mapping.cov_radius``).

    The table keeps the values the drawings were tuned with (Mn/Fe/Co are
    the low-spin Cordero radii, not DELFIN's high-spin ones); an element it
    does not list -- Ru, Ir, every lanthanide -- gets its real radius
    instead of one flat 1.20 A, which left a Tb-N bond of 2.55 A unbonded.
    """
    radius = _XYZ_COVALENT.get(symbol)
    return radius if radius is not None else cov_radius(symbol)


#: A bond forms when d(i,j) <= BOND_FACTOR * (r_i + r_j).
BOND_FACTOR = 1.15

# Display radii (Angstrom) per element, roughly ball-and-stick scaled.
_XYZ_RADII = {
    "H": 0.32, "C": 0.55, "N": 0.56, "O": 0.53, "F": 0.47, "P": 0.80,
    "S": 0.80, "Cl": 0.79, "B": 0.70, "Si": 0.85, "Br": 0.94, "I": 1.05,
    "Na": 0.90, "K": 1.20, "Li": 0.70, "Mg": 0.90, "Ca": 1.10,
}
# Default radii for transition metals and any element not listed.
_XYZ_RADIUS_DEFAULT = 0.95

# CPK-like colours (hex) for the common elements.
_XYZ_COLORS = {
    "H": "#f0f0f0", "C": "#404040", "N": "#3050f8", "O": "#ff2d2d",
    "F": "#90e050", "P": "#ff8000", "S": "#ffff30", "Cl": "#1ff01f",
    "B": "#ffb5b5", "Si": "#f0c8a0", "Br": "#a62929", "I": "#940094",
    "Na": "#ab5cf2", "K": "#8f40d4", "Li": "#cc80ff", "Mg": "#8aff00",
    "Ca": "#3dff00", "Ti": "#bfc2c7", "V": "#a6a6ab", "Cr": "#8a99c7",
    "Mn": "#9c7ac7", "Fe": "#e06633", "Co": "#f090a0", "Ni": "#50d050",
    "Cu": "#c88033", "Zn": "#7d80b0", "Mo": "#54b5b5",
    "Pd": "#cdA0a0", "Ag": "#c0c0c0", "Sn": "#668f8f", "Pt": "#d0d0e0",
    "Au": "#ffd123", "Hg": "#b8b8d0", "Pb": "#575961",
}
_XYZ_COLOR_DEFAULT = "#d0a070"  # muted metal tone


def _parse_xyz(calc_dir: str):
    """Read initial.xyz -> [(symbol, x, y, z), ...] or None.

    Line 0 is a free-text title; line 1 the atom count (standard XYZ).
    ORCA's initial.xyz variant instead starts coordinates at line 1 with
    the count in the title line 0, so parse robustly: take any line whose
    first token is an element and whose next three fields are numbers.

    The first column is an ALLOW-LIST check, not ``capitalize()``: the file
    is data from outside and its first column is not obliged to be an
    element. ``"<img onerror=...>".capitalize()`` passed straight through
    into the formula, which is rendered as HTML and as LaTeX, so a hostile
    ``initial.xyz`` was a cross-site-scripting and a LaTeX-injection
    primitive. ``"<img onerror=x>"`` now ends the coordinate block like any
    other non-atom line.
    """
    xyz = os.path.join(calc_dir, "initial.xyz")
    try:
        with open(xyz, "r", encoding="utf-8", errors="replace") as fh:
            lines = fh.readlines()
    except OSError:
        return None
    atoms = []
    for line in lines[1:]:
        parts = line.split()
        if len(parts) >= 4 and is_element_symbol(parts[0]):
            try:
                atoms.append((parts[0], float(parts[1]),
                              float(parts[2]), float(parts[3])))
                continue
            except ValueError:
                pass
        if atoms:
            break  # coordinate block ended
    return atoms or None


def _rotate_inertia(sym, pts):
    """Mass-weighted principal inertia rotation: largest cross-section on z.

    The camera looks along z; the SMALLEST extent axis must become z so the
    largest cross-section faces the viewer.  eigh() sorts ascending, so
      column 0 (smallest eigenvalue) becomes z.

    A view straight along a principal axis can align two bonds to the
    same ligand atom near-collinearly in projection (user report
    106-138_111: the two Ni-Cl bonds projected 1 deg apart and read as
    one "Cl-Cl-Ni" line).  A rotation WITHIN the projection plane
    cannot change that (angles are invariant); only tilting the camera
    off the axis can.  Tilt the view in 20 deg steps around the
    projected x/y axes and keep the orientation that separates
    near-collinear METAL-LIGAND bond pairs the most; ties keep the
    first (deterministic).
    """
    import numpy
    pts = numpy.asarray(pts, dtype=float)
    pts = pts - pts.mean(axis=0)  # geometry centre is enough for orientation
    weights = numpy.array([atomic_mass(s) for s in sym])
    inertia = (pts * weights[:, None]).T @ pts
    _eigvals, eigvecs = numpy.linalg.eigh(inertia)
    if numpy.linalg.det(eigvecs) < 0:  # keep a right-handed frame
        eigvecs[:, 2] = -eigvecs[:, 2]
    base = pts @ eigvecs
    base = base[:, [1, 2, 0]]

    def _tilt(view, ax_deg, ay_deg):
        # Rotate the point cloud (equivalently: the camera moves the
        # opposite way) around the view-plane x and y axes.
        import numpy as _n
        r = _n.radians(ax_deg)
        cx_, sx_ = _n.cos(r), _n.sin(r)
        y = cx_ * view[:, 1] - sx_ * view[:, 2]
        z = sx_ * view[:, 1] + cx_ * view[:, 2]
        r = _n.radians(ay_deg)
        cy_, sy_ = _n.cos(r), _n.sin(r)
        x2 = cy_ * view[:, 0] + sy_ * z
        z2 = -sy_ * view[:, 0] + cy_ * z
        out = view.copy()
        out[:, 0] = x2
        out[:, 1] = y
        out[:, 2] = z2
        return out

    def _collinear_penalty(view):
        # 0 when no two metal bonds are near-collinear in projection;
        # grows as the smallest angle between two metal bonds shrinks.
        met = metal_symbols()
        met_idx = [i for i, s in enumerate(sym) if s in met]
        if len(met_idx) == 0:
            return 0.0
        v2 = view[:, :2]
        worst = 1e9
        for m in met_idx:
            dirs = []
            for j, s in enumerate(sym):
                if j == m or s in ("H",):
                    continue
                d = v2[j] - v2[m]
                n = float(numpy.hypot(d[0], d[1]))
                if n < 1e-6:
                    continue
                dirs.append(d / n)
            for a in range(len(dirs)):
                for b in range(a + 1, len(dirs)):
                    cross = abs(dirs[a][0] * dirs[b][1]
                                - dirs[a][1] * dirs[b][0])
                    ang = numpy.arcsin(min(1.0, cross))
                    worst = min(worst, ang)
        if worst > 1e8:
            return 0.0
        return 1.0 / (worst + 1e-3)

    best, best_pen = base, _collinear_penalty(base)
    for ax in range(-40, 41, 20):
        for ay in range(-40, 41, 20):
            view = _tilt(base, ax, ay)
            pen = _collinear_penalty(view)
            if pen < best_pen - 1e-9:
                best, best_pen = view, pen
    rotated = best
    # Centre on the projected bounding box, not the mean: the mean can
    # sit off-centre after an asymmetric rotation and then the frame
    # clips atoms on one side (user report 430-450_432).
    rotated[:, 0] -= 0.5 * (rotated[:, 0].min() + rotated[:, 0].max())
    rotated[:, 1] -= 0.5 * (rotated[:, 1].min() + rotated[:, 1].max())
    return rotated


def initial_xyz_png_bytes(calc_dir: str, size: int = 320, show_h=True,
                         bond_orders=None, fmt="png"):
    """Skeletal formula of ``initial.xyz`` (PNG bytes), or None.

    The structure is rotated onto its principal inertia axes so the largest
    cross-section faces the camera (most atoms visible), then depth-sorted
    and drawn with matplotlib (Agg) as a skeletal wireframe (bonds as black
    lines, atom symbols in gaps, H suppressed) in RDKit-2D style.  Returns None when no readable initial.xyz exists or
    numpy/matplotlib are unavailable.  It never runs a program.
    """
    atoms = _parse_xyz(calc_dir)
    if not atoms:
        return None
    try:
        import numpy
        import matplotlib
        matplotlib.use("Agg")
    except ImportError:
        return None

    sym = [a[0] for a in atoms]
    pts = numpy.array([[a[1], a[2], a[3]] for a in atoms])
    try:
        rotated = _rotate_inertia(sym, pts)
    except numpy.linalg.LinAlgError:
        return None

    # Bond detection: covalent radii sum x BOND_FACTOR (Cordero 2008).
    cov = [_xyz_cov(s) for s in sym]
    bonds = _detect_bonds(sym, cov, rotated)
    if bond_orders is None:
        # First source: the calc's own SMILES (correct even for
        # metal-coordinated heteroaromatics, calc 428).
        from delfin.analysis._smiles_orders import smiles_bond_orders
        bond_orders = smiles_bond_orders(sym, bonds, calc_dir)
    bond_orders = bond_orders if bond_orders is not None \
        else _rdkit_bond_orders(sym, bonds, rotated)

    # Skeletal convention, INDEPENDENT of the checkbox: aliphatic H
    # (C-H) are never drawn in the skeleton; protons on heteroatoms
    # (OH, NH2, COOH, SH...) always are.  The "Show hydrogen atoms"
    # checkbox steers only the ball-stick view (optimized 3D column).
    _hetero = {"O", "N", "S", "P", "Se", "B", "Si", "F", "Cl", "Br", "I"}
    hetero_h_count = {}
    for i, j in bonds:
        for h, other in ((i, j), (j, i)):
            if sym[h] == "H" and sym[other] in _hetero:
                hetero_h_count[other] = hetero_h_count.get(other, 0) + 1
    # All H atoms drop out of the geometry; their count merges into the
    # heteroatom LABEL ("NH2", "OH", "SH").  This avoids dangling H
    # bonds to nowhere and the wrong "proton on the carbonyl O" look.
    _h_suffix = {0: "", 1: "H", 2: "H2", 3: "H3"}
    label = {i: (s + _h_suffix.get(hetero_h_count.get(i, 0), "")
                 if s in _hetero else s)
             for i, s in enumerate(sym)}
    # Hydroxyl reading direction: the label sits on the side of the O
    # away from its single heavy partner.  C right of O -> text left
    # of O -> "HO"; C left of O -> "OH".
    _odeg = [0] * len(sym)
    for i, j in bonds:
        _odeg[i] += 1
        _odeg[j] += 1
    for i, s in enumerate(sym):
        if s == "O" and hetero_h_count.get(i, 0) == 1 and _odeg[i] == 2:
            _pc = next((j if k == i else k) for k, j in bonds
                       if i in (k, j) and sym[j if k == i else k] != "H")
            label[i] = ("HO" if rotated[i][0] < rotated[_pc][0]
                        else "OH")
    keep = [i for i, s in enumerate(sym) if s != "H"]
    keepset = set(keep)
    remap = {old_i: new_i for new_i, old_i in enumerate(keep)}
    sym_vis = [label[i] for i in keep]
    rotated = rotated[keep]
    bonds_vis = [(remap[i], remap[j]) for i, j in bonds
                 if i in keepset and j in keepset]
    # The upgrade indices must follow the remap or the double-bond
    # lines point at hidden atoms and silently disappear.
    bond_orders = {(remap[i], remap[j]): o
                   for (i, j), o in bond_orders.items()
                   if i in keepset and j in keepset}
    # Label collisions: two atoms projecting onto nearly the same 2D
    # point (Cl label on top of the metal label, user report pages
    # 109-112) both labels become unreadable.  Push each atom of a
    # colliding pair APART along its bond direction away from the
    # pair centre; only atoms that are actually labelled move.
    _MET = metal_symbols()
    labelled = [k for k, s in enumerate(sym_vis) if s not in ("C",)]
    adj_vis = {}
    for i, j in bonds_vis:
        adj_vis.setdefault(i, []).append(j)
        adj_vis.setdefault(j, []).append(i)
    min_sep = 0.06 * (rotated[:, 0].max() - rotated[:, 0].min()
                      + rotated[:, 1].max() - rotated[:, 1].min())
    pts2 = rotated[:, :2]
    for a in labelled:
        for b in labelled:
            if b <= a:
                continue
            d = pts2[b] - pts2[a]
            dist = float(numpy.hypot(d[0], d[1]))
            if dist >= min_sep:
                continue
            # push a and b apart along the direction away from each
            # other; prefer the bond direction when the pair is bonded
            if dist < 1e-6:
                vec = numpy.array([1.0, 0.0])
            else:
                vec = d / dist
            # The separation must cover the label WIDTHS, not the bare
            # point distance: "OH2" next to "Fe" needs more room than
            # two single-char labels (315-334_324, 371-394_382).
            pair_sep = min_sep * (1.0 + 0.25 * (len(sym_vis[a])
                                                + len(sym_vis[b]) - 2))
            shift = 0.5 * (pair_sep - dist)
            rotated[a][0] -= vec[0] * shift
            rotated[a][1] -= vec[1] * shift
            rotated[b][0] += vec[0] * shift
            rotated[b][1] += vec[1] * shift
    return _render_skeleton(sym_vis, rotated, bonds_vis, size,
                            bond_orders=bond_orders, fmt=fmt)


def _detect_bonds(sym, cov, pts):
    """Bond pairs (i, j) with d <= BOND_FACTOR * (cov_i + cov_j).

    A fixed cutoff joined everything within ~2.4 A and drew far too
    many bonds; per-element radii keep H-H and ring gaps unbound.
    A per-pair sanity cap removes close NON-bonded contacts that pass
    the generic factor (stacked rings, crowded metal spheres).
    """
    import numpy
    cov = numpy.asarray(cov, dtype=float)
    n = len(sym)
    _MAX = {("C", "C"): 1.80, ("C", "H"): 1.30, ("H", "H"): 1.05,
            ("N", "H"): 1.30, ("O", "H"): 1.25}
    bonds = []
    for i in range(n):
        for j in range(i + 1, n):
            d = pts[i] - pts[j]
            dist = float(numpy.sqrt(d @ d))
            if dist > BOND_FACTOR * (cov[i] + cov[j]):
                continue
            key = tuple(sorted((sym[i], sym[j])))
            if dist <= _MAX.get(key, 2.4):
                bonds.append((i, j))
    return bonds


def _render_ball_stick(sym, rotated, bonds, size, atom_scale=0.8,
                       bond_lw=1.4, fmt="png"):
    """Draw a depth-sorted ball-and-stick projection (PNG bytes).

    ``atom_scale`` scales the display radii (0.8 = classic filling),
    ``bond_lw`` the bond line width.  The dashboard 3Dmol viewer style
    corresponds to small spheres on thick sticks (molecule_viewer.py:
    sphere scale 0.28 of vdW, bond radius 0.11 A).
    """
    import numpy
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.backends.backend_agg import FigureCanvasAgg

    radii = numpy.array([_XYZ_RADII.get(s, _XYZ_RADIUS_DEFAULT) for s in sym])
    # Headroom framing: cover outermost atoms PLUS their display radii,
    # else carbonyl O (428) or balls (434) clip at the frame edge.
    disp = 0.55 * radii
    cx, cy = (0.5 * (rotated[:, 0].max() + rotated[:, 0].min()),
              0.5 * (rotated[:, 1].max() + rotated[:, 1].min()))
    rmax = float(disp.max())
    scale = size / (2.0 * (max(abs(rotated[:, 0] - cx).max() + rmax,
                               abs(rotated[:, 1] - cy).max() + rmax)))
    rotated = rotated - numpy.array([cx, cy] + [0.0]
                            * (rotated.shape[1] - 2))
    fig = plt.figure(figsize=(size / 100, size / 100), dpi=100)
    canvas = FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    half = 0.5 * size / scale  # data half-width in Angstrom
    ax.set_xlim(-half, half)
    ax.set_ylim(-half, half)
    ax.set_aspect("equal")

    # Bonds behind atoms, depth-sorted by their average z (far first).
    for i, j in sorted(bonds, key=lambda b: rotated[b[0]][2] + rotated[b[1]][2]):
        ax.plot([rotated[i][0], rotated[j][0]],
                [rotated[i][1], rotated[j][1]],
                color="#909090", lw=bond_lw, zorder=1, solid_capstyle="round")

    # Atoms: near atoms (large z) last, on top.
    for idx in numpy.argsort(rotated[:, 2]):
        x, y = rotated[idx][0], rotated[idx][1]
        r_px = radii[idx] * scale * atom_scale
        r_data = r_px / size * (2 * half)
        ax.add_patch(mpatches.Circle(
            (x, y), r_data,
            facecolor=_XYZ_COLORS.get(sym[idx], _XYZ_COLOR_DEFAULT),
            edgecolor="white", linewidth=0.6,
            zorder=2 + rotated[idx][2] / (2.0 * (abs(rotated[:, 2]).max()
                                                 + 1e-6))))
    from io import BytesIO
    buf = BytesIO()
    fig.savefig(buf, format=fmt, dpi=100)
    plt.close(fig)
    return buf.getvalue()


def molecular_formula(calc_dir: str):
    """Hill-ordered molecular formula of initial.xyz, e.g. C34H24N4Ni.

    C first, H second, remaining elements alphabetically; None when no
    readable initial.xyz exists.
    """
    import collections
    if not calc_dir:
        return None
    atoms = _parse_xyz(calc_dir)
    if not atoms:
        return None
    counts = collections.Counter(a[0] for a in atoms)
    parts = []
    for s in ("C", "H") + tuple(sorted(k for k in counts
                                      if k not in ("C", "H"))):
        n = counts.pop(s, 0)
        if n:
            parts.append(s if n == 1 else f"{s}{n}")
    return "".join(parts)


def formula_to_html(formula: str) -> str:
    """Molecular formula with true sub/superscripts for the browser.

    Trailing digits become <sub>2</sub>, a trailing charge like 2+ or
    2- becomes <sup>2+</sup>: "[Fe(bpy)3]2+" -> "[Fe(bpy)<sub>3</sub>]"
    with a <sup>2+</sup> suffix.  Formulas without indices pass through.

    TEXT is escaped BEFORE any markup is added, and the escaping is
    ``html.escape`` with its default quotes=True. The formula is built from
    a coordinate file's first column, so without this a hostile
    ``initial.xyz`` put a live ``<img onerror=...>`` into the results table
    -- the parser's allow-list is the first line, this is the second.
    Escaping first also means the sub/sup tags added below are the only
    tags in the result: the input can never contribute one.
    """
    import html
    import re
    if not formula:
        return formula or ""
    out = re.sub(r"(?<=[A-Za-z\)])((?:\d+)+)", r"<sub>\1</sub>",
                 html.escape(str(formula), quote=True))
    m = re.search(r"(\d*[+-])$", out)
    if m and m.group(1):
        out = out[:m.start()] + "<sup>" + m.group(1) + "</sup>"
    return out


_TEX_ESCAPE = str.maketrans({
    "\\": r"\textbackslash{}", "&": r"\&", "%": r"\%", "$": r"\$",
    "#": r"\#", "_": r"\_", "{": r"\{", "}": r"\}",
    "~": r"\textasciitilde{}", "^": r"\textasciicircum{}",
})


def tex_escape(text: str) -> str:
    """Escape ``text`` for LaTeX.

    The tree's ONE LaTeX escaping rule. It lived in
    ``ResultsOverviewPanel._tex_escape`` and is defined here because the
    export module is what emits LaTeX for text read from files; the panel
    delegates to it so there is a single table to change and no second,
    weaker copy.

    Covers the ten characters that end a document or start an argument:
    ``\\input{/etc/hostname}`` reads a file, ``\\end{verbatim}`` closes the
    block the coordinates are wrapped in, ``$``/``&``/``_``/``^``/``#``
    break or comment out the rest of the line.
    """
    return str(text).translate(_TEX_ESCAPE)


def formula_to_latex(formula: str, escape=None) -> str:
    """Molecular formula in LaTeX math: digits become _{n}, a trailing
    charge like 2+ becomes $^{2+}$.

    TEXT is escaped before any markup is added. Without it a hostile
    formula was a LaTeX-injection primitive in three ways:
    ``\\input{/etc/hostname}`` read a file into the PDF, ``\\end{verbatim}``
    closed the block the export wraps coordinates in, and ``$`` or ``{}``
    broke the surrounding math. A hostile ``initial.xyz`` reached all three,
    because the formula is built from a coordinate file's first column.

    ``escape`` defaults to :func:`tex_escape`, which is what makes every
    call safe rather than the ones a caller remembered: the parameter exists
    only so a caller with its own rule can supply it, and the default is the
    tree's single rule.
    """
    import re
    if not formula:
        return formula or ""
    esc = tex_escape if escape is None else escape
    text = esc(str(formula))
    m = re.search(r"(\d*[+-])$", text)
    body, charge = text, ""
    if m and m.group(1):
        body, charge = text[:m.start()], m.group(1)
    out = re.sub(r"(?<=[A-Za-z\)])((?:\d+)+)", r"$_{\1}$", body)
    if charge:
        out += "$^{" + charge + "}$"
    return out


def formula_to_richtext(formula: str):
    """Molecular formula as openpyxl rich text: list of (text, vertAlign).

    vertAlign 'subscript' for the index runs, None elsewhere; charges
    become 'superscript'.  Suitable for openpyxl CellRichText.
    """
    import re
    if not formula:
        return [(formula or "", None)]
    parts, i = [], 0
    for m in re.finditer(r"(?<=[A-Za-z\)])((?:\d+)+)|(\d*[+-]$)", formula):
        if m.start() > i:
            parts.append((formula[i:m.start()], None))
        if m.group(1):
            parts.append((m.group(1), "subscript"))
        else:
            parts.append((m.group(2), "superscript"))
        i = m.end()
    if i < len(formula):
        parts.append((formula[i:], None))
    return parts or [(formula, None)]


def _rdkit_bond_orders(sym, bonds, positions):
    """Bond orders via RDKit: metal-free graph, DetermineBondOrders,
    kekulize; mapped back to the original indices.

    Metals and their bonds are removed (the ligands become fragments);
    RDKit assigns orders from valences (charged fragments allowed, total
    charge 0); Kekulization produces the alternating aromatic pattern.
    Falls back to the valence heuristic on any failure.  Returns
    {(i, j): 2|3} over ORIGINAL indices; metal bonds are never upgraded.
    """
    try:
        from rdkit import Chem
        from rdkit.Chem import rdDetermineBonds
    except ImportError:
        return _infer_bond_orders(sym, bonds)
    metal = metal_symbols()
    keep = [i for i, s in enumerate(sym) if s not in metal]
    if len(keep) < 2:
        return _infer_bond_orders(sym, bonds)
    kset = set(keep)
    remap = {old: new for new, old in enumerate(keep)}
    rw = Chem.RWMol()
    for i in keep:
        rw.AddAtom(Chem.Atom(sym[i]))
    for i, j in bonds:
        if i in kset and j in kset:
            rw.AddBond(remap[i], remap[j], Chem.BondType.SINGLE)
    conf = Chem.Conformer(rw.GetNumAtoms())
    for n, o in enumerate(keep):
        conf.SetAtomPosition(n, tuple(float(x) for x in positions[o]))
    conf.SetId(0)
    rw.AddConformer(conf, assignId=True)
    mol = rw.GetMol()
    # The complex may be an anion/cation (e.g. 428: Co complex -1):
    # try small charges until one fits, else fall back.
    orders_ok = False
    for charge in (1, -1, 0, 2, -2, 3, -3, 4, -4):
        try:
            probe = Chem.Mol(mol)
            rdDetermineBonds.DetermineBondOrders(
                probe, charge=charge, allowChargedFragments=True)
            Chem.SanitizeMol(probe)
            Chem.Kekulize(probe)
            mol = probe
            orders_ok = True
            break
        except Exception:
            continue
    if not orders_ok:
        return _pyrazolate_complete(sym, bonds, taken=set(),
                                    matched=_infer_bond_orders(sym, bonds))
    upgrades = {}
    for b in range(mol.GetNumBonds()):
        bond = mol.GetBondWithIdx(b)
        name = str(bond.GetBondType())
        if name not in ("DOUBLE", "TRIPLE"):
            continue
        i = keep[bond.GetBeginAtomIdx()]
        j = keep[bond.GetEndAtomIdx()]
        upgrades[(i, j)] = 2 if name == "DOUBLE" else 3
    # Deprotonated pyrrole-type N (bonded to a metal plus exactly two
    # ring carbons, no H): the metal bond consumes its lone pair, so
    # its ring double bonds sit BETWEEN CARBONS - never C=N (user,
    # 428 pyrrole ligand).  Drop N doubles at such N; the adjacent C
    # keeps the alternation from its other edge.
    # SIX-membered rings are pyridine-type: the coordinated ring N
    # KEEPS its C=N double bond (removing it left pyridine rings with
    # 2 instead of 3 doubles, user report 106-138_108..113).  The drop
    # therefore applies only when the N sits in a FIVE-membered ring
    # (pyrrole/pyrazolate).  Ring membership is decided on the heavy-
    # atom graph by walking 3 and 4 steps back to the N itself.
    _METALS = metal_symbols()
    _neigh = {}
    for a, b in bonds:
        _neigh.setdefault(a, []).append(b)
        _neigh.setdefault(b, []).append(a)

    def _in_ring_of_size(atom, size, hops):
        """True if a cycle of length `size` returns to `atom` within
        `hops` heavy-atom steps (H and metals excluded from the walk)."""
        targets = {size}
        frontier = [(atom, frozenset())]
        for _ in range(hops):
            nxt = []
            for node, path in frontier:
                for k in _neigh.get(node, ()):
                    if sym[k] in _METALS or sym[k] == "H":
                        continue
                    if k in path:
                        continue
                    if k == atom and len(path) + 1 == size:
                        return True
                    nxt.append((k, path | {node}))
            frontier = nxt
        return False

    drop = set()
    for atom, ns in _neigh.items():
        # Target the metal-coordinated deprotonated N: it must have a
        # metal neighbour, no H, and exactly two ring-carbon neighbours,
        # and sit in a five-membered ring (pyrrolate); a pyridine-type
        # N in a six-membered ring keeps its C=N double bond.
        if sym[atom] != "N" or not any(sym[k] in _METALS for k in ns):
            continue
        hs = [k for k in ns if sym[k] == "H"]
        cs = [k for k in ns if sym[k] == "C"]
        if len(hs) == 0 and len(cs) == 2 \
                and _in_ring_of_size(atom, 5, 4):
            for k in ns:
                if sym[k] != "H":
                    drop.add(tuple(sorted((atom, k))))
    upgrades = {pair: o for pair, o in upgrades.items()
                if pair not in drop}
    # DetermineBondOrders can hand a coordinating heteroatom TWO double
    # bonds (pyridine N drawn as an N+ fragment: N= and =N).  A valid
    # kekule structure is a MATCHING: every atom sits in at most one
    # double bond.  Greedy shortest-first matching: accept a candidate
    # if neither endpoint is taken yet; this keeps the true C=N/C=C
    # (shorter) bonds and repairs the alternation (user report 428).
    import numpy as _np
    def _len(pair):
        d = positions[pair[0]] - positions[pair[1]]
        return float(_np.sqrt(d @ d))
    # Metal-ligand bonds are dative: they consume a valence of the
    # ligand atom.  DetermineBondOrders sees only the metal-stripped
    # fragment, so a ligand atom that carries the metal in the FULL
    # graph got its order assigned WITHOUT that bond.  For a thiolate
    # S (metal + ring-C) that produced a quinoid "C=S" to the ring
    # (user report class C, 11-14).  But a blanket drop would also
    # strip the pyridine C=N the metal-coordinated ring N must keep
    # (class A fix).  The precise rule: drop an upgrade only when the
    # atom would become OVERVALENT in the full graph - its heavy-atom
    # degree there (metal bonds included) already reaches its normal
    # valence, so a double bond has no valence left to use.
    _MET = metal_symbols()
    _VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "P": 3, "Si": 4, "B": 3}
    _nb_full = {}
    for a, b in bonds:
        _nb_full.setdefault(a, []).append(b)
        _nb_full.setdefault(b, []).append(a)

    def _overvalent(atom):
        # A ligand atom bonded to the metal got its fragment order
        # assigned WITHOUT the dative bond: a thiolate S (metal +
        # ring-C) rendered with a quinoid C=S into the ring (class C,
        # 11-14).  An upgrade on a metal-bound atom is dropped - its
        # valence is spent on the dative bond.
        # Exemption: a metal-coordinated pyridine-type ring N (metal +
        # two ring carbons, no H) keeps its C=N; donating the lone
        # pair leaves N+ with the double bond intact (class A, user
        # report 106-138_108..113).
        if any(sym[k] in _MET for k in _nb_full.get(atom, ())):
            if sym[atom] == "N":
                ns = _nb_full.get(atom, ())
                cs = [k for k in ns if sym[k] == "C"]
                hs = [k for k in ns if sym[k] == "H"]
                if len(cs) == 2 and not hs:
                    return False
            return True
        # No metal bond: the fragment order already includes every
        # valence the atom has in the full graph - hypervalent S/P
        # (sulfonate S=O, phosphate) are drawn as RDKit assigned them.
        return False

    upgrades = {pair: o for pair, o in upgrades.items()
                if not (_overvalent(pair[0]) or _overvalent(pair[1]))}
    taken = set()
    matched = {}
    for pair in sorted(upgrades, key=_len):
        i, j = pair
        if i in taken or j in taken:
            continue
        matched[pair] = upgrades[pair]
        taken.add(i)
        taken.add(j)

    # Pyrazolate rings: a metal-coordinated 5-ring with adjacent N-N
    # and three carbons needs exactly TWO doubles on its ring edges,
    # neither on the N-N edge nor at the coordinated N (its valence is
    # spent on the dative bond).  The fragment sweep often spends the
    # ring's valence elsewhere (user report 106-138_111: 1 of 2
    # doubles), so the two missing doubles are added greedily on the
    # still-unmatched ring edges (carbon-carbon edges preferred over
    # C-N edges).  Runs on EVERY return path (see _pyrazolate_complete).
    return _pyrazolate_complete(sym, bonds, taken=taken, matched=matched)


def _pyrazolate_complete(sym, bonds, taken, matched):
    """Add missing pyrazolate ring doubles; shared by all return paths.

    A metal-coordinated pyrazolate 5-ring (adjacent N-N, three C) needs
    two doubles on its ring edges, neither on the N-N edge nor at the
    coordinated N.  ``matched`` is mutated in place and returned.
    """
    metal = metal_symbols()
    _nb_full = {}
    for a, b in bonds:
        _nb_full.setdefault(a, []).append(b)
        _nb_full.setdefault(b, []).append(a)
    for ring in _find_rings(sym, bonds):
        if len(ring) != 5:
            continue
        ns = [k for k in ring if sym[k] == "N"]
        cs = [k for k in ring if sym[k] == "C"]
        if len(ns) != 2 or len(cs) != 3:
            continue
        # N-N adjacent pair identifies the pyrazole; skip pyrrole
        # (N not adjacent) - those keep the pyrrolate drop rule above.
        edges = list(zip(ring, ring[1:] + ring[:1]))
        if not any({a, b} == set(ns) for a, b in edges):
            continue
        # The ring is pyrazolate only when one N coordinates the metal
        # (its lone pair is donated, the ring is an anion): an unbound
        # neutral pyrazole already renders correctly.
        if not any(any(sym[k] in metal for k in _nb_full.get(n, ()))
                   for n in ns):
            continue
        # Pyrazolate kekule: one C=N double at the UNBOUND (deprotonated)
        # N - its lone pair is in the pi system - and one C=C; the
        # coordinated N stays single (its valence is spent on the dative
        # bond).  Only when the unbound N carries an H (neutral pyrazole)
        # do both doubles go on the C-C edges instead.  Existing ring
        # doubles are rebuilt from scratch: they are removed and their
        # atoms freed ONLY if those atoms carry no double outside the
        # ring.
        coord_n = next(n for n in ns
                       if any(sym[k] in metal for k in _nb_full.get(n, ())))
        ring_edges = {(min(a, b), max(a, b)) for a, b in edges}
        outside = {}
        for a, b in bonds:
            p = (min(a, b), max(a, b))
            if p[0] in ring and p[1] in ring:
                continue
            outside.setdefault(p[0], set()).add(p[1])
            outside.setdefault(p[1], set()).add(p[0])
        out_dbl = {a for a in ring
                   if any(matched.get((min(a, o), max(a, o))) for o in
                          outside.get(a, ()))}
        for p in ring_edges:
            if matched.get(p):
                del matched[p]
                for x in p:
                    if x not in out_dbl:
                        taken.discard(x)
        # Doubles: neutral pyrazole (unbound N carries an H) -> both
        # doubles on the C-C edges; pyrazolate -> one C=N at the unbound
        # N and one C=C.  The N-C edge to the unbound N is ring edges[?]:
        # pick the ring edge that joins an N (not coord_n) with a C.
        nb_full = _nb_full
        unbound_ns = [n for n in ns if n != coord_n]
        has_h = any(sym[k] == "H" for o in unbound_ns
                    for k in nb_full.get(o, ()))
        cand = [(min(a, b), max(a, b)) for a, b in edges
                if sym[a] == "C" and sym[b] == "C"]
        if has_h:
            for p in cand[:2]:
                matched[p] = 2
                taken.add(p[0])
                taken.add(p[1])
        else:
            for un in unbound_ns:
                nc = [(min(a, b), max(a, b)) for a, b in edges
                      if a == un and sym[b] == "C" or b == un and sym[a] == "C"]
                if nc:
                    matched[nc[0]] = 2
                    taken.add(nc[0][0])
                    taken.add(nc[0][1])
                    break
            for p in cand:
                if p[0] in taken or p[1] in taken:
                    continue
                matched[p] = 2
                taken.add(p[0])
                taken.add(p[1])
                break
    return matched


def _len_orig(sym, bonds, pair):
    """Edge length helper for _pyrazolate_complete (no positions here:
    prefer carbon-carbon edges; equal rank keeps insertion order)."""
    return 0.0 if (sym[pair[0]] == "C" and sym[pair[1]] == "C") else 1.0


def _infer_bond_orders(sym, bonds, rotated_pos=None):
    """Assign bond orders from valence deficits (heuristic, no charges).

    Each heavy atom gets its typical valence (C 4, N 3, O 2, S 2, ...);
    every single bond consumes one bond from each partner.  Deficits are
    filled greedily: two atoms each missing >=2 bonds form a double bond,
    missing >=3 a triple bond.  Metals and H never take multiple bonds.
    Returns {(i, j): 2|3} for the bonds upgraded.
    """
    import collections
    _VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "P": 3, "Si": 4, "B": 3}
    order = collections.defaultdict(int)   # per-atom bonds consumed
    upgrades = {}
    for i, j in bonds:
        order[i] += 1
        order[j] += 1
    # Metal bonds are dative and do not consume organic valence: a
    # pyridine N coordinated to Fe still has its valence 3 available,
    # so the C=N of the ring is recognised again (same for fluorenyl).
    _METAL = metal_symbols()
    need = {}
    for i, s in enumerate(sym):
        v = _VALENCE.get(s)
        if v is None or s == "H" or s in _METAL:
            continue
        # H bonds DO consume valence (a CH2 carbon has none left);
        # only metal bonds are dative and skipped.
        used = sum(1 for i2, j2 in bonds
                   if (i2 == i or j2 == i) and sym[i2] not in _METAL
                   and sym[j2] not in _METAL)
        need[i] = max(0, v - used)
    # Aromatic/ring alternating bonds leave BOTH partners one short
    # (pyridine C=N, benzene C=C, fluorenyl), so single-deficit pairs
    # upgrade to double as well; higher deficits stay greedy.
    def bond_length(i, j):
        if rotated_pos is None:
            return 0.0
        import numpy
        di = rotated_pos[i] - rotated_pos[j]
        return float(numpy.sqrt(di @ di))

    # At most ONE double bond per atom: in a pyridine ring every C is
    # one bond short, and the greedy all-pairs pass drew double lines
    # on adjacent ring bonds (wrong alternation, user report 406).
    # One double bond per atom, preferring larger deficits and shorter
    # bonds (true C=N/C=C are shorter than their single neighbours),
    # reproduces the alternating pattern.
    # Only TWO situations deserve a drawn double bond:
    # 1. both partners sit in a common ring (aromatic alternation -
    #    pyridine C=N/C=C, benzene, fluorenyl).  Ring bonds are found
    #    with a simple cycle search over the bond graph.
    # 2. a short C=O carbonyl (bond < 1.30 A; a hydroxyl C-OH is
    #    ~1.36 A and stays single - its O is labeled OH instead).
    # Everything else (bridging single bonds, long C-N links) must NOT
    # be doubled even when both ends are one bond short - the greedy
    # all-pairs rule drew double lines everywhere (user report 406).
    METAL = metal_symbols()
    # Chelate rings through the metal are coordination, not aromatic -
    # their bonds must never be doubled.
    rings = [r for r in _find_rings(sym, bonds)
             if not any(sym[a] in METAL for a in r)]
    in_same_ring = {}
    for ring in rings:
        rset = set(ring)
        for a in ring:
            for b in ring:
                if a < b:
                    in_same_ring[(a, b)] = True
    atom_upgraded = set()
    candidates = []
    for i, j in bonds:
        if i not in need or j not in need:
            continue
        if i in atom_upgraded or j in atom_upgraded:
            continue
        deficit = min(need[i], need[j])
        length = bond_length(i, j)
        carbonyl = ({sym[i], sym[j]} == {"C", "O"} and length < 1.30)
        if (i, j) not in in_same_ring and not carbonyl:
            continue
        candidates.append((deficit, -length, i, j))
    candidates.sort(reverse=True)
    for deficit, _neglen, i, j in candidates:
        if deficit >= 3:
            upgrades[(i, j)] = 3
            need[i] -= 3; need[j] -= 3
        elif deficit >= 1:
            upgrades[(i, j)] = 2
            need[i] -= 1; need[j] -= 1
        atom_upgraded.add(i)
        atom_upgraded.add(j)
    return upgrades


def _find_rings(sym, bonds):
    """Small rings (<= 8 atoms) of the bond graph, as index tuples.

    Simple DFS cycle detection over heavy-atom bonds; returns each
    shortest cycle once.  Good enough to mark aromatic systems.
    """
    import collections
    adj = collections.defaultdict(set)
    for i, j in bonds:
        if sym[i] != "H" and sym[j] != "H":
            adj[i].add(j)
            adj[j].add(i)
    rings = []
    seen = set()
    for start in adj:
        # BFS shortest cycle through start via each neighbour pair.
        for n1 in adj[start]:
            for n2 in adj[start]:
                if n1 >= n2:
                    continue
                # shortest path n1 -> n2 not through start
                prev = {start: None}
                queue = collections.deque([n1])
                dist = {n1: 0}
                parent = {}
                while queue:
                    cur = queue.popleft()
                    if cur == n2:
                        break
                    for nb in adj[cur]:
                        if nb == start:
                            continue
                        if nb not in dist:
                            dist[nb] = dist[cur] + 1
                            parent[nb] = cur
                            queue.append(nb)
                if n2 in dist and dist[n2] <= 7:
                    path = [n2]
                    while path[-1] != n1:
                        path.append(parent[path[-1]])
                    cycle = tuple(sorted(path + [start]))
                    if cycle not in seen and len(cycle) <= 8:
                        seen.add(cycle)
                        rings.append(cycle)
    return rings


def _render_skeleton(sym, rotated, bonds, size,
                     bond_orders=None, fmt="png", colored=False):
    """Wireframe of the rotated structure in RDKit-2D style (PNG bytes).

    Same geometry as the ball-and-stick column (positions kept, no
    snapping to ideal bond lengths): bonds as black lines - H-bonds thin,
    heavy-atom bonds thick - atom symbols drawn inside gaps, H symbols
    suppressed so it reads like a skeletal formula.
    """
    import numpy
    import matplotlib.pyplot as plt
    import matplotlib.patches as mpatches
    from matplotlib.backends.backend_agg import FigureCanvasAgg
    from io import BytesIO

    radii = numpy.array([_XYZ_RADII.get(s, _XYZ_RADIUS_DEFAULT) for s in sym])
    # Headroom framing: cover outermost atoms PLUS their display radii,
    # else carbonyl O (428) or balls (434) clip at the frame edge.
    disp = 0.55 * radii
    cx, cy = (0.5 * (rotated[:, 0].max() + rotated[:, 0].min()),
              0.5 * (rotated[:, 1].max() + rotated[:, 1].min()))
    rmax = float(disp.max())
    scale = size / (2.0 * (max(abs(rotated[:, 0] - cx).max() + rmax,
                               abs(rotated[:, 1] - cy).max() + rmax)))
    rotated = rotated - numpy.array([cx, cy] + [0.0]
                            * (rotated.shape[1] - 2))
    fig = plt.figure(figsize=(size / 100, size / 100), dpi=100)
    FigureCanvasAgg(fig)
    ax = fig.add_axes([0, 0, 1, 1])
    ax.set_axis_off()
    half = 0.5 * size / scale
    ax.set_xlim(-half, half)
    ax.set_ylim(-half, half)
    ax.set_aspect("equal")

    is_h = numpy.array([s == "H" for s in sym])
    heavy_bonds = [(i, j) for i, j in bonds if not (is_h[i] or is_h[j])]
    h_bonds = [(i, j) for i, j in bonds if (is_h[i] or is_h[j])]

    # A double/triple bond REPLACES its base line: the parallel lines
    # must sit visibly beside each other.  With lw 1.8 a 0.06 A offset
    # hides entirely under the base line (bug: upgrades were computed
    # and drawn but invisible).
    _dbl = {tuple(sorted(p)) for p in bond_orders} if bond_orders else set()
    # Metal-ligand bonds are drawn thinner and grey (user report 2026-11-21,
    # Aufgabe 5): they are dative bonds and must read as different from the
    # covalent ligand skeleton.
    _MET = metal_symbols()
    for i, j in heavy_bonds:
        if tuple(sorted((i, j))) in _dbl:
            continue
        is_metal_bond = sym[i] in _MET or sym[j] in _MET
        ax.plot([rotated[i][0], rotated[j][0]],
                [rotated[i][1], rotated[j][1]],
                color="0.45" if is_metal_bond else "black",
                lw=1.0 if is_metal_bond else 1.8,
                solid_capstyle="round", zorder=1)
    for i, j in h_bonds:
        ax.plot([rotated[i][0], rotated[j][0]],
                [rotated[i][1], rotated[j][1]],
                color="black", lw=0.8, solid_capstyle="round", zorder=1)

    # Skeletal convention: C is implicit (never labelled), only
    # heteroatoms (+ metals) get a white gap and a symbol.  H labelled
    # only when show_h is on.
    _implicit = {"C"}
    # A terminal, single-bonded O carries its proton in these
    # complexes (acid OH / ester O-alkyl chain end): label it "OH"
    # instead of a bare "O" (user request, 406).
    _degree = [0] * len(sym)
    _dbl_here = {tuple(sorted(p)) for p in (bond_orders or {})}
    for i, j in bonds:
        _degree[i] += 1
        _degree[j] += 1
    zcol = rotated[:, 2] if rotated.shape[1] > 2 else numpy.zeros(len(sym))
    for idx in numpy.argsort(zcol):
        s = sym[idx]
        if s == "H":
            continue  # heteroatom protons were kept by the caller; C-H are gone
        # Formal charges from valence + REAL proton count (never an
        # invented H): nitro (N+ with one =O and one -O), carboxylate
        # / phenolate / sulfonate anions (-O), N-oxide, pyridinium-N.
        # O without a real proton never gains an H label (classes E/F).
        _nbidx = [b if a == idx else a for a, b in bonds if idx in (a, b)]
        _h_here = sum(1 for k in _nbidx if sym[k] == "H")
        _ord_here = [bond_orders.get((min(idx, k), max(idx, k)), 1)
                     for k in _nbidx if sym[k] != "H"]
        _vsum = sum(_ord_here) + _h_here
        _deg_heavy = len(_ord_here)
        if s == "N" and _deg_heavy == 3 and sum(1 for o in _ord_here
                                                if o >= 2) == 1 \
                and any(sym[k] == "O" and bond_orders.get(
                    (min(idx, k), max(idx, k)), 1) == 1
                        and not any(k in (a, b) and sym[b if a == k else a]
                                    == "H" for a, b in bonds)
                        for k in _nbidx):
            s = "N+"
        elif s == "O" and _deg_heavy == 1 and _h_here == 0:
            _o_on_dbl = any(_ord_here[i] >= 2 for i in range(len(_ord_here))) \
                if _ord_here else False
            if not _o_on_dbl:
                s = "O-"
        if s == "O" and _degree[idx] <= 1:
            # A carbonyl O (double bond to its only neighbour) must
            # NOT be labeled OH - only a single-bonded hydroxyl O
            # carries the proton.
            on_double = any(
                idx in (a, b) and tuple(sorted((a, b))) in _dbl_here
                for a, b in bonds)
            # The OH/HO label requires a REAL proton on the O.  A
            # deprotonated terminal O (carboxylate O-, nitro O, phenolate
            # drawn as terminal) has no H; forcing "OH" onto it invented
            # hydrogens (user report classes E/F: "HO-N=O" on nitro,
            # "HO-CH" in the oxalyl region).
            _has_h = any(idx in (a, b) and sym[b if a == idx else a] == "H"
                         for a, b in bonds)
            if not on_double and _has_h:
                # Direction along the O-C bond, not global x: the
                # partner sits at the other end of the O's only bond.
                # The label reads away from the partner: when the C
                # sits to the right of the O the text goes left of the
                # O, so it must read "HO" (and vice versa).
                _pc = next((j if i == idx else i) for i, j in bonds
                           if idx in (i, j))
                s = "HO" if rotated[idx][0] < rotated[_pc][0] else "OH"
        if s in _implicit:
            continue
        x, y = rotated[idx][0], rotated[idx][1]
        r_data = radii[idx] * scale * 0.55 / size * (2 * half)
        ax.add_patch(mpatches.Circle(
            (x, y), r_data, facecolor="white", edgecolor="none", zorder=2))
        ax.text(x, y, s, ha="center", va="center", fontsize=11,
                color=(colored and _XYZ_COLORS.get(s, "black")
                       or "black"), zorder=3)
    # Double / triple bonds: parallel offset lines per order.
    if bond_orders:
        import math
        for (i, j), order in bond_orders.items():
            if order < 2 or order > 3:
                continue
            x1, y1 = rotated[i][0], rotated[i][1]
            x2, y2 = rotated[j][0], rotated[j][1]
            dx, dy = x2 - x1, y2 - y1
            length = math.hypot(dx, dy) or 1.0
            nx, ny = -dy / length, dx / length
            gap = 0.10 * length if order == 2 else 0.22 * length
            style = dict(color="black", lw=1.2,
                         solid_capstyle="round", zorder=1)
            if order == 2:
                offs = (gap / 2, -gap / 2)
            else:
                offs = (0.0, gap, -gap)  # middle + two outer
            for off in offs:
                ax.plot([x1 + nx * off, x2 + nx * off],
                        [y1 + ny * off, y2 + ny * off], **style)
    buf = BytesIO()
    fig.savefig(buf, format=fmt, dpi=100)
    plt.close(fig)
    return buf.getvalue()


def optimize_view_direction(sym, pts3d, bonds, n_samples: int = 500):
    """Fibonacci-sphere search for the least-overlapping camera direction.

    Samples ~500 directions (Fibonacci sphere) plus the three PCA axes;
    scores each by projected atom overlap and bond crossings and breaks
    ties by the larger projected area.  Returns the view unit vector.
    """
    import numpy
    pts3d = numpy.asarray(pts3d, dtype=float)
    radii = numpy.array([_XYZ_RADII.get(s, _XYZ_RADIUS_DEFAULT)
                         for s in sym])
    # Fibonacci sphere directions.
    i = numpy.arange(n_samples, dtype=float) + 0.5
    phi = numpy.pi * (3.0 - numpy.sqrt(5.0))
    z = 1.0 - 2.0 * i / n_samples
    r = numpy.sqrt(numpy.maximum(0.0, 1.0 - z * z))
    dirs = numpy.stack([r * numpy.cos(phi * i), r * numpy.sin(phi * i), z],
                       axis=1)
    # PCA axes as candidates: the inertia-view (smallest extent on z) and
    # the two neighbours.
    pts3d_c = pts3d - pts3d.mean(axis=0)
    cov = (pts3d_c * 1.0).T @ pts3d_c  # unweighted for extent ordering
    try:
        _w, vecs = numpy.linalg.eigh(cov)
    except numpy.linalg.LinAlgError:
        vecs = numpy.eye(3)
    for k in range(3):
        dirs = numpy.vstack([dirs, vecs[:, k]])

    # Precompute pairwise projected data once per direction; scoring is
    # vectorized.  Bond-crossing penalty: count segment intersections.
    def total_score(view):
        helper = numpy.array([1.0, 0.0, 0.0])
        if abs(view[0]) > 0.9:
            helper = numpy.array([0.0, 1.0, 0.0])
        x = numpy.cross(view, helper)
        x /= numpy.linalg.norm(x)
        y = numpy.cross(view, x)
        px, py = pts3d_c @ x, pts3d_c @ y
        dx = px[:, None] - px[None, :]
        dy = py[:, None] - py[None, :]
        d = numpy.sqrt(dx * dx + dy * dy)
        iu = numpy.triu_indices(len(sym), 1)
        sums = 0.8 * (radii[:, None] + radii[None, :])
        overlap = numpy.maximum(0.0, sums[iu] - d[iu])
        s = float(overlap.sum())
        # Crossing bonds in projection: segment intersection test.
        cross = 0
        for a, b in bonds:
            for c, d2 in bonds:
                if len({a, b} & {c, d2}) == 1:
                    # 2D segment intersection (cross products).
                    p0, p1 = (px[a], py[a]), (px[b], py[b])
                    q0, q1 = (px[c], py[c]), (px[d2], py[d2])
                    d1 = (p1[0] - p0[0], p1[1] - p0[1])
                    d2v = (q1[0] - q0[0], q1[1] - q0[1])
                    denom = d1[0] * d2v[1] - d1[1] * d2v[0]
                    if abs(denom) < 1e-12:
                        continue
                    t = ((q0[0] - p0[0]) * d2v[1]
                         - (q0[1] - p0[1]) * d2v[0]) / denom
                    u = ((q0[0] - p0[0]) * d1[1]
                         - (q0[1] - p0[1]) * d1[0]) / denom
                    if 0.02 < t < 0.98 and 0.02 < u < 0.98:
                        cross += 1
        area = float(numpy.ptp(px) * numpy.ptp(py))
        return s + 2.0 * cross, area

    best = None
    for k in range(dirs.shape[0]):
        sc, area = total_score(dirs[k])
        if best is None or sc < best[0] or (sc == best[0] and area > best[1]):
            best = (sc, area, dirs[k])
    return best[2]


def optimized_3d_png_bytes(calc_dir: str, size: int = 320, show_h=False,
                           fmt="png"):
    """Structure view with the camera direction optimized for least overlap,

    drawn in the style of the dashboard 3Dmol viewer: small van-der-Waals
    spheres (scale 0.28) on thick bonds (0.11 A radius), Jmol palette.
    ~500 Fibonacci-sphere directions (+ the three PCA axes) are scored for
    projected atom overlap and bond crossings, the best faces the camera.
    Returns None on any failure.
    """
    atoms = _parse_xyz(calc_dir)
    if not atoms:
        return None
    try:
        import numpy
        import matplotlib
        matplotlib.use("Agg")
    except ImportError:
        return None
    sym = [a[0] for a in atoms]
    pts = numpy.array([[a[1], a[2], a[3]] for a in atoms])
    cov = [_xyz_cov(s) for s in sym]
    bonds = _detect_bonds(sym, cov, pts)
    try:
        view = optimize_view_direction(sym, pts, bonds)
    except Exception:
        return None
    # Rotate onto that view: z-axis along the view vector.
    z = numpy.asarray(view, dtype=float)
    z /= numpy.linalg.norm(z)
    helper = numpy.array([1.0, 0.0, 0.0])
    if abs(z[0]) > 0.9:
        helper = numpy.array([0.0, 1.0, 0.0])
    x = numpy.cross(z, helper)
    x /= numpy.linalg.norm(x)
    y = numpy.cross(z, x)
    pts_c = pts - pts.mean(axis=0)
    rotated = numpy.stack([pts_c @ x, pts_c @ y, pts_c @ z], axis=1)
    # Dashboard viewer style: small spheres on thick sticks
    # (molecule_viewer.py DEFAULT_3DMOL_ATOM_SCALE=0.28,
    # DEFAULT_3DMOL_BOND_RADIUS=0.11 vs. the classic 0.8/1.4 here).
    if not show_h:
        is_h = numpy.array([s == "H" for s in sym])
        keep = [i for i in range(len(sym)) if not is_h[i]]
        keepset = set(keep)
        remap = {old: new for new, old in enumerate(keep)}
        sym = [sym[i] for i in keep]
        rotated = rotated[keep]
        bonds = [(remap[i], remap[j]) for i, j in bonds
                 if i in keepset and j in keepset]
    return _render_ball_stick(sym, rotated, bonds, size,
                              atom_scale=0.55, bond_lw=3.2, fmt=fmt)


def rss_metrics(calc_dir: str) -> Dict[str, Any]:
    """RSS energetics: E(2.0 A) vs E(3.5 A) plus shape around the bound point.

    These are ELECTRONIC energies from the relaxed scan, i.e. a dE and not a
    dG: no thermal or entropic term enters the number. The wording below
    therefore says "lower/higher" (or "binding pays off / costs"), never
    "exergonic/endergonic" -- a free-energy word on a dE is a claim the
    calculation does not support, and a reader who takes it as a dG has a
    wrong delta G in a paper.

    The unbound reference is 3.5 A, not 4.0 A: at 4.0 A the curve is already
    near a plain minimum and the sign of the difference mislabels a
    coordination that costs energy.  3.5 A is still on the descending branch,
    so ``delta = E(2.0) - E(3.5)`` answers "does binding pay off" cleanly.

    When the delta is positive (binding costs energy) the bound point can
    still be a true local minimum or sit on a shoulder/saddle.  The shape is
    judged from the neighbourhood (1.7 ... 2.3 A): if E rises on both sides
    of 2.0 A, it is a minimum; if it falls monotonically towards 2.0 A from
    above while the short side keeps falling, it reads as "no clear minimum
    (saddle/shoulder)".
    """
    points = parse_rss_dat(calc_dir)
    result: Dict[str, Any] = {}
    if not points:
        return result
    # Keep the first sweep only: distances decreasing from 4.0 A.
    sweep: List[tuple] = []
    prev = None
    for dist, energy in points:
        if prev is not None and dist > prev + 1e-9:
            break
        sweep.append((dist, energy))
        prev = dist
    if not sweep:
        sweep = points

    by_dist = {round(d, 4): e for d, e in sweep}
    ref = by_dist.get(round(RSS_REF_DISTANCE, 4))
    bound = by_dist.get(round(RSS_BOUND_DISTANCE, 4))
    if ref is None or bound is None:
        return result

    delta_ha = bound - ref
    result["rss_delta_kj"] = round(delta_ha * HARTREE_KJ_MOL, 2)
    # The VALUES stay as they are (consumers and tests depend on them); only
    # the meaning is stated correctly: this is an electronic dE, so a
    # negative delta means the bound geometry is LOWER in electronic energy.
    result["rss_direction"] = ("exergonic" if delta_ha < 0
                            else "endergonic")
    result["rss_points"] = len(sweep)

    # Shape judgement around the bound point (only meaningful endergonic;
    # reported either way so the table stays complete).
    neighbours = {}
    for d in RSS_SHAPE_DISTANCES:
        e = by_dist.get(round(d, 4))
        if e is not None:
            neighbours[d] = e
    # Shape judgement per user specification (2026-10-30):
    # exergonic -> "global minimum"; endergonic -> E(2.1 A):
    # higher than E(2.0 A) -> "local minimum", else no minimum.
    # The old left/right neighbourhood criteria are retired.
    shape = None
    if result.get("rss_direction") == "exergonic":
        shape = "global minimum"
    elif result.get("rss_direction") == "endergonic":
        e_20 = by_dist.get(round(RSS_BOUND_DISTANCE, 4))
        e_21 = by_dist.get(round(RSS_BOUND_DISTANCE + 0.1, 4))
        if e_20 is not None and e_21 is not None:
            shape = ("local minimum" if e_21 > e_20
                     else "no minimum")
    if shape:
        result["rss_shape"] = shape
    # Legacy columns kept: global minimum of the sweep (wherever it sits).
    window = [(d, e) for d, e in sweep if d < round(RSS_REF_DISTANCE, 4) - 0.05]
    if window:
        min_d, min_e = min(window, key=lambda p: p[1])
        result["rss_min_distance"] = round(min_d, 3)
        result["rss_min_delta_kj"] = round(
            (min_e - ref) * HARTREE_KJ_MOL, 2)
    tight = [
        (d, e) for d, e in sweep if RSS_MIN_WINDOW[0] <= d <= RSS_MIN_WINDOW[1]
    ]
    if tight:
        t_d, t_e = min(tight, key=lambda p: p[1])
        result["rss_tight_min_distance"] = round(t_d, 3)
        result["rss_tight_delta_kj"] = round(
            (t_e - ref) * HARTREE_KJ_MOL, 2)
    return result


def extract(calc_dir: str, metric_ids: List[str]) -> Dict[str, Any]:
    """Extract the requested metrics from one calculation folder.

    Returns ``{metric_id: value}``; absent quantities are omitted.
    """
    data = _load_delfin_data(calc_dir)
    wanted = set(metric_ids)
    out: Dict[str, Any] = {}
    if data is None:
        # No DELFIN_Data.json: still offer RSS + PNGs which need no JSON.
        if wanted & {"rss_min_distance", "rss_delta_kj", "rss_direction",
                     "rss_shape", "rss_min_delta_kj",
                     "rss_tight_min_distance", "rss_tight_delta_kj"}:
            out.update(rss_metrics(calc_dir))
        if "rss_pngs" in wanted:
            out["rss_pngs"] = list_rss_pngs(calc_dir)
        return out

    # Extractor that scans the ORCA inputs of a calculation for
    # ``%scf BrokenSym ... end`` lines, keyed by state.  Defined here so
    # extract() and the tests share one source of truth.
    def broken_sym_map() -> Dict[str, str]:
        found: Dict[str, str] = {}
        try:
            inps = sorted(glob.glob(os.path.join(calc_dir, "*.inp")))
        except OSError:
            return found
        for inp in inps:
            stem = os.path.splitext(os.path.basename(inp))[0]
            try:
                with open(inp, "r", encoding="utf-8", errors="replace") as fh:
                    for line in fh:
                        if "brokensym" in line.lower():
                            found[stem] = line.strip()
                            break
            except OSError:
                continue
        return found

    meta = data.get("metadata") or {}
    rp = _redox(data) or {}

    def want(mid: str) -> bool:
        return mid in wanted

    if want("method"):
        out["method"] = "/".join(
            str(meta.get(k, "?")) for k in
            ("functional", "basis_set", "solvent", "charge")
        )
    if want("redox_E_ox"):
        # Two decimals only: redox potentials carry no more precision than
        # the method supports.
        v = (rp.get("final") or {}).get("E_ox")
        out["redox_E_ox"] = round(v, 2) if isinstance(v, float) else v
    if want("redox_E_ox_2"):
        v = (rp.get("final") or {}).get("E_ox_2")
        out["redox_E_ox_2"] = round(v, 2) if isinstance(v, float) else v
    if want("redox_E_ox_3"):
        v = (rp.get("final") or {}).get("E_ox_3")
        out["redox_E_ox_3"] = round(v, 2) if isinstance(v, float) else v
    if want("redox_E_red"):
        v = (rp.get("final") or {}).get("E_red")
        out["redox_E_red"] = round(v, 2) if isinstance(v, float) else v
    if want("redox_E_red_2"):
        v = (rp.get("final") or {}).get("E_red_2")
        out["redox_E_red_2"] = round(v, 2) if isinstance(v, float) else v
    if want("redox_E_red_3"):
        v = (rp.get("final") or {}).get("E_red_3")
        out["redox_E_red_3"] = round(v, 2) if isinstance(v, float) else v
    if want("redox_E_ref"):
        out["redox_E_ref"] = rp.get("E_ref")
    if want("redox_method"):
        flags = rp.get("method_flags") or {}
        active = [k.lstrip("use_m") for k, v in flags.items() if v]
        out["redox_method"] = "+".join(active) if active else None
    if want("mult_ground"):
        out["mult_ground"] = _format_mult(
            _state_opt(data, "ground_state_S0"),
            broken_sym_map().get("initial"))
    if want("mult_oxidized"):
        out["mult_oxidized"] = _format_mult(
            _state_opt(data, "oxidized_state"),
            broken_sym_map().get("ox_step_1"))
    if want("mult_reduced"):
        out["mult_reduced"] = _format_mult(
            _state_opt(data, "reduced_state"),
            broken_sym_map().get("red_step_1"))
    if want("mult_reduced2"):
        red2 = (data.get("reduced_states") or {}).get("red_step_2")
        out["mult_reduced2"] = _format_mult(
            red2.get("optimization") if isinstance(red2, dict) else None,
            broken_sym_map().get("red_step_2"))
    if want("gibbs_ground"):
        thermo = (data.get("ground_state_S0") or {}).get("thermochemistry") or {}
        out["gibbs_ground"] = thermo.get("total_gibbs_free_energy_hartree")
    if want("gap_ground"):
        orbitals = (data.get("ground_state_S0") or {}).get("orbitals") or {}
        out["gap_ground"] = orbitals.get("gap_eV")
    for spin in ("alpha", "beta"):
        if want(f"gap_ground_{spin}"):
            orbitals = (data.get("ground_state_S0") or {}).get("orbitals") or {}
            # present only for an open-shell ground state
            out[f"gap_ground_{spin}"] = orbitals.get(f"gap_{spin}_eV")
    if want("converged_flags"):
        flags = []
        states = [("S0", data.get("ground_state_S0")),
                  ("ox", data.get("oxidized_state")),
                  ("red", data.get("reduced_state"))]
        for name, payload in states:
            opt = (payload or {}).get("optimization") if payload else None
            conv = opt.get("converged") if opt else None
            flags.append((name, conv))
        for prefix, mapping in (
            ("ox", data.get("oxidized_states") or {}),
            ("red", data.get("reduced_states") or {}),
        ):
            for step, payload in sorted(mapping.items()):
                opt = (payload or {}).get("optimization") or {}
                flags.append((f"{prefix}/{step}", opt.get("converged")))
        names_true = [n for n, c in flags if c is True]
        names_false = [n for n, c in flags if c is False]
        names_unknown = [n for n, c in flags if c is not True and c is not False]
        if not names_false and not names_unknown and names_true:
            out["converged_flags"] = "true"
        else:
            parts = ["false"]
            if names_false:
                parts.append("(" + ", ".join(names_false) + " false)")
            if names_unknown:
                # English in output text: this string reaches the exported
                # table and the LaTeX page, so a German word here is a wrong
                # language in a published document.
                parts.append("(" + ", ".join(names_unknown) + " unknown)")
            out["converged_flags"] = " ".join(parts)
    if wanted & {"rss_min_distance", "rss_delta_kj", "rss_direction",
                 "rss_shape", "rss_min_delta_kj",
                 "rss_tight_min_distance", "rss_tight_delta_kj"}:
        out.update(rss_metrics(calc_dir))
    if want("rss_pngs"):
        out["rss_pngs"] = list_rss_pngs(calc_dir)
    return out


def list_rss_pngs(calc_dir: str) -> List[Dict[str, str]]:
    """All PNGs under the relaxed surface scan dir, relative to calc_dir."""
    pattern = os.path.join(calc_dir, RSS_DIR, "*.png")
    rels = sorted(
        os.path.relpath(p, calc_dir) for p in glob.glob(pattern)
    )
    return [{"rel": rel, "abs": os.path.join(calc_dir, rel)} for rel in rels]


def rss_plot_pdf_bytes(calc_dir: str) -> Optional[bytes]:
    """Vector RSS plot from ``scan.relaxscanact.dat`` (PDF bytes).

    The scan PNGs in the calc dir are raster; the LaTeX export embeds
    this redrawn vector variant instead (crisp at any zoom).  Falls
    back to None when no scan data exists or the distances are not a
    simple scan (then the caller keeps the raster PNG).
    """
    points = parse_rss_dat(calc_dir)
    if len(points) < 2:
        return None
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    dist = [p[0] for p in points]
    e0 = points[0][1]
    conv = HARTREE_TO_KJ_MOL  # hartree -> kJ/mol, delfin.common.units
    rel = [(e - e0) * conv for _, e in points]
    fig, ax = plt.subplots(figsize=(6.4, 4.0), dpi=100)
    ax.plot(dist, rel, "o-", color="#1f77b4", markersize=3.5)
    ax.set_xlabel("Scan coordinate [Å]")
    ax.set_ylabel("ΔE [kJ/mol], rel. to first point")
    ax.set_title("Relaxed Surface Scan")
    ax.grid(True, alpha=0.3)
    fig.tight_layout()
    from io import BytesIO
    buf = BytesIO()
    fig.savefig(buf, format="pdf")
    plt.close(fig)
    return buf.getvalue()


def coordinates_page_lines(calc_dir: str) -> Optional[List[str]]:
    """Initial coordinates as text lines (symbol x y z per atom).

    Plain numeric text (no LaTeX markup): the caller runs it through
    \\texttt / verbatim so ORCA can re-read it directly.  None when no
    initial.xyz parses.
    """
    atoms = _parse_xyz(calc_dir)
    if not atoms:
        return None
    lines = []
    for sym, x, y, z in atoms:
        lines.append(f"{sym:<3s} {x:>14.8f} {y:>14.8f} {z:>14.8f}")
    return lines


# The redox stages DELFIN writes into a calculation folder. ``<stage>.inp``
# is that stage's INPUT -- its ``* xyz`` block carries the START geometry,
# the one the stage optimised FROM. ``<stage>.xyz`` is the optimised
# RESULT, written beside it the way the recovery path writes
# ``<base>.xyz`` (delfin.orca_recovery._continue_from_own_geometry). Reading
# the ``.inp`` and labelling it "optimised" published the starting structure
# under the result's name. S0 is not a stage file: its geometry is
# initial.xyz.
#
# The one list of stage names and their order: the dashboard's stage
# selector and its export column order read it from here.
REDOX_STAGES = ("ox_step_1", "ox_step_2", "ox_step_3",
                "red_step_1", "red_step_2", "red_step_3")


def _parse_xyz_file(path: str):
    """Atoms of a plain XYZ file -> [(symbol, x, y, z), ...] or None.

    The standard layout: an atom count on line 0, a comment on line 1,
    then the atoms. ORCA writes exactly this. Anything whose first column
    is not an element ends the block (see :func:`_parse_xyz`).
    """
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            lines = fh.read().splitlines()
    except OSError:
        return None
    atoms = []
    for line in lines[2:]:
        parts = line.split()
        if len(parts) >= 4 and is_element_symbol(parts[0]):
            try:
                atoms.append((parts[0], float(parts[1]),
                              float(parts[2]), float(parts[3])))
                continue
            except ValueError:
                pass
        if atoms:
            break
    return atoms or None


def _parse_orca_inp_xyz(path: str):
    """Atoms of an ORCA input's ``* xyz <charge> <mult>`` block.

    Returns [(symbol, x, y, z), ...] or None.  The per-atom trailing
    fields an ORCA input may carry (``NewGTO "def2-TZVP" end``) are
    ignored: only the first four columns are read.

    The first column is an allow-list check -- an input file is data from
    outside, and ``capitalize()`` let a hostile token through into the HTML
    and LaTeX exports. Use :func:`orca_inp_charge` for the declared charge.
    """
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            lines = fh.read().splitlines()
    except OSError:
        return None
    start = None
    for i, line in enumerate(lines):
        stripped = line.strip()
        if stripped.startswith("*") and "xyz" in stripped:
            start = i + 1
            break
    if start is None:
        return None
    atoms = []
    for line in lines[start:]:
        stripped = line.strip()
        if stripped.startswith("*"):
            break
        parts = stripped.split()
        if len(parts) < 4:
            continue
        if not is_element_symbol(parts[0]):
            continue
        try:
            atoms.append((parts[0], float(parts[1]),
                          float(parts[2]), float(parts[3])))
        except ValueError:
            continue
    return atoms or None


def orca_inp_charge(path: str) -> Optional[int]:
    """The charge declared by an ORCA input's ``* xyz <charge> <mult>``.

    ``None`` when the file has no such block or the token does not parse as
    a whole integer. This is the KNOWN charge of the structure -- the number
    the calculation was actually run at -- and it is what the structure
    export must use. Guessing the charge from a SMILES ("the spelling with
    the fewest brackets") is a different number whenever the complex is not
    neutral, and it silently changes the molecule.
    """
    try:
        with open(path, "r", encoding="utf-8", errors="replace") as fh:
            lines = fh.read().splitlines()
    except OSError:
        return None
    for line in lines:
        stripped = line.strip()
        if not (stripped.startswith("*") and "xyz" in stripped):
            continue
        for tok in stripped.split()[1:]:
            if tok.lower() in ("xyz", "xyzfile"):
                continue
            try:
                return int(tok)
            except ValueError:
                return None
    return None


def state_geometries(calc_dir: str) -> List[Dict[str, str]]:
    """Geometry of every redox stage the calculation holds.

    One entry per stage with a readable geometry, in the order DELFIN
    numbers its states: ``S0`` (initial.xyz), then ``ox_step_1``,
    ``ox_step_2``, ``ox_step_3``, ``red_step_1``, ``red_step_2``,
    ``red_step_3``. Each entry is ``{"stage", "xyz", "source", "label",
    "charge"}``:
    the block in the same plain numeric text
    :func:`coordinates_page_lines` produces, so a reader can paste it
    straight into an ORCA input.

    ``source`` says which file the coordinates came from, and ``label``
    says what they ARE. The optimised ``<stage>.xyz`` is preferred; when it
    is absent the stage's ``.inp`` is used and labelled ``"start geometry"``
    -- the geometry the stage optimised FROM, not its result. Reporting the
    start geometry under the result's name is a wrong number, not a
    cosmetic slip: for a relaxation that moves a bond by 0.2 A the two
    structures are different molecules at the same label.

    ``charge`` is the total charge the stage was computed at: the
    ``* xyz <charge> <mult>`` line of ``<stage>.inp`` (also when the
    coordinates come from ``<stage>.xyz``), DELFIN_Data.json
    ``metadata.charge`` for S0; None when neither says.  A SMILES derived
    from the geometry needs it to carry the right net charge.

    Empty list when the folder holds neither initial.xyz nor a stage.
    """
    entries: List[Dict[str, Any]] = []
    for stage in ("S0",) + REDOX_STAGES:
        atoms = None
        source = ""
        label = ""
        charge = None
        if stage == "S0":
            # S0 has no stage file at all; initial.xyz IS its geometry.
            atoms = _parse_xyz(calc_dir)
            if atoms:
                source = "initial.xyz"
                label = "start geometry"
                charge = _metadata_charge(_load_delfin_data(calc_dir))
        else:
            charge = orca_inp_charge(os.path.join(calc_dir, stage + ".inp"))
            optimised = os.path.join(calc_dir, stage + ".xyz")
            atoms = _parse_xyz_file(optimised)
            if atoms:
                source = stage + ".xyz"
                label = "optimised"
            else:
                atoms = _parse_orca_inp_xyz(
                    os.path.join(calc_dir, stage + ".inp"))
                if atoms:
                    source = stage + ".inp"
                    label = "start geometry"
        if not atoms:
            continue
        entries.append({
            "stage": stage,
            "xyz": "\n".join(
                f"{sym:<3s} {x:>14.8f} {y:>14.8f} {z:>14.8f}"
                for sym, x, y, z in atoms),
            "source": source,
            "label": label,
            "charge": charge,
        })
    return entries


#: calc_dir -> (signature of its geometry files, stage ids found there).
_RUN_STAGES_CACHE: Dict[str, Tuple[tuple, List[str]]] = {}
_RUN_STAGES_CACHE_MAX = 20000


def _geometry_file_signature(calc_dir: str) -> tuple:
    """(name, mtime_ns, size) of every file :func:`state_geometries` reads
    a stage from. One directory listing; nothing is opened."""
    names = {"initial.xyz"}
    for stage in REDOX_STAGES:
        names.update((stage + ".xyz", stage + ".inp"))
    sig = []
    with os.scandir(calc_dir) as entries:
        for entry in entries:
            if entry.name in names:
                st = entry.stat()
                sig.append((entry.name, st.st_mtime_ns, st.st_size))
    return tuple(sorted(sig))


def _run_stages(calc_dir: str) -> List[str]:
    """Stage ids :func:`state_geometries` reports for *calc_dir*, cached.

    Every rescan asks this for every discovered run; parsing each stage's
    coordinates again is what made the rescan slower. The answer is reused
    while the geometry files keep their names, mtimes and sizes, and is
    recomputed as soon as one is added, removed or rewritten.
    """
    sig = _geometry_file_signature(calc_dir)
    hit = _RUN_STAGES_CACHE.get(calc_dir)
    if hit is not None and hit[0] == sig:
        return list(hit[1])
    stages = [s["stage"] for s in state_geometries(calc_dir)]
    if len(_RUN_STAGES_CACHE) >= _RUN_STAGES_CACHE_MAX:
        _RUN_STAGES_CACHE.clear()
    _RUN_STAGES_CACHE[calc_dir] = (sig, stages)
    return list(stages)


def stage_ids_for_runs(calc_dirs) -> List[str]:
    """Stage ids at least one of *calc_dirs* holds, in DELFIN's own order.

    The one discovery both the dashboard's "Show stages" selector and its
    SMILES columns ask the same question with: a stage is offered because
    a run actually contains it, not because a fixed tuple names it. ``S0``
    (the initial structure) sorts first, further stages follow
    :data:`REDOX_STAGES`, and a stage that list does not name keeps its
    discovery place at the end -- an unfamiliar pack must still be
    selectable, not silently dropped.

    A folder that cannot be read is skipped, never fatal: one broken run
    must not empty the list for every other one. A run with no readable
    geometry contributes nothing; the caller decides what an empty answer
    means (the selector keeps its defaults when nothing was discovered).
    """
    seen: List[str] = []
    for path in calc_dirs or ():
        try:
            stages = _run_stages(str(path))
        except Exception:  # noqa: BLE001 - one unreadable run, not all
            continue
        for stage in stages:
            if stage not in seen:
                seen.append(stage)
    order = ["S0"] + list(REDOX_STAGES)
    return sorted(seen, key=lambda s: order.index(s)
                  if s in order else len(order))


def smiles_from_coordinate_block(block: str, charge: Optional[int] = None):
    """SMILES for a coordinate block in the printed text form.

    A redox stage's geometry is no longer a file of its own by the time
    an exporter sees it: :func:`state_geometries` hands out the atom list
    as text, so it is rebuilt here and passed to the same derivation
    initial.xyz uses.  ``charge`` is the stage's known total charge
    (``state_geometries`` entry ``"charge"``), so the SMILES net charge
    matches the stage.  None when nothing parses or RDKit cannot derive
    one.
    """
    atoms = []
    for line in block.splitlines():
        parts = line.split()
        if len(parts) < 4:
            continue
        try:
            atoms.append((parts[0].capitalize(), float(parts[1]),
                          float(parts[2]), float(parts[3])))
        except ValueError:
            continue
    if not atoms:
        return None
    return _smiles_from_atoms(atoms, charge=charge)


def format_value(value: Any) -> str:
    """One table cell: value or a dash for "not computed"."""
    if value is None:
        return "–"
    if isinstance(value, float):
        if abs(value) >= 1e6:
            return f"{value:.4g}"
        return f"{value:.4f}".rstrip("0").rstrip(".")
    return str(value)


def sort_table(table: Dict[str, Any], column_id: str,
               descending: bool = False) -> Dict[str, Any]:
    """Return a copy of *table* sorted by one column.

    Numeric cells sort numerically (None always last), text cells
    alphabetically; the label column sorts by label.
    """
    if column_id == "label":
        key = lambda r: r["label"]  # noqa: E731
    else:
        key = lambda r: r["values"].get(column_id)  # noqa: E731
    rows = [r for r in table["rows"] if r["values"].get(column_id) is not None]
    rest = [r for r in table["rows"] if r["values"].get(column_id) is None]
    numeric = all(
        isinstance(r["values"].get(column_id), (int, float))
        for r in rows
    ) and column_id != "label"
    if numeric:
        rows.sort(key=key, reverse=descending)
    else:
        rows.sort(key=lambda r: str(key(r)), reverse=descending)
    return {**table, "rows": rows + rest}


def _json_path_get(data: Any, path: str):
    """Follow a dotted JSON path like ``computed.final.energy``; list
    indices as digits, ``[*]`` applies the following hop to every list
    element (collecting a list of values), and ``?(@.key=="value")``
    filters list elements by string equality. Returns None when any
    hop is missing."""
    def walk(cur: Any, hops: List[str]) -> Any:
        if not hops:
            return cur
        hop = hops[0]
        # Re-join hops that were split inside a ?(...) filter: the '.'
        # after '?(@' belongs to the filter (@.key), not to the path.
        # Keep consuming hops until the filter's ')]' ends.
        if '?(@' in hop and not hop.rstrip().endswith(')]'):
            while hops[1:] and not hop.endswith(')]'):
                hop += '.' + hops.pop(1)
        filt = None
        if "?(@" in hop and '=="' in hop:
            base, _, tail = hop.partition('?(@.')
            base = base.rstrip('[')
            tail = tail.rstrip(']').rstrip(')')
            conds = [c.strip() for c in tail.split('&&')]
            parsed = []
            for cond in conds:
                key, _, val = cond.partition('=="')
                val = val.split('"')[0] if val.startswith('"') else val
                parsed.append((key.strip('@. '), val.rstrip('"')))
            filt = parsed
            hop = base
        star = hop.endswith("[*]")
        if star:
            hop = hop[:-3]
        if isinstance(cur, dict):
            cur = cur.get(hop)
        elif isinstance(cur, list) and hop.isdigit():
            try:
                cur = cur[int(hop)]
            except IndexError:
                return None
        else:
            return None
        if cur is None:
            return None
        if filt is not None and isinstance(cur, list):
            cur = [el for el in cur if isinstance(el, dict) and all(
                str(el.get(key)) == val for key, val in filt)]
            if not cur:
                return None
            # The filter selected elements; a following field hop applies
            # to each selected element (or the single one, directly).
            if len(cur) == 1:
                cur = cur[0]
        if star and isinstance(cur, list):
            rest = hops[1:]
            if not rest:
                return cur
            results = []
            for el in cur:
                got = walk(el, rest)
                if got is not None:
                    results.append(got)
            return results
        return walk(cur, hops[1:])
    return walk(data, path.split("."))


#: Bytes a custom column reads from one file.  An ORCA output of a long
#: run reaches hundreds of MB; the table builds every row in the kernel
#: that serves the dashboard.
CUSTOM_COLUMN_READ_BYTES = 64 * 1024 * 1024


def _read_capped_text(path: str, cap: Optional[int] = None) -> str:
    """Text of ``path``, at most ``cap`` bytes of it.

    A file within the cap is read whole.  A larger one is read as its first
    and last ``cap // 2`` bytes joined by a newline: "first" patterns live
    at the head of an output and "last" ones (the final energy) at its
    tail, and both survive, while a match that would span the cut is lost.
    """
    cap = CUSTOM_COLUMN_READ_BYTES if cap is None else int(cap)
    with open(path, "rb") as fh:
        size = os.fstat(fh.fileno()).st_size
        if size <= cap:
            raw = fh.read(cap)
        else:
            half = cap // 2
            head = fh.read(half)
            fh.seek(size - half)
            raw = head + b"\n" + fh.read(half)
    return raw.decode("utf-8", errors="replace")


def extract_custom(calc_dir: str, columns: List[Dict[str, Any]]) -> Dict[str, Any]:
    """User-defined columns, semantics from the calculations-browser
    table panel: {id, label, file, type: text|regex|jsonpath,
    pattern, occurrence: first|last|all}.

    text: the raw matched line (file must exist); regex: first capture
    group or the whole match; jsonpath: a dotted path into
    DELFIN_Data.json. occurrence selects which match is returned
    (all joins matches with ``; ``). Missing values are omitted.
    """
    out: Dict[str, Any] = {}
    for col in columns:
        cid = str(col.get("id") or "").strip()
        if not cid:
            continue
        ftype = (col.get("type") or "text").lower()
        pattern = col.get("pattern")
        occurrence = (col.get("occurrence") or "first").lower()
        value = None
        try:
            if ftype == "jsonpath":
                data = _load_delfin_data(calc_dir)
                if data is not None:
                    value = _json_path_get(data, str(pattern or ""))
            else:
                target = os.path.join(calc_dir, str(col.get("file") or ""))
                if os.path.isfile(target):
                    content = _read_capped_text(target)
                    if ftype == "regex":
                        matches = re.findall(str(pattern or ""), content)
                        if matches:
                            if occurrence == "all":
                                value = "; ".join(
                                    m if isinstance(m, str)
                                    else (m[0] if m and m[0] else "")
                                    for m in matches)
                            elif occurrence == "last":
                                m = matches[-1]
                                value = (m if isinstance(m, str)
                                         else (m[0] if m and m[0] else ""))
                            else:
                                m = matches[0]
                                value = (m if isinstance(m, str)
                                         else (m[0] if m and m[0] else ""))
                    else:  # text: every line containing the pattern
                        hits = [ln.strip() for ln in content.splitlines()
                                if str(pattern or "") in ln]
                        if hits:
                            if occurrence == "all":
                                value = "; ".join(hits)
                            elif occurrence == "last":
                                value = hits[-1]
                            else:
                                value = hits[0]
        except (OSError, re.error):
            value = None
        if value not in (None, ""):
            out[cid] = value
    return out


def build_table(calc_dirs: List[str], metric_ids: List[str],
                custom_columns: Optional[List[Dict[str, Any]]] = None
                ) -> Dict[str, Any]:
    """Rows for the dashboard table: one per calculation, columns per metric.

    Metric ids are de-duplicated, unknown ids are dropped, and the label of
    each column comes from :data:`METRICS`. ``custom_columns`` appends
    user-defined text/regex/jsonpath columns (see :func:`extract_custom`).
    """
    seen: List[str] = []
    known_ids = {m["id"] for m in METRICS}
    for mid in metric_ids:
        if mid in known_ids and mid not in seen:
            seen.append(mid)
    custom = list(custom_columns or [])
    rows: List[Dict[str, Any]] = []
    for calc_dir in calc_dirs:
        values = extract(calc_dir, seen)
        values.update(extract_custom(calc_dir, custom))
        rows.append({
            "path": calc_dir,
            "label": os.path.basename(os.path.normpath(calc_dir)),
            "values": values,
        })
    columns = [{"id": m["id"], "label": m["label"]} for m in METRICS
               if m["id"] in seen]
    columns.extend({"id": c["id"], "label": str(c.get("label") or c["id"])}
                   for c in custom if str(c.get("id") or "").strip())
    return {"columns": columns, "rows": rows}
