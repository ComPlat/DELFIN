#!/usr/bin/env python3
"""find_stereocenter_completeness.py — STEREOCENTRE (R/S) COMPLETENESS + realism (2026-07-17).

THE GAP this closes.  The eye already sees the RELATIVE backbone config (``ccdc_backbone_stereo``,
find_ligand_quality) — a MIRROR-INVARIANT cis/trans sign that CANNOT see an ABSOLUTE R/S (enantiomeric)
difference by construction.  So an absolute-configuration incompleteness slips through: the human calibration
case (a Cu bis(diaminocyclohexane-diimine) chelate crystal) has its crystal's FULL stereoisomer built in
ZERO frames — the two cyclohexane backbones' R/S is realised, but never JOINTLY with the crystal's
metal-centred (pseudo-tetrahedral Cu) twist handedness.  Mirror-invariant axes are blind to this.

GOVERNING PRINCIPLE (user 2026-07-17).  DELFIN builds the COMPLETE realistic space, so BOTH R and S
(and every diastereomer / metal twist) are realistic members — building one is NOT a defect.  This axis
is therefore a COMPLETENESS + realism check, NEVER a "must match the crystal" defect:

  * COMPLETENESS.  Is the CRYSTAL's full stereo-configuration realised in SOME built frame (the ONE frame
    that IS the crystal's stereoisomer — for which the total comparison is legitimate)?  An ALTERNATIVE
    valid configuration (a different frame) is diversity and is NEVER penalised for differing.  Fire only
    when NO built frame realises the crystal's config -> a build-it target.
  * REALISM.  Is each built main-group sp3 stereocentre a proper tetrahedral centre (not a flattened /
    inverted artefact)?  Fire a build frame that collapses an sp3 stereocentre to planar.  (A metal is
    NEVER realism-flagged — square-planar is a valid geometry, owned by the coord-geometry axes.)

METHOD (same doctrine as the SMILES∧CCDC crystal-anchored axes — coord_angle / donor_angle / M-L).
  * Stereocentres are defined on the SMILES GRAPH (universal, first-principles; no refcode/SMILES-string
    hardcoding): any non-aromatic atom with sigma-degree 4 and >=3 heavy neighbours that is either a
    main-group centre with 4 CONSTITUTIONALLY-DISTINCT substituent branches (graph canonical ranks) OR a
    coordination-number-4 metal whose crystal geometry is non-planar (a genuine Delta/Lambda tetrahedral
    twist; a square-planar metal is excluded as non-stereogenic).
  * Each centre's ABSOLUTE chirality is the SIGN of the signed volume of its neighbour directions in a
    FIXED rdkit-template neighbour order.  Because the SAME template order is used for the crystal and for
    every build frame, the sign is directly comparable WITHOUT an atom correspondence — the rdkit index is
    the common anchor.  rdkit index -> xyz index is the robust ``_structure_mapping`` (identity ->
    graph-isomorphism -> ligand+metal) the M-L / angle axes already trust (it maps the CRYSTAL, whose atom
    order != the SMILES, via graph iso; ``_stereo_ref.map_template_to_geometry`` cannot — it needs SMILES
    order and scores the crystal at quality 0.19).
  * A molecule's graph AUTOMORPHISMS (rdkit substructure self-match) permute symmetry-equivalent centres,
    so completeness is matched UP TO automorphism: the crystal's sign vector is realised in a frame iff
    some automorphism maps it onto the frame's sign vector.  This makes a non-stereogenic centre harmless
    (it always matches) and a genuine Delta/Lambda twist decisive (no automorphism flips its sign).

Two-sided by construction: crystal-as-build realises its own config (silent); a frame that never builds
the crystal's exact stereoisomer fires.  License-clean: RDKit + numpy + DELFIN's own map/bond model.

Public API
    stereocentre_completeness(smi, ccdc_syms, ccdc_P, build_frames) -> dict   # the eye row
CLI
    python find_stereocenter_completeness.py <eyepkg_dir>            # batch: *_ON.xyz + *_CCDC.xyz
    python find_stereocenter_completeness.py <build.xyz> <crystal.xyz> smi=<SMILES>
"""
from __future__ import annotations

import os
import sys
from typing import Dict, List, Optional, Tuple

from delfin.weddell import _config

import numpy as np


try:
    from delfin.weddell.detectors import _stereo_ref as sref  # defensive_mol / is_metal (organometallic-safe)
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
    _HAVE = sref.have_rdkit()
except Exception:                                   # pragma: no cover
    _HAVE = False

try:
    from delfin.weddell.detectors.find_ml_bond_length import _structure_mapping   # rdkit_idx -> xyz_idx (identity/graph-iso/ligand)
    _HAVE_MAP = True
except Exception:                                   # pragma: no cover
    _HAVE_MAP = False

# elements that can be genuine main-group sp3 tetrahedral stereocentres (mirror rs_stereo)
STEREO_ELEMENTS = {"C", "N", "Si", "P", "Ge", "Sn", "S", "B", "As", "Se", "Sb"}
_FLAT_NORM = 0.20      # |NORMALISED signed volume| below this at a 4-substituent centre = FLAT / planar
_METAL_TAU4 = 0.50     # a CN4 metal is a genuine tetrahedral (Delta/Lambda-twist) stereocentre only when it
#                        is MORE tetrahedral than square-planar (Yang tau4 >= 0.5).  Below -> square-planar /
#                        seesaw: its stereochemistry is cis/trans (owned by the ARRANGEMENT axis), NOT a twist,
#                        so it is dropped here (else a square-planar Ni/Pd/Pt with thermal pucker false-fires).
_AUTO_CAP = 4000       # cap on automorphisms enumerated (falls back to class-multiset match if exceeded)


# ---------------------------------------------------------------------------
# geometry
# ---------------------------------------------------------------------------
def _sign_from_neighbours(P, c_xyz: int, neigh_xyz: List[int]) -> Tuple[int, float]:
    """NORMALISED signed-volume handedness sign (+1/-1, 0 when flat/planar) and |volume| about centre
    ``c_xyz`` using the neighbour xyz indices in the GIVEN (rdkit-template) order.  Neighbour directions
    are UNIT vectors, so the measure is SCALE-FREE (bond-length-independent -- one flat threshold serves a
    C-C 1.5 A centre and an M-N 2.1 A centre alike; mirrors rs_stereo._signed_vol_norm).  >=4 heavy
    neighbours -> 4-direction signed volume; exactly 3 -> triple product about the centre (the implicit-H /
    4th substituent sits anti to the heavy centroid, so its sign is a consistent chirality descriptor)."""
    c = P[c_xyz]
    u = []
    for k in neigh_xyz:
        d = P[k] - c
        nrm = np.linalg.norm(d)
        if nrm < 1e-6:
            return 0, 0.0
        u.append(d / nrm)
    if len(u) >= 4:
        a, b, cc, dd = u[0], u[1], u[2], u[3]
        v = float(np.dot(np.cross(b - a, cc - a), dd - a) / 6.0)
    elif len(u) == 3:
        v = float(np.dot(u[0], np.cross(u[1], u[2])))
    else:
        return 0, 0.0
    if abs(v) < _FLAT_NORM:
        return 0, abs(v)
    return (1 if v > 0 else -1), abs(v)


def _tau4(P, c_xyz: int, neigh_xyz: List[int]) -> Optional[float]:
    """Yang tau4 geometry index of a 4-coordinate centre (0 = square planar, 1 = tetrahedral):
    (360 - (a1 + a2)) / 141, a1,a2 = the two largest L-M-L angles.  None if not 4-coordinate."""
    if len(neigh_xyz) != 4:
        return None
    c = P[c_xyz]
    angs = []
    for i in range(4):
        for j in range(i + 1, 4):
            v1 = P[neigh_xyz[i]] - c
            v2 = P[neigh_xyz[j]] - c
            nn = np.linalg.norm(v1) * np.linalg.norm(v2)
            if nn < 1e-9:
                continue
            angs.append(np.degrees(np.arccos(max(-1.0, min(1.0, float(np.dot(v1, v2)) / nn)))))
    if len(angs) < 2:
        return None
    angs.sort()
    return (360.0 - (angs[-1] + angs[-2])) / 141.0


# ---------------------------------------------------------------------------
# template stereocentres (graph, universal)
# ---------------------------------------------------------------------------
def _template_centres(m) -> Tuple[List[dict], List[Tuple[int, ...]]]:
    """Candidate stereocentres on the SMILES graph + the graph automorphism group.

    A candidate = non-aromatic atom, sigma-degree 4 (heavy + implicit H), >=3 heavy neighbours, that is
    either a main-group STEREO_ELEMENT with 4 constitutionally-distinct substituent branches (canonical
    ranks; implicit H is its own branch) OR a degree-4 metal (a possible Delta/Lambda tetrahedral twist —
    the non-planar test is applied later on the crystal geometry).  Each entry carries the rdkit-index
    ordered heavy-neighbour list used for the sign.  Returns (candidates, automorphisms)."""
    ranks = list(Chem.CanonicalRankAtoms(m, breakTies=False))
    cands = []
    for a in m.GetAtoms():
        sym = a.GetSymbol()
        if sym == "H" or a.GetIsAromatic():
            continue
        heavy = sorted(n.GetIdx() for n in a.GetNeighbors() if n.GetSymbol() != "H")
        nH = a.GetTotalNumHs() + sum(1 for n in a.GetNeighbors() if n.GetSymbol() == "H")
        if len(heavy) < 3 or len(heavy) + nH != 4:
            continue
        metal = sref.is_metal(sym)
        if metal:
            kind = "metal"
        else:
            if sym not in STEREO_ELEMENTS:
                continue
            # no double / aromatic bond to any neighbour (a true sp3 sigma-only centre)
            if any(b.GetBondType() not in (Chem.BondType.SINGLE, Chem.BondType.DATIVE)
                   for b in a.GetBonds()):
                continue
            branch = [ranks[k] for k in heavy] + (["H"] * nH)
            if len(set(map(str, branch))) < 4:        # 4 distinct branches -> genuinely stereogenic
                continue
            kind = "sp3"
        cands.append({"idx": a.GetIdx(), "sym": sym, "heavy": heavy, "kind": kind,
                      "cls": ranks[a.GetIdx()]})
    # automorphisms (self substructure matches); cap to stay cheap on very symmetric ligands
    try:
        autos = m.GetSubstructMatches(m, uniquify=False, maxMatches=_AUTO_CAP)
    except Exception:
        autos = ((tuple(range(m.GetNumAtoms()))),)
    if not autos:
        autos = (tuple(range(m.GetNumAtoms())),)
    return cands, list(autos)


def _structure_signs(m, cands: List[dict], syms, P, smi) -> Optional[Dict[int, Tuple[int, float, Optional[float]]]]:
    """{centre_rdkit -> (sign, |vol_norm|, tau4|None)} for one structure (crystal OR a build frame) via
    _structure_mapping.  tau4 is filled for metal (CN4) centres only.  None when the structure cannot be
    mapped onto the template at all (undecidable -> caller stays silent for the crystal; a build frame that
    fails to map simply does not realise anything)."""
    P = np.asarray(P, float)
    try:
        imap = _structure_mapping(list(syms), P, smi, m)          # rdkit_idx -> xyz_idx
    except Exception:
        imap = None
    if not imap:
        return None
    out = {}
    for cd in cands:
        c = cd["idx"]
        if c not in imap:
            continue
        nx = [imap[k] for k in cd["heavy"] if k in imap]
        if len(nx) < 3:
            continue
        sgn, vol = _sign_from_neighbours(P, imap[c], nx)
        t4 = _tau4(P, imap[c], nx) if cd["kind"] == "metal" else None
        out[cd["idx"]] = (sgn, vol, t4)
    return out


def _realized(cr_signs: Dict[int, int], fr_signs: Dict[int, int],
              centres: List[int], autos: List[Tuple[int, ...]]) -> bool:
    """Does the frame realise the crystal's sign vector over ``centres`` UP TO a graph automorphism?
    (crystal sign at automorphism-image sigma(c) must equal the frame sign at c, for all c.)"""
    cset = set(centres)
    for a in autos:
        ok = True
        for c in centres:
            sc = a[c] if c < len(a) else None
            cs = cr_signs.get(sc) if sc in cset else None
            fs = fr_signs.get(c)
            if cs is None or fs is None or cs != fs:
                ok = False
                break
        if ok:
            return True
    return False


# ---------------------------------------------------------------------------
# the eye row
# ---------------------------------------------------------------------------
def _blank(reason=None):
    return {"stereo_config_realized": None, "stereo_backbone_realized": None, "stereo_metal_realized": None,
            "n_stereocentres": 0, "n_backbone_stereocentres": 0, "n_metal_stereocentres": 0,
            "stereo_realized_frac": None, "n_stereo_flat_build": 0,
            "stereo_missing_where": None, "stereo_detail": reason}


def stereocentre_completeness(smi: Optional[str], ccdc_syms, ccdc_P, build_frames) -> dict:
    """Does the build MANIFOLD realise the CRYSTAL's full stereocentre configuration (COMPLETENESS), and
    are all built main-group sp3 stereocentres geometrically valid (REALISM)?

      build_frames : list of (syms, P) heavy(+H) per build frame.  ccdc_* : crystal metal fragment.
      smi          : the refcode SMILES (the graph the stereocentres live on).

    Returns the eye-row columns:
      stereo_config_realized : bool|None  # some frame IS the crystal's full stereoisomer (up to automorph)
      n_stereocentres        : int        # genuine stereocentres (main-group sp3 + non-planar CN4 metal)
      stereo_realized_frac   : float|None # fraction of frames realising the crystal's full config
      n_stereo_flat_build    : int        # build frames carrying a FLATTENED sp3 stereocentre (realism)
      stereo_missing_where    : str|None  # the bottleneck centre(s): element+idx, built vs crystal sign
      stereo_detail          : str|None
    None-valued (silent) when there is no SMILES / no mappable crystal / no genuine stereocentre."""
    if not _HAVE or not _HAVE_MAP or not smi or not ccdc_syms:
        return _blank("no_smiles_or_rdkit")
    m = sref.defensive_mol(smi)
    if m is None:
        return _blank("smiles_unparseable")
    cands, autos = _template_centres(m)
    if not cands:
        return _blank(None)                                     # no stereocentre -> silent
    ccdc_P = np.asarray(ccdc_P, float)
    cr = _structure_signs(m, cands, list(ccdc_syms), ccdc_P, smi)
    if cr is None:
        return _blank("crystal_unmappable")                     # cannot place template on crystal -> silent

    # keep only GENUINE stereocentres in the CRYSTAL reference:
    #   main-group sp3 -> the crystal resolves a definite (non-flat) sign;
    #   metal          -> the crystal is a genuine tetrahedral twist (tau4 >= _METAL_TAU4), NOT square-planar.
    def _is_genuine(cd):
        sgn, vol, t4 = cr.get(cd["idx"], (0, 0.0, None))
        if sgn == 0:
            return False
        if cd["kind"] == "metal":
            return t4 is not None and t4 >= _METAL_TAU4
        return True
    genuine = [cd for cd in cands if _is_genuine(cd)]
    if not genuine:
        return _blank(None)                                     # crystal has no resolved stereocentre -> silent
    centres = [cd["idx"] for cd in genuine]
    cr_sign = {c: cr[c][0] for c in centres}
    by_idx = {cd["idx"]: cd for cd in genuine}
    backbone_c = [c for c in centres if by_idx[c]["kind"] == "sp3"]
    metal_c = [c for c in centres if by_idx[c]["kind"] == "metal"]

    n_frames = 0
    n_joint = n_bb = n_met = 0
    n_flat_frames = 0
    per_centre_ever = {c: False for c in centres}               # centre's crystal sign realised in ANY frame
    for fr in build_frames:
        syms, P = fr[0], np.asarray(fr[1], float)
        fs_full = _structure_signs(m, genuine, list(syms), P, smi)
        if fs_full is None:
            continue
        n_frames += 1
        fr_sign = {c: fs_full.get(c, (None, 0.0, None))[0] for c in centres}
        # REALISM: a main-group sp3 genuine centre that went FLAT in this frame is an invalid artefact.
        if any(by_idx[c]["kind"] == "sp3" and fs_full.get(c, (1, 1.0, None))[0] == 0 for c in centres):
            n_flat_frames += 1
        # COMPLETENESS: full config up to automorphism (joint), and separately backbone-only / metal-only.
        if _realized(cr_sign, fr_sign, centres, autos):
            n_joint += 1
        if backbone_c and _realized(cr_sign, fr_sign, backbone_c, autos):
            n_bb += 1
        if metal_c and _realized(cr_sign, fr_sign, metal_c, autos):
            n_met += 1
        # per-centre "ever realised" (automorphism-aware, single centre) for the bottleneck diagnosis
        for c in centres:
            if per_centre_ever[c]:
                continue
            if _realized(cr_sign, fr_sign, [c], autos):
                per_centre_ever[c] = True

    if n_frames == 0:
        return _blank("no_mappable_frame")

    realized = n_joint > 0
    frac = round(n_joint / n_frames, 3)
    # bottleneck: the genuine centre realised in the fewest frames (never-realised centres first)
    never = [c for c in centres if not per_centre_ever[c]]
    detail_bits = []
    for cd in genuine:
        c = cd["idx"]
        detail_bits.append(f"{cd['sym']}{c}[{cd['kind']}]={'+' if cr_sign[c] > 0 else '-'}"
                           f"{'' if per_centre_ever[c] else '(never built)'}")
    where = None
    if not realized:
        if never:
            where = ",".join(f"{by_idx[c]['sym']}{c}" for c in never)
            reason = (f"crystal stereocentre config unrealised: {where} never built with the crystal's "
                      f"handedness in any of {n_frames} frames")
        else:
            # each centre individually built, but never JOINTLY -> the exact stereoisomer is missing
            where = "joint"
            reason = (f"crystal's FULL stereoisomer unrealised: every centre's handedness is built "
                      f"individually but never in one frame together (0/{n_frames} joint) — the exact "
                      f"stereoisomer is a build-it target")
    else:
        reason = f"crystal stereocentre config realised in {n_joint}/{n_frames} frames"
    reason += " | centres: " + "; ".join(detail_bits)

    return {"stereo_config_realized": bool(realized),
            "stereo_backbone_realized": (bool(n_bb > 0) if backbone_c else None),
            "stereo_metal_realized": (bool(n_met > 0) if metal_c else None),
            "n_stereocentres": len(genuine),
            "n_backbone_stereocentres": len(backbone_c),
            "n_metal_stereocentres": len(metal_c),
            "stereo_realized_frac": frac,
            "n_stereo_flat_build": int(n_flat_frames),
            "stereo_missing_where": where,
            "stereo_detail": reason}


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------
def _read_multi(path):
    L = open(path).read().splitlines()
    frames, i = [], 0
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        syms, P = [], []
        for ln in L[i + 2:i + 2 + n]:
            p = ln.split()
            if len(p) >= 4:
                syms.append(p[0]); P.append([float(p[1]), float(p[2]), float(p[3])])
        frames.append((syms, np.asarray(P, float)))
        i += 2 + n
    return frames


def _heavy(syms, P):
    idx = [i for i in range(len(syms)) if syms[i] != "H"]
    return [syms[i] for i in idx], np.asarray([P[i] for i in idx], float)


def _smiles_for(rc):
    # the configured SMILES pool file (WEDDELL_SMILES_POOL), if any
    for cand in ([_config.smiles_pool()] if _config.smiles_pool() else []):
        if not os.path.exists(cand):
            continue
        try:
            for ln in open(cand):
                if ln.startswith(rc + ";") or ln.startswith(rc + " "):
                    return ln.strip().split(";" if ";" in ln else None)[1].split()[0]
        except Exception:
            pass
    return None


def main() -> int:
    import glob
    args = sys.argv[1:]
    if not args:
        print("usage: find_stereocenter_completeness.py <eyepkg_dir | build.xyz crystal.xyz smi=...>")
        return 2
    target = args[0]
    if os.path.isdir(target):
        # --crystal-as-build : feed each CRYSTAL as its own single build frame -> the XRD-silent-by-
        #   construction calibration (MUST be 0 FIRE).  --limit N caps the sweep.  --all prints silents too.
        cab = "--crystal-as-build" in args or "--cab" in args
        limit = None
        for i, a in enumerate(args):
            if a == "--limit" and i + 1 < len(args):
                limit = int(args[i + 1])
        ons = sorted(glob.glob(os.path.join(target, "*_ON.xyz")))
        if limit:
            ons = ons[:limit]
        fired = silent = undef = 0
        for onf in ons:
            rc = os.path.basename(onf)[:-len("_ON.xyz")]
            ccf = os.path.join(target, f"{rc}_CCDC.xyz")
            if not os.path.exists(ccf):
                continue
            smi = _smiles_for(rc)
            cframes = _read_multi(ccf)
            if not cframes:
                continue
            csyms, cP = _heavy(cframes[0][0], cframes[0][1])
            if cab:
                bframes = [(csyms, cP)]                          # crystal IS the build -> must realise itself
            else:
                frames = _read_multi(onf)
                if not frames:
                    continue
                bframes = [_heavy(s, p) for s, p in frames]
            r = stereocentre_completeness(smi, csyms, cP, bframes)
            v = r["stereo_config_realized"]
            tag = ("FIRE " if v is False else ("silent" if v is True else "n/a  "))
            if v is False: fired += 1
            elif v is True: silent += 1
            else: undef += 1
            if v is False or "--all" in args:
                print(f"{tag} {rc}: n_sc={r['n_stereocentres']} frac={r['stereo_realized_frac']} "
                      f"flat={r['n_stereo_flat_build']} where={r['stereo_missing_where']}")
        mode = "CRYSTAL-AS-BUILD (must be 0 FIRE)" if cab else "real build-vs-crystal"
        print(f"\n[{mode}]  TOTAL: {fired} FIRE / {silent} silent / {undef} n-a  over {len(ons)} systems")
        return 0
    # two-file mode:  build.xyz crystal.xyz [smi=...]   (smi auto-looked-up from the refcode if omitted)
    crystal = args[1] if len(args) > 1 and not args[1].startswith("smi=") else None
    smi = None
    for tok in args:
        if tok.startswith("smi="):
            smi = tok[4:]
    if smi is None:                                             # derive refcode from the build filename
        rc = os.path.basename(target)
        for suf in ("_ON.xyz", "_CCDC.xyz", ".xyz"):
            if rc.endswith(suf):
                rc = rc[:-len(suf)]; break
        smi = _smiles_for(rc)
    frames = _read_multi(target)
    cframes = _read_multi(crystal) if crystal else []
    csyms, cP = _heavy(cframes[0][0], cframes[0][1])
    bframes = [_heavy(s, p) for s, p in frames]
    r = stereocentre_completeness(smi, csyms, cP, bframes)
    for k, v in r.items():
        print(f"  {k}: {v}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
