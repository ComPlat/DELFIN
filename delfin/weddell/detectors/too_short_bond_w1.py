#!/usr/bin/env python3
"""WEDDELL2 W1 -- a too-short-bond detector for EVERY bond of the SMILES graph, plus a
frame-level flag when one metal centre's M-L distances deviate SYSTEMATICALLY.

THE GAP (paper 1, weakness W1)
------------------------------
The defect-injection benchmark stretches bonds by 1 A (found in 100 %) but SHORTENS them by
0.35 A (found in only 47 %), and systematic deviations of metal-ligand lengths are not seen at
all.  A 0.35 A shortening is a *physically fine* bond (it is not sub-physical), so the existing
always-on `too_short_bonds` -- which flags only the negative extreme against a per-element-pair
ABSOLUTE floor (the shortest real bond, metals excluded) -- is largely blind to it: a C-C single
crushed 1.52 -> 1.17 A is well above the C-C absolute floor of ~1.16 A, and a metal-ligand bond
is excluded entirely (metals are out of scope there).  And a single M-L distance off its crystal
statistics is deliberately NOT a hard finding (it is within the real crystal variability), so a
centre whose WHOLE coordination sphere moved together is invisible.

WHAT THIS DETECTOR ADDS (behind ONE switch, WEDDELL2_SHORT_BOND, default off)
------------------------------------------------------------------------------
(a) A TOO-SHORT-BOND check for every bond of the SMILES graph against the element-pair (and,
    where available, bond-order) FLOORS of the statistics WEDDELL already ships.  The floor for a
    bond is the LOW EDGE of the shipped clean-crystal band for that bond's type -- except where the
    band is SMALL-N, where its low edge is NOT a percentile (the generator's lo = v[int(0.001*n)]
    degenerates to the pool's sample minimum for n < 1000, so one outlier crystal pins the floor):
      * organic (both endpoints non-metal): the (element-pair, bond-order) band of
        `calibration/_org_bond_prior.json` (key "eLo|eHi|order") when it is RESOLVED (n >=
        SMALL_N_BANDS); for a small-n band -- and where the (pair, order) is not shipped at all --
        the per-element-pair absolute floor the always-on `too_short_bonds` already ships (the
        shortest REAL bond of that element pair, multiple-bond-aware).  No bond type is dropped:
        a small-n bond type is checked at the pair level instead.
      * metal-ligand (exactly one endpoint a coordination centre): the (metal, donor, kind) band of
        `calibration/_ml_prior.json` (key "Metal|Donor|kind", kind in {sigma, me}); the always-on
        detector excludes metals by design (dative / M=E bonds are legitimately short), so this is
        the only floor that reaches an M-L bond.
    A bond shorter than its floor - floor_pad is flagged.  The floor is the p0.5 low edge of the
    shipped band, so 99.5 % of REAL bonds of that type are longer -- a flagged bond is in the
    defective low tail, not a normal short bond.  A 0.35 A shortening of a TYPICAL (median) bond
    lands below the floor for every shipped organic (pair, order) band and for the large majority
    of M-L bands (measured: 593/760); the wide sigma M-L bands (Fe-N, Mn-N, Mo-O, Ni-N, V-O, W-O,
    whose median-to-low-edge spread is 0.37-0.61 A) are the honest exception -- a 0.35 A shortening
    of their median is still a real crystal bond there, and part (b) below is what catches a
    coordinated shortening of them.
(b) A FRAME-LEVEL SYSTEMATIC flag: for each coordination centre, when ALL of its M-L distances
    (the ones with a shipped band) deviate from their shipped MEDIAN (mu) by more than
    ml_sys_margin, in the SAME direction -- all too long or all too short.  A single M-L bond off
    its statistics is within real variability (Jahn-Teller, trans influence, apical elongation);
    the WHOLE sphere moving together is a build/optimisation error, not physics.  This is the
    detector a metal-ligand statistic that is off by a coordinated amount needs, and it catches
    exactly the "systematic deviations of metal-ligand lengths are not seen at all" gap, including
    the wide M-L pairs where (a) is deliberately silent.

WHY A NEW MODULE, NOT AN EDIT TO `too_short_bonds`
--------------------------------------------------
`too_short_bonds` is an always-on detector (it is in the verdict registry unconditionally).  Editing
its floors would change the verdict on EVERY run.  W1 is a NEW, GATED axis: it lives here, and
`full_verdict` registers it only when WEDDELL2_SHORT_BOND is on (import-time, like the
DELFIN_EYE_H_* entries) -- so with the switch off the registry is byte-identical to before and
every verdict is unchanged.

CALIBRATION
-----------
The thresholds are NAMED parameters (below).  The WEDDELL2 calibration script (archived with the data; run over a directory
of crystal xyz + their SMILES) reports the flag rate on the crystals so the coordinator can
confirm "no new false alarms on crystals" and, if the rate is above target, raise FLOOR_PAD
(more conservative) or ML_SYS_MARGIN without a code change.  The shipped bands are the reference;
this detector invents no lengths of its own -- a bond type with no shipped band is simply not
checked (no fallback floor is fabricated).
"""
from __future__ import annotations

import json
import os
from typing import Dict, List, Optional

import numpy as np

from delfin.weddell import _config

try:
    from rdkit import Chem
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception:  # pragma: no cover
    Chem = None

from delfin.weddell.detectors.find_ml_bond_length import (  # noqa: E402
    _structure_mapping, ml_bonds_from_smiles)
from delfin.weddell.detectors.find_organic_bond_length import (  # noqa: E402
    organic_bonds_from_smiles)

# ===================================================================================================
# NAMED THRESHOLDS (the calibration script's knobs).  All are keyword parameters of
# analyze_too_short_bond_w1; these are the defaults the verdict adapter uses.
# ===================================================================================================
# FLOOR_PAD (A): extra margin BELOW the shipped low edge before a single bond is flagged.  0.10 is
# the value calibrated on 173 real crystals (coordinator sweep: 0.00 -> 12.1 % false alarms, 0.05
# -> 2.9 %, 0.10 -> 0.6 % / 99.4 % sensitivity, 0.15 -> 0.6 % / 77 %): it absorbs the p0.1 tail of
# the RESOLVED bands (the C-Car and Fe-Osigma flag classes, which are genuine percentiles), which
# no floor-source change can fix.  Raise it to be more conservative on crystals -- at the cost of
# missing the weakest 0.35 A shortenings (see the calibration report, which re-checks the 0.35 A
# test cases at the chosen pad).
FLOOR_PAD = 0.10
# SMALL_N_BANDS (int): a shipped (pair, order) / (metal, donor, kind) band with fewer clean
# observations than this is SMALL-N: the band generator's low edge is lo = v[max(0,
# int(0.001*n))], which for n < 1000 is v[0] -- the pool's SAMPLE MINIMUM, not a percentile (one
# outlier crystal pins the floor).  1000 is exactly the n at which that formula stops degenerating.
# A small-n band's edge is therefore NOT used as a "shortest real bond" floor: the organic
# floor falls back to the per-element-pair absolute floor the always-on `too_short_bonds` ships
# (the shortest REAL bond of that pair, multiple-bond-aware), and the M-L floor stays at the band
# edge (there is no non-metal pair floor for metals -- excluded from that table by design); the
# FLOOR_PAD above is the extra margin below it.
SMALL_N_BANDS = 1000
# ML_SYS_MARGIN (A): per-bond deviation from the shipped MEDIAN (mu) beyond which an M-L bond counts
# as "too long / too short" for the systematic check.  0.25 A is inside the normal Jahn-Teller /
# trans-influence spread a SINGLE bond can show, but a whole sphere moving >0.25 A together is not.
ML_SYS_MARGIN = 0.25
# ML_SYS_MIN_BONDS (int): a centre needs this many M-L bonds WITH a shipped band to be assessed as
# "systematic" -- one or two off is normal variability, not a coordinated shift.
ML_SYS_MIN_BONDS = 3
# SEV_SCALE (A): severity scaling (deviation / this); a 0.35 A excess beyond the floor -> ~3.5.
SEV_SCALE = 0.10


# ===================================================================================================
# shipped-band loading (lazy, reference-free when a table is absent)
# ===================================================================================================
_BAND_CACHE: Dict[str, Dict[str, tuple]] = {}


def _load_bands(name: str) -> Dict[str, tuple]:
    """key -> (mu, lo, hi, n) for a shipped prior table; {} when absent / unreadable."""
    if name in _BAND_CACHE:
        return _BAND_CACHE[name]
    out: Dict[str, tuple] = {}
    path = _config.calibration_file(name)
    if path is not None and os.path.exists(path):
        try:
            for k, v in json.load(open(path)).get("pair", {}).items():
                out[k] = (float(v[0]), float(v[1]), float(v[2]), int(v[3]))
        except Exception:
            out = {}
    _BAND_CACHE[name] = out
    return out


_ORG_BANDS = _ML_BANDS = None


def _org_bands():
    global _ORG_BANDS
    if _ORG_BANDS is None:
        _ORG_BANDS = _load_bands("_org_bond_prior.json")
    return _ORG_BANDS


def _ml_bands():
    global _ML_BANDS
    if _ML_BANDS is None:
        _ML_BANDS = _load_bands("_ml_prior.json")
    return _ML_BANDS


# ===================================================================================================
# floors
# ===================================================================================================
def organic_floor(e1: str, e2: str, order: str, pad: float = FLOOR_PAD) -> Optional[float]:
    """Too-short floor (A) for an organic bond of element pair (e1,e2) and bond order (1/2/3/ar):
    the LOW edge of the shipped (pair, order) band when that band is RESOLVED (n >= SMALL_N_BANDS,
    where the generator's lo is a genuine p0.1); for a small-n band -- whose lo is the pool's
    sample minimum, not a percentile -- and where the (pair, order) is not shipped at all, the
    per-element-pair absolute floor the always-on `too_short_bonds` ships (the shortest REAL bond
    of that pair, multiple-bond-aware).  None when no shipped floor exists for the pair (no
    fallback length is fabricated)."""
    lo, hi = sorted((e1, e2))
    key = f"{lo}|{hi}|{order}"
    b = _org_bands().get(key)
    if b is not None and len(b) > 3 and int(b[3]) >= SMALL_N_BANDS:
        return b[1] - pad                    # lo of the RESOLVED (pair, order) band
    # small-n band (lo = the sample minimum of < 1000 crystals, not a percentile) or no shipped
    # (pair, order) band -> the always-on pair absolute floor (shortest real bond of the element
    # pair).  A small-n bond type is thus checked at the PAIR level, not dropped.
    try:
        from delfin.weddell.detectors import too_short_bonds as _tsb
    except Exception:
        return None
    fl = _tsb.floor_for(lo, hi)
    if fl is None:
        return None
    return fl - pad


def ml_floor(metal: str, donor: str, kind: str, pad: float = FLOOR_PAD) -> Optional[float]:
    """Too-short floor (A) for a metal-ligand bond (metal, donor, kind in {sigma, me}): the LOW edge
    of the shipped (metal, donor, kind) band.  None when the pair has no shipped band (the always-on
    detector excludes metals by design, so there is no pair fallback to invent)."""
    if donor in ("H", "D"):                   # M-H is XRD-soft; the shipped M-L bands are heavy-donor
        return None                          # only (a dedicated hydride axis owns it)
    bands = _ml_bands()
    for k in (f"{metal}|{donor}|{kind}", f"{donor}|{metal}|{kind}"):
        b = bands.get(k)
        if b is not None:
            return b[1] - pad                # lo of the (metal, donor, kind) band
    return None


def ml_median(metal: str, donor: str, kind: str) -> Optional[float]:
    """Shipped MEDIAN (mu) for a metal-ligand bond type -- the reference the systematic check
    (part b) measures deviations against.  None when the pair has no shipped band."""
    if donor in ("H", "D"):
        return None
    bands = _ml_bands()
    for k in (f"{metal}|{donor}|{kind}", f"{donor}|{metal}|{kind}"):
        b = bands.get(k)
        if b is not None:
            return b[0]
    return None


# ===================================================================================================
# geometry helpers
# ===================================================================================================
def _dist(p1, p2) -> float:
    return float(np.linalg.norm(np.asarray(p1, float) - np.asarray(p2, float)))


def _resolve_map(syms: List[str], P, smi: str, m) -> Optional[Dict[int, int]]:
    """rdkit heavy index -> xyz index for this structure (identity / full-graph / ligand+metal).
    None when the SMILES cannot be parsed or mapped -- the caller then reports no findings rather
    than guess which atom is which."""
    if Chem is None or smi is None:
        return None
    if m is None:
        m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    try:
        return _structure_mapping(list(syms), np.asarray(P, float), smi, m)
    except Exception:
        return None


# ===================================================================================================
# the detector
# ===================================================================================================
def analyze_too_short_bond_w1(syms, P, smiles,
                              floor_pad: float = FLOOR_PAD,
                              ml_sys_margin: float = ML_SYS_MARGIN,
                              ml_sys_min_bonds: int = ML_SYS_MIN_BONDS) -> Dict:
    """W1 detector: (a) every SMILES-graph bond vs its shipped element-pair / bond-order floor, and
    (b) the frame-level systematic M-L deviation per coordination centre.  Returns
    {"too_short": [...], "ml_systematic": [...], "n_checked": int, "mapped": bool}.  Every list is
    empty when the switch is off (the caller does not invoke this) or when the structure has no
    mappable SMILES -- never a partial / guessed result.  Reference-free apart from the shipped
    bands; a bond type with no shipped band is skipped, not fabricated."""
    P = np.asarray(P, float)
    n = len(syms)
    result = {"too_short": [], "ml_systematic": [], "n_checked": 0, "mapped": False}
    m = Chem.MolFromSmiles(smiles) if (Chem is not None and smiles) else None
    imap = _resolve_map(syms, P, smiles, m)
    if imap is None:
        return result
    result["mapped"] = True

    # ---- (a) organic bonds (both endpoints non-metal) ------------------------------------------
    for bd in organic_bonds_from_smiles(smiles):
        a, b = bd["a"], bd["b"]
        if a not in imap or b not in imap:
            continue
        ia, ib = imap[a], imap[b]
        if not (0 <= ia < n and 0 <= ib < n) or ia == ib:
            continue
        d = _dist(P[ia], P[ib])
        fl = organic_floor(bd["ea"], bd["eb"], bd["order"], floor_pad)
        if fl is None:
            continue                        # no shipped floor for this bond type
        result["n_checked"] += 1
        if d < fl:
            frac = (fl - d) / fl if fl > 0 else 0.0
            result["too_short"].append({
                "a": ia, "b": ib, "ea": bd["ea"], "eb": bd["eb"], "order": bd["order"],
                "d": round(d, 4), "floor": round(fl, 4), "below_frac": round(frac, 4),
                "severity": round(1.0 + frac / SEV_SCALE, 3), "source": "org",
            })

    # ---- (a) metal-ligand bonds (exactly one endpoint a coordination centre) --------------------
    for bd in ml_bonds_from_smiles(smiles):
        mk, lk = bd["m"], bd["l"]
        if mk not in imap or lk not in imap:
            continue
        im, il = imap[mk], imap[lk]
        if not (0 <= im < n and 0 <= il < n) or im == il:
            continue
        d = _dist(P[im], P[il])
        fl = ml_floor(bd["metal"], bd["donor"], bd["kind"], floor_pad)
        if fl is None:
            continue                        # no shipped M-L band for this pair (H donors included)
        result["n_checked"] += 1
        if d < fl:
            frac = (fl - d) / fl if fl > 0 else 0.0
            result["too_short"].append({
                "a": im, "b": il, "ea": bd["metal"], "eb": bd["donor"], "order": bd["kind"],
                "d": round(d, 4), "floor": round(fl, 4), "below_frac": round(frac, 4),
                "severity": round(1.0 + frac / SEV_SCALE, 3), "source": "ml",
            })

    # ---- (b) systematic M-L deviation per coordination centre -----------------------------------
    # group the M-L bonds (the ones with a shipped median) by centre (metal xyz index)
    by_centre: Dict[int, List[Dict]] = {}
    for bd in ml_bonds_from_smiles(smiles):
        mk, lk = bd["m"], bd["l"]
        if mk not in imap or lk not in imap:
            continue
        im, il = imap[mk], imap[lk]
        if not (0 <= im < n and 0 <= il < n) or im == il:
            continue
        mu = ml_median(bd["metal"], bd["donor"], bd["kind"])
        if mu is None:
            continue                        # no shipped statistics for this bond type -> not assessable
        d = _dist(P[im], P[il])
        by_centre.setdefault(im, []).append({"donor": il, "d": d, "mu": mu,
                                             "metal": bd["metal"], "donor_el": bd["donor"]})
    for im, bonds in by_centre.items():
        if len(bonds) < ml_sys_min_bonds:
            continue
        devs = [b["d"] - b["mu"] for b in bonds]            # negative = too short
        if all(x < -ml_sys_margin for x in devs):
            direction = "short"
        elif all(x > ml_sys_margin for x in devs):
            direction = "long"
        else:
            continue                            # not all in the same direction beyond the margin
        mean_dev = sum(abs(x) for x in devs) / len(devs)
        result["ml_systematic"].append({
            "metal": im, "metal_el": bonds[0]["metal"], "direction": direction,
            "donors": [b["donor"] for b in bonds],
            "n_bonds": len(bonds), "mean_dev": round(mean_dev, 4),
            "margin": ml_sys_margin,
            "severity": round(1.0 + (mean_dev - ml_sys_margin) / SEV_SCALE, 3),
        })

    result["too_short"].sort(key=lambda r: -r["severity"])
    result["ml_systematic"].sort(key=lambda r: -r["severity"])
    return result
