#!/usr/bin/env python3
"""simulated_xrd_pattern.py — Phase 12 metric: simulated powder-XRD / PDF
match vs CCDC reference structures.

Why
---
The Nature-paper claim that DELFIN structures are "XRD-indistinguishable"
from CCDC ground truth needs a measurement that LITERALLY simulates the
powder XRD pattern of the proposed structure and the CCDC reference, then
quantifies how close the two patterns are.  Bond/angle/torsion z-scores do
NOT do this — they probe local geometry; XRD probes the whole molecular
fingerprint.

How
---
For each XYZ frame in a pool:

  1.  Try pymatgen's `XRDCalculator` (Cu Kα, 2θ 5-90°) on the molecule
      placed in a 30×30×30 Å P1 box.  Compute pattern.
  2.  If pymatgen is not installed (this install: not installed), or for
      every frame anyway, ALSO compute the pair-distribution function (PDF):
        - all pairwise inter-atomic distances (heavy atoms only),
        - Gaussian-smeared histogram on 0..15 Å, 0.05 Å bins.
      This is the well-known "atomic PDF" used in total-scattering analyses
      and is information-equivalent to powder XRD for amorphous samples.
  3.  Find the matching CCDC refcode by:
        a) refcode-in-filename hit, e.g. `042-<REFCODE>.xyz` → <REFCODE>
        b) refcode-in-comment hit (smi=<REFCODE>)
        c) molecular-formula match against parsed mol2 reference set
      Compute the same XRD/PDF on the CCDC reference (cache per refcode).
  4.  Pattern similarity:
        - PDF correlation coefficient (Pearson r)
        - Rietveld-style weighted profile R-factor (Rwp)
        - (if pymatgen) XRD peak-position cross-correlation

Output (per frame, JSONL)
  path, frame_idx, smiles,
  refcode_matched, match_method,
  pdf_correlation,            # Pearson r over PDF histogram bins
  pdf_R_factor,               # Σ|q-r|² / Σr² (lower = better)
  xrd_R_factor,               # only when pymatgen present (else null)
  n_atoms

Summary (per pool)
  xrd_pdf_correlation_mean   (higher = better)
  xrd_R_factor_mean          (lower  = better)
  n_matched_ccdc, n_no_ref

Usage
  python simulated_xrd_pattern.py <archive_dir|xyz> [--ref-dir DIR] [options]

  --ref-dir DIR  folder of reference crystal .mol2 files named by refcode
                 (default: the crystal folder of delfin.weddell._config, WEDDELL_CRYSTAL_DIR)
"""
from __future__ import annotations

import argparse
import json
import math
import os
import re
import sys
from collections import Counter
from pathlib import Path
from typing import Dict, List, Optional, Tuple

_HERE = Path(__file__).resolve().parent

from delfin.weddell import _config  # noqa: E402
from delfin.weddell.detectors._crystal_api_utils import (  # noqa: E402
    iter_xyz_archive, parse_xyz_frames, safe_mean, safe_median,
    write_jsonl, _dist, METALS,
)

DEFAULT_CRYSTAL_DIR = _config.crystal_dir()   # None when no crystal folder is configured

# ----------------------------------------------------------------------------
# PDF (Pair-Distribution-Function) — primary similarity engine.
# ----------------------------------------------------------------------------

PDF_RMAX = 15.0       # Å
PDF_BIN = 0.05        # Å
PDF_SIGMA = 0.10      # Å Gaussian smear (corresponds to 2θ peak FWHM)
PDF_NBINS = int(PDF_RMAX / PDF_BIN)


def pdf_from_atoms(atoms, include_h: bool = False) -> List[float]:
    """Return Gaussian-smeared PDF histogram (length PDF_NBINS).

    Each pairwise distance contributes a Gaussian centred at d with σ=PDF_SIGMA,
    weighted by Z_i * Z_j (atomic-number product, classic powder weighting).
    """
    # Atomic numbers (use the smallest table that covers everything we hit)
    Z = {
        "H": 1, "He": 2, "Li": 3, "Be": 4, "B": 5, "C": 6, "N": 7, "O": 8,
        "F": 9, "Ne": 10, "Na": 11, "Mg": 12, "Al": 13, "Si": 14, "P": 15,
        "S": 16, "Cl": 17, "Ar": 18, "K": 19, "Ca": 20,
        "Sc": 21, "Ti": 22, "V": 23, "Cr": 24, "Mn": 25, "Fe": 26, "Co": 27,
        "Ni": 28, "Cu": 29, "Zn": 30, "Ga": 31, "Ge": 32, "As": 33, "Se": 34,
        "Br": 35, "Rb": 37, "Sr": 38, "Y": 39, "Zr": 40, "Nb": 41, "Mo": 42,
        "Tc": 43, "Ru": 44, "Rh": 45, "Pd": 46, "Ag": 47, "Cd": 48, "In": 49,
        "Sn": 50, "Sb": 51, "Te": 52, "I": 53, "Cs": 55, "Ba": 56, "La": 57,
        "Ce": 58, "Pr": 59, "Nd": 60, "Sm": 62, "Eu": 63, "Gd": 64, "Tb": 65,
        "Dy": 66, "Ho": 67, "Er": 68, "Tm": 69, "Yb": 70, "Lu": 71, "Hf": 72,
        "Ta": 73, "W": 74, "Re": 75, "Os": 76, "Ir": 77, "Pt": 78, "Au": 79,
        "Hg": 80, "Tl": 81, "Pb": 82, "Bi": 83, "Th": 90, "U": 92,
    }
    h = [0.0] * PDF_NBINS
    n = len(atoms)
    if include_h:
        elems = [e for e, _ in atoms]
        coords = [p for _, p in atoms]
    else:
        elems, coords = [], []
        for e, p in atoms:
            if e != "H":
                elems.append(e)
                coords.append(p)
    n2 = len(elems)
    if n2 < 2:
        return h
    inv_sigma2 = 1.0 / (2.0 * PDF_SIGMA * PDF_SIGMA)
    norm = 1.0 / (PDF_SIGMA * math.sqrt(2.0 * math.pi))
    # half-window: 4 sigma covers ~99.99% of Gaussian
    half = int(4.0 * PDF_SIGMA / PDF_BIN) + 1
    for i in range(n2):
        zi = Z.get(elems[i], 6)
        xi, yi, zii = coords[i]
        for j in range(i + 1, n2):
            zj = Z.get(elems[j], 6)
            dx = coords[j][0] - xi
            dy = coords[j][1] - yi
            dz = coords[j][2] - zii
            d = math.sqrt(dx * dx + dy * dy + dz * dz)
            if d <= 0 or d >= PDF_RMAX:
                continue
            wgt = zi * zj
            ctr = int(d / PDF_BIN)
            for k in range(max(0, ctr - half), min(PDF_NBINS, ctr + half + 1)):
                r = (k + 0.5) * PDF_BIN
                dr = r - d
                h[k] += wgt * norm * math.exp(-dr * dr * inv_sigma2)
    return h


def pearson(a: List[float], b: List[float]) -> float:
    n = min(len(a), len(b))
    if n < 2:
        return float("nan")
    sa = sum(a[:n]) / n
    sb = sum(b[:n]) / n
    num = 0.0
    da2 = 0.0
    db2 = 0.0
    for i in range(n):
        da = a[i] - sa
        db = b[i] - sb
        num += da * db
        da2 += da * da
        db2 += db * db
    den = math.sqrt(da2 * db2)
    if den < 1e-12:
        return float("nan")
    return num / den


def r_factor(query: List[float], ref: List[float]) -> float:
    """Rietveld-style weighted profile R-factor.
        Rwp = sqrt( Σ (q_i - r_i)² / Σ r_i² )
    """
    n = min(len(query), len(ref))
    num = 0.0
    den = 0.0
    # normalize both to unit area first (XRD patterns are intensity-relative)
    sq = sum(query[:n]) or 1.0
    sr = sum(ref[:n]) or 1.0
    for i in range(n):
        q = query[i] / sq
        r = ref[i] / sr
        d = q - r
        num += d * d
        den += r * r
    if den < 1e-12:
        return float("nan")
    return math.sqrt(num / den)


# ----------------------------------------------------------------------------
# pymatgen-XRD path (optional)
# ----------------------------------------------------------------------------

_PYMATGEN_OK: Optional[bool] = None


def have_pymatgen() -> bool:
    global _PYMATGEN_OK
    if _PYMATGEN_OK is None:
        try:
            from pymatgen.analysis.diffraction.xrd import XRDCalculator  # noqa: F401
            from pymatgen.core import Lattice, Structure  # noqa: F401
            _PYMATGEN_OK = True
        except Exception:
            _PYMATGEN_OK = False
    return _PYMATGEN_OK


def xrd_pattern_pymatgen(atoms, box: float = 30.0,
                         two_theta_range=(5.0, 90.0),
                         bin_deg: float = 0.05) -> Optional[List[float]]:
    """Return Cu Kα powder pattern as a regularly-binned intensity vector,
    or None if pymatgen is unavailable / the call fails."""
    if not have_pymatgen():
        return None
    try:
        from pymatgen.analysis.diffraction.xrd import XRDCalculator
        from pymatgen.core import Lattice, Structure
        lat = Lattice.cubic(box)
        elems = []
        frac = []
        for e, (x, y, z) in atoms:
            elems.append(e)
            # center the molecule in the box
            frac.append([(x + box / 2.0) / box,
                         (y + box / 2.0) / box,
                         (z + box / 2.0) / box])
        s = Structure(lat, elems, frac, coords_are_cartesian=False)
        calc = XRDCalculator(wavelength="CuKa")
        ptn = calc.get_pattern(s, two_theta_range=two_theta_range)
        # Discretise: lay each peak (x, intensity) on a Gaussian of σ=0.1°
        lo, hi = two_theta_range
        nbins = int((hi - lo) / bin_deg)
        h = [0.0] * nbins
        sigma = 0.15
        inv_sigma2 = 1.0 / (2.0 * sigma * sigma)
        norm = 1.0 / (sigma * math.sqrt(2.0 * math.pi))
        half = int(4.0 * sigma / bin_deg) + 1
        for x, ity in zip(ptn.x, ptn.y):
            ctr = int((x - lo) / bin_deg)
            for k in range(max(0, ctr - half), min(nbins, ctr + half + 1)):
                r = lo + (k + 0.5) * bin_deg
                dr = r - x
                h[k] += ity * norm * math.exp(-dr * dr * inv_sigma2)
        return h
    except Exception:
        return None


# ----------------------------------------------------------------------------
# CCDC reference index (refcode → atoms).
# ----------------------------------------------------------------------------

_REF_CACHE: Dict[str, List[Tuple[str, Tuple[float, float, float]]]] = {}
_REF_FORMULA: Dict[str, str] = {}
_REF_PDF: Dict[str, List[float]] = {}
_REF_XRD: Dict[str, Optional[List[float]]] = {}


def parse_mol2(path: str) -> List[Tuple[str, Tuple[float, float, float]]]:
    atoms: List[Tuple[str, Tuple[float, float, float]]] = []
    with open(path) as fh:
        block = None
        for line in fh:
            ln = line.rstrip("\n")
            if ln.startswith("@<TRIPOS>"):
                block = ln[len("@<TRIPOS>"):]
                continue
            if block == "ATOM":
                p = ln.split()
                if len(p) < 6:
                    continue
                try:
                    x, y, z = float(p[2]), float(p[3]), float(p[4])
                except ValueError:
                    continue
                # column 6 is sybyl type "C.ar" etc.; column 2 is label "C1"
                # Use the SYBYL type or label to recover element.
                token = p[5].split(".")[0]
                # if token is "Du" or non-element, try the label
                if not re.match(r"^[A-Z][a-z]?$", token):
                    label = p[1]
                    m = re.match(r"^([A-Z][a-z]?)", label)
                    if m:
                        token = m.group(1)
                    else:
                        continue
                atoms.append((token, (x, y, z)))
    return atoms


def hill_formula(atoms) -> str:
    counts = Counter(e for e, _ in atoms)
    parts = []
    for el in ("C", "H"):
        if el in counts:
            n = counts.pop(el)
            parts.append(f"{el}{n if n > 1 else ''}")
    for el in sorted(counts):
        n = counts[el]
        parts.append(f"{el}{n if n > 1 else ''}")
    return "".join(parts)


def load_ref_dir(ref_dir: str) -> None:
    """Populate _REF_CACHE: filename-stem → atoms.  Lazy."""
    if _REF_CACHE:
        return
    p = Path(ref_dir)
    if not p.is_dir():
        sys.stderr.write(f"[xrd] WARN: ref dir not found: {ref_dir}\n")
        return
    for f in sorted(p.iterdir()):
        if f.suffix.lower() != ".mol2":
            continue
        try:
            atoms = parse_mol2(str(f))
        except Exception as e:
            sys.stderr.write(f"[xrd] mol2 parse fail {f.name}: {e}\n")
            continue
        if not atoms:
            continue
        stem = f.stem.upper()
        _REF_CACHE[stem] = atoms
        _REF_FORMULA[stem] = hill_formula(atoms)
    sys.stderr.write(f"[xrd] loaded {len(_REF_CACHE)} CCDC refs from {ref_dir}\n")


def get_ref_pdf(ref: str) -> Optional[List[float]]:
    if ref not in _REF_CACHE:
        return None
    if ref not in _REF_PDF:
        _REF_PDF[ref] = pdf_from_atoms(_REF_CACHE[ref])
    return _REF_PDF[ref]


def get_ref_xrd(ref: str) -> Optional[List[float]]:
    if ref not in _REF_CACHE:
        return None
    if ref not in _REF_XRD:
        _REF_XRD[ref] = xrd_pattern_pymatgen(_REF_CACHE[ref])
    return _REF_XRD[ref]


# ----------------------------------------------------------------------------
# Refcode matching strategies
# ----------------------------------------------------------------------------

_REFCODE_RE = re.compile(r"\b([A-Z]{4,8}\d{0,3})\b")  # CCDC refcode shape


def smiles_from_comment(comment: str) -> str:
    if not comment:
        return ""
    for tok in comment.split():
        if tok.startswith("smi="):
            return tok[4:]
    return ""


def match_refcode(xyz_path: str, smi: str, formula: str) -> Tuple[Optional[str], str]:
    """Return (refcode, match_method) or (None, 'no_match')."""
    # 1) filename hit
    stem = Path(xyz_path).stem
    # support 042-<REFCODE> style (number-CODE)
    for cand in re.findall(_REFCODE_RE, stem.upper()):
        if cand in _REF_CACHE:
            return cand, "filename"
    # 2) SMILES/comment hit
    for cand in re.findall(_REFCODE_RE, smi.upper()):
        if cand in _REF_CACHE:
            return cand, "smiles"
    # 3) formula match
    if formula:
        hits = [r for r, f in _REF_FORMULA.items() if f == formula]
        if len(hits) == 1:
            return hits[0], "formula"
        # if multiple — return None (ambiguous)
    return None, "no_match"


# ----------------------------------------------------------------------------
# Driver
# ----------------------------------------------------------------------------

def process_one_frame(atoms, xyz_path, smi):
    formula = hill_formula(atoms)
    ref, method = match_refcode(xyz_path, smi, formula)
    rec = {
        "n_atoms": len(atoms),
        "formula": formula,
        "refcode_matched": ref,
        "match_method": method,
        "pdf_correlation": None,
        "pdf_R_factor": None,
        "xrd_R_factor": None,
    }
    if ref is None:
        return rec
    qpdf = pdf_from_atoms(atoms)
    rpdf = get_ref_pdf(ref)
    if rpdf is None:
        return rec
    rec["pdf_correlation"] = round(pearson(qpdf, rpdf), 4)
    rec["pdf_R_factor"] = round(r_factor(qpdf, rpdf), 4)
    qxrd = xrd_pattern_pymatgen(atoms)
    rxrd = get_ref_xrd(ref)
    if qxrd is not None and rxrd is not None:
        rec["xrd_R_factor"] = round(r_factor(qxrd, rxrd), 4)
    return rec


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("archive", help="directory of XYZ files OR single .xyz")
    ap.add_argument("--ref-dir", default=DEFAULT_CRYSTAL_DIR,
                    help="folder of reference crystal .mol2 files (default: WEDDELL_CRYSTAL_DIR)")
    ap.add_argument("--sample", type=int, default=None)
    ap.add_argument("--output", default=None, help="JSONL per-frame")
    ap.add_argument("--summary", default=None, help="aggregate JSON summary")
    args = ap.parse_args()
    if not args.ref_dir:
        sys.exit("simulated_xrd_pattern: no reference crystal folder (pass --ref-dir DIR or set WEDDELL_CRYSTAL_DIR)")

    if (args.output and os.path.isfile(args.output)
            and args.summary and os.path.isfile(args.summary)
            and os.path.getsize(args.summary) > 200):
        sys.stderr.write(f"[xrd] idempotent skip — outputs already present\n")
        return

    load_ref_dir(args.ref_dir)

    n_files = 0
    n_frames = 0
    n_matched = 0
    n_no_ref = 0
    n_err = 0
    pdf_corr_vals: List[float] = []
    pdf_r_vals: List[float] = []
    xrd_r_vals: List[float] = []
    out_records: List[dict] = []

    for xyz_path in iter_xyz_archive(args.archive, sample=args.sample):
        n_files += 1
        try:
            frames = list(parse_xyz_frames(xyz_path))
        except Exception as e:
            n_err += 1
            out_records.append({"path": xyz_path, "frame_idx": -1,
                                "error": f"parse: {type(e).__name__}: {e}"})
            continue
        for fi, (comment, atoms) in enumerate(frames):
            n_frames += 1
            smi = smiles_from_comment(comment)
            rec = {"path": xyz_path, "frame_idx": fi, "smiles": smi}
            try:
                rec.update(process_one_frame(atoms, xyz_path, smi))
            except Exception as e:
                rec["error"] = f"detect: {type(e).__name__}: {e}"
                n_err += 1
                out_records.append(rec)
                continue
            if rec.get("refcode_matched"):
                n_matched += 1
                if rec.get("pdf_correlation") is not None and not math.isnan(rec["pdf_correlation"]):
                    pdf_corr_vals.append(rec["pdf_correlation"])
                if rec.get("pdf_R_factor") is not None and not math.isnan(rec["pdf_R_factor"]):
                    pdf_r_vals.append(rec["pdf_R_factor"])
                if rec.get("xrd_R_factor") is not None and not math.isnan(rec["xrd_R_factor"]):
                    xrd_r_vals.append(rec["xrd_R_factor"])
            else:
                n_no_ref += 1
            out_records.append(rec)

    if args.output:
        os.makedirs(os.path.dirname(os.path.abspath(args.output)) or ".", exist_ok=True)
        write_jsonl(out_records, args.output)
        sys.stderr.write(f"[xrd] wrote {len(out_records)} records → {args.output}\n")
    else:
        for r in out_records:
            print(json.dumps(r, sort_keys=True))

    summary = {
        "archive": args.archive,
        "n_files": n_files,
        "n_frames": n_frames,
        "n_matched_ccdc": n_matched,
        "n_no_ref": n_no_ref,
        "n_errors": n_err,
        "pymatgen_available": have_pymatgen(),
        "xrd_pdf_correlation_mean": safe_mean(pdf_corr_vals),
        "xrd_pdf_correlation_median": safe_median(pdf_corr_vals),
        "xrd_pdf_R_factor_mean": safe_mean(pdf_r_vals),
        "xrd_pdf_R_factor_median": safe_median(pdf_r_vals),
        "xrd_pattern_R_factor_mean": safe_mean(xrd_r_vals) if xrd_r_vals else None,
        "n_with_pdf_score": len(pdf_corr_vals),
        "n_with_xrd_score": len(xrd_r_vals),
    }
    sys.stderr.write(json.dumps(summary, indent=2, sort_keys=True) + "\n")
    if args.summary:
        with open(args.summary, "w") as fh:
            json.dump(summary, fh, indent=2, sort_keys=True)
        sys.stderr.write(f"[xrd] summary → {args.summary}\n")


if __name__ == "__main__":
    main()
