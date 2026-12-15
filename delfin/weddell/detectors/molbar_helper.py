"""molbar_helper.py — MolBar barcode wrapper for the WEDDELL group-theoretic axis.

MolBar (J. Chem. Inf. Model. 2024) is a molecular identifier that is INVARIANT to
rotation / translation / atom-indexing / CONFORMATION, yet SENSITIVE to constitution
and CONFIGURATION (cis/trans, fac/mer, R/S, Lambda/Delta).  That makes it the exact
discriminator the isomer-completeness axis needs: two frames with different barcodes
are distinct coordination isomers; two frames with the SAME barcode are the SAME
isomer (mere conformers / re-emissions), no matter how their Cartesians differ.

Public API (import-safe, license-clean — molbar/rdkit/numpy only):
  barcode(coords, elements, mode="mb")  -> canonical barcode string, or None on any
                                           failure (molbar missing, parse error, ...).
                                           Never raises -> the eye never crashes.
  barcode_from_file(path, index=0)      -> barcode of frame `index` of an xyz file.
  section(barcode, i)                   -> i-th '|'-delimited barcode section (str|None).
  distinct_barcodes(frames)             -> (n_distinct, [barcode|None per frame]) deduped.

CLI (unchanged, gen-vs-ref topology/config match, used by run_all_detectors):
  python molbar_helper.py <gen.xyz> <ref.xyz>   ->  "<topo 0/1> <config 0/1>"
  F2 = heavy_atom_topology_spectrum (conformer-invariant connectivity);
  F3 = topography (configuration).
"""
from __future__ import annotations

import warnings

warnings.filterwarnings("ignore")


def _load():
    """Lazy import of molbar's coordinate + file barcode entry points.

    Returns (from_coords, from_file) or (None, None) if molbar is unavailable.
    Kept lazy + guarded so `import molbar_helper` never fails when molbar is
    absent (the eye then degrades to its geometric fingerprint fallback)."""
    try:
        from molbar.barcode import (get_molbar_from_coordinates as _c,
                                     get_molbar_from_file as _f)
        return _c, _f
    except Exception:
        return None, None


def barcode(coords, elements, mode: str = "mb"):
    """coords (Nx3 list/array) + elements (list of symbols) -> MolBar string, or None.

    Robust to every failure mode (molbar missing, singular geometry, timeout):
    returns None instead of raising so the caller can fall back gracefully."""
    from_coords, _ = _load()
    if from_coords is None:
        return None
    try:
        coords = [[float(x) for x in row] for row in coords]
        bc = from_coords(coords, list(elements), mode=mode)
        if isinstance(bc, str) and bc.strip():
            return bc
        return None
    except Exception:
        return None


def barcode_from_file(path: str, index: int = 0, mode: str = "mb"):
    """MolBar of frame `index` of an xyz file, or None on failure."""
    try:
        L = open(path).read().splitlines()
        i = 0
        fr = 0
        while i < len(L):
            try:
                n = int(L[i].split()[0])
            except Exception:
                break
            if fr == index:
                syms, P = [], []
                for ln in L[i + 2:i + 2 + n]:
                    t = ln.split()
                    if len(t) >= 4:
                        syms.append(t[0]); P.append([float(x) for x in t[1:4]])
                return barcode(P, syms, mode=mode)
            i += 2 + n; fr += 1
    except Exception:
        return None
    return None


def section(bc, i: int):
    """i-th '|'-delimited section of a barcode string (0-based), or None."""
    try:
        return bc.split("|")[i].strip()
    except Exception:
        return None


def distinct_barcodes(frames, mode: str = "mb"):
    """frames = iterable of (syms, coords).  Returns (n_distinct, barcodes) where
    barcodes[k] is the MolBar of frame k (or None).  n_distinct counts distinct
    non-None barcodes; frames whose barcode could not be computed are counted as
    individually distinct (conservative: never merges two frames we cannot verify
    identical)."""
    barcodes = []
    seen = set()
    n_none = 0
    for syms, P in frames:
        bc = barcode(P, syms, mode=mode)
        barcodes.append(bc)
        if bc is None:
            n_none += 1
        else:
            seen.add(bc)
    return len(seen) + n_none, barcodes


# ---------------------------------------------------------------------------
# CLI (unchanged behaviour) — gen-vs-ref topo/config match for run_all_detectors
# ---------------------------------------------------------------------------
def _dump_sections(path: str):
    """Diagnostic: barcode every frame of an xyz and report, per '|'-section, how many DISTINCT
    values it takes across the manifold.  The section whose distinct-count matches the chemistry
    (~n_theory) is the clean isomer discriminator; a section that over-splits (distinct >> theory)
    is carrying conformer/metric noise (unstable at floppy M-L distances), one that under-splits
    (distinct == 1 while isomers differ) is BLIND to that axis (e.g. connectivity can't see the
    polyhedron shape: Oh vs TPR share the same bond graph)."""
    L = open(path).read().splitlines(); i = 0; frames = []
    while i < len(L):
        try:
            n = int(L[i].split()[0])
        except Exception:
            break
        syms, P = [], []
        for ln in L[i + 2:i + 2 + n]:
            t = ln.split()
            if len(t) >= 4:
                syms.append(t[0]); P.append([float(x) for x in t[1:4]])
        frames.append((syms, P)); i += 2 + n
    bcs = [barcode(P, syms) for syms, P in frames]
    ok = [b for b in bcs if b]
    print(f"frames={len(frames)} barcoded={len(ok)} distinct_FULL_barcode={len(set(ok))}")
    if ok:
        nsec = max(len(b.split("|")) for b in ok)
        for s in range(nsec):
            vals = [section(b, s) for b in ok]
            vals = [v for v in vals if v is not None]
            print(f"  section[{s}] distinct={len(set(vals))}")


def _main():
    import sys
    if len(sys.argv) >= 3 and sys.argv[1] == "--dump":
        _dump_sections(sys.argv[2]); return
    try:
        from molbar.barcode import get_molbar_from_file as _gb
    except Exception:
        print("NA NA"); return

    def _F(p, i):
        try:
            return _gb(p, mode="mb").split("|")[i].strip()
        except Exception:
            return None

    g, r = sys.argv[1], sys.argv[2]
    f2g, f2r = _F(g, 5), _F(r, 5)
    f3g, f3r = _F(g, 6), _F(r, 6)
    topo = 1 if (f2g is not None and f2g == f2r) else 0
    conf = 1 if (f3g is not None and f3g == f3r) else 0
    print(f"{topo} {conf}")


if __name__ == "__main__":
    _main()
