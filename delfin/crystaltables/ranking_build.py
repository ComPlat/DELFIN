"""Build the crystal-frequency table of the ranking (R2) from a folder of crystal structures.

The table counts, per coordination PATTERN, how often each ARRANGEMENT of the
donors occurs in crystals:

* pattern -- ``M|CN|k:els,k:els,...``: the one metal, its coordination number
  and the multiset of ligand units, each as its denticity and the sorted
  donor elements (``Cu|4|2:NN,2:NN``);
* arrangement -- the polyhedron, the donor element at every vertex and the
  vertex set of every multidentate unit, canonical under the polyhedron's
  rotations AND its mirror (enantiomers merged: crystal statistics of
  racemates carry no handedness).

Both are read from each crystal the way WEDDELL reads a crystal
(:mod:`delfin.weddell.detectors.find_isomer_coverage`, under the judge
configuration of the paper, ``delfin/weddell/configs/paper_2026.env``): the
crystal's own donors (the eye's per-donor cutoff), its own ligand units on the
crystal graph, its own polyhedron (best continuous-shape fit) and WEDDELL's
orbit key on it. WEDDELL itself is only read, never changed.

Input: a folder of ``<id>.xyz`` files holding one complete complex each (the
COD clean-up of the shipped WEDDELL tables, or the CSD export of
``delfin/weddell/tools/calibration/export_csd_corpus.py``). Structures with
more than one metal atom are skipped. Held-out systems never enter a table:
``--exclude`` takes ``id;SMILES`` / ``id|SMILES`` files and drops every
structure whose heavy-atom formula equals the formula of a listed complex (or
of one of its metal-bearing fragments) and, for CSD ids, every structure of a
listed refcode family; ``--exclude-formulas`` takes such formulas directly
(one per line). One count per (heavy formula, pattern, arrangement): a
database often holds one compound several times.

    python -m delfin.crystaltables.ranking_build --corpus DIR --out TABLE.tsv \\
        --source "COD 2026-05-21 (Crystallography Open Database, CC0), ..." [--exclude F1,F2] [--workers N]

The shipped table ``delfin/crystaltables/data/crystal_frequency_cod.tsv`` was
written by this module from the COD metal set of the WEDDELL tables
(``delfin/weddell/calibration/cod/cod_metal.ids.gz``).
"""
from __future__ import annotations

import argparse
import os
import re
import sys
import time
from collections import Counter, defaultdict
from functools import lru_cache
from multiprocessing import Pool
from typing import Dict, Iterable, List, Optional, Sequence, Set, Tuple

#: Version of the key definition. A table built with another key version is
#: not comparable; the loader reports it.
KEY_VERSION = "1"
HEADER_COLUMNS = "# pattern\tarrangement\tn"
_EL_RE = re.compile(r"[A-Z][a-z]?")
_ROOT_RE = re.compile(r"^([A-Z]{6})")
_ISO = None


def rk_judge_env() -> Dict[str, str]:
    """The judge configuration the keys are read under (the paper's switches)."""
    from delfin.common.weddell_judge import config_env
    return config_env("paper_2026")


def rk_iso():
    """WEDDELL's isomer module, imported once per process under the judge configuration."""
    global _ISO
    if _ISO is None:
        os.environ.update(rk_judge_env())
        from delfin.weddell.detectors import find_isomer_coverage as iso
        _ISO = iso
    return _ISO


# ----------------------------------------------------------------------------------------------- keys
def rk_pattern_key(metal: str, cn: int, units: Iterable[Tuple[int, str]]) -> str:
    """``M|CN|k:els,...`` with the units sorted."""
    return f"{metal}|{int(cn)}|" + ",".join(f"{k}:{e}" for k, e in sorted(units))


def rk_smiles_pattern(smiles: str) -> Optional[str]:
    """The pattern of a one-metal SMILES (donors = the metal's neighbours; units = the
    connected ligand pieces once the metal is removed), or None."""
    from rdkit import Chem
    iso = rk_iso()
    m = Chem.MolFromSmiles(smiles, sanitize=False)
    if m is None:
        return None
    mets = [a for a in m.GetAtoms() if a.GetSymbol() in iso.METALS]
    if len(mets) != 1:
        return None
    mi = mets[0].GetIdx()
    donors = {n.GetIdx() for n in mets[0].GetNeighbors()}
    seen, units = set(), []
    for d in sorted(donors):
        if d in seen:
            continue
        stack, comp = [d], {d}
        while stack:
            c = stack.pop()
            for n in m.GetAtomWithIdx(c).GetNeighbors():
                j = n.GetIdx()
                if j != mi and j not in comp:
                    comp.add(j)
                    stack.append(j)
        seen |= comp
        arms = sorted(x for x in comp if x in donors)
        units.append((len(arms), "".join(sorted(m.GetAtomWithIdx(x).GetSymbol() for x in arms))))
    return rk_pattern_key(mets[0].GetSymbol(), len(donors), units)


@lru_cache(maxsize=None)
def rk_mirror_perm(geom: str) -> Optional[Tuple[int, ...]]:
    """Vertex permutation induced by a reflection of the ideal polyhedron (up to a rotation)."""
    import numpy as np
    iso = rk_iso()
    V = np.asarray(iso._GEOM_REF[geom], float)
    V = V / np.linalg.norm(V, axis=1, keepdims=True)
    perm, resid = iso._kabsch_best_perm(V * np.array([-1.0, 1.0, 1.0]), V)
    if resid > 1e-3:
        return None
    return tuple(int(x) for x in perm)


def rk_decode(fp, n: int):
    """WEDDELL fingerprint -> (element per vertex, [(unit class, vertex tuple)]) or None."""
    iso = rk_iso()
    vert: List[Optional[str]] = [None] * n
    hyper = []
    if fp and fp[0] == iso._OKEY_TAG:
        for typ, vs in fp[1]:
            els = _EL_RE.findall(typ.split(":", 1)[0])
            vv = [v[0] if isinstance(v, tuple) else v for v in vs]
            if len(els) != len(vv):
                return None
            for a, v in enumerate(vv):
                vert[v] = els[a]
            if len(vv) > 1:
                hyper.append(((len(vv), "".join(sorted(els))), tuple(vv)))
    else:
        lab, edges = fp
        if len(lab) != n:
            return None
        vert = list(lab)
        for e in edges:
            hyper.append(((2, "".join(sorted(vert[v] for v in e))), tuple(e)))
    if any(x is None for x in vert):
        return None
    return vert, hyper


def rk_arrangement_key(fp, geom: Optional[str]) -> Optional[str]:
    """Canonical arrangement key (string) of one WEDDELL fingerprint on polyhedron ``geom``."""
    iso = rk_iso()
    if fp is None or geom is None or geom not in iso._GROUPS:
        return None
    group, n = iso._GROUPS[geom]
    dec = rk_decode(fp, n)
    if dec is None:
        return None
    vert, hyper = dec
    mp = rk_mirror_perm(geom)
    best = None
    for m0 in [tuple(range(n))] + ([mp] if mp else []):
        for g in group:
            gm = [g[m0[v]] for v in range(n)]
            lab = tuple(e for _, e in sorted((gm[v], vert[v]) for v in range(n)))
            hy = tuple(sorted((c, tuple(sorted(gm[v] for v in vs))) for c, vs in hyper))
            if best is None or (lab, hy) < best:
                best = (lab, hy)
    lab, hy = best
    return geom + "|" + "".join(lab) + "|" + ";".join(f"{c[0]}{c[1]}@" + ".".join(map(str, vs)) for c, vs in hy)


def rk_heavy_formula(symbols: Iterable[str]) -> str:
    c = Counter(s for s in symbols if s != "H")
    return " ".join(f"{e}{c[e]}" for e in sorted(c))


def rk_structure_row(path: str) -> Tuple[str, str, int, str, int, str, str]:
    """(id, metal, cn, pattern, hapto, arrangement or '!reason', heavy formula) of one crystal."""
    from pathlib import Path
    iso = rk_iso()
    sid = os.path.basename(path)[:-4]
    try:
        frames = list(iso.parse_multiframe_xyz(Path(path)))
        atoms = frames[0][1] if frames else None
    except Exception as exc:  # noqa: BLE001 - one structure never stops a build
        return sid, "", 0, "", 0, f"!read {type(exc).__name__}", ""
    if not atoms:
        return sid, "", 0, "", 0, "!read_none", ""
    form = rk_heavy_formula(a[0] for a in atoms)
    mets = [i for i, a in enumerate(atoms) if a[0] in iso.METALS]
    if len(mets) != 1:
        return sid, "", 0, "", 0, f"!metals_{min(len(mets), 2)}", form
    mi = mets[0]
    metal = atoms[mi][0]
    try:
        donors = iso._find_donors(atoms, mi)
        cn = len(donors)
        if cn == 0:
            return sid, metal, 0, "", 0, "!cn0", form
        nb = iso._nonmetal_graph(atoms)
        ds = set(donors)
        hapto = int(any(j in ds for d in donors for j in nb.get(d, ())))
        geom = iso._crystal_geometry(atoms, cn)
        if geom is None:
            return sid, metal, cn, "", hapto, "!no_geom", form
        donors = iso._find_donors(atoms, mi, cn_cap=cn)
        if len(donors) != cn:
            return sid, metal, cn, "", hapto, "!donors", form
        units = iso._ligand_units(atoms, donors, nb)
        fp, _resid = iso._realized_okey(atoms, mi, donors, geom, units, None)
        if fp is None:
            return sid, metal, cn, "", hapto, "!no_fp", form
        cls = [(len(u["arms"]), "".join(sorted(u["el"]))) for u in units]
        key = rk_arrangement_key(fp, geom)
    except Exception as exc:  # noqa: BLE001
        return sid, metal, 0, "", 0, f"!err {type(exc).__name__}", form
    if key is None:
        return sid, metal, cn, "", hapto, "!no_key", form
    return sid, metal, cn, rk_pattern_key(metal, cn, cls), hapto, key, form


# ----------------------------------------------------------------------------------------------- built frames
def rk_pattern_cn(pattern: Optional[str]) -> int:
    """The coordination number a pattern key names (0 when there is none)."""
    try:
        return int(str(pattern).split("|")[1])
    except (IndexError, TypeError, ValueError):
        return 0


def rk_frame_spec(frames: Sequence[List[tuple]], smiles: str) -> Optional[dict]:
    """WEDDELL's donor map of a build from its SMILES (``_graph_spec_from_smiles``): the
    metal, its donors and the heavy-atom graph come from the SMILES, mapped onto the first
    intact frame; None when no frame maps."""
    iso = rk_iso()
    try:
        spec = iso._graph_spec_from_smiles(smiles, [("", a) for a in frames])
    except Exception:  # noqa: BLE001 - a build that maps nowhere falls back to distances
        return None
    return None if (spec is None or "error" in spec) else spec


def rk_frame_arrangement(atoms: List[tuple], cn: int, spec: Optional[dict] = None) -> Optional[str]:
    """Arrangement key of one BUILT frame, the R2 order's per-frame key.

    Read the way the evaluation read every built frame: the donors of the SMILES (``spec``,
    :func:`rk_frame_spec`; without one the eye's distance donors capped at ``cn``), the
    ligand units on that graph, the frame's OWN polyhedron (``_frame_geometry``, best
    continuous-shape fit) and WEDDELL's orbit key on it, accepted under the eye's per-donor
    residual floor (a force-mapped frame realises no arrangement). Same canonical key as the
    crystals of the table (:func:`rk_arrangement_key`). None when the frame has no key.
    """
    iso = rk_iso()
    if cn < 1:
        return None
    try:
        mets = [i for i, a in enumerate(atoms) if a[0] in iso.METALS]
        if len(mets) != 1:
            return None
        mi = mets[0]
        if spec is not None and spec.get("mi") == mi and len(spec.get("donors") or ()) == cn:
            donors, nb = list(spec["donors"]), spec["nb"]
        else:
            donors, nb = iso._find_donors(atoms, mi, cn_cap=cn), iso._nonmetal_graph(atoms)
        if len(donors) != cn:
            return None
        geom = iso._frame_geometry(atoms, mi, donors, cn)
        if geom is None:
            return None
        units = iso._ligand_units(atoms, donors, nb)
        fp, resid = iso._realized_okey(atoms, mi, donors, geom, units, None)
    except Exception:  # noqa: BLE001 - one frame never stops a ranking
        return None
    if fp is None or resid / max(1, cn) > iso._RESID_FLOOR_PER_DONOR:
        return None
    return rk_arrangement_key(fp, geom)


def rk_frame_keys(frames: Sequence[List[tuple]], smiles: str) -> Tuple[Optional[str], List[Optional[str]]]:
    """``(pattern of the SMILES, arrangement key of every frame)``: everything the R2 order
    reads from one ensemble. The donor map is made once per element order of the frames
    (builders do not all write the atoms in the SMILES order)."""
    pattern = rk_smiles_pattern(smiles) if smiles else None
    cn = rk_pattern_cn(pattern)
    if not pattern or cn < 1:
        return pattern, [None] * len(frames)
    by_order: Dict[Tuple[str, ...], List[int]] = defaultdict(list)
    for k, atoms in enumerate(frames):
        by_order[tuple(a[0] for a in atoms)].append(k)
    keys: List[Optional[str]] = [None] * len(frames)
    for idx in by_order.values():
        spec = rk_frame_spec([frames[k] for k in idx], smiles)
        if spec is not None and spec.get("cn") != cn:
            spec = None
        for k in idx:
            keys[k] = rk_frame_arrangement(frames[k], cn, spec)
    return pattern, keys


# ----------------------------------------------------------------------------------------------- table
def rk_exclusions(paths: Sequence[str]) -> Tuple[Set[str], Set[str]]:
    """(refcode family roots, heavy formulas) of every complex in ``id;SMILES`` / ``id|SMILES`` files."""
    from rdkit import Chem
    iso = rk_iso()
    roots, forms = set(), set()
    for p in paths:
        with open(p, encoding="utf-8") as fh:
            for ln in fh:
                s = ln.strip()
                if not s or s.startswith("#"):
                    continue
                sep = ";" if ";" in s else ("|" if "|" in s else None)
                rid, smi = s.split(sep, 1) if sep else (s, "")
                m = _ROOT_RE.match(rid.strip())
                if m:
                    roots.add(m.group(1))
                mol = Chem.MolFromSmiles(smi.strip(), sanitize=False) if smi.strip() else None
                if mol is None:
                    continue
                forms.add(rk_heavy_formula(a.GetSymbol() for a in mol.GetAtoms()))
                for frag in Chem.GetMolFrags(mol, asMols=False, sanitizeFrags=False):
                    sy = [mol.GetAtomWithIdx(i).GetSymbol() for i in frag]
                    if any(s2 in iso.METALS for s2 in sy):
                        forms.add(rk_heavy_formula(sy))
    return roots, forms


def rk_count(rows: Iterable[Sequence[str]], roots: Set[str] = frozenset(), forms: Set[str] = frozenset(),
             dedup: bool = True):
    """pattern -> Counter(arrangement -> n) and the bookkeeping counts."""
    table: Dict[str, Counter] = defaultdict(Counter)
    stat: Counter = Counter()
    seen = set()
    for sid, _metal, _cn, pat, _hap, key, form in rows:
        stat["structures"] += 1
        if str(key).startswith("!"):
            stat["no_key_" + str(key)[1:].split()[0]] += 1
            continue
        m = _ROOT_RE.match(sid)
        if (m and m.group(1) in roots) or form in forms:
            stat["excluded"] += 1
            continue
        k = (form, pat, key)
        if dedup and k in seen:
            stat["duplicate"] += 1
            continue
        seen.add(k)
        stat["used"] += 1
        table[pat][key] += 1
    return table, stat


def rk_write(table: Dict[str, Counter], out: str, source: str, generator: str) -> None:
    d = os.path.dirname(os.path.abspath(out))
    os.makedirs(d, exist_ok=True)
    tmp = out + ".tmp"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(f"# source: {source}\n# generator: {generator}\n# key_version: {KEY_VERSION}\n{HEADER_COLUMNS}\n")
        for pat in sorted(table):
            for key, n in sorted(table[pat].items(), key=lambda x: (-x[1], x[0])):
                fh.write(f"{pat}\t{key}\t{n}\n")
    os.replace(tmp, out)


def _rk_worker_init():
    rk_iso()


def main(argv: Optional[Sequence[str]] = None) -> int:
    ap = argparse.ArgumentParser(prog="python -m delfin.crystaltables.ranking_build",
                                 description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--corpus", required=True, help="folder of single-complex <id>.xyz files")
    ap.add_argument("--out", required=True, help="output TSV (never inside the repository)")
    ap.add_argument("--source", required=True, help="provenance label written as '# source: ...'")
    ap.add_argument("--exclude", default="", help="comma-separated id;SMILES files of held-out systems")
    ap.add_argument("--exclude-formulas", default="", help="file with one heavy-atom formula per line to drop")
    ap.add_argument("--ids", default="", help="optional file restricting the corpus to these ids (one per line)")
    ap.add_argument("--rows-out", default="", help="optional TSV of the per-structure keys (for audits)")
    ap.add_argument("--rows-in", default="", help="count a --rows-out file of an earlier run instead of "
                                                  "reading the corpus again (other exclusions, no dedup)")
    ap.add_argument("--no-dedup", action="store_true")
    ap.add_argument("--workers", type=int, default=8)
    a = ap.parse_args(argv)
    ids = sorted(f[:-4] for f in os.listdir(a.corpus) if f.endswith(".xyz"))
    if a.ids:
        keep = {ln.strip() for ln in open(a.ids, encoding="utf-8") if ln.strip()}
        ids = [i for i in ids if i in keep]
    paths = [os.path.join(a.corpus, i + ".xyz") for i in ids]
    roots, forms = rk_exclusions([p for p in a.exclude.split(",") if p]) if a.exclude else (set(), set())
    if a.exclude_formulas:
        forms |= {ln.strip() for ln in open(a.exclude_formulas, encoding="utf-8") if ln.strip()}
    t0 = time.time()
    if a.rows_in:
        keep = set(ids)
        with open(a.rows_in, encoding="utf-8") as fh:
            rows = [tuple(ln.rstrip("\n").split("\t")) for ln in fh if ln.strip()]
        rows = [r for r in rows if len(r) == 7 and r[0] in keep]
    else:
        with Pool(max(1, a.workers), initializer=_rk_worker_init) as pool:
            rows = list(pool.imap(rk_structure_row, paths, chunksize=50))
    if a.rows_out:
        with open(a.rows_out, "w", encoding="utf-8") as fh:
            for r in rows:
                fh.write("\t".join(str(x) for x in r) + "\n")
    table, stat = rk_count(rows, roots, forms, dedup=not a.no_dedup)
    gen = (f"delfin.crystaltables.ranking_build (key version {KEY_VERSION}; judge configuration paper_2026; "
           f"{len(ids)} structures; {'one count per formula, pattern and arrangement' if not a.no_dedup else 'no-dedup'}; "
           f"{len(roots)} excluded families, {len(forms)} excluded formulas)")
    rk_write(table, a.out, a.source, gen)
    print(f"{dict(stat)}; patterns {len(table)}, rows {sum(len(v) for v in table.values())}; {time.time() - t0:.0f} s")
    return 0


if __name__ == "__main__":
    sys.exit(main())
