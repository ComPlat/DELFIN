#!/usr/bin/env python
"""donor_env_coloring_measure.py -- MEASUREMENT ONLY.  No build, no geometry, no flag,
no change to the builder.  Pure combinatorics over the existing Burnside machinery.

THE CLAIM UNDER TEST
--------------------
converter_backend.py:2216 `lab_elem[lab] = lg["donor_elem"]` was reported as "the Polya
enumerator colours the polyhedron vertices by the ELEMENT of the donor".  Read the code:
`lab_elem` feeds ONLY `_classify_coloring` (the cis/trans/fac/mer NAME).  The Polya spec
in the monodentate path is `Counter(Chem.MolToSmiles(fragment))` -- whole-ligand identity.
The place where an ELEMENT really decides the enumeration is

    converter_backend.py:1485   "asym": len(set(lg.get("donor_elems", []))) > 1

-- the flag that tells polya_isomer_count.enumerate_chelate_configs whether a chelate's
arms are distinguishable.  Two chemically different arms of the SAME element (imine-N vs
amine-NH) read as symmetric, so the arm-swap configs are never enumerated and canon_key
merges them.  That is the mechanism this script quantifies.

FOUR COUNTS PER SYSTEM (all from the SHIPPED enumerators, nothing is built)
--------------------------------------------------------------------------
 A   today          shipped delfin.manta.polya_isomer_count, type = fragment SMILES,
                    asym = len(set(donor_elems)) > 1
 B   env-descriptor same enumerator, type = SMILES + sorted donor descriptors,
                    asym = len(set(donor descriptors)) > 1
 B2  symmetry-class same enumerator, same type refinement, but asym decided by RDKit
                    graph symmetry classes (CanonicalRankAtoms breakTies=False) --
                    the EXACT "are these two arms interchangeable" criterion.  Second
                    instrument: it says whether the descriptor over- or under-splits.
 C   backbone       the EYE's enumerator (weddell/detectors/_polya_isomer_count.py),
                    which already carries the arm_adj branch the shipped copy lacks:
                    for kappa>=3 it EMBEDS the ligand backbone onto cis vertices and
                    permutes arms, instead of the shipped `combinations(free, dent)`
                    with arms in one fixed order.  Fed with descriptor labels.

Plus two pure-resolution numbers that ignore ligand topology entirely:
 P_elem / P_desc    Burnside count of the donor ELEMENT multiset vs the donor
                    DESCRIPTOR multiset on the same polyhedron.  This is the "how much
                    finer is the colouring at all" number, and the one the TMC090321
                    argument (O2N4 -> O2 Nimine2 NH2) is really about.

DESCRIPTOR (graph only, universal -- no 3D, no SMILES pattern, no element allowlist):
    element . total-H . hybridisation . aromatic-flag . highest bond order at the donor

REUSED, NOT REWRITTEN (check_exists_first, 2026-08-10):
  * delfin.manta.decompose.decompose            -- the ligand split
  * delfin.manta.polya_isomer_count             -- A / B / B2 / P_*
  * weddell/detectors/_polya_isomer_count.py    -- C (arm_adj backbone embedding)
  * weddell/detectors/find_isomer_coverage._arm_adjacency  -- backbone arm pairs
  The eye ALSO already owns a donor-environment alphabet (`_donor_env_types`, WL-2,
  env-gated DELFIN_EYE_DONOR_ENV_LABEL) -- but only on the THEORY/denominator side.
  Nothing of that reaches the builder; that asymmetry is the point of this measurement.

Usage
-----
  python harness/donor_env_coloring_measure.py --pool results/pool_full_1000.txt \
         --out results/donor_env_coloring.tsv --jobs 24
  python harness/donor_env_coloring_measure.py --detail TMC090321
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import argparse
import itertools
import os
import signal
import sys
from collections import Counter, defaultdict

ANCHOR = os.environ.get("DELFIN_SRC", _paper_path("ComPlat/DELFIN"))
M2 = _paper_path("MANTA2", workspace=True)
for p in (ANCHOR, os.path.join(M2, "weddell", "detectors")):
    if p not in sys.path:
        sys.path.insert(0, p)

for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
           "NUMBA_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[_v] = "1"


def _install_champion_env():
    """Resolve the champion flag set exactly like loop.py:2578 and export it."""
    from delfin.cli_manta import _CHAMPION_FLAGS as _CF
    names = []
    for f in _CF:
        n = f if f.startswith("DELFIN_") else "DELFIN_FFFREE_" + f
        os.environ.setdefault(n, "1")
        names.append(n)
    os.environ.setdefault("DELFIN_FFFREE_DETERMINISTIC_ENUM", "1")   # order only
    return sorted(names)


CHAMPION_ENV = _install_champion_env()

from rdkit import Chem, RDLogger                                    # noqa: E402
RDLogger.DisableLog("rdApp.*")
from delfin.manta import decompose as DEC                           # noqa: E402
from delfin.manta import polya_isomer_count as PIC                  # noqa: E402
from delfin.manta.converter_backend import _GEOM_TO_POLYA           # noqa: E402

EYE_PIC = None
EYE_ARMADJ = None
try:
    import _polya_isomer_count as EYE_PIC                           # noqa: E402
    from find_isomer_coverage import _arm_adjacency as EYE_ARMADJ   # noqa: E402
except Exception as _e:                                            # pragma: no cover
    sys.stderr.write("[warn] eye enumerator unavailable: %r\n" % (_e,))


# --------------------------------------------------------------------------- #
# the descriptor
# --------------------------------------------------------------------------- #
_HYB = {"SP": "sp", "SP2": "sp2", "SP3": "sp3", "SP3D": "sp3d", "SP3D2": "sp3d2",
        "S": "s", "UNSPECIFIED": "?"}


def env_descriptor(mol, idx: int) -> str:
    """element + #H + hybridisation + aromaticity + highest bond order.  Graph only."""
    a = mol.GetAtomWithIdx(idx)
    el = a.GetSymbol()
    try:
        nh = a.GetTotalNumHs(includeNeighbors=True)
    except Exception:
        nh = a.GetTotalNumHs()
    hyb = _HYB.get(str(a.GetHybridization()), str(a.GetHybridization()).lower())
    ar = 1 if a.GetIsAromatic() else 0
    bo = 0.0
    for b in a.GetBonds():
        v = 1.5 if b.GetIsAromatic() else b.GetBondTypeAsDouble()
        bo = max(bo, v)
    s = ("%.1f" % bo).rstrip("0").rstrip(".")
    return "%s.H%d.%s.ar%d.bo%s" % (el, nh, hyb, ar, s)


def arm_indices(lg):
    if lg.get("is_eta"):
        return []
    return list(lg.get("donor_local_idxs") or [lg.get("donor_local_idx")])


def arm_descriptors(lg):
    if lg.get("is_eta"):
        return ["Cpi.eta%d" % int(lg.get("eta_n", 0))]
    mol = lg["mol"]
    out = []
    for i in arm_indices(lg):
        try:
            out.append(env_descriptor(mol, int(i)))
        except Exception:
            out.append("?")
    return out


def arm_symclasses(lg):
    """RDKit graph symmetry class per arm (breakTies=False == automorphism orbit)."""
    if lg.get("is_eta"):
        return ["eta"]
    mol = lg["mol"]
    try:
        rk = list(Chem.CanonicalRankAtoms(mol, breakTies=False))
    except Exception:
        return ["?"] * len(arm_indices(lg))
    out = []
    for i in arm_indices(lg):
        try:
            out.append("c%d" % rk[int(i)])
        except Exception:
            out.append("?")
    return out


def backbone_arm_adj(lg):
    """arm-INDEX adjacency pairs of one polydentate ligand, via the eye's _arm_adjacency."""
    if EYE_ARMADJ is None or lg.get("is_eta"):
        return None
    idxs = arm_indices(lg)
    if len(idxs) < 3:
        return None
    mol = lg["mol"]
    nb = defaultdict(set)
    for b in mol.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        nb[i].add(j)
        nb[j].add(i)
    pos = {int(dd): a for a, dd in enumerate(idxs)}
    try:
        pairs = EYE_ARMADJ([int(x) for x in idxs], nb)
    except Exception:
        return None
    return sorted(tuple(sorted((pos[x], pos[y])))
                  for e in pairs for x, y in [tuple(e)])


# --------------------------------------------------------------------------- #
# trans read-out (the TMC090321 question)
# --------------------------------------------------------------------------- #
_ANTI = {"octahedron": {0: 1, 2: 3, 4: 5},
         "square_planar": {0: 2, 1: 3},
         "trigonal_bipyramid": {0: 1},
         "pentagonal_bipyramid": {5: 6}}


def trans_signature(geom_key, config, arms_by_lig):
    anti = _ANTI.get(geom_key)
    if anti is None:
        return ""
    pairs = []
    for v, w in anti.items():
        a, b = config.get(v), config.get(w)
        if a is None or b is None:
            continue
        pairs.append(tuple(sorted((arms_by_lig[a[0]][a[1]], arms_by_lig[b[0]][b[1]]))))
    return " ; ".join("%s/%s" % p for p in sorted(pairs))


# --------------------------------------------------------------------------- #
# per-system measurement
# --------------------------------------------------------------------------- #
class _Timeout(Exception):
    pass


def _on_alarm(sig, frm):
    raise _Timeout()


COLS = ["refcode", "status", "metal", "cn", "geom", "path", "reach",
        "A", "B", "B2", "C", "P_elem", "P_desc", "descs", "collisions"]


def measure_system(refcode, smiles, timeout=90, detail=False):
    rec = {c: "" for c in COLS}
    rec["refcode"] = refcode
    rec["detail"] = {}
    signal.signal(signal.SIGALRM, _on_alarm)
    signal.alarm(timeout)
    try:
        try:
            d = DEC.decompose(smiles)
        except Exception as e:
            rec["status"] = "DECOMPOSE_RAISED_%s" % type(e).__name__
            return rec
        if d is None:
            rec["status"] = "NOT_DECOMPOSABLE"
            return rec
        gk = _GEOM_TO_POLYA.get(d["geometry"])
        rec["metal"], rec["cn"], rec["geom"] = d["metal"], d["cn"], d["geometry"]
        if gk is None or gk not in PIC._GROUPS:
            rec["status"] = "NO_POLYA_GROUP"
            return rec
        ligs = d["ligands"]
        descs = [arm_descriptors(lg) for lg in ligs]
        syms = [arm_symclasses(lg) for lg in ligs]
        smis = []
        for lg in ligs:
            try:
                smis.append(Chem.MolToSmiles(lg["mol"]))
            except Exception:
                smis.append("?")
        dents = [(1 if lg.get("is_eta") else int(lg["denticity"])) for lg in ligs]
        has_chel = any(x >= 2 for x in dents)
        rec["path"] = "chelate" if has_chel else "mono"
        rec["descs"] = " | ".join("+".join(x) for x in descs)

        reach = "yes"
        if has_chel:
            if (os.environ.get("DELFIN_FFFREE_KAPPA4", "0") != "1"
                    and any(x >= 4 for x in dents)):
                reach = "no_KAPPA4_OFF"
            elif gk in ("trigonal_bipyramid", "square_pyramid"):
                for lg in ligs:
                    if any(lg["mol"].GetAtomWithIdx(int(i)).GetIsAromatic()
                           for i in arm_indices(lg)):
                        reach = "no_AROM_CN5_CHELATE"
                        break
        rec["reach"] = reach

        def mkspec(asym_src, refine_type):
            out = []
            for i, lg in enumerate(ligs):
                t = smis[i]
                if refine_type:
                    t = t + "#" + "/".join(sorted(descs[i]))
                out.append({"type": t, "denticity": dents[i],
                            "asym": len(set(asym_src[i])) > 1,
                            "rigid_planar": bool(lg.get("rigid_planar"))})
            return out

        elems = [[x.split(".")[0] for x in descs[i]] for i in range(len(ligs))]

        if has_chel:
            for key, spec in (("A", mkspec(elems, False)),
                              ("B", mkspec(descs, True)),
                              ("B2", mkspec(syms, True))):
                try:
                    cfg = PIC.enumerate_chelate_configs(gk, spec)
                    rec[key] = len(cfg) if cfg is not None else ""
                    if detail and key == "A" and cfg:
                        rec["detail"]["A"] = [trans_signature(gk, c, descs) for c in cfg]
                except Exception as e:
                    rec[key] = "ERR_%s" % type(e).__name__
            if EYE_PIC is not None:
                specC = mkspec(descs, True)
                for i, lg in enumerate(ligs):
                    aa = backbone_arm_adj(lg)
                    if aa is not None:
                        specC[i]["arm_adj"] = aa
                try:
                    cfgC = EYE_PIC.enumerate_chelate_configs(gk, specC)
                    rec["C"] = len(cfgC) if cfgC is not None else ""
                    if detail and cfgC:
                        rec["detail"]["C"] = [trans_signature(gk, c, descs) for c in cfgC]
                except Exception as e:
                    rec["C"] = "ERR_%s" % type(e).__name__
        else:
            labA = Counter(smis)
            labB = Counter(smis[i] + "#" + descs[i][0] for i in range(len(ligs)))
            for key, lab in (("A", labA), ("B", labB), ("B2", labB)):
                try:
                    rec[key] = len(PIC.enumerate_isomers(gk, dict(lab)))
                except Exception as e:
                    rec[key] = "ERR_%s" % type(e).__name__
            rec["C"] = rec["B"]

        # pure colouring resolution, ligand topology ignored
        flat_el = [e for x in elems for e in x]
        flat_de = [e for x in descs for e in x]
        for key, flat in (("P_elem", flat_el), ("P_desc", flat_de)):
            try:
                rec[key] = PIC.count_isomers(gk, dict(Counter(flat)))
            except Exception:
                rec[key] = ""

        # collisions: same element, different descriptor
        coll = set()
        for i in range(len(ligs)):
            if dents[i] >= 2:
                by = defaultdict(set)
                for x in descs[i]:
                    by[x.split(".")[0]].add(x)
                for el, s in by.items():
                    if len(s) > 1:
                        for p in itertools.combinations(sorted(s), 2):
                            coll.add("intra|" + "~".join(p))
        bysmi = defaultdict(set)
        for i in range(len(ligs)):
            bysmi[smis[i]].add("/".join(sorted(descs[i])))
        for s, v in bysmi.items():
            if len(v) > 1:
                for p in itertools.combinations(sorted(v), 2):
                    coll.add("samesmiles|" + "~".join(p))
        allel = defaultdict(set)
        for i in range(len(ligs)):
            for x in descs[i]:
                allel[x.split(".")[0]].add(x)
        for el, s in allel.items():
            if len(s) > 1:
                for p in itertools.combinations(sorted(s), 2):
                    coll.add("inter|" + "~".join(p))
        rec["collisions"] = " ;; ".join(sorted(coll))
        rec["status"] = "OK"
        return rec
    except _Timeout:
        rec["status"] = "TIMEOUT"
        return rec
    except Exception as e:
        rec["status"] = "ERROR_%s" % type(e).__name__
        return rec
    finally:
        signal.alarm(0)


def _measure_row(arg):
    r = measure_system(arg[0], arg[1])
    r.pop("detail", None)
    return r


def _num(x):
    try:
        return int(x)
    except Exception:
        return None


def _pct(xs, q):
    xs = sorted(xs)
    return xs[min(len(xs) - 1, int(q * (len(xs) - 1)))] if xs else None


def _delta_block(name, key, rows, base="A"):
    rows = [r for r in rows if _num(r[key]) is not None and _num(r[base]) is not None]
    d = [_num(r[key]) - _num(r[base]) for r in rows]
    pos = [x for x in d if x > 0]
    print("\n-- %s vs %s   n=%d" % (name, base, len(rows)))
    print("   more %d | equal %d | fewer %d (must be 0) | SUM delta %d"
          % (len(pos), sum(1 for x in d if x == 0),
             sum(1 for x in d if x < 0), sum(d)))
    if d:
        print("   delta over all n : p50=%s p90=%s max=%s"
              % (_pct(d, .5), _pct(d, .9), max(d)))
    if pos:
        print("   delta over the %d that change : p50=%s p90=%s max=%s"
              % (len(pos), _pct(pos, .5), _pct(pos, .9), max(pos)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--pool", default=M2 + "/results/pool_full_1000.txt")
    ap.add_argument("--out", default=M2 + "/results/donor_env_coloring.tsv")
    ap.add_argument("--jobs", type=int, default=24)
    ap.add_argument("--limit", type=int, default=0)
    ap.add_argument("--detail", default="")
    a = ap.parse_args()

    items = []
    for line in open(a.pool):
        line = line.strip()
        if "|" in line:
            r, s = line.split("|", 1)
            items.append((r.strip(), s.strip()))
    if a.limit:
        items = items[:a.limit]

    if a.detail:
        for r, s in items:
            if r != a.detail:
                continue
            rec = measure_system(r, s, timeout=600, detail=True)
            print("=== %s ===" % r)
            print("SMILES %s" % s)
            for k in COLS:
                print("%-11s %s" % (k, rec[k]))
            for key in ("A", "C"):
                lst = rec["detail"].get(key, [])
                print("--- %s: %d config(s), trans pairs per config:" % (key, len(lst)))
                for i, t in enumerate(lst):
                    print("   %s%-3d %s" % (key, i + 1, t))
            return
        print("refcode %s not in pool" % a.detail)
        return

    from concurrent.futures import ProcessPoolExecutor
    recs = []
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        for i, rec in enumerate(ex.map(_measure_row, items, chunksize=2)):
            recs.append(rec)
            if (i + 1) % 100 == 0:
                print("[%d/%d]" % (i + 1, len(items)), flush=True)

    with open(a.out, "w") as fh:
        fh.write("\t".join(COLS) + "\n")
        for r in recs:
            fh.write("\t".join(str(r[c]) for c in COLS) + "\n")

    ok = [r for r in recs if r["status"] == "OK"
          and _num(r["A"]) is not None and _num(r["B"]) is not None]
    print("\n===== DONOR-ENVIRONMENT COLOURING =====")
    print("pool                 : %s" % a.pool)
    print("champion env         : %s" % ",".join(CHAMPION_ENV))
    print("pool lines           : %d" % len(recs))
    print("evaluable (A and B)  : %d" % len(ok))
    for k, v in Counter(r["status"] for r in recs if r["status"] != "OK").most_common():
        print("   excluded %-24s %d" % (k, v))
    print("   of the evaluable: chelate path %d / mono path %d"
          % (sum(1 for r in ok if r["path"] == "chelate"),
             sum(1 for r in ok if r["path"] == "mono")))
    print("   shipped chelate enumerator actually reached: %s"
          % dict(Counter(r["reach"] for r in ok)))

    _delta_block("B  (env descriptor, shipped enumerator)", "B", ok)
    _delta_block("B2 (graph symmetry class, shipped enum)", "B2", ok)
    _delta_block("C  (env descriptor, EYE enum + arm_adj)", "C", ok)
    _delta_block("P_desc (pure colouring resolution)", "P_desc", ok, base="P_elem")

    for key, base in (("B", "A"), ("C", "A"), ("P_desc", "P_elem")):
        rows = [r for r in ok if _num(r[key]) is not None and _num(r[base]) is not None]
        print("\n-- TOP 10 by delta_%s" % key)
        for r in sorted(rows, key=lambda r: -(_num(r[key]) - _num(r[base])))[:10]:
            print("   %-8s %-3s CN%-2s %-24s %s=%-4s %s=%-4s  %s"
                  % (r["refcode"], r["metal"], r["cn"], r["geom"], base, r[base],
                     key, r[key], r["descs"][:120]))

    print("\n-- WHICH COLLISION CARRIES THE GAIN")
    for key, base, title in (("B", "A", "B (shipped enumerator)"),
                             ("C", "A", "C (eye enumerator)"),
                             ("P_desc", "P_elem", "P_desc (pure resolution)")):
        rows = [r for r in ok if _num(r[key]) is not None and _num(r[base]) is not None
                and _num(r[key]) > _num(r[base])]
        el_sys, el_del, pair_sys = Counter(), Counter(), Counter()
        for r in rows:
            dd = _num(r[key]) - _num(r[base])
            ks = [c for c in r["collisions"].split(" ;; ") if c]
            if not ks:
                el_sys["(no same-element collision)"] += 1
                el_del["(no same-element collision)"] += dd
                continue
            els = set()
            for c in ks:
                pair_sys[c] += 1
                for half in c.split("|", 1)[1].split("~"):
                    for one in half.split("/"):
                        if one:
                            els.add(one.split(".")[0])
            t = "+".join(sorted(els))
            el_sys[t] += 1
            el_del[t] += dd
        print("   %s : %d systems gain" % (title, len(rows)))
        for t, c in el_sys.most_common(10):
            print("      %-16s %4d systems  summed delta %d" % (t, c, el_del[t]))
        for t, c in pair_sys.most_common(8):
            print("        %4d sys  %s" % (c, t))

    print("\nwrote %s" % a.out)


if __name__ == "__main__":
    main()
