#!/usr/bin/env python
"""Held-out benchmark set: Batch.txt minus the development pool, stratified, deterministic.

    select_heldout.py [--batch Batch.txt] [--pools results/pool_6000.txt] [--n 20000] [--floor 50]
                      [--min-atoms 12] [--decomp-atoms TSV] [--outdir .]
                      [--keep-dev-smiles] [--keep-dup-smiles]

UNIVERSE (user decision 29.09.2026)
  Batch.txt (REFCODE;SMILES) minus the DEVELOPMENT POOL results/pool_6000.txt (refcode|SMILES),
  on which MANTA was optimised (92 runs).  Systems of the older pools (pool_full_*, diverse_*,
  fast*, org_*, minis ...) are allowed, even with the same SMILES.
    * dev-SMILES cut (ON): a refcode whose SMILES is written identically in pool_6000 is the same
      molecule -> out  (--keep-dev-smiles: keep)
    * duplicate cut (ON): identical SMILES are selected once (the refcode with the smallest
      sha1); same input -> same MANTA output.  The mapping to ALL refcodes of that SMILES is kept
      in heldout_dup_groups.tsv (private)  (--keep-dup-smiles: keep all)
    * size cut: complexes with fewer than --min-atoms atoms (total incl. every hydrogen, RDKit
      AddHs on the as-written SMILES) are removed before the stratification and counted.  A SMILES
      RDKit cannot parse takes its atom count from --decomp-atoms (refcode<TAB>n_atoms from the
      DELFIN decomposition); without it such a system is reported and left out.

FEATURES (raw SMILES graph, rdkit sanitize=False, no DELFIN code; every system gets them, hapto
and multinuclear included):
  metal      every atom not in NONMETALS (same set as delfin/common/external_builders.py)
  centre     the metal with most bonded atoms (+ its explicit H); ties: higher Z, then first
  row        3d / 4d / 5d (La, Hf-Hg) / f (Ce-Lu, Ac-Lr) / main (everything else) / none
  topo       mono | hapto | multi | multi+hapto   (hapto = two bonded atoms of one ligand both on
             the same metal; multi = >= 2 metal atoms)
  cn         bonded atoms of the centre incl. metal neighbours and hydrides; bin 1-2,3,4,5,6,7-8,9+
  dent       ligand = connected component after deleting ALL metal atoms; denticity = its atoms
             bonded to the centre; max over ligands, bin 1,2,3,4,5+
  donors     set of donor classes on the centre: N O P S C X(halogen) Ch(Se,Te) H M(metal)
             Z(other); a combination seen < --rare times in the universe -> 'rare'
  size       heavy atoms of the largest ligand on the centre; bin <=5, 6-15, 16-30, 31-60, >60
  charge     total SMILES charge; bin <=-2, -1, 0, +1, >=+2
STRATA.  The full 7-way cross product has ~9 500 cells (floor 50 each would cost ~61 000 systems),
so the design is two-level:
  primary stratum  = (row, topo, cn, dent)             explicit, floor + proportional allocation
  secondary        = (donors, size, charge)            implicit: inside a primary stratum the
                     members are sorted by (donors, size, charge, sha1(refcode)) and drawn by
                     systematic sampling (index floor((j + 0.5) m / k)), so every secondary cell
                     is represented in proportion to its share of the primary stratum
  marginal floors  = afterwards every value of every dimension (row, topo, cn, dent, donors, size,
                     charge) with >= floor members in the universe is topped up to >= floor
                     selected (unselected members of that value in sha1 order); the top-ups are
                     reported and make n slightly larger than --n.

ALLOCATION (primary): every stratum gets min(members, floor); the rest of n is split
proportionally to the members left (largest remainder, ties by stratum key).  No RNG anywhere.

OUTPUT ORDER (both files): inside a primary stratum the members (secondary-sorted) are permuted
in van-der-Corput (bit-reversal) order, then member i of a stratum with m members gets the global
rank (i + 0.5) / m; files are sorted by (rank, sha1).  Every prefix is therefore spread over the
primary AND the secondary cells; heldout_extra.txt can be run in blocks of 10 000
(block k = lines 10000k+1 .. 10000(k+1)).

Writes into --outdir: heldout_20k.txt, heldout_extra.txt (REFCODE;SMILES), heldout_features.tsv
(all universe members), heldout_strata.csv, heldout_census.txt, heldout_dup_groups.tsv.
CCDC-derived: private agent_workspace only.
"""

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
import collections
import csv
import glob
import hashlib
import os

NONMETALS = {"H", "He", "B", "C", "N", "O", "F", "Ne", "Si", "P", "S", "Cl", "Ar",
             "Ge", "As", "Se", "Br", "Kr", "Sb", "Te", "I", "Xe", "At", "Rn"}
ROW = {}
for _s in "Sc Ti V Cr Mn Fe Co Ni Cu Zn".split():
    ROW[_s] = "3d"
for _s in "Y Zr Nb Mo Tc Ru Rh Pd Ag Cd".split():
    ROW[_s] = "4d"
for _s in "La Hf Ta W Re Os Ir Pt Au Hg".split():
    ROW[_s] = "5d"
for _s in ("Ce Pr Nd Pm Sm Eu Gd Tb Dy Ho Er Tm Yb Lu "
           "Ac Th Pa U Np Pu Am Cm Bk Cf Es Fm Md No Lr").split():
    ROW[_s] = "f"
DONOR_CLASS = {"N": "N", "O": "O", "P": "P", "S": "S", "C": "C", "F": "X", "Cl": "X",
               "Br": "X", "I": "X", "Se": "Ch", "Te": "Ch", "H": "H"}


def sha1(s):
    return hashlib.sha1(s.encode()).hexdigest()


def cn_bin(c):
    return "1-2" if c <= 2 else ("7-8" if c <= 8 and c >= 7 else ("9+" if c >= 9 else str(c)))


def dent_bin(d):
    return "5+" if d >= 5 else str(d)


def size_bin(n):
    for hi, lab in ((5, "<=5"), (15, "6-15"), (30, "16-30"), (60, "31-60")):
        if n <= hi:
            return lab
    return ">60"


def charge_bin(q):
    return "<=-2" if q <= -2 else (">=+2" if q >= 2 else "%+d" % q if q else "0")


def total_atoms(m):
    """Atoms incl. every hydrogen: RDKit AddHs on the as-written (unsanitised) SMILES."""
    from rdkit import Chem
    try:
        return Chem.AddHs(m).GetNumAtoms()
    except Exception:  # noqa: BLE001  (same count, without building the H atoms)
        return m.GetNumAtoms() + sum(a.GetTotalNumHs() for a in m.GetAtoms())


def featurize(smi):
    from rdkit import Chem
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None or m.GetNumAtoms() == 0:
        return {"ok": False}
    m.UpdatePropertyCache(strict=False)
    charge = int(sum(a.GetFormalCharge() for a in m.GetAtoms()))
    metals = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() not in NONMETALS]
    f = {"ok": True, "charge": charge, "n_metals": len(metals), "n_atoms": total_atoms(m),
         "metals": "-".join(sorted({m.GetAtomWithIdx(i).GetSymbol() for i in metals}))}
    if not metals:
        f.update(centre="", row="none", topo="nometal", cn=0, dent=0, donors="none",
                 size=m.GetNumHeavyAtoms(), hapto=False)
        return f

    def ncoord(i):
        a = m.GetAtomWithIdx(i)
        return a.GetDegree() + a.GetTotalNumHs()
    c = max(metals, key=lambda i: (ncoord(i), m.GetAtomWithIdx(i).GetAtomicNum(), -i))
    ca = m.GetAtomWithIdx(c)
    mset = set(metals)
    # ligands: components of the graph without any metal atom
    comp = {}
    seen = set()
    for a in m.GetAtoms():
        s = a.GetIdx()
        if s in mset or s in seen:
            continue
        stack, members = [s], []
        seen.add(s)
        while stack:
            x = stack.pop()
            members.append(x)
            for nb in m.GetAtomWithIdx(x).GetNeighbors():
                y = nb.GetIdx()
                if y not in mset and y not in seen:
                    seen.add(y)
                    stack.append(y)
        for x in members:
            comp[x] = (s, len([y for y in members if m.GetAtomWithIdx(y).GetAtomicNum() > 1]))
    dent = collections.Counter()
    lsize = {}
    classes = set()
    for nb in ca.GetNeighbors():
        y = nb.GetIdx()
        sym = nb.GetSymbol()
        if y in mset:
            classes.add("M")
            continue
        classes.add(DONOR_CLASS.get(sym, "Z"))
        key, hv = comp[y]
        dent[key] += 1
        lsize[key] = hv
    if ca.GetTotalNumHs():
        classes.add("H")
    hapto = False
    for mi in metals:
        nbs = {nb.GetIdx() for nb in m.GetAtomWithIdx(mi).GetNeighbors()} - mset
        for x in nbs:
            for nb in m.GetAtomWithIdx(x).GetNeighbors():
                if nb.GetIdx() in nbs:
                    hapto = True
    multi = len(metals) >= 2
    topo = ("multi+hapto" if multi and hapto else "multi" if multi
            else "hapto" if hapto else "mono")
    f.update(centre=ca.GetSymbol(), row=ROW.get(ca.GetSymbol(), "main"), topo=topo,
             cn=ncoord(c), dent=max(dent.values()) if dent else (1 if ca.GetTotalNumHs() else 0),
             donors="+".join(sorted(classes)) or "none",
             size=max(lsize.values()) if lsize else 0, hapto=hapto)
    return f


def read_pools(pattern):
    refs, smis = set(), set()
    for fn in sorted(glob.glob(pattern)):
        for ln in open(fn):
            ln = ln.strip()
            if not ln:
                continue
            sep = "|" if "|" in ln else (";" if ";" in ln else None)
            r, s = (ln.split(sep, 1) if sep else (ln, ""))
            refs.add(r.strip())
            if s.strip():
                smis.add(s.strip())
    return refs, smis


def vdc_perm(m):
    """0..m-1 in bit-reversal (van der Corput) order: every prefix spread over the range."""
    if m <= 1:
        return list(range(m))
    nb = (m - 1).bit_length()
    return sorted(range(m), key=lambda i: int(format(i, "0%db" % nb)[::-1], 2))


def interleave(strata_members):
    """(rank, sha1, key, rec) sorted: stratum permuted by vdc_perm, member i of m -> (i+0.5)/m."""
    out = []
    for k, mem in strata_members.items():
        n = len(mem)
        for i, j in enumerate(vdc_perm(n)):
            out.append(((i + 0.5) / n, mem[j]["sha1"], k, mem[j]))
    out.sort(key=lambda t: (t[0], t[1]))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--batch", default=_paper_path("MANTA2/Batch.txt", workspace=True))
    ap.add_argument("--pools", default=_paper_path("MANTA2/results/pool_6000.txt", workspace=True),
                    help="development pool(s), glob allowed")
    ap.add_argument("--min-atoms", type=int, default=12)
    ap.add_argument("--decomp-atoms", default=None,
                    help="refcode<TAB>n_atoms from the DELFIN decomposition, for unparseable SMILES")
    ap.add_argument("--n", type=int, default=20000)
    ap.add_argument("--floor", type=int, default=50)
    ap.add_argument("--rare", type=int, default=50, help="donor-set combos below this -> 'rare'")
    ap.add_argument("--outdir", default=os.path.dirname(os.path.abspath(__file__)))
    ap.add_argument("--keep-dev-smiles", action="store_true")
    ap.add_argument("--keep-dup-smiles", action="store_true")
    a = ap.parse_args()

    dev_r, dev_s = read_pools(a.pools)
    n_pools = len(glob.glob(a.pools))
    batch = []
    for ln in open(a.batch):
        ln = ln.rstrip("\n")
        if ln.strip():
            r, s = ln.split(";", 1)
            batch.append((r.strip(), s.strip()))
    cen = collections.OrderedDict()
    cen["batch_lines"] = len(batch)
    cen["dev_pool_files"] = n_pools
    cen["dev_refcodes"] = len(dev_r)
    cen["dev_refcodes_not_in_batch"] = len(dev_r - {r for r, _ in batch})
    u = [(r, s) for r, s in batch if r not in dev_r]
    cen["heldout_by_refcode"] = len(u)
    if not a.keep_dev_smiles:
        u2 = [(r, s) for r, s in u if s not in dev_s]
        cen["removed_same_smiles_as_dev"] = len(u) - len(u2)
        u = u2
    groups = collections.defaultdict(list)
    for r, s in u:
        groups[s].append(r)
    dup_rows = []
    if not a.keep_dup_smiles:
        keep = {}
        for s, rs in groups.items():
            rs = sorted(rs, key=sha1)
            keep[rs[0]] = True
            if len(rs) > 1:
                dup_rows.append((rs[0], ",".join(rs[1:])))
        u2 = [(r, s) for r, s in u if r in keep]
        cen["removed_duplicate_smiles"] = len(u) - len(u2)
        u = u2
    cen["universe"] = len(u)

    recs = []
    for r, s in u:
        f = featurize(s)
        f.update(refcode=r, smiles=s, sha1=sha1(r))
        recs.append(f)
    dec = {}
    if a.decomp_atoms:
        for ln in open(a.decomp_atoms):
            p = ln.split()
            if len(p) >= 2 and p[1].isdigit():
                dec[p[0]] = int(p[1])
    bad = [x for x in recs if not x["ok"]]
    cen["unparseable_smiles"] = len(bad)
    cen["unparseable_with_decomp_atomcount"] = sum(1 for x in bad if x["refcode"] in dec)
    cen["unparseable_below_min_atoms"] = sum(1 for x in bad
                                             if dec.get(x["refcode"], 10 ** 9) < a.min_atoms)
    recs = [x for x in recs if x["ok"]]
    small = [x for x in recs if x["n_atoms"] < a.min_atoms]
    cen["removed_below_%d_atoms" % a.min_atoms] = len(small)
    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, "heldout_removed_small.tsv"), "w") as fh:
        fh.write("refcode\tn_atoms\n")
        for x in sorted(small, key=lambda x: x["sha1"]):
            fh.write("%s\t%d\n" % (x["refcode"], x["n_atoms"]))
    recs = [x for x in recs if x["n_atoms"] >= a.min_atoms]
    cen["stratified_universe"] = len(recs)
    dcount = collections.Counter(x["donors"] for x in recs)
    for x in recs:
        dn = x["donors"] if dcount[x["donors"]] >= a.rare else "rare"
        x["key"] = (x["row"], x["topo"], cn_bin(x["cn"]), dent_bin(x["dent"]), dn,
                    size_bin(x["size"]), charge_bin(x["charge"]))
        x["stratum"] = "|".join(x["key"][:4])
    strata = collections.defaultdict(list)
    for x in recs:
        strata[x["key"][:4]].append(x)
    for k in strata:
        strata[k].sort(key=lambda x: (x["key"][4:], x["sha1"]))
    keys = sorted(strata)
    alloc = {k: min(len(strata[k]), a.floor) for k in keys}
    n = max(a.n, sum(alloc.values()))
    cen["primary_floor_sum"] = sum(alloc.values())
    rest = n - sum(alloc.values())
    tot = sum(len(strata[k]) - alloc[k] for k in keys)
    while rest > 0 and tot > 0:
        share = {k: rest * (len(strata[k]) - alloc[k]) / tot for k in keys}
        add = {k: int(share[k]) for k in keys}
        if sum(add.values()) == 0:
            k = max(keys, key=lambda k: (share[k] - add[k], k))
            add[k] = 1
        for k in keys:
            add[k] = min(add[k], len(strata[k]) - alloc[k])
            alloc[k] += add[k]
        rest = n - sum(alloc.values())
        tot = sum(len(strata[k]) - alloc[k] for k in keys)
    chosen = set()
    for k in keys:
        m, kk = len(strata[k]), alloc[k]
        for j in range(kk):
            chosen.add(strata[k][int((j + 0.5) * m / kk)]["refcode"])
    alloc0 = dict(alloc)
    # marginal floors over every dimension
    topups = collections.OrderedDict()
    dims = ("row", "topo", "cn", "max_dent", "donors", "lig_size", "charge")
    for idx, dim in enumerate(dims):
        byv = collections.defaultdict(list)
        for x in recs:
            byv[x["key"][idx]].append(x)
        for v in sorted(byv):
            mem = sorted(byv[v], key=lambda x: x["sha1"])
            have = sum(1 for x in mem if x["refcode"] in chosen)
            need = min(a.floor, len(mem)) - have
            if len(mem) >= a.floor and need > 0:
                for x in mem:
                    if need <= 0:
                        break
                    if x["refcode"] not in chosen:
                        chosen.add(x["refcode"])
                        alloc[x["key"][:4]] += 1
                        need -= 1
                        topups[dim + "=" + v] = topups.get(dim + "=" + v, 0) + 1
    cen["marginal_topups"] = sum(topups.values())
    sel = {k: [x for x in strata[k] if x["refcode"] in chosen] for k in keys}
    sel = {k: v for k, v in sel.items() if v}
    rem = {k: [x for x in strata[k] if x["refcode"] not in chosen] for k in keys}
    rem = {k: v for k, v in rem.items() if v}
    sel_order = interleave(sel)
    rem_order = interleave(rem)
    os.makedirs(a.outdir, exist_ok=True)
    with open(os.path.join(a.outdir, "heldout_20k.txt"), "w") as fh:
        for _, _, _, x in sel_order:
            fh.write("%s;%s\n" % (x["refcode"], x["smiles"]))
    with open(os.path.join(a.outdir, "heldout_extra.txt"), "w") as fh:
        for _, _, _, x in rem_order:
            fh.write("%s;%s\n" % (x["refcode"], x["smiles"]))
    with open(os.path.join(a.outdir, "heldout_features.tsv"), "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t")
        w.writerow(["refcode", "set", "primary_stratum", "centre", "metals", "n_metals", "row",
                    "topo", "cn", "max_dent", "donors", "max_lig_heavy", "charge", "n_atoms"])
        for x in sorted(recs, key=lambda x: x["sha1"]):
            w.writerow([x["refcode"], "20k" if x["refcode"] in chosen else "extra", x["stratum"],
                        x["centre"], x["metals"], x["n_metals"], x["row"], x["topo"], x["cn"],
                        x["dent"], x["key"][4], x["size"], x["charge"], x["n_atoms"]])
    with open(os.path.join(a.outdir, "heldout_strata.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["row", "topo", "cn", "max_dent", "members", "allocated", "selected_final"])
        for k in keys:
            w.writerow(list(k) + [len(strata[k]), alloc0[k], alloc[k]])
    with open(os.path.join(a.outdir, "heldout_dup_groups.tsv"), "w") as fh:
        fh.write("selected_refcode\tother_refcodes_same_smiles\n")
        for row in sorted(dup_rows):
            fh.write("%s\t%s\n" % row)
    # census
    cen["n_selected"] = len(sel_order)
    cen["n_extra"] = len(rem_order)
    cen["primary_strata"] = len(keys)
    cen["primary_strata_ge_floor_members"] = sum(1 for k in keys if len(strata[k]) >= a.floor)
    cen["primary_strata_ge_floor_members_with_lt_floor_selected"] = sum(
        1 for k in keys if len(strata[k]) >= a.floor and alloc[k] < a.floor)
    cen["full_7d_cells"] = len({x["key"] for x in recs})
    cen["full_7d_cells_selected"] = len({x["key"] for _, _, _, x in sel_order})
    lines = ["held-out universe (defaults: dev-SMILES cut %s, duplicate cut %s)"
             % (not a.keep_dev_smiles, not a.keep_dup_smiles)]
    lines += ["  %-56s %d" % kv for kv in cen.items()]
    lines.append("marginal top-ups: " + (", ".join("%s +%d" % kv for kv in topups.items()) or "none"))
    for idx, dim in enumerate(dims):
        cu = collections.Counter(x["key"][idx] for x in recs)
        cs = collections.Counter(x["key"][idx] for _, _, _, x in sel_order)
        lines.append("marginal %s (universe / selected)" % dim)
        for v, c in sorted(cu.items(), key=lambda t: -t[1]):
            lines.append("    %-22s %7d %7d" % (v, c, cs.get(v, 0)))
    open(os.path.join(a.outdir, "heldout_census.txt"), "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
