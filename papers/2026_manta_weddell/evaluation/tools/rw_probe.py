"""Reichweite probe 19.10.2026 -- per-frame defect classes against the SMILES graph (read only).

Independent of the eye (only the eye's xyz parser, metal predicate and radius tables are reused).
Mapping: SMILES heavy graph (RDKit, sanitize=False, H counts from UpdatePropertyCache/explicit H)
onto the xyz heavy graph by VF2 with node label (element, nH):
  mode 'iso'  : isomorphism onto the majority-consensus heavy graph of all frames (bond in >= 50 % of frames)
  mode 'mono' : monomorphism of the SMILES graph into the union graph (bond in any frame, 1.30 x rcov)
  (suffix _el: node label = element only, H counts disagreed)
H atoms: parent = heavy non-metal atom with the smallest median distance over frames (xyz side).
Donor bookkeeping is automorphism-invariant: atoms are grouped by Weisfeiler-Lehman class of the
SMILES organic graph (metal removed); per (metal, class) the SMILES gives k donors; per frame the k nearest
atoms of that class are the donors.

Frame classes:
  A_inter   heavy-heavy bond (< 1.15 x rcov sum) between different SMILES ligands, or inter-ligand pair < 0.6 x vdW
  A_intrab  heavy-heavy bond inside one ligand that is not in the SMILES graph (topological distance >= 2)
  B_intra   intra-ligand nonbonded pair (topological distance >= 3) < 0.6 x vdW
  C_hstr    X-H > 1.20 A (H on a non-metal parent)
  G_broken  SMILES heavy-heavy bond > 1.30 x rcov sum
  D_lost    SMILES M-donor > 1.25 x (rcov_M + rcov_D);  D_str: 1.15-1.25 x
  E_extraX  non-donor heavy atom < 1.10 x (rcov_M + rcov_X) of a metal;  E_extraH: H < rcov_M + 0.31 + 0.25
  F_ml      |M-D(build) - M-D(crystal)| > 0.08 A for any donor (class-sorted pairing, crystal mapped the same way)
Element order: frames are grouped by element sequence and each group gets its own mapping (fix of 01.12.2026,
rw_probe_fixel_check.py); RW_PROBE_FIRST_ORDER_ONLY=1 restores the old skip of every frame not in the order of
frame 0 ({"skip": "elements"}), only to reproduce numbers made before the fix.
Usage: rw_probe.py OUT.jsonl ARCHIVE_DIR POOL.txt [--crystal|--floor] [--ids file]
"""
import json
import os
import signal
import sys
from multiprocessing import Pool
from pathlib import Path

import networkx as nx
import numpy as np
from networkx.algorithms import isomorphism as iso
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, str(Path.home() / "agent_workspace/MANTA2/weddell/detectors"))
import find_inter_ligand_clash as F  # noqa: E402

PT = Chem.GetPeriodicTable()
VDW = {"H": 1.10, "C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80, "Si": 2.10, "Cl": 1.75, "Br": 1.85,
       "I": 1.98, "F": 1.47, "B": 1.92, "Se": 1.90, "As": 1.85, "Te": 2.06, "Ge": 2.11, "Sn": 2.17, "Sb": 2.06}
CCDC = Path.home() / "agent_workspace/MANTA2/ccdc"


def rw_rcov(e):
    r = F._COV_RADII.get(e)
    if r is None:
        try:
            r = PT.GetRcovalent(PT.GetAtomicNumber(e))
        except Exception:
            r = 1.5
    return r


def rw_vdw(e):
    return VDW.get(e, F._VDW_RADII.get(e, 2.0))


class RwTimeout(Exception):
    pass


def rw_on_alarm(*_):
    raise RwTimeout()


def rw_frames(path):
    out = []
    for hdr, at in F.parse_multiframe_xyz(Path(path)):
        out.append((hdr, [a[0] for a in at], np.array([[a[1], a[2], a[3]] for a in at], float)))
    return out


def rw_smiles_graph(smi):
    """Heavy graph incl. metals: elements, nH, bonds (i, j, is_metal_bond, order), formal charges."""
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    m.UpdatePropertyCache(strict=False)
    el = [a.GetSymbol() for a in m.GetAtoms()]
    nh = [a.GetTotalNumHs() for a in m.GetAtoms()]
    met = [F.is_metal_symbol(e) for e in el]
    bonds = []
    for b in m.GetBonds():
        i, j = b.GetBeginAtomIdx(), b.GetEndAtomIdx()
        bonds.append((i, j, met[i] or met[j], b.GetBondTypeAsDouble()))
    return {"el": el, "nh": nh, "met": met, "bonds": bonds,
            "fc": [a.GetFormalCharge() for a in m.GetAtoms()]}


def rw_bondmat(el, X, fac):
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    r = np.array([rw_rcov(e) for e in el])
    B = D < fac * (r[:, None] + r[None])
    np.fill_diagonal(B, False)
    return B, D


def rw_map(sg, el, Xs):
    """Map SMILES non-metal heavy atoms -> xyz indices. Returns (mapping s->x or None, hparent_x, mode)."""
    n = len(el)
    heavy = [i for i in range(n) if el[i] != "H"]
    hidx = [i for i in range(n) if el[i] == "H"]
    xmet = [F.is_metal_symbol(e) for e in el]
    Ds = np.array([np.linalg.norm(X[:, None] - X[None], axis=2) for X in Xs])
    Dmed = np.median(Ds, axis=0)
    hpar = {}
    nonmetal_heavy = [i for i in heavy if not xmet[i]]
    if not nonmetal_heavy:
        return None, hpar, "none"
    for h in hidx:
        hpar[h] = min(nonmetal_heavy, key=lambda k: Dmed[h, k])
    nhx = {i: 0 for i in heavy}
    mets = [k for k in heavy if xmet[k]]
    for h, j in list(hpar.items()):
        if mets and Dmed[h, j] > 1.6 and min(Dmed[h, k] for k in mets) < Dmed[h, j]:
            del hpar[h]                       # hydride
        else:
            nhx[j] += 1
    Gs = nx.Graph()
    for i, e in enumerate(sg["el"]):
        if e != "H" and not sg["met"][i]:
            Gs.add_node(i, lab=(e, sg["nh"][i]))
    for i, j, mb, _ in sg["bonds"]:
        if not mb and i in Gs and j in Gs:
            Gs.add_edge(i, j)
    nm = nonmetal_heavy
    if sorted(sg["el"][i] for i in Gs) != sorted(el[i] for i in nm):
        return None, hpar, "nomatch_comp"
    lab_ok = sorted(nx.get_node_attributes(Gs, "lab").values()) == sorted((el[i], nhx[i]) for i in nm)
    nm_attr = (lambda a, b: a["lab"] == b["lab"]) if lab_ok else (lambda a, b: a["lab"][0] == b["lab"][0])
    frac = np.array([rw_bondmat(el, X, 1.20)[0] for X in Xs]).mean(axis=0)
    Bu = np.array([rw_bondmat(el, X, 1.30)[0] for X in Xs]).any(axis=0)
    for mode, E in (("iso", frac >= 0.5), ("mono", Bu)):
        Gx = nx.Graph()
        for i in nm:
            Gx.add_node(i, lab=(el[i], nhx[i]))
        for a in range(len(nm)):
            for b in range(a + 1, len(nm)):
                if E[nm[a], nm[b]]:
                    Gx.add_edge(nm[a], nm[b])
        GM = iso.GraphMatcher(Gx, Gs, node_match=nm_attr)
        signal.signal(signal.SIGALRM, rw_on_alarm)
        signal.alarm(15)
        try:
            ok = GM.is_isomorphic() if mode == "iso" else GM.subgraph_is_monomorphic()
            mp = {v: k for k, v in GM.mapping.items()} if ok else None
        except RwTimeout:
            ok, mp = False, None
        finally:
            signal.alarm(0)
        if ok:
            return mp, hpar, mode + ("" if lab_ok else "_el")
    return None, hpar, "nomatch_graph"


def rw_wl_classes(sg):
    G = nx.Graph()
    for i, e in enumerate(sg["el"]):
        if not sg["met"][i] and e != "H":
            G.add_node(i, lab=f"{e}{sg['nh'][i]}")
    for i, j, mb, _ in sg["bonds"]:
        if not mb and i in G and j in G:
            G.add_edge(i, j)
    h = nx.weisfeiler_lehman_subgraph_hashes(G, node_attr="lab", iterations=4)
    return {i: h[i][-1] if h[i] else G.nodes[i]["lab"] for i in G}


def rw_crystal_path(rid):
    for d in ("clean_v2", "csd_fetched"):
        p = CCDC / d / f"{rid}.xyz"
        if p.exists():
            return p
    return None


def rw_ligands(sg):
    G = nx.Graph()
    for i, e in enumerate(sg["el"]):
        if not sg["met"][i] and e != "H":
            G.add_node(i)
    for i, j, mb, _ in sg["bonds"]:
        if not mb and i in G and j in G:
            G.add_edge(i, j)
    lig = {}
    for k, c in enumerate(nx.connected_components(G)):
        for i in c:
            lig[i] = k
    sp = dict(nx.all_pairs_shortest_path_length(G, cutoff=2))
    return lig, sp


def rw_donor_sets(sg, cls):
    """{smiles metal index: {class: k}}; explicit SMILES hydrides counted under 'HYD'."""
    out = {}
    for i, j, mb, _ in sg["bonds"]:
        if not mb:
            continue
        for m, d in ((i, j), (j, i)):
            if sg["met"][m] and not sg["met"][d]:
                c = "HYD" if sg["el"][d] == "H" else cls[d]
                out.setdefault(m, {}).setdefault(c, 0)
                out[m][c] += 1
    return out


def rw_metal_map(sg, mp, el, Xs):
    """SMILES metal -> xyz metal (same element; ties broken by mean distance to mapped SMILES neighbours)."""
    smet = [i for i, m in enumerate(sg["met"]) if m]
    xmet = [i for i, e in enumerate(el) if F.is_metal_symbol(e)]
    nb = {m: [] for m in smet}
    for i, j, mb, _ in sg["bonds"]:
        if mb:
            for m, d in ((i, j), (j, i)):
                if m in nb and d in mp:
                    nb[m].append(mp[d])
    Xm = np.median(np.array(Xs), axis=0)
    used, out = set(), {}
    for m in sorted(smet, key=lambda m: -len(nb[m])):
        cand = [x for x in xmet if el[x] == sg["el"][m] and x not in used]
        if not cand:
            return None
        best = min(cand, key=lambda x: np.mean([np.linalg.norm(Xm[x] - Xm[d]) for d in nb[m]])) if nb[m] \
            else cand[0]
        out[m] = best
        used.add(best)
    return out


def rw_crystal_ml(rid, sg, cls, dsets):
    """({(smiles metal, class): sorted crystal M-D distances}, status, mapped crystal) or (None, status, None)."""
    p = rw_crystal_path(rid)
    if p is None:
        return None, "no_crystal", None
    try:
        fr = rw_frames(p)
    except Exception:
        return None, "crystal_parse", None
    if not fr:
        return None, "crystal_parse", None
    _, el, X = fr[0]
    mp, hpar, mode = rw_map(sg, el, [X])
    if mp is None:
        return None, "crystal_" + mode, None
    mm = rw_metal_map(sg, mp, el, [X])
    if mm is None:
        return None, "crystal_metal", None
    xcls = {mp[s]: c for s, c in cls.items() if s in mp}
    out = {}
    for m, dd in dsets.items():
        D = np.linalg.norm(X - X[mm[m]], axis=1)
        for c, k in dd.items():
            if c != "HYD":
                out[(m, c)] = sorted(float(D[x]) for x, cc in xcls.items() if cc == c)[:k]
    return out, "crystal_" + mode, (el, X, mp, mm, hpar)


def rw_classify_frame(el, X, ctx):
    """Class flags + details for one frame."""
    sg, mp, cls, lig, sp, dsets, mm, hpar = (ctx[k] for k in ("sg", "mp", "cls", "lig", "sp", "dsets", "mm",
                                                               "hpar"))
    n = len(el)
    D = np.linalg.norm(X[:, None] - X[None], axis=2)
    r = np.array([rw_rcov(e) for e in el])
    vd = np.array([rw_vdw(e) for e in el])
    xmet = np.array([F.is_metal_symbol(e) for e in el])
    inv = {x: s for s, x in mp.items()}
    xlig = np.full(n, -1)
    for x, s in inv.items():
        xlig[x] = lig[s]
    for h, p in hpar.items():
        if p in inv:
            xlig[h] = lig[inv[p]]
    out = {}
    heavy_nm = [i for i in range(n) if el[i] != "H" and not xmet[i]]
    sbond = set()
    for i, j, mb, _ in sg["bonds"]:
        if not mb and i in mp and j in mp:
            sbond.add((min(mp[i], mp[j]), max(mp[i], mp[j])))
    a_int, a_intb, b_int, g_br = [], [], [], []
    for ai, i in enumerate(heavy_nm):
        for j in heavy_nm[ai + 1:]:
            d = D[i, j]
            if (min(i, j), max(i, j)) in sbond:
                if d > 1.30 * (r[i] + r[j]):
                    g_br.append((round(d, 2), el[i] + el[j]))
                continue
            bonded = d < 1.15 * (r[i] + r[j])
            if xlig[i] != xlig[j]:
                if bonded or d < 0.6 * (vd[i] + vd[j]):
                    a_int.append((round(d, 2), el[i] + el[j]))
            else:
                tdist = sp.get(inv[i], {}).get(inv[j], 99)
                if bonded and tdist >= 2:
                    a_intb.append((round(d, 2), el[i] + el[j], tdist))
                elif tdist >= 3 and d < 0.6 * (vd[i] + vd[j]):
                    b_int.append((round(d, 2), el[i] + el[j]))
    for h, ph in hpar.items():
        for j in range(n):
            if j == h or xmet[j] or j == ph or (el[j] == "H" and j < h):
                continue
            d = D[h, j]
            if d >= 0.6 * (vd[h] + vd[j]):
                continue
            pj = hpar.get(j) if el[j] == "H" else j
            if pj is None or pj not in inv or ph not in inv:
                continue
            if xlig[h] != xlig[j]:
                a_int.append((round(d, 2), "H" + el[j]))
            else:
                td = sp.get(inv[ph], {}).get(inv[pj], 99) + (2 if el[j] == "H" else 1)
                if td >= 3:
                    b_int.append((round(d, 2), "H" + el[j]))
    out["A_inter"] = bool(a_int)
    out["A_intrab"] = bool(a_intb)
    out["B_intra"] = bool(b_int)
    out["G_broken"] = bool(g_br)
    out["A_det"] = sorted(a_int)[:2]
    out["Ab_det"] = sorted(a_intb)[:2]
    out["B_det"] = sorted(b_int)[:2]
    out["G_det"] = sorted(g_br, reverse=True)[:2]
    hstr = [(round(D[h, p], 2), el[p]) for h, p in hpar.items() if D[h, p] > 1.20]
    out["C_hstr"] = bool(hstr)
    out["C_det"] = sorted(hstr, reverse=True)[:2]
    xcls = {mp[s]: c for s, c in cls.items() if s in mp}
    lost, strd, exX, exH, ml = [], [], [], [], []
    for m, dd in dsets.items():
        xm = mm[m]
        rm = r[xm]
        donors = set()
        for c, k in dd.items():
            if c == "HYD":
                continue
            atoms = sorted((x for x, cc in xcls.items() if cc == c), key=lambda x: D[xm, x])
            for x in atoms[:k]:
                donors.add(x)
                q = D[xm, x] / (rm + r[x])
                if q > 1.25:
                    lost.append((round(D[xm, x], 2), el[x]))
                elif q > 1.15:
                    strd.append((round(D[xm, x], 2), el[x]))
            ml.append((m, c, [float(D[xm, x]) for x in atoms[:k]], el[atoms[0]] if atoms else "?"))
        for x in range(n):
            if x == xm or xmet[x] or x in donors:
                continue
            if el[x] == "H":
                if x in hpar and D[xm, x] < rm + 0.31 + 0.25:
                    exH.append((round(D[xm, x], 2), el[hpar[x]]))
            elif D[xm, x] < 1.10 * (rm + r[x]):
                exX.append((round(D[xm, x], 2), el[x]))
    out["D_lost"] = bool(lost)
    out["D_str"] = bool(strd)
    out["E_extraX"] = bool(exX)
    out["E_extraH"] = bool(exH)
    out["D_det"] = sorted(lost, reverse=True)[:2] + sorted(strd, reverse=True)[:1]
    out["E_det"] = sorted(exX)[:2] + sorted(exH)[:1]
    out["_ml"] = ml
    return out


def rw_group_ctx(sg, el, Xs, base):
    """Mapping context of one element-order group (the same steps as for the group of frame 0): (ctx or None, mode)."""
    try:
        mp, hpar, mode = rw_map(sg, el, Xs)
    except Exception as e:
        return None, f"maperr {e}"
    if mp is None:
        return None, mode
    mm = rw_metal_map(sg, mp, el, Xs)
    if mm is None:
        return None, mode + "_nometal"
    return dict(base, mp=mp, mm=mm, hpar=hpar), mode


def rw_system(args):
    rid, path, smi, do_cry = args
    res = {"rid": rid}
    try:
        fr = rw_frames(path)
    except Exception as e:
        res["err"] = f"parse {e}"
        return res
    if not fr:
        res["err"] = "empty"
        return res
    sg = rw_smiles_graph(smi) if smi else None
    if sg is None:
        res["err"] = "smiles"
        return res
    el = fr[0][1]
    if any(f[1] != el for f in fr):
        res["mixed_frames"] = sum(f[1] != el for f in fr)
    smet = [i for i, m in enumerate(sg["met"]) if m]
    res["metals"] = [sg["el"][i] for i in smet]
    res["metal_fc"] = [sg["fc"][i] for i in smet]
    bos = {m: 0.0 for m in smet}
    for i, j, mb, bo in sg["bonds"]:
        if mb:
            for m, d in ((i, j), (j, i)):
                if m in bos and not sg["met"][d]:
                    bos[m] += bo
    res["ox_est"] = [int(round(bos[m] + sg["fc"][m])) for m in smet]
    res["natoms"] = len(el)
    res["natoms_smiles"] = len(sg["el"]) + sum(sg["nh"])
    if res["natoms_smiles"] != len(el):
        res["err"] = "atomcount"
        return res
    # element-order groups (fix of 01.12.2026): an archive may hold frames in two atom orders (MANTA: constructor
    # frames metal first, force-field frames in SMILES order; MeCoBi, epic-MACE likewise).  The mapping is built
    # once per group, so every frame is probed in its own order.  Before the fix only the group of frame 0 was
    # mapped and every other frame carried {"skip": "elements"}; RW_PROBE_FIRST_ORDER_ONLY=1 restores that, only
    # to reproduce old numbers.  On an archive with one order both are byte-identical.
    groups = {}
    for k, f in enumerate(fr):
        groups.setdefault(tuple(f[1]), []).append(k)
    per_group = len(groups) > 1 and os.environ.get("RW_PROBE_FIRST_ORDER_ONLY") != "1"
    good = [f for f in fr if f[1] == el]
    try:
        mp, hpar, mode = rw_map(sg, el, [f[2] for f in good])
    except Exception as e:
        mp, hpar, mode = None, {}, f"maperr {e}"
    res["map"] = mode
    if mp is None and not per_group:
        return res
    cls = rw_wl_classes(sg)
    lig, sp = rw_ligands(sg)
    dsets = rw_donor_sets(sg, cls)
    dset_atoms = {}
    for i, j, mb, _ in sg["bonds"]:
        if mb:
            for m, d in ((i, j), (j, i)):
                if sg["met"][m] and not sg["met"][d]:
                    dset_atoms.setdefault(m, set()).add(d)
    res["hapto"] = any(not mb and any(i in ds and j in ds for ds in dset_atoms.values())
                       for i, j, mb, _ in sg["bonds"])
    res["donor_el"] = sorted({sg["el"][d] for ds in dset_atoms.values() for d in ds})
    res["cn_smiles"] = [len(dset_atoms.get(m, ())) for m in smet]
    mm = rw_metal_map(sg, mp, el, [f[2] for f in good]) if mp is not None else None
    if mp is not None and mm is None:
        res["map"] = mode + "_nometal"
        if not per_group:
            return res
    base = {"sg": sg, "cls": cls, "lig": lig, "sp": sp, "dsets": dsets}
    ctx = dict(base, mp=mp, mm=mm, hpar=hpar) if mm is not None else None
    gctx = {tuple(el): ctx}
    if per_group:
        gmaps = [{"n": len(groups[tuple(el)]), "map": res["map"]}]
        for key, ks in groups.items():
            if key == tuple(el):
                continue
            gctx[key], gm = rw_group_ctx(sg, list(key), [fr[k][2] for k in ks], base)
            gmaps.append({"n": len(ks), "map": gm})
        res["map_groups"] = gmaps
    cry = None
    if do_cry:
        cry, res["cry"], cmap = rw_crystal_ml(rid, sg, cls, dsets)
        if cmap is not None and do_cry == "floor" and len(cmap[0]) == res["natoms"]:
            cel, cX, cmp_, cmm, chpar = cmap
            try:
                f0 = rw_classify_frame(cel, cX, dict(base, mp=cmp_, mm=cmm, hpar=chpar))
                res["crystal_floor"] = {k: v for k, v in f0.items() if not k.endswith("_det") and k != "_ml"}
                res["crystal_floor_det"] = {k: v for k, v in f0.items() if k.endswith("_det") and v}
            except Exception as e:
                res["crystal_floor_err"] = str(e)
    frames = []
    for k, (hdr, e, X) in enumerate(fr):
        parts = hdr.split(None, 2)
        lab = parts[2] if len(parts) > 2 else ""
        fctx = gctx.get(tuple(e)) if per_group else (ctx if e == el else None)
        if fctx is None:
            # per group: this order's mapping failed (graph not matched); first order only: another element order
            frames.append({"k": k, "label": lab, "skip": "map" if per_group else "elements"})
            continue
        f = rw_classify_frame(e, X, fctx)
        ml = f.pop("_ml")
        if cry is not None:
            dv = []
            for m, c, bl, de in ml:
                cl = cry.get((m, c))
                if cl is None or len(cl) != len(bl):
                    continue
                for b, cc in zip(sorted(bl), cl):
                    dv.append((round(b - cc, 3), de, sg["el"][m]))
            f["ml_dev"] = dv
            f["F_ml"] = any(abs(d) > 0.08 for d, _, _ in dv) if dv else None
        f["k"] = k
        f["label"] = lab
        frames.append(f)
    res["frames"] = frames
    return res


def rw_load_pool(p):
    d = {}
    for line in open(p):
        if "|" in line:
            a, b = line.rstrip("\n").split("|", 1)
            d.setdefault(a, b)
    return d


if __name__ == "__main__":
    outp, arch, pool = sys.argv[1], Path(sys.argv[2]), sys.argv[3]
    do_cry = "floor" if "--floor" in sys.argv else ("--crystal" in sys.argv)
    ids = None
    if "--ids" in sys.argv:
        ids = {l.strip() for l in open(sys.argv[sys.argv.index("--ids") + 1]) if l.strip()}
    smi = rw_load_pool(pool)
    files = sorted(arch.glob("*.xyz"))
    jobs = [(p.stem, p, smi.get(p.stem), do_cry) for p in files
            if (ids is None or p.stem in ids) and "_" not in p.stem]
    with Pool(32) as pl, open(outp, "w") as fh:
        for r in pl.imap_unordered(rw_system, jobs, chunksize=2):
            fh.write(json.dumps(r) + "\n")
    print(f"{len(jobs)} systems -> {outp}")
