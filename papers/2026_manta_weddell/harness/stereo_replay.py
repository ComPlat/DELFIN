#!/usr/bin/env python3
"""Replay _stereocenter_enum.expand_results on an archived multi-frame xyz.

MESSUNG ONLY -- reads the archive, imports the real DELFIN module, and reports
per FAMILY / per coordination-isomer GROUP:
  * how many stereocentres _find_centers sees (chemistry),
  * which sign vectors are already present (completeness),
  * for every MISSING fold: whether _build_fold succeeds and, if not, WHY
    (degenerate plane / reflection did not realise / steric clash).
Nothing is written back.  Frame reader reused from weddell/detectors.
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


import re
import sys
from collections import defaultdict
from pathlib import Path

M2 = Path(_paper_path("MANTA2", workspace=True))
sys.path.insert(0, _paper_path("ComPlat/DELFIN"))
sys.path.insert(0, str(M2 / "weddell" / "detectors"))

import numpy as np  # noqa: E402
from find_triangle_h import parse_multiframe_xyz  # noqa: E402
from delfin.manta import _stereocenter_enum as SC  # noqa: E402


def to_xyz(header, atoms):
    body = "\n".join(f"{s:<2} {x!r} {y!r} {z!r}" for s, x, y, z in atoms)
    return f"{len(atoms)}\n{header}\n{body}\n"


def family(header):
    m = re.match(r"^\S+\s+frame\d+\s+(.*)$", header)
    return m.group(1) if m else header


def base_family(lbl):
    lbl = lbl.split("_stereo-")[0]
    return re.sub(r"-conf\d+$", "", lbl)


def why_fail(A, target, h_heavy_min, h_h_min):
    syms, pts = A["syms"], A["pts"]
    nbrs, metal_set, centers, base = A["nbrs"], A["metal_set"], A["centers"], A["base_signs"]
    k = len(centers)
    flips = [i for i in range(k) if target[i] != base[i]]
    if not flips:
        return "IST_BASIS"
    reflected = pts.copy()
    flipped_atoms = []
    for i in flips:
        c = centers[i]
        normal = SC._center_plane_normal(pts, c)
        if normal is None:
            return "PLANE_DEGENERATE"
        D = pts[c["d"]]
        for a in c["flip"]:
            v = pts[a] - D
            reflected[a] = pts[a] - 2.0 * float(np.dot(v, normal)) * normal
            flipped_atoms.append(a)
    if [SC._center_sign(reflected, centers[i]) for i in range(k)] != target:
        return "SIGN_NOT_REALISED"
    relaxed = SC._relax_flipped(syms, reflected, nbrs, metal_set, flipped_atoms)
    use = relaxed if [SC._center_sign(relaxed, centers[i]) for i in range(k)] == target else reflected
    if SC._flip_clash(syms, use, nbrs, flipped_atoms, h_heavy_min, h_h_min):
        return "CLASH"
    return "OK"


def stereo_reach_over_archive(root: Path):
    """REICHWEITE ueber ein ganzes Archiv: hat das System ueberhaupt ein
    koordinationserzeugtes Stereozentrum (erstes Frame), und hat es Falten bekommen?

    'legacy' = irgendein Frame traegt einen Konformer-/Pucker-Suffix.  Gemessener Proxy
    (Kommentar smiles_converter.py:31968ff): der FF-freie Bauer emittiert NULL solche
    Frames, der legacy-Pfad 30,6 je System -- also 'ohne Suffix' ~ FF-frei beantwortet,
    und genau die erreichen die Lesestelle nie (early return smiles_converter.py:31999).
    """
    n = has_c = fired = 0
    cell = defaultdict(int)
    named = defaultdict(list)
    for f in sorted(root.glob("*.xyz")):
        n += 1
        txt = f.read_text()
        legacy = ("-conf" in txt) or ("pucker-" in txt)
        stereo = "_stereo-" in txt
        first = next(parse_multiframe_xyz(f), None)
        if first is None:
            continue
        syms, pts, _l = SC._parse_xyz(to_xyz(*first))
        nbrs, _bd = SC._build_geometric_adjacency(syms, pts)
        mset = {i for i, s in enumerate(syms) if SC._is_metal_sym(s)}
        k = len(SC._find_centers(syms, pts, nbrs, mset)) if mset else 0
        if k:
            has_c += 1
        if stereo:
            fired += 1
        cell[(bool(k), legacy, stereo)] += 1
        if k:
            named[(legacy, stereo)].append(f"{f.stem}(k={k})")
    print(f"ARCHIV {root}   systeme={n}")
    print(f"  mit >=1 Stereozentrum im ERSTEN Frame: {has_c}/{n}")
    print(f"  mit >=1 _stereo- Frame (gefeuert):     {fired}/{n}")
    print("  zentrum | legacy-suffixe | _stereo- | systeme")
    for (kk, lg, st), c in sorted(cell.items(), key=lambda kv: -kv[1]):
        print(f"     {int(kk)}    |       {int(lg)}        |    {int(st)}     | {c}")
    for (lg, st), rids in sorted(named.items()):
        print(f"  ZENTRUM, legacy={int(lg)}, _stereo-={int(st)}: {len(rids)}  "
              f"{' '.join(rids[:25])}")


def classify_silent_systems(root: Path, want: int = 60):
    """WARUM hat ein System mit Stereozentrum KEINE Falte bekommen?  Drei Ursachen sind
    zu trennen, und nur die letzte ist ein GELTUNGSBEREICHS-Befund:
        VOLLSTAENDIG  -- alle 2^k Falten liegen schon im Manifold (nichts zu tun),
        NUR_CLASH     -- jede fehlende Falte wird von _build_fold verworfen (Physik),
        BAUBAR_FEHLT  -- >=1 fehlende Falte ist baubar, wurde aber nicht gebaut
                         => der Enumerator ist auf diesem System NIE GELAUFEN.
    """
    hhm = SC._env_float("DELFIN_STEREOCENTER_H_HEAVY_MIN", 1.45)
    hhh = SC._env_float("DELFIN_STEREOCENTER_H_H_MIN", 1.25)
    cnt = defaultdict(int)
    ex = defaultdict(list)
    seen = 0
    for f in sorted(root.glob("*.xyz")):
        txt = f.read_text()
        if "_stereo-" in txt:
            continue                                   # gefeuert -- nicht die Frage hier
        first = next(parse_multiframe_xyz(f), None)
        if first is None:
            continue
        syms, pts, _l = SC._parse_xyz(to_xyz(*first))
        nbrs, _bd = SC._build_geometric_adjacency(syms, pts)
        mset = {i for i, s in enumerate(syms) if SC._is_metal_sym(s)}
        if not mset or not SC._find_centers(syms, pts, nbrs, mset):
            continue
        reps, present = {}, set()
        for h, a in parse_multiframe_xyz(f):
            A = SC._analyze_frame(to_xyz(h, a))
            if A is None:
                continue
            present.add((A["group"], tuple(A["base_signs"])))
            reps.setdefault(A["group"], A)
        verdict = "VOLLSTAENDIG"
        for g, A in reps.items():
            k = len(A["centers"])
            ps = {sv for (gg, sv) in present if gg == g}
            for combo in range(1 << k):
                t = ["+" if (combo >> i) & 1 else "-" for i in range(k)]
                if tuple(t) in ps:
                    continue
                if why_fail(A, t, hhm, hhh) == "OK":
                    verdict = "BAUBAR_FEHLT"
                    break
                verdict = "NUR_CLASH" if verdict == "VOLLSTAENDIG" else verdict
            if verdict == "BAUBAR_FEHLT":
                break
        cnt[verdict] += 1
        if len(ex[verdict]) < 8:
            ex[verdict].append(f.stem)
        seen += 1
        if seen >= want:
            break
    print(f"STILLE SYSTEME mit Stereozentrum in {root}: {seen} klassifiziert")
    for v, c in sorted(cnt.items(), key=lambda kv: -kv[1]):
        print(f"  {v:<14} {c:>4}   z.B. {' '.join(ex[v])}")


def main():
    path = Path(sys.argv[1])
    if path.is_dir() and "--silent" in sys.argv:
        return classify_silent_systems(path, int(sys.argv[sys.argv.index("--silent") + 1]))
    if path.is_dir():
        return stereo_reach_over_archive(path)
    frames = [(to_xyz(h, a), family(h)) for h, a in parse_multiframe_xyz(path)]
    print(f"FILE {path}   frames={len(frames)}")
    base = [(x, l) for x, l in frames if "_stereo-" not in l]
    added = [(x, l) for x, l in frames if "_stereo-" in l]
    print(f"  Basisframes (ohne _stereo-): {len(base)}   angehaengte folds: {len(added)}")

    fam_n = defaultdict(int)
    for _x, lbl in base:
        fam_n[base_family(lbl)] += 1
    print("\nFAMILIEN (Basisframes):")
    for f, n in sorted(fam_n.items(), key=lambda kv: -kv[1])[:24]:
        print(f"  {n:>4}  {f}")

    # ---- WELCHE Donoren werden Zentrum, welche nicht (frame 0) -------------
    syms, pts, _ln = SC._parse_xyz(base[0][0])
    nbrs, _bd = SC._build_geometric_adjacency(syms, pts)
    mset = {i for i, s in enumerate(syms) if SC._is_metal_sym(s)}
    cen = {c["d"]: c for c in SC._find_centers(syms, pts, nbrs, mset)}
    print(f"\nDONOREN in frame0 ('{base[0][1]}')  metall={[syms[m] for m in sorted(mset)]}:")
    for m in sorted(mset):
        for d in sorted(j for j in nbrs[m] if j not in mset):
            nb = [syms[x] for x in nbrs[d] if x not in mset]
            nh = sum(1 for x in nbrs[d] if syms[x] == "H")
            hv = sum(1 for x in nbrs[d] if x not in mset and syms[x] != "H")
            if syms[d] not in SC._STEREO_DONOR_ELEMENTS:
                why = "kein Pnictogen"
            elif d in cen:
                why = f"ZENTRUM ({cen[d]['type']}, sign={SC._center_sign(pts, cen[d])})"
            else:
                why = f"verworfen (H={nh}, heavy={hv})"
            print(f"     {syms[d]}{d:<3} nb={''.join(sorted(nb)):<8} {why}")

    reps = {}
    present = set()
    grp_frames = defaultdict(list)
    no_center = []
    for order, (xyz, lbl) in enumerate(base):
        A = SC._analyze_frame(xyz)
        if A is None:
            no_center.append(lbl)
            continue
        g = A["group"]
        present.add((g, tuple(A["base_signs"])))
        grp_frames[g].append((lbl, tuple(A["base_signs"]), len(A["centers"])))
        if g not in reps:
            reps[g] = (A, lbl, order)
    print(f"\n_analyze_frame: {len(base) - len(no_center)}/{len(base)} Basisframes mit >=1 "
          f"nicht-degeneriertem Stereozentrum;  {len(no_center)} ohne")
    if no_center:
        cnt = defaultdict(int)
        for l in no_center:
            cnt[base_family(l)] += 1
        for f, n in sorted(cnt.items(), key=lambda kv: -kv[1])[:12]:
            print(f"      ohne Zentrum: {n:>4}  {f}")

    # ---- FAMILIE x FOLD: traegt die Familie selbst schon alle 2^k Falten? ----
    fam_sig = defaultdict(lambda: defaultdict(int))
    fam_grp = defaultdict(set)
    for g, rows in grp_frames.items():
        for l, s, _k in rows:
            tag = "".join("u" if c == "+" else "d" for c in s)
            fam_sig[base_family(l)][tag] += 1
            fam_grp[base_family(l)].add(g)
    # ---- RESTLUECKE: Falte fehlt der FAMILIE und wurde ihr auch nicht angehaengt -----
    add_fam = defaultdict(set)
    for _x, lbl in added:
        add_fam[base_family(lbl)].add(lbl.split("_stereo-")[1])
    # Die Faltungs-Etiketten haengen an k (Zahl der Zentren): k=2 -> uu/ud/du/dd, k=1 -> u/d.
    # Nur fuer EIN einheitliches k ist die Tabelle lesbar; sonst wird sie nur aufgezaehlt.
    ks = {kk for rows in grp_frames.values() for _l, _s, kk in rows}
    kk0 = next(iter(ks)) if len(ks) == 1 else 0
    tags4 = tuple("".join(t) for t in __import__("itertools").product("ud", repeat=kk0)) \
        if kk0 else tuple(sorted({t for d in fam_sig.values() for t in d}))
    print(f"\nFAMILIE x FALTUNG (Basisframes, k={kk0 or 'gemischt'}; 'gruppen' = in wie vielen "
          "Isomer-Schluesseln die Familie liegt):")
    for f in sorted(fam_sig, key=lambda x: -sum(fam_sig[x].values())):
        tot = sum(fam_sig[f].values())
        cells = "  ".join(f"{t}:{fam_sig[f].get(t, 0)}" for t in tags4)
        print(f"  {tot:>4}  {cells}   gruppen={len(fam_grp[f])}   {f}")

    gap_fams, gap_cells = [], 0
    for f in fam_sig:
        miss = [t for t in tags4
                if not fam_sig[f].get(t, 0) and t not in add_fam.get(f, set())]
        if miss:
            gap_fams.append((f, miss))
            gap_cells += len(miss)
    print(f"\nRESTLUECKE nach dem Lauf: {len(gap_fams)}/{len(fam_sig)} Familien fehlt >=1 der "
          f"{len(tags4)} Falten ({gap_cells}/{len(tags4) * len(fam_sig)} Zellen), weil die Falte im "
          f"GRUPPEN-Schluessel schon von einer ANDEREN Familie belegt war:")
    for f, miss in sorted(gap_fams, key=lambda kv: -sum(fam_sig[kv[0]].values()))[:12]:
        print(f"     {sum(fam_sig[f].values()):>4} frames   fehlt {','.join(miss)}   {f}")

    print(f"\nGRUPPEN (Koordinations-Isomer-Schluessel): {len(reps)}")
    h_heavy_min = SC._env_float("DELFIN_STEREOCENTER_H_HEAVY_MIN", 1.45)
    h_h_min = SC._env_float("DELFIN_STEREOCENTER_H_H_MIN", 1.25)
    for gi, (g, (A, lbl, order)) in enumerate(reps.items()):
        k = len(A["centers"])
        fams = sorted({base_family(l) for l, _s, _k in grp_frames[g]})
        sigs = sorted({"".join("u" if c == "+" else "d" for c in s)
                       for _l, s, _k in grp_frames[g]})
        targets = [["+" if (combo >> i) & 1 else "-" for i in range(k)] for combo in range(1 << k)]
        present_signs = {sv for (gg, sv) in present if gg == g}
        rows = []
        for t in targets:
            tag = "".join("u" if s == "+" else "d" for s in t)
            rows.append(f"{tag}=DA" if tuple(t) in present_signs
                        else f"{tag}={why_fail(A, t, h_heavy_min, h_h_min)}")
        print(f"\n  [{gi}] k={k}  frames={len(grp_frames[g]):>3}  rep='{lbl}'")
        print(f"       familien: {', '.join(fams)}")
        print(f"       vorhandene folds: {','.join(sigs)}")
        print(f"       ziele: {'  '.join(rows)}")


if __name__ == "__main__":
    main()
