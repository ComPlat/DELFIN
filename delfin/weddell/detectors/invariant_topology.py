"""Order-free topology diagnostic (WEDDELL2_INVARIANT, w33-invar)."""
from delfin.weddell.detectors.find_topology_diagnostic_v2 import HALIDES, METALS, bond_category, bond_threshold, dist


def pair_within(a, sj, syms, xyz, thr):
    for b in range(len(xyz)):
        if b == a or syms[b] != sj:
            continue
        if dist(xyz[a], xyz[b]) <= thr:
            return True
    return False

def frame_bonds_present(smi_syms, smi_bonds, heavy_syms, heavy_coords):
    present = set()
    missing = []
    for i, j, bt in smi_bonds:
        si = smi_syms[i]
        sj = smi_syms[j]
        cat = bond_category(si, sj, bt)
        thr = bond_threshold(si, sj, cat)
        found = any(
            pair_within(a, sj, heavy_syms, heavy_coords, thr)
            for a in range(len(heavy_coords)) if heavy_syms[a] == si
        )
        if found:
            present.add(tuple(sorted((si, sj))))
        else:
            best = None
            for a2 in range(len(heavy_coords)):
                if heavy_syms[a2] != si:
                    continue
                for b2 in range(len(heavy_coords)):
                    if b2 == a2 or heavy_syms[b2] != sj:
                        continue
                    d = dist(heavy_coords[a2], heavy_coords[b2])
                    if best is None or d < best[2]:
                        best = (a2, b2, d)
            row = {"sym_i": si, "sym_j": sj, "cat": cat,
                   "thr": round(thr, 3), "bt": bt,
                   "i": best[0] if best else None,
                   "j": best[1] if best else None,
                   "d_min": round(best[2], 3) if best else None}
            if best:
                # the ordered path's keys, which adapt_topodiag reads: without
                # 'dist' every invariant-path row was reported as "d 0.0A"
                row["dist"] = round(best[2], 3)
                row["ratio"] = round(best[2] / thr, 3)
            missing.append(row)
    return present, missing

def analyze_frame_invariant(smi_syms, smi_bonds, heavy_syms, heavy_coords):
    present, missing = frame_bonds_present(smi_syms, smi_bonds, heavy_syms, heavy_coords)
    extra = []
    for a in range(len(heavy_syms)):
        for b in range(a + 1, len(heavy_syms)):
            si = heavy_syms[a]
            sj = heavy_syms[b]
            if si in METALS or sj in METALS:
                continue
            d = dist(heavy_coords[a], heavy_coords[b])
            cat = "halide_pair" if (si in HALIDES and sj in HALIDES) else "organic"
            thr = bond_threshold(si, sj, cat)
            if d <= thr and not any(tuple(sorted((si, sj))) == pr for pr in present):
                extra.append({"i": a, "j": b, "sym_i": si, "sym_j": sj, "cat": "extra_" + cat,
                              "dist": round(d, 3), "thr": round(thr, 3),
                              "ratio": round(d / thr, 3)})
    # per category of SMILES bond: n, ok, missing -- the ordered path's
    # cat_stats, which the find_topology_diagnostic_v2 CLI sums per archive
    cat_stats = {}
    for i, j, bt in smi_bonds:
        cs = cat_stats.setdefault(bond_category(smi_syms[i], smi_syms[j], bt),
                                  {"ok": 0, "missing": 0, "n": 0})
        cs["n"] += 1
    for row in missing:
        cat_stats[row["cat"]]["missing"] += 1
    for cs in cat_stats.values():
        cs["ok"] = cs["n"] - cs["missing"]
    return {
        "n_heavy": len(heavy_syms), "n_smi_bonds": len(smi_bonds),
        "n_missing": len(missing), "n_extra": len(extra),
        "intact": (len(missing) == 0 and len(extra) == 0),
        "cat_stats": cat_stats,
        "missing": missing[:15], "extra": extra[:15],
    }
