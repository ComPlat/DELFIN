"""Measured values of panel a of the construction-vs-force-field figure (printed Fig. 5), from the
shipped pair frames only (figures/assets/fig3_pairs/P*/{constructor,forcefield}.xyz).

No crystal structure is read: every value is a property of the built frame itself, or of the frame
against the ideal geometry MANTA targets (tau4 = 0 for a square plane; trigonal twist 60 deg for an
octahedron, 0 deg for a trigonal prism; a metal in the plane of an sp2 ring donor, 0 deg).

Writes data/tables/fig5a_pair_measures.csv (pair, measure, constructor, forcefield, unit, definition);
the panel prints the rows of figures_config.yaml whose values are written '@<pair>/<measure>' from it.

  python figures/tools/fig5a_pair_measures_2026_12_01.py            # write the table
  python figures/tools/fig5a_pair_measures_2026_12_01.py --check    # fail if the table is stale

(Helper names carry the prefix p5a_ to stay unique in the code base: hook check_exists_first.)
"""
import csv
import io
import itertools
import os
import sys

import numpy as np

REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
ADIR = os.path.join(REPO, "figures", "assets", "fig3_pairs")
OUT = os.path.join(REPO, "data", "tables", "fig5a_pair_measures.csv")
METALS = {"Pt", "Cu", "Rh", "Ni", "Pd", "Co", "Fe", "Zn", "Ru"}
# covalent radii (Cordero et al. 2008), angstrom
RCOV = {"H": 0.31, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "P": 1.07, "S": 1.05, "Cl": 1.02, "Se": 1.20,
        "Br": 1.20, "Pt": 1.36, "Cu": 1.32, "Rh": 1.42, "Ni": 1.24, "Pd": 1.39, "Co": 1.26, "Fe": 1.32,
        "Zn": 1.22, "Ru": 1.46}
SIDES = ("constructor", "forcefield")


def p5a_read_frame(path):
    lines = open(path).read().splitlines()
    n = int(lines[0].split()[0])
    el, xyz = [], []
    for ln in lines[2:2 + n]:
        p = ln.split()
        el.append(p[0])
        xyz.append([float(v) for v in p[1:4]])
    return el, np.array(xyz)


def p5a_bonds(el, X, scale=1.25):
    d = np.linalg.norm(X[:, None] - X[None], axis=2)
    nb = {i: set() for i in range(len(el))}
    for i, j in itertools.combinations(range(len(el)), 2):
        if el[i] == "H" and el[j] == "H":
            continue
        if d[i, j] <= scale * (RCOV[el[i]] + RCOV[el[j]]):
            nb[i].add(j)
            nb[j].add(i)
    return nb


def p5a_angle(a, b, c):
    u, v = a - b, c - b
    return float(np.degrees(np.arccos(np.clip(u @ v / np.linalg.norm(u) / np.linalg.norm(v), -1, 1))))


def p5a_frame_measures(el, X):
    nb = p5a_bonds(el, X)
    m = next(i for i, e in enumerate(el) if e in METALS)
    don = sorted(nb[m])
    out = {}
    # angle M-Se-C at every selenium donor
    sec = [p5a_angle(X[m], X[d], X[c]) for d in don if el[d] == "Se" for c in nb[d] if c != m and el[c] == "C"]
    if sec:
        out["m_se_c"] = sec
    # metal out of the local plane of every sp2 ring N donor (donor + its two non-metal neighbours)
    oop = []
    for d in don:
        heavy = [c for c in nb[d] if c != m and el[c] != "H"]
        if el[d] == "N" and len(heavy) == 2 and not any(el[c] == "H" for c in nb[d]):
            nrm = np.cross(X[heavy[0]] - X[d], X[heavy[1]] - X[d])
            u = X[m] - X[d]
            oop.append(float(np.degrees(np.arcsin(abs(nrm @ u) / np.linalg.norm(nrm) / np.linalg.norm(u)))))
    if oop:
        out["m_oop"] = oop
    # metal-nitrogen distances
    mn = [float(np.linalg.norm(X[m] - X[d])) for d in don if el[d] == "N"]
    if mn:
        out["m_n"] = mn
    # tau4 of a four-coordinate centre (Yang, Powell, Houser 2007)
    if len(don) == 4:
        a = sorted(p5a_angle(X[i], X[m], X[j]) for i, j in itertools.combinations(don, 2))
        out["tau4"] = [(360.0 - a[-1] - a[-2]) / (360.0 - 2 * 109.5)]
    # trigonal twist of a six-coordinate tris-chelate: the two donor triangles farthest apart (one donor of
    # every chelate in each), mean torsion of the chelate donor pairs about the axis through their centroids
    if len(don) == 6:
        chel = []
        for i, j in itertools.combinations(don, 2):
            # two donors of one chelate: joined through the ligand within three bonds, not via the metal
            seen, front = {i}, {i}
            for _ in range(3):
                front = {c for a_ in front for c in nb[a_] if c != m} - seen
                seen |= front
            if j in seen:
                chel.append((i, j))
        if len(chel) == 3 and len({x for p in chel for x in p}) == 6:
            best = None
            for flip in itertools.product((0, 1), repeat=3):
                A = [p[f] for p, f in zip(chel, flip)]
                B = [p[1 - f] for p, f in zip(chel, flip)]
                sep = np.linalg.norm(X[A].mean(0) - X[B].mean(0))
                if best is None or sep > best[0]:
                    best = (sep, A, B)
            _, A, B = best
            ax = X[A].mean(0) - X[B].mean(0)
            ax /= np.linalg.norm(ax)
            tw = []
            for a_, b_ in zip(A, B):
                pa = X[a_] - X[m]
                pb = X[b_] - X[m]
                pa -= (pa @ ax) * ax
                pb -= (pb @ ax) * ax
                tw.append(float(np.degrees(np.arccos(np.clip(pa @ pb / np.linalg.norm(pa) / np.linalg.norm(pb), -1, 1)))))
            out["twist"] = [float(np.mean(tw))]
    return out


UNIT = {"m_se_c": "deg", "m_oop": "deg", "m_n": "A", "tau4": "", "twist": "deg"}
DEFN = {"m_se_c": "angle metal-Se-C at the selenium donors (range over donors)",
        "m_oop": "largest angle of the metal out of the local plane of an sp2 ring N donor",
        "m_n": "metal-N distances (range over N donors)",
        "tau4": "tau4 of the four-coordinate centre (0 square plane, 1 tetrahedron)",
        "twist": "trigonal twist of the tris-chelate (60 deg octahedron, 0 deg trigonal prism)"}


def p5a_fmt(key, vals):
    if key == "m_oop":
        vals = [max(vals)]
    if key == "m_n":
        lo, hi = f"{min(vals):.2f}", f"{max(vals):.2f}"
        return (lo if lo == hi else f"{lo}–{hi}") + " Å"
    if key == "tau4":
        return f"{vals[0]:.2f}"
    if key == "m_oop":
        v = vals[0]
        t = f"{v:.1f}" if v < 10 else f"{v:.0f}"
        return (t[:-2] if t.endswith(".0") else t) + "°"
    lo, hi = min(vals), max(vals)
    a, b = f"{lo:.0f}", f"{hi:.0f}"
    return (a if a == b else f"{a}–{b}") + "°"


def p5a_table_text():
    rows = []
    for p in sorted(os.listdir(ADIR)):
        d = os.path.join(ADIR, p)
        if not os.path.isdir(d):
            continue
        ms = {s: p5a_frame_measures(*p5a_read_frame(os.path.join(d, s + ".xyz"))) for s in SIDES}
        for k in DEFN:
            if all(k in ms[s] for s in SIDES):
                rows.append([p, k] + [p5a_fmt(k, ms[s][k]) for s in SIDES] + [UNIT[k], DEFN[k]])
    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["pair", "measure", "constructor", "forcefield", "unit", "definition"])
    w.writerows(rows)
    return buf.getvalue()


def p5a_main():
    text = p5a_table_text()
    if "--check" in sys.argv:
        old = open(OUT).read() if os.path.exists(OUT) else ""
        if old != text:
            sys.exit(f"{os.path.relpath(OUT, REPO)} is out of date: run {os.path.relpath(__file__, REPO)}")
        print("fig5a pair measures up to date")
        return
    open(OUT, "w").write(text)
    sys.stdout.write(text)


if __name__ == "__main__":
    p5a_main()
