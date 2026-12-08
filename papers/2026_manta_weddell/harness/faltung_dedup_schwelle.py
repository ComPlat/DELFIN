#!/usr/bin/env python3
"""faltung_dedup_schwelle.py -- FRISST DIE RMSD-ENTDOPPLUNG DIE RINGFALTUNGEN?

DER VERDACHT (26.08.2026).  Die Entdopplung im Bau rechnet Gesamt-RMSD ueber die
schweren Atome.  Eine Ringfaltung bewegt aber nur die RINGATOME.  Bei 60 schweren
Atomen und einem kippenden Sechsring mit je 0,6 A Weg waere die Gesamt-RMSD
sqrt(6/60 * 0,36) = 0,19 A -- unter JEDER der drei Schwellen (0,50 / 0,30 / 0,25).
Dann waere jeder Faltungs-A/B ein Nulltest gewesen.

DIESES SKRIPT MISST NUR.  Es baut nichts, es aendert nichts, es startet keinen Lauf.

⚠ GEMESSEN WIRD MIT DEM INSTRUMENT DES BAUS.  ``_kabsch_rot``/``_rmsd_aligned``
werden aus ``delfin.manta.assemble_complex`` IMPORTIERT, ``_ring_plane`` aus
``delfin.manta._pi_coplanar_m`` -- kein Nachbau, sonst misst man das eigene Skript
statt den Bau.  Nur ``_anhang_ueber`` ist neu: das vorhandene
``assemble_complex._subtree`` laeuft ueber einen RDKit-Mol, hier gibt es nur eine
XYZ-Adjazenz aus dem Archiv.

ZWEI MESSUNGEN, GEGENEINANDER GEHALTEN (die Maschine heilt sich nicht selbst):

  A) WAS UEBERLEBT HAT.  Paarweise Schwer-Atom-RMSD zwischen den Frames EINES
     Systems im fertigen Archiv, aufgeteilt danach, in wie vielen Ringen sich die
     Faltungs-BASIN unterscheidet.  ⚠ ZENSIERT: was die Entdopplung gefressen hat,
     steht per Konstruktion nicht im Archiv.  Diese Messung kann den Verdacht
     also NICHT bestaetigen -- sie kann ihn nur WIDERLEGEN (stehen faltungs-
     verschiedene Paare UNTER der Schwelle im Archiv, hat dort keine Entdopplung
     zugegriffen).

  B) DER GEGENFAKTISCHE FALL, unzensiert.  An ECHTEN Frames wird die Faltung
     GESETZT -- mit ``_ring_pucker._set_pucker`` und ``_ring_pucker._amp(n)``,
     also dem ERZEUGER DES BAUS selbst, ueber dessen eigene Kandidatenliste
     ``_pucker_candidates(n)`` (Aequator-Pseudorotation + beide Polkappen =
     Sessel und Gegensessel).  Dann wird gemessen, welche RMSD eine Entdopplung
     zwischen Original und Faltungsgeschwister SEHEN wuerde.  Vier Varianten,
     weil der Verdacht drei Gegengruende hat, die einzeln fallen muessen:
       komplex_nur_ring   -- nur Ringatome bewegt (der Erzeuger VOR dem Relax)
       komplex_mit_subst  -- Substituenten-Teilbaeume reiten starr am lokalen
                             Ringframe mit  (Gegengrund c: "der Ligand schwingt mit")
       ligandblock_*      -- RMSD nur ueber den LIGANDBLOCK, alle Atome inkl. H,
                             nur schwerpunktzentriert OHNE Drehung -- exakt die
                             Rechnung in assemble_complex.py:3084 / :3115 / :5228
                             (Gegengrund a: "vergleicht nur Ligandkonformere")

NENNER UEBERALL MITGEFUEHRT.  Kein Prozentsatz ohne Nenner.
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
import json
import math
import random
import sys
from collections import Counter
from pathlib import Path

import numpy as np

_DET = Path(_paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, str(_DET))

import find_conformer_coverage as FCC              # noqa: E402
from find_triangle_h import parse_multiframe_xyz   # noqa: E402

# DAS INSTRUMENT DES BAUS, importiert statt nachgebaut.
from delfin.manta.assemble_complex import _kabsch_rot, _rmsd_aligned  # noqa: E402
from delfin.manta._ring_pucker import (                               # noqa: E402
    _amp, _pucker_candidates, _set_pucker)

SCHWELLEN = (0.50, 0.30, 0.25)


def rmsd_centroid(A: np.ndarray, B: np.ndarray) -> float:
    """NUR schwerpunktzentriert, KEINE Drehung -- die Intraligand-Entdopplung in
    assemble_complex.py:3084 / :3115 / :5228 rechnet buchstaeblich so
    (``c0 = Q - Q.mean(axis=0)`` ... ``sqrt(((c0-c1)**2).sum(axis=1).mean())``)."""
    if A.shape != B.shape:
        return float("inf")
    D = (A - A.mean(0)) - (B - B.mean(0))
    return float(np.sqrt((D * D).sum(axis=1).mean()))


def _anhang_ueber(nb: dict, ring_set: set, anker: int) -> list:
    """Alle Atome, die ueber ``anker`` am Ring haengen (Ringatome ausgenommen).

    NEU, weil ``assemble_complex._subtree`` einen RDKit-Mol braucht; hier gibt es
    nur die aus der Geometrie perzipierte XYZ-Adjazenz des Archivs."""
    out: list = []
    stack = [j for j in nb.get(anker, ()) if j not in ring_set]
    seen = set(stack) | ring_set
    while stack:
        a = stack.pop()
        out.append(a)
        for b in nb.get(a, ()):
            if b not in seen:
                seen.add(b)
                stack.append(b)
    return out


class _Konf:
    """Minimal-Konformer-Attrappe: ``_set_pucker`` liest ausschliesslich
    ``GetPositions`` und schreibt ``SetAtomPosition`` -- eine RDKit-Mol mit
    Bindungen ist dafuer nicht noetig, und ihr Nachbau aus einer XYZ waere die
    fehlerhafteste Stelle der ganzen Messung."""

    __slots__ = ("P",)

    def __init__(self, P):
        self.P = np.asarray(P, float).copy()

    def GetPositions(self):
        return self.P

    def SetAtomPosition(self, idx, xyz):
        self.P[int(idx)] = xyz


def setze_faltung(coords: np.ndarray, ring: list, kand, nb: dict, frozen: set):
    """Setzt EINE Faltung mit dem Erzeuger des Baus und laesst die Substituenten
    mitreiten.

    ``kand`` = ``(q_scale, theta, phi)`` aus ``_pucker_candidates``.  Liefert
    (P_nur_ring, P_mit_substituenten, Wegstrecken der Ringatome)."""
    n = len(ring)
    konf = _Konf(coords)
    _set_pucker(konf, ring, _amp(n) * float(kand[0]), kand[1], kand[2], frozen=frozen)
    P_ring = konf.P
    weg = np.linalg.norm(P_ring[ring] - coords[ring], axis=1)

    P_prop = P_ring.copy()
    ring_set = set(ring)
    bewegt = list(ring)
    for k, idx in enumerate(ring):
        sub = _anhang_ueber(nb, ring_set, idx)
        if not sub:
            continue
        tri = [ring[(k - 1) % n], idx, ring[(k + 1) % n]]
        A = coords[tri]
        B = P_ring[tri]
        R = _kabsch_rot(A - A.mean(0), B - B.mean(0))
        P_prop[sub] = (coords[sub] - A.mean(0)) @ R.T + B.mean(0)
        bewegt.extend(sub)
    return P_ring, P_prop, weg, bewegt


def _ligandblock(nb: dict, metalle: set, seed: int) -> list:
    """Zusammenhangskomponente des Rings NACH Entfernen der Metallatome -- der
    Block, den der Bauer als EINEN Liganden setzt und intraligand entdoppelt."""
    seen = {seed}
    stack = [seed]
    while stack:
        a = stack.pop()
        for b in nb.get(a, ()):
            if b in metalle or b in seen:
                continue
            seen.add(b)
            stack.append(b)
    return sorted(seen)


def analysiere(pfad: Path, max_atome: int, max_frames: int):
    try:
        frames = list(parse_multiframe_xyz(pfad))
    except Exception:
        return None
    if not frames:
        return None
    atoms0 = frames[0][1]
    nat = len(atoms0)
    if nat > max_atome:
        return {"file": pfad.name, "status": "zu_gross", "n_atoms": nat}

    nb = FCC._bonds(atoms0)                        # ohne Metall-Kanten
    nb_m = FCC._bonds_metal_aware(atoms0)          # mit Metall-Kanten
    ringe_all = FCC._smallest_rings(nb, max_size=FCC._RING_PROBE_MAX)
    ringe = [r for r in ringe_all if len(r) in FCC.RING_SIZES]
    if not ringe:
        return {"file": pfad.name, "status": "kein_ring", "n_atoms": nat}

    coords, labels = [], []
    for _h, at in frames:
        if len(at) != nat:
            return {"file": pfad.name, "status": "frames_inkonsistent"}
        coords.append(np.array([(a[1], a[2], a[3]) for a in at], float))
        # Kommentarzeile: "<REFCODE> frameN <label>"
        labels.append(" ".join(str(_h).split()[2:]))
    coords = coords[:max_frames]
    labels = labels[:max_frames]
    n_frames = len(coords)

    flex = []
    for r in ringe:
        o = FCC._order_ring(r, nb)
        if o is None or len(o) not in FCC.RING_SIZES:
            continue
        ok, _why = FCC._ring_is_flexible(o, atoms0, coords, nb)
        if ok:
            flex.append(o)
    if not flex:
        return {"file": pfad.name, "status": "kein_flexibler_ring",
                "n_atoms": nat, "n_rings": len(ringe)}

    heavy = [i for i, a in enumerate(atoms0) if a[0] != "H"]
    metalle = {i for i, a in enumerate(atoms0) if a[0] in FCC.METALS}
    rec = {"file": pfad.name, "status": "ok", "n_atoms": nat, "n_heavy": len(heavy),
           "n_frames": n_frames, "n_flex_rings": len(flex),
           "ring_sizes": [len(r) for r in flex]}

    # ---------- A) was ueberlebt hat -----------------------------------------
    basins = [[FCC.pucker_basin(FCC.cremer_pople(c[o])) for o in flex]
              for c in coords]
    # ⚠ WOHER DAS PAAR KOMMT, ENTSCHEIDET, WELCHES TOR ES GESEHEN HAT.
    #   "-confN" (converter_backend:2091/:2773) sind die SIGMA_ENSEMBLE-Frames --
    #   die sind durch assemble_complex :5336/:3253 gelaufen (Gesamtkomplex, 0,5 A).
    #   "-pucker r..." (_append_ffree_ring_puckers) hat KEINE Entdopplung gesehen.
    import re as _re
    _basis = [_re.sub(r"-(conf\d+|pucker .*|torsion .*)$", "", l) for l in labels]
    _art = ["pucker" if "pucker r" in l else ("conf" if _re.search(r"-conf\d+$", l)
                                              else "prim") for l in labels]
    paare = []
    for i in range(n_frames):
        for j in range(i + 1, n_frames):
            nd = sum(1 for a, b in zip(basins[i], basins[j]) if a != b)
            if "pucker" in (_art[i], _art[j]):
                kind = "pucker_beteiligt"
            elif _art[i] == _art[j] == "conf" and _basis[i] == _basis[j]:
                kind = "ens_conf_gleiche_basis"
            elif _basis[i] == _basis[j]:
                kind = "gleiche_basis_sonst"
            else:
                kind = "andere_basis"
            paare.append((nd, round(_rmsd_aligned(coords[i][heavy],
                                                  coords[j][heavy]), 4), kind))
    rec["paare"] = paare
    rec["label_arten"] = dict(Counter(_art))

    # ---------- B) gegenfaktisch: die Faltung setzen --------------------------
    # frozen = Metall + seine ersten Nachbarn (Donoren) -- exakt das, was
    # _append_ffree_ring_puckers als ``frozen = {0} | donors`` uebergibt.
    frozen = set(metalle)
    for m in metalle:
        frozen |= set(nb_m.get(m, ()))
    kipp = []
    c0 = coords[0]
    for ri, o in enumerate(flex):
        n = len(o)
        blk = _ligandblock(nb_m, metalle, o[0])
        pro_kand = []
        P_pole = {}
        for kand in _pucker_candidates(n):
            try:
                P_ring, P_prop, weg, bewegt = setze_faltung(c0, o, kand, nb, frozen)
            except Exception:
                continue
            e = {
                "kand": [kand[0], kand[1], kand[2]],
                "d_ring_mean": round(float(weg.mean()), 4),
                "d_ring_max": round(float(weg.max()), 4),
                "n_bewegt_heavy": len({b for b in set(bewegt) if atoms0[b][0] != "H"}),
                "rmsd_ring": round(_rmsd_aligned(c0[heavy], P_ring[heavy]), 4),
                "rmsd_prop": round(_rmsd_aligned(c0[heavy], P_prop[heavy]), 4),
                "rmsd_ligand_prop": round(rmsd_centroid(c0[blk], P_prop[blk]), 4),
                "rmsd_ligand_ring": round(rmsd_centroid(c0[blk], P_ring[blk]), 4),
            }
            pro_kand.append(e)
            if kand[1] in (0.0, 180.0) and float(kand[0]) == 1.0:
                P_pole[kand[1]] = (P_ring, P_prop)
        if not pro_kand:
            continue
        eintrag = {"ring_idx": ri, "n_ring": n, "n_lig_atoms": len(blk),
                   "n_kand": len(pro_kand), "kandidaten": pro_kand}
        # Sessel gegen Gegensessel -- der klassische Ringumschlag, als EIGENE Zahl
        if 0.0 in P_pole and 180.0 in P_pole:
            a_r, a_p = P_pole[0.0]
            b_r, b_p = P_pole[180.0]
            eintrag["sessel_flip_ring"] = round(_rmsd_aligned(a_r[heavy], b_r[heavy]), 4)
            eintrag["sessel_flip_prop"] = round(_rmsd_aligned(a_p[heavy], b_p[heavy]), 4)
            eintrag["sessel_flip_ligand"] = round(rmsd_centroid(a_p[blk], b_p[blk]), 4)
        kipp.append(eintrag)
    rec["kipp"] = kipp
    return rec


def _hist(werte, name: str, nenner_label: str) -> dict:
    n = len(werte)
    out = {"was": name, "nenner": n, "nenner_von": nenner_label}
    if not n:
        return out
    a = np.array(werte, float)
    for s in SCHWELLEN:
        k = int((a < s).sum())
        out[f"unter_{s:.2f}"] = k
        out[f"unter_{s:.2f}_pct"] = round(100.0 * k / n, 2)
    out.update(median=round(float(np.median(a)), 4),
               p10=round(float(np.percentile(a, 10)), 4),
               p90=round(float(np.percentile(a, 90)), 4),
               min=round(float(a.min()), 4), max=round(float(a.max()), 4))
    return out


def _wrap(t):
    p, ma, mf = t
    try:
        return analysiere(Path(p), ma, mf)
    except Exception as e:
        return {"file": Path(p).name, "status": "fehler", "error": repr(e)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archiv")
    ap.add_argument("--sample", type=int, default=300)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--max-atoms", type=int, default=400)
    ap.add_argument("--max-frames", type=int, default=40)
    ap.add_argument("--procs", type=int, default=1)
    ap.add_argument("--output", default="")
    args = ap.parse_args()

    arch = Path(args.archiv)
    dateien = sorted(arch.glob("*.xyz"))
    gesamt = len(dateien)
    if args.sample and args.sample < gesamt:
        dateien = random.Random(args.seed).sample(dateien, args.sample)
        dateien.sort()

    jobs = [(str(p), args.max_atoms, args.max_frames) for p in dateien]
    if args.procs > 1:
        from multiprocessing import Pool
        with Pool(args.procs) as pool:
            recs = pool.map(_wrap, jobs)
    else:
        recs = [_wrap(j) for j in jobs]
    recs = [r for r in recs if r]

    status = Counter(r.get("status") for r in recs)
    ok = [r for r in recs if r.get("status") == "ok"]

    a_gleich, a_1ring, a_mehr = [], [], []
    nach_art = {}
    label_arten = Counter()
    for r in ok:
        label_arten.update(r.get("label_arten", {}))
        for nd, val, kind in r["paare"]:
            if not math.isfinite(val):
                continue
            (a_gleich if nd == 0 else (a_1ring if nd == 1 else a_mehr)).append(val)
            if nd >= 1:
                nach_art.setdefault(kind, []).append(val)

    b_ring, b_prop, b_lig, b_lig_ring, d_mean, d_max, anteil = [], [], [], [], [], [], []
    best_ring, best_prop, best_lig = [], [], []
    flip_ring, flip_prop, flip_lig = [], [], []
    n_ringe = 0
    for r in ok:
        for k in r["kipp"]:
            n_ringe += 1
            anteil.append(k["n_ring"] / max(1, r["n_heavy"]))
            kk = k["kandidaten"]
            for e in kk:
                b_ring.append(e["rmsd_ring"]); b_prop.append(e["rmsd_prop"])
                b_lig.append(e["rmsd_ligand_prop"]); b_lig_ring.append(e["rmsd_ligand_ring"])
                d_mean.append(e["d_ring_mean"]); d_max.append(e["d_ring_max"])
            best_ring.append(max(e["rmsd_ring"] for e in kk))
            best_prop.append(max(e["rmsd_prop"] for e in kk))
            best_lig.append(max(e["rmsd_ligand_prop"] for e in kk))
            if "sessel_flip_prop" in k:
                flip_ring.append(k["sessel_flip_ring"])
                flip_prop.append(k["sessel_flip_prop"])
                flip_lig.append(k["sessel_flip_ligand"])

    zus = {
        "archiv": str(arch),
        "dateien_im_archiv": gesamt,
        "dateien_gezogen": len(dateien),
        "status": dict(status),
        "systeme_ok": len(ok),
        "ringe_gefaltet": n_ringe,
        "faltungskandidaten_gesamt": len(b_ring),
        "A_archivpaare": {
            "gleiche_faltung": _hist(a_gleich, "Schwer-RMSD, Faltung GLEICH", "Framepaare"),
            "genau_1_ring_anders": _hist(a_1ring, "Schwer-RMSD, GENAU 1 Ring anders", "Framepaare"),
            "mehrere_ringe_anders": _hist(a_mehr, "Schwer-RMSD, >=2 Ringe anders", "Framepaare"),
            "faltungsverschieden_nach_herkunft": {
                k: _hist(v, "Schwer-RMSD, >=1 Ring anders, Herkunft " + k, "Framepaare")
                for k, v in sorted(nach_art.items())},
            "frames_nach_label_art": dict(label_arten),
        },
        "B_alle_kandidaten": {
            "komplex_nur_ring": _hist(b_ring, "Gesamt-Schwer-RMSD, nur Ringatome bewegt",
                                      "Faltungskandidaten"),
            "komplex_mit_substituenten": _hist(b_prop, "Gesamt-Schwer-RMSD, Teilbaeume reiten mit",
                                               "Faltungskandidaten"),
            "ligandblock_mit_substituenten": _hist(
                b_lig, "Ligandblock, alle Atome, nur zentriert (Bau :3084/:5228)",
                "Faltungskandidaten"),
            "ligandblock_nur_ring": _hist(
                b_lig_ring, "Ligandblock, alle Atome, nur Ringatome bewegt",
                "Faltungskandidaten"),
        },
        "B_bester_kandidat_je_ring": {
            "komplex_nur_ring": _hist(best_ring, "MAX ueber alle Faltungen des Rings, nur Ring",
                                      "gefaltete Ringe"),
            "komplex_mit_substituenten": _hist(best_prop, "MAX ueber alle Faltungen, mit Substituenten",
                                               "gefaltete Ringe"),
            "ligandblock_mit_substituenten": _hist(best_lig, "MAX ueber alle Faltungen, Ligandblock",
                                                   "gefaltete Ringe"),
        },
        "B_sessel_gegen_gegensessel": {
            "komplex_nur_ring": _hist(flip_ring, "Sessel vs Gegensessel, nur Ring", "gerade Ringe"),
            "komplex_mit_substituenten": _hist(flip_prop, "Sessel vs Gegensessel, mit Substituenten",
                                               "gerade Ringe"),
            "ligandblock_mit_substituenten": _hist(flip_lig, "Sessel vs Gegensessel, Ligandblock",
                                                   "gerade Ringe"),
        },
        "ringweg": {
            "nenner": len(d_mean),
            "d_ring_mean_median": round(float(np.median(d_mean)), 4) if d_mean else None,
            "d_ring_max_median": round(float(np.median(d_max)), 4) if d_max else None,
            "ringanteil_an_schweratomen_median": round(float(np.median(anteil)), 4) if anteil else None,
        },
    }
    print(json.dumps(zus, indent=2, ensure_ascii=False))
    if args.output:
        Path(args.output).write_text(json.dumps(
            {"zusammenfassung": zus, "records": recs}, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
