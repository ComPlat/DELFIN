#!/usr/bin/env python3
"""faltung_fp_rettung.py -- WIEVIELE FALTUNGEN RETTET DER FINGERABDRUCK?

Am 26.08. wurde gemessen (``faltung_dedup_schwelle.py``, Rohdaten unter
``results/FALTUNG_DEDUP_2026_08_26/``), dass die RMSD-Entdopplung im Bau
Faltungsvarianten frisst: 4539 von 5754 Faltungskandidaten liegen unter 0,50 A
Gesamt-Schwer-RMSD, 2672 von 5754 unter 0,25 A.

Das verschaerfte Praedikat lautet

    rmsd < thr      ->      rmsd < thr  UND  gleicher Faltungs-Fingerabdruck

Dieses Skript beantwortet die eine Frage, die daraus folgt: WIEVIELE dieser
Kandidaten holt der Fingerabdruck zurueck?  Also -- von denen, die unter der
Schwelle liegen und darum HEUTE sterben, bei wievielen sagt ``_fold_same``
"verschieden gefaltet", so dass sie kuenftig ueberleben?

⚠ WARUM EIN EIGENES SKRIPT UND KEINE ERWEITERUNG VON `faltung_dedup_schwelle`.
  Dessen ``analysiere``/``_wrap`` messen RMSD-VERTEILUNGEN und haben genau so
  die Rohdaten in ``results/FALTUNG_DEDUP_2026_08_26/`` erzeugt.  Wuerde man sie
  umbauen, waere die Herkunft dieser Zahlen nicht mehr nachvollziehbar.  Hier
  wird darum die MESSFRAGE getauscht (Urteil statt Verteilung) und alles, was
  gleich bleibt, IMPORTIERT statt kopiert: ``setze_faltung`` (und damit
  ``_ring_pucker._set_pucker`` / ``_amp`` / ``_pucker_candidates``),
  ``_rmsd_aligned``, ``parse_multiframe_xyz`` und ``find_conformer_coverage``.

⚠ GEMESSEN WIRD MIT DEM INSTRUMENT DES BAUS.  ``_fold_fp`` und ``_fold_same``
  kommen aus ``delfin.manta.assemble_complex`` -- kein Nachbau.

⚠ NENNER UEBERALL MITGEFUEHRT.  Und die REICHWEITE steht ehrlich dabei: die
  Ringe kommen hier aus der Archivgeometrie (``find_conformer_coverage``, ohne
  Metallkanten), im Bau aus dem RDKit-Ligandmol.  Beide Mengen sind
  "organischer, flexibler Ring im Ligandblock" -- METALLACYCLEN sind in beiden
  NICHT enthalten, die Zahl unten gilt also fuer die organischen Ringe.

DIESES SKRIPT MISST NUR.  Es baut nichts und startet keinen Bau- oder Augenlauf.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from collections import Counter
from pathlib import Path

import numpy as np

_HIER = Path(__file__).resolve().parent
sys.path.insert(0, str(_HIER))

import faltung_dedup_schwelle as FDS               # noqa: E402
from faltung_dedup_schwelle import FCC             # noqa: E402
from delfin.manta._ring_pucker import _pucker_candidates                     # noqa: E402
from delfin.manta.assemble_complex import (                                  # noqa: E402
    _fold_fp, _fold_same, _FOLD_FP_QMIN)

SCHWELLEN = (0.50, 0.30, 0.25)


def fingerabdruck_je_datei(pfad: Path, max_atome: int, max_frames: int):
    """EIN Archivsystem: jede Faltung des Erzeugers setzen und den Bau-eigenen
    Fingerabdruck darueber urteilen lassen.  Gibt je Kandidat (RMSD, Urteil)."""
    try:
        frames = list(FDS.parse_multiframe_xyz(pfad))
    except Exception:
        return None
    if not frames:
        return None
    atoms0 = frames[0][1]
    nat = len(atoms0)
    if nat > max_atome:
        return {"status": "zu_gross"}

    nb = FCC._bonds(atoms0)
    nb_m = FCC._bonds_metal_aware(atoms0)
    ringe_all = FCC._smallest_rings(nb, max_size=FCC._RING_PROBE_MAX)
    ringe = [r for r in ringe_all if len(r) in FCC.RING_SIZES]
    if not ringe:
        return {"status": "kein_ring"}

    coords = []
    for _h, at in frames[:max_frames]:
        if len(at) != nat:
            return {"status": "frames_inkonsistent"}
        coords.append(np.array([(a[1], a[2], a[3]) for a in at], float))
    if not coords:
        return {"status": "kein_frame"}

    flex = []
    for r in ringe:
        o = FCC._order_ring(r, nb)
        if o is None or len(o) not in FCC.RING_SIZES:
            continue
        ok, _why = FCC._ring_is_flexible(o, atoms0, coords, nb)
        if ok:
            flex.append(o)
    if not flex:
        return {"status": "kein_flexibler_ring"}

    heavy = [i for i, a in enumerate(atoms0) if a[0] != "H"]
    metalle = {i for i, a in enumerate(atoms0) if a[0] in FCC.METALS}
    # frozen = Metall + seine ersten Nachbarn (Donoren) -- genau das, was
    # `_append_ffree_ring_puckers` als ``frozen = {0} | donors`` uebergibt.
    frozen = set(metalle)
    for m in metalle:
        frozen |= set(nb_m.get(m, ()))

    c0 = coords[0]
    eintraege = []
    for o in flex:
        n = len(o)
        fa = _fold_fp(c0, [tuple(o)])
        if fa is None:
            continue
        pole = {}
        for kand in _pucker_candidates(n):
            try:
                _P_ring, P_prop, _weg, _bew = FDS.setze_faltung(c0, o, kand, nb, frozen)
            except Exception:
                continue
            fb = _fold_fp(P_prop, [tuple(o)])
            if fb is None:
                continue
            eintraege.append({
                "n": n,
                "rmsd": round(FDS._rmsd_aligned(c0[heavy], P_prop[heavy]), 4),
                "gleich": bool(_fold_same(fa, fb)),
                "Q_vorher": round(fa[0][1], 4),
                "Q_nachher": round(fb[0][1], 4),
            })
            if float(kand[0]) == 1.0 and kand[1] in (0.0, 180.0):
                pole[kand[1]] = (P_prop, fb)
        # Sessel gegen GEGENsessel: der klassische Ringumschlag als eigene Zahl.
        if 0.0 in pole and 180.0 in pole:
            (Pa, fpa), (Pb, fpb) = pole[0.0], pole[180.0]
            eintraege.append({
                "n": n, "sessel_flip": True,
                "rmsd": round(FDS._rmsd_aligned(Pa[heavy], Pb[heavy]), 4),
                "gleich": bool(_fold_same(fpa, fpb)),
                "Q_vorher": round(fpa[0][1], 4), "Q_nachher": round(fpb[0][1], 4),
            })
    if not eintraege:
        return {"status": "keine_kandidaten"}
    return {"status": "ok", "n_flex": len(flex), "eintraege": eintraege}


def _job(t):
    p, ma, mf = t
    try:
        return fingerabdruck_je_datei(Path(p), ma, mf)
    except Exception as e:
        return {"status": "fehler", "error": repr(e)}


def _tafel(werte, was: str, nenner_von: str) -> dict:
    """werte: Liste von (rmsd, gleich).  ``gleich=False`` = der Fingerabdruck
    nennt sie VERSCHIEDEN gefaltet, sie ueberleben also kuenftig."""
    n = len(werte)
    out = {"was": was, "nenner": n, "nenner_von": nenner_von}
    if not n:
        return out
    for s in SCHWELLEN:
        unter = [g for r, g in werte if r < s]
        k = len(unter)
        gerettet = sum(1 for g in unter if not g)
        out[f"unter_{s:.2f}"] = k
        out[f"unter_{s:.2f}_pct_von_allen"] = round(100.0 * k / n, 2)
        out[f"unter_{s:.2f}_gerettet"] = gerettet
        out[f"unter_{s:.2f}_gerettet_pct_der_gefressenen"] = (
            round(100.0 * gerettet / k, 2) if k else None)
        out[f"unter_{s:.2f}_gerettet_pct_von_allen"] = round(100.0 * gerettet / n, 2)
    return out


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archiv")
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--max-atoms", type=int, default=400)
    ap.add_argument("--max-frames", type=int, default=40)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--output", default="")
    args = ap.parse_args()

    arch = Path(args.archiv)
    dateien = sorted(arch.glob("*.xyz"))
    gesamt = len(dateien)
    if args.sample and args.sample < gesamt:
        # gleiche Ziehung wie faltung_dedup_schwelle -> gleiche Nenner, vergleichbar
        dateien = random.Random(args.seed).sample(dateien, args.sample)
        dateien.sort()
    jobs = [(str(p), args.max_atoms, args.max_frames) for p in dateien]
    if args.procs > 1:
        from multiprocessing import Pool
        with Pool(args.procs) as pool:
            recs = pool.map(_job, jobs)
    else:
        recs = [_job(j) for j in jobs]
    recs = [r for r in recs if r]
    status = Counter(r.get("status") for r in recs)
    ok = [r for r in recs if r.get("status") == "ok"]

    alle, flip, nach_n = [], [], {}
    for r in ok:
        for e in r["eintraege"]:
            paar = (e["rmsd"], e["gleich"])
            if e.get("sessel_flip"):
                flip.append(paar)
            else:
                alle.append(paar)
                nach_n.setdefault(e["n"], []).append(paar)

    zus = {
        "archiv": str(arch),
        "dateien_im_archiv": gesamt,
        "dateien_gezogen": len(dateien),
        "status": dict(status),
        "systeme_ok": len(ok),
        "ringe_flexibel": sum(r["n_flex"] for r in ok),
        "Q_boden_des_praedikats": _FOLD_FP_QMIN,
        "alle_faltungskandidaten": _tafel(
            alle, "Faltungskandidat gegen Ausgangsframe", "Faltungskandidaten"),
        "nach_ringgroesse": {
            str(k): _tafel(v, f"Ringgroesse {k}", "Faltungskandidaten")
            for k, v in sorted(nach_n.items())},
        "sessel_gegen_gegensessel": _tafel(
            flip, "Sessel gegen Gegensessel", "gerade Ringe"),
    }
    print(json.dumps(zus, indent=2, ensure_ascii=False))
    if args.output:
        Path(args.output).write_text(json.dumps(zus, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
