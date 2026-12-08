#!/usr/bin/env python3
"""faltung_mc_ringzensus.py -- WAS SIND DIESE METALLACYCLEN UEBERHAUPT?

Der erste Durchlauf von ``faltung_fp_rettung_metallacyclus.py`` fand in 24
Systemen 288 VIERRINGE und ganze 5 groessere.  Zwoelf Vierringe je System ist
keine Chemie, das ist ein Verdacht.  Dieses Skript zaehlt nach, BEVOR eine Zahl
weitergereicht wird:

  * wieviele "Donoren" die Abstandsperzeption ``FCC._bonds_metal_aware`` dem
    Metall gibt (der Bau kennt statt dessen eine EXAKTE Liste,
    ``lg["donor_local_idxs"]``, deren Laenge die Zahnigkeit ist),
  * welche Ringe daraus entstehen -- mit Elementkette, damit man sieht, ob
    M-O-C-O (echtes Carboxylat) oder M-C-C-C (zerschnittener eta-Ring) dasteht,
  * und zum Gegenhalten dieselbe Frage mit dem Instrument des AUGES:
    ``FCC._smallest_rings`` auf dem metallbewussten Graphen, genau wie
    ``find_conformer_coverage._ring_basins_of_frame`` es tut.

EIN INSTRUMENT OHNE ZWEITES SAGT NICHTS.  Beide Ringmengen werden nebeneinander
ausgegeben, nicht gegeneinander verrechnet.

DIESES SKRIPT MISST NUR.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from collections import Counter
from pathlib import Path

_HIER = Path(__file__).resolve().parent
sys.path.insert(0, str(_HIER))

import faltung_dedup_schwelle as FDS               # noqa: E402
from faltung_dedup_schwelle import FCC             # noqa: E402
from faltung_fp_rettung_metallacyclus import (               # noqa: E402
    metallacyclen, organischer_graph)


def _kette(atoms, ring) -> str:
    return "-".join(atoms[i][0] for i in ring)


def zensus_je_datei(pfad: Path, max_atome: int, ringmax: int):
    try:
        frames = list(FDS.parse_multiframe_xyz(pfad))
    except Exception:
        return None
    if not frames:
        return None
    atoms0 = frames[0][1]
    if len(atoms0) > max_atome:
        return {"status": "zu_gross"}
    nb = organischer_graph(atoms0, FCC._bonds(atoms0))
    nb_m = FCC._bonds_metal_aware(atoms0)
    metalle = [i for i, a in enumerate(atoms0) if a[0] in FCC.METALS]
    if not metalle:
        return {"status": "kein_metall"}

    donorzahl = {}
    for m in metalle:
        donorzahl[atoms0[m][0]] = len([j for j in nb_m.get(m, ())
                                       if atoms0[j][0] not in FCC.METALS])

    # (A) Bau-Spiegel: Donorpaare + kuerzester ligandinterner Weg
    a_ringe = metallacyclen(atoms0, nb, nb_m, ringmax)
    a_ketten = Counter(_kette(atoms0, r) for r, _m in a_ringe)

    # (B) Augen-Spiegel: SSSR-artig auf dem metallbewussten Graphen
    b_ringe = []
    for r in FCC._smallest_rings(nb_m, max_size=ringmax):
        if not any(atoms0[i][0] in FCC.METALS for i in r):
            continue
        o = FCC._order_ring(r, nb_m)
        if o is None:
            continue
        b_ringe.append(o)
    b_ketten = Counter(_kette(atoms0, r) for r in b_ringe)

    return {"status": "ok", "datei": pfad.name,
            "metalle": donorzahl,
            "A_n": len(a_ringe), "A_groessen": dict(Counter(len(r) for r, _ in a_ringe)),
            "A_ketten": dict(a_ketten),
            "B_n": len(b_ringe), "B_groessen": dict(Counter(len(r) for r in b_ringe)),
            "B_ketten": dict(b_ketten)}


def _job(t):
    p, ma, rm = t
    try:
        return zensus_je_datei(Path(p), ma, rm)
    except Exception as e:
        return {"status": "fehler", "error": repr(e)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archiv")
    ap.add_argument("--sample", type=int, default=25)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--max-atoms", type=int, default=400)
    ap.add_argument("--ringmax", type=int, default=12)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--zeige", type=int, default=8)
    args = ap.parse_args()

    arch = Path(args.archiv)
    dateien = sorted(arch.glob("*.xyz"))
    if args.sample and args.sample < len(dateien):
        dateien = random.Random(args.seed).sample(dateien, args.sample)
        dateien.sort()
    jobs = [(str(p), args.max_atoms, args.ringmax) for p in dateien]
    if args.procs > 1:
        from multiprocessing import Pool
        with Pool(args.procs) as pool:
            recs = pool.map(_job, jobs)
    else:
        recs = [_job(j) for j in jobs]
    ok = [r for r in recs if r and r.get("status") == "ok"]

    a_g, b_g = Counter(), Counter()
    a_k, b_k = Counter(), Counter()
    dz = Counter()
    for r in ok:
        a_g.update({int(k): v for k, v in r["A_groessen"].items()})
        b_g.update({int(k): v for k, v in r["B_groessen"].items()})
        a_k.update(r["A_ketten"])
        b_k.update(r["B_ketten"])
        for el, n in r["metalle"].items():
            dz[f"{el}:{n}"] += 1
    print(json.dumps({
        "systeme": len(ok),
        "donorzahl_je_metall_perzipiert": dict(dz.most_common()),
        "A_bau_spiegel": {"groessen": dict(sorted(a_g.items())),
                          "haeufigste_ketten": a_k.most_common(args.zeige)},
        "B_augen_spiegel": {"groessen": dict(sorted(b_g.items())),
                            "haeufigste_ketten": b_k.most_common(args.zeige)},
        "beispiele": [{"datei": r["datei"], "metalle": r["metalle"],
                       "A": r["A_groessen"], "B": r["B_groessen"]}
                      for r in ok[:args.zeige]],
    }, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
