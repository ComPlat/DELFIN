#!/usr/bin/env python3
"""faltung_fp_rettung_metallacyclus.py -- DIE LUECKE DES FALTUNGS-FINGERABDRUCKS.

Der Fingerabdruck (``DELFIN_FFFREE_DEDUP_FOLD_FP``, 26.08.) rettet gemessene
4257 von 5754 Faltungskandidaten (73,98 %) bei Schwelle 0,50 -- aber sein
Erbauer hat die Luecke selbst benannt: **die Ringe kommen ausschliesslich aus dem
ORGANISCHEN Ligandblock.**  Das ist keine Nachlaessigkeit, es ist im Messwerkzeug
festverdrahtet: ``find_conformer_coverage._ring_is_flexible`` gibt fuer jeden Ring
mit einem Metallatom ``(False, "metal_ring")`` zurueck.  Die 459 flexiblen Ringe
des Vorgaengermasses enthalten also per Konstruktion KEINEN Metallacyclus.

DIESES SKRIPT SCHLIESST GENAU DIESEN NENNER.  Gleiches Archiv, gleicher Seed,
gleiche Ziehung, gleiches Urteil (``assemble_complex._fold_fp`` / ``_fold_same``),
gleiche Faltsetzung (``faltung_dedup_schwelle.setze_faltung`` ->
``_ring_pucker._set_pucker`` / ``_amp`` / ``_pucker_candidates``), gleiche
Auswertungstafel (``faltung_fp_rettung._tafel``, IMPORTIERT statt kopiert) -- nur
die RINGMENGE ist eine andere.

⚠ WIE DIE METALLACYCLEN GEFUNDEN WERDEN, UND WARUM NICHT PER ABSTANDSGRAPH.
  Naheliegend waere ``FCC._bonds_metal_aware`` + ``_smallest_rings``.  Das ist hier
  FALSCH, und zwar messbar: bei einem eta-Liganden bindet das Metall an JEDES
  Ringatom, der kuerzeste Zyklus durch die Bindung C1-C2 ist dann das DREIECK
  C1-M-C2 -- der Cp-Fuenfring verschwindet aus der Ringliste und an seiner Stelle
  stehen fuenf Dreiecke, die kein Faltungsfreiheitsgrad sind.  Ein Abstandsgraph
  misst dann etwas anderes als das, was der Bau spaeter sieht.

  Gesucht wird darum GENAU SO, WIE DIE BAU-ERWEITERUNG ES TUT:
      Donoren  = Nachbarn des Metalls im metallbewussten Graphen
      Weg      = kuerzester Weg zwischen zwei Donoren im ORGANISCHEN Graphen
                 (ohne Metallkanten -- der Weg darf nicht ueber das Metall
                 abkuerzen, sonst ist es kein Chelatring)
      Ring     = [M] + Weg,   verworfen wenn der Weg einen DRITTEN Donor
                 desselben Metalls enthaelt (dann ist es kein MINIMALER Ring,
                 sondern die Verkettung zweier Chelatringe)
  Das ist zyklische Ordnung per Konstruktion (M-d1, Wegbindungen, d2-M), also
  genau das, was ``_cp_theta_phi`` verlangt.

⚠ ``_ring_is_flexible`` WIRD BEWUSST NICHT ANGEWENDET.  Seine beiden Kriterien
  (kein Metall im Ring; nicht planar-starr) sind die organischen Kriterien, an
  denen der Metallacyclus laut ``_ring_pucker._is_puckerable`` (Block bei
  DELFIN_FFFREE_PUCKER_MC) aus dem FALSCHEN Grund faellt.

DREI FRAGEN, DIE DIESES SKRIPT BEANTWORTET:
  (1) RETTUNG.  Wieviele Metallacyclus-Faltungen liegen unter der Schwelle
      (= werden heute gefressen), und bei wievielen sagt ``_fold_same``
      "verschieden"?  Nenner ueberall mitgefuehrt.
  (2) HAELT DIE CP-RECHNUNG DAS METALL AUS?  Ruecklesetest: die Faltung wird
      GESETZT und danach mit ``_cp_theta_phi`` wieder ABGELESEN.  Stimmt die
      abgelesene Amplitude nicht mit der gesetzten ueberein, ist die
      Metall-Bindungslaenge ein Problem und die Zahl aus (1) waere wertlos.
  (3) TAUGT DIE TOLERANZ 180/max(8,2n)?  Sie ist die HALBE Abtastweite des
      Aequators, den ``_pucker_candidates`` selbst zieht.  Gemessen wird der
      CP-Abstand zwischen den RUECKGELESENEN Zustaenden BENACHBARTER
      Generatorkandidaten: liegt er ueber der Toleranz, trennt sie das eigene
      Gitter des Erzeugers auch am Metallacyclus; liegt er darunter, ist sie zu
      grob und der Fingerabdruck wuerde zwei echte Kandidaten verschmelzen.

DIESES SKRIPT MISST NUR.  Es baut nichts und startet keinen Bau- oder Augenlauf.
"""
from __future__ import annotations

import argparse
import json
import random
import sys
from collections import Counter, deque
from pathlib import Path

import numpy as np

_HIER = Path(__file__).resolve().parent
sys.path.insert(0, str(_HIER))

import faltung_dedup_schwelle as FDS               # noqa: E402
from faltung_dedup_schwelle import FCC             # noqa: E402
# DIE AUSWERTUNGSTAFEL DES VORGAENGERS, IMPORTIERT -- damit die Zahlen unten
# buchstaeblich dieselbe Rechnung sind wie die 73,98 %, gegen die sie stehen.
from faltung_fp_rettung import _tafel, SCHWELLEN   # noqa: E402
from delfin.manta._ring_pucker import (            # noqa: E402
    _pucker_candidates, _cp_theta_phi, _cp_abstand, _amp)
from delfin.manta.assemble_complex import (        # noqa: E402
    _fold_fp, _fold_same, _FOLD_FP_QMIN, _FOLD_FP_RINGMAX)

assert SCHWELLEN == (0.50, 0.30, 0.25)


def _kuerzester_weg(nb: dict, a: int, b: int, deckel: int) -> list:
    """Kuerzester Weg a->b im ORGANISCHEN Graphen (Metallkanten fehlen dort
    ohnehin).  Nachbarn aufsteigend -> deterministisch bei Gleichstand.
    ``deckel`` begrenzt die Weglaenge in ATOMEN."""
    if a == b:
        return [a]
    vor = {a: None}
    dq = deque([(a, 1)])
    while dq:
        cur, tiefe = dq.popleft()
        if tiefe >= deckel:
            continue
        for w in sorted(nb.get(cur, ())):
            if w in vor:
                continue
            vor[w] = cur
            if w == b:
                weg = [b]
                while vor[weg[-1]] is not None:
                    weg.append(vor[weg[-1]])
                weg.reverse()
                return weg
            dq.append((w, tiefe + 1))
    return []


def organischer_graph(atoms, nb: dict) -> dict:
    """``nb`` OHNE die Metallatome.

    ⚠ NOETIG, WEIL ``FCC._bonds`` TROTZ SEINES NAMENS METALLKANTEN TRAEGT.  Es
      laeuft ueber ALLE Schweratome und nimmt fuer jedes unbekannte Element
      ``COV_DEFAULT = 1,10`` -- fuer ein Metall also einen Radius, der zusammen
      mit ``BOND_TOL`` jede M-N-Bindung ab 2,26 A perzipiert.  (Der Kommentar
      "ohne Metall-Kanten" in ``faltung_dedup_schwelle`` ist an dieser Stelle zu
      grosszuegig gelesen.)
      GEMESSEN, was das anrichtet (25 Systeme, `faltung_mc_ringzensus.py`): die
      haeufigsten "Chelatringe" hiessen dann ``Co-N-Co-N`` (31x),
      ``Re-Br-Re-Br`` (18x), ``Ru-N-Ru-N`` (15x) -- der kuerzeste Weg zwischen
      zwei Donoren lief ueber ein ZWEITES METALL.  288 von 293 Ringen waren
      solche Vierringe.  Das ist kein Chelatring, das ist eine Metall-Metall-
      Verbrueckung, und im Bau gibt es sie nicht: dort ist der Ligandmol ein
      RDKit-Graph ganz ohne Metall.
    """
    metalle = {i for i, a in enumerate(atoms) if a[0] in FCC.METALS}
    return {i: {j for j in s if j not in metalle}
            for i, s in nb.items() if i not in metalle}


def ganz_aromatischer_weg(atoms, nb_org: dict, ring, planare_ringatome: set) -> bool:
    """Naeherung fuer die Regel, die der BAU auf den Chelatring anwendet.

    ``_fold_mc_rings`` verwirft einen Chelatring, dessen Wegatome ALLE aromatisch
    sind (Metallabenzol / Bipyridin) -- dieselbe Regel, die
    ``_ring_pucker._is_puckerable`` unter DELFIN_FFFREE_PUCKER_MC anwendet.  Der
    Erzeuger faltet solche Ringe nie, also gibt es dort auch nichts zu retten.

    ⚠ EINE XYZ HAT KEINE AROMATIZITAET.  Genaehert wird darum ueber die Geometrie:
      ein Wegatom gilt als aromatisch, wenn es in einem PLANAREN organischen
      Fuenf- oder Sechsring liegt.  Der Test trifft die Faelle, um die es geht --
      Bipyridin (alle vier Wegatome in planaren Pyridinringen) faellt,
      Salicylaldiminat (N und O liegen in KEINEM organischen Ring) bleibt.
      Er ist eine NAEHERUNG und wird darum als EIGENE Spalte gefuehrt, nicht in
      die Hauptzahl gerechnet."""
    weg = ring[1:]                                 # ohne das Metall
    return bool(weg) and all(i in planare_ringatome for i in weg)


def planare_ringatome_von(atoms, nb_org: dict, coords, ringmax: int) -> set:
    """Atome, die in einem planaren organischen 5-/6-Ring liegen (s.o.)."""
    aus = set()
    for r in FCC._smallest_rings(nb_org, max_size=max(6, min(ringmax, 7))):
        if len(r) not in (5, 6):
            continue
        o = FCC._order_ring(r, nb_org)
        if o is None:
            continue
        try:
            cp = FCC.cremer_pople(coords[o])
        except Exception:
            continue
        if cp.get("ok", False) and cp.get("Q", 1.0) < FCC.PLANAR_Q_MAX:
            aus.update(o)
    return aus


def metallacyclen(atoms, nb_org: dict, nb_m: dict, ringmax: int):
    """Chelatringe als ``(ring_in_zyklischer_ordnung, metallindex)``.

    Exakt das Verfahren, das die Bau-Erweiterung benutzt -- Donorpaare plus
    kuerzester LIGANDINTERNER Weg.  ``nb_org`` MUSS metallfrei sein
    (``organischer_graph``), sonst kuerzt der Weg ueber ein anderes Metall ab."""
    nb = nb_org
    metalle = [i for i, a in enumerate(atoms) if a[0] in FCC.METALS]
    out = []
    gesehen = set()
    for m in metalle:
        dons = sorted(j for j in nb_m.get(m, ()) if atoms[j][0] not in FCC.METALS)
        dset = set(dons)
        for ai in range(len(dons)):
            for bi in range(ai + 1, len(dons)):
                a, b = dons[ai], dons[bi]
                weg = _kuerzester_weg(nb, a, b, ringmax)
                if not weg or len(weg) < 3:
                    continue                    # kein Weg / Ringgroesse < 4
                if len(weg) + 1 > ringmax:
                    continue
                if any(x in dset for x in weg[1:-1]):
                    continue                    # dritter Donor drin: nicht minimal
                ring = [m] + weg
                schl = frozenset(ring)
                if schl in gesehen:
                    continue
                gesehen.add(schl)
                out.append((ring, m))
    out.sort(key=lambda t: (len(t[0]), t[0]))
    return out


def _je_datei(pfad: Path, max_atome: int, max_frames: int, ringmax: int):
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

    nb_roh = FCC._bonds(atoms0)                    # traegt Metallkanten, s.u.
    nb = organischer_graph(atoms0, nb_roh)         # WIRKLICH ohne Metall
    nb_m = FCC._bonds_metal_aware(atoms0)          # mit Metallkanten (nur fuer Donoren)
    metalle = {i for i, a in enumerate(atoms0) if a[0] in FCC.METALS}
    if not metalle:
        return {"status": "kein_metall"}

    mcr = metallacyclen(atoms0, nb, nb_m, ringmax)
    if not mcr:
        return {"status": "kein_metallacyclus"}

    coords = []
    for _h, at in frames[:max_frames]:
        if len(at) != nat:
            return {"status": "frames_inkonsistent"}
        coords.append(np.array([(a[1], a[2], a[3]) for a in at], float))
    if not coords:
        return {"status": "kein_frame"}

    heavy = [i for i, a in enumerate(atoms0) if a[0] != "H"]
    # frozen = Metall + seine ersten Nachbarn (Donoren) -- identisch zum Vorgaenger
    # und zu dem, was `_append_ffree_ring_puckers` als ``frozen = {0} | donors`` gibt.
    frozen = set(metalle)
    for m in metalle:
        frozen |= set(nb_m.get(m, ()))

    c0 = coords[0]
    # Naeherung fuer die Aromatenregel des Baus -- eigene Spalte, s.o.
    _plan = planare_ringatome_von(atoms0, nb, c0, ringmax)
    eintraege, rueck, nachbar_abstand = [], [], []
    n_flach_gegen_gefaltet = 0
    n_flach_gegen_gefaltet_gleich = 0
    groessen = Counter()
    groessen_bau = Counter()
    for ring, _m in mcr:
        n = len(ring)
        groessen[n] += 1
        _arom = ganz_aromatischer_weg(atoms0, nb, ring, _plan)
        if not _arom:
            groessen_bau[n] += 1
        fa = _fold_fp(c0, [tuple(ring)])
        if fa is None:
            continue
        pole, aequator = {}, []
        for kand in _pucker_candidates(n):
            try:
                P_ring, P_prop, _weg, _bew = FDS.setze_faltung(c0, ring, kand, nb, frozen)
            except Exception:
                continue
            fb = _fold_fp(P_prop, [tuple(ring)])
            if fb is None:
                continue
            gleich = bool(_fold_same(fa, fb))
            # ⚠ ZWEITE RMSD MIT DEM ROHEN GRAPHEN, damit die Vergleichbarkeit mit
            #   den 73,98 % des Vorgaengers eine ZAHL hat statt einer Meinung: er
            #   reicht ``FCC._bonds`` an ``setze_faltung`` weiter, und darueber
            #   koennen die mitreitenden Teilbaeume ueber das Metall in die
            #   NACHBARLIGANDEN auslaufen -- dann dreht der lokale Kabsch den
            #   halben Komplex mit und die RMSD faellt zu gross aus.  Das Urteil
            #   ``_fold_same`` ist davon unberuehrt (es liest nur Ringatome, und
            #   die schreibt der Teilbaumschritt nicht).
            try:
                _Pr, P_roh, _w2, _b2 = FDS.setze_faltung(c0, ring, kand, nb_roh, frozen)
                r_roh = round(FDS._rmsd_aligned(c0[heavy], P_roh[heavy]), 4)
            except Exception:
                r_roh = None
            eintraege.append({
                "n": n,
                "rmsd": round(FDS._rmsd_aligned(c0[heavy], P_prop[heavy]), 4),
                "rmsd_roh": r_roh,
                "gleich": gleich,
                "arom": _arom,
                "Q_vorher": round(fa[0][1], 4),
                "Q_nachher": round(fb[0][1], 4),
            })
            # (2) Ruecklesetest: gesetzte gegen abgelesene Amplitude.  Gelesen wird
            #     `P_ring` (nur der Ring gesetzt) -- `P_prop` haengt zusaetzlich die
            #     Substituenten an, was die Ringatome nicht mehr bewegt.
            q_soll = _amp(n) * float(kand[0])
            try:
                q_ist, th_ist, ph_ist = _cp_theta_phi(P_ring, list(ring))
            except Exception:
                q_ist = None
            if q_ist is not None:
                rueck.append({
                    "n": n, "q_soll": round(q_soll, 4), "q_ist": round(float(q_ist), 4),
                    "th_soll": kand[1], "th_ist": round(float(th_ist), 2),
                    "ph_soll": round(float(kand[2]), 2), "ph_ist": round(float(ph_ist), 2),
                })
                if float(kand[0]) == 1.0 and kand[1] in (0.0, 180.0):
                    pole[kand[1]] = (P_prop, fb)
                elif float(kand[0]) == 1.0:
                    aequator.append((float(kand[2]),
                                     (float(q_ist), float(th_ist), float(ph_ist))))
            # (2b) flach gegen gefaltet: genau der Fall, in dem `_cp_abstand` ueber
            #      ein bedeutungsloses theta/phi urteilt, weil EIN Ring flach ist.
            if min(fa[0][1], fb[0][1]) < _FOLD_FP_QMIN <= max(fa[0][1], fb[0][1]):
                n_flach_gegen_gefaltet += 1
                if gleich:
                    n_flach_gegen_gefaltet_gleich += 1
        # Sessel gegen Gegensessel -- eigene Zahl wie beim Vorgaenger
        if 0.0 in pole and 180.0 in pole:
            (Pa, fpa), (Pb, fpb) = pole[0.0], pole[180.0]
            eintraege.append({
                "n": n, "sessel_flip": True,
                "rmsd": round(FDS._rmsd_aligned(Pa[heavy], Pb[heavy]), 4),
                "gleich": bool(_fold_same(fpa, fpb)),
                "Q_vorher": round(fpa[0][1], 4), "Q_nachher": round(fpb[0][1], 4),
            })
        # (3) Toleranz: CP-Abstand BENACHBARTER Aequatorkandidaten, RUECKGELESEN.
        aequator.sort(key=lambda t: t[0])
        for k in range(len(aequator) - 1):
            nachbar_abstand.append(
                {"n": n, "d": round(float(_cp_abstand(aequator[k][1],
                                                      aequator[k + 1][1])), 3)})
    if not eintraege:
        return {"status": "keine_kandidaten"}
    return {"status": "ok", "n_mc": len(mcr), "groessen": dict(groessen),
            "groessen_bau": dict(groessen_bau),
            "eintraege": eintraege, "rueck": rueck, "nachbar": nachbar_abstand,
            "flach_gegen_gefaltet": n_flach_gegen_gefaltet,
            "flach_gegen_gefaltet_gleich": n_flach_gegen_gefaltet_gleich}


def _job(t):
    p, ma, mf, rm = t
    try:
        return _je_datei(Path(p), ma, mf, rm)
    except Exception as e:
        return {"status": "fehler", "error": repr(e)}


def _stat(v):
    if not v:
        return {"nenner": 0}
    a = np.array(v, float)
    return {"nenner": len(v), "median": round(float(np.median(a)), 4),
            "p10": round(float(np.percentile(a, 10)), 4),
            "p90": round(float(np.percentile(a, 90)), 4),
            "max": round(float(a.max()), 4)}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("archiv")
    ap.add_argument("--sample", type=int, default=500)
    ap.add_argument("--seed", type=int, default=11)
    ap.add_argument("--max-atoms", type=int, default=400)
    ap.add_argument("--max-frames", type=int, default=40)
    ap.add_argument("--ringmax", type=int, default=_FOLD_FP_RINGMAX)
    ap.add_argument("--procs", type=int, default=4)
    ap.add_argument("--output", default="")
    args = ap.parse_args()

    arch = Path(args.archiv)
    dateien = sorted(arch.glob("*.xyz"))
    gesamt = len(dateien)
    if args.sample and args.sample < gesamt:
        # IDENTISCHE Ziehung wie faltung_fp_rettung / faltung_dedup_schwelle
        dateien = random.Random(args.seed).sample(dateien, args.sample)
        dateien.sort()
    jobs = [(str(p), args.max_atoms, args.max_frames, args.ringmax) for p in dateien]
    if args.procs > 1:
        from multiprocessing import Pool
        with Pool(args.procs) as pool:
            recs = pool.map(_job, jobs)
    else:
        recs = [_job(j) for j in jobs]
    recs = [r for r in recs if r]
    status = Counter(r.get("status") for r in recs)
    ok = [r for r in recs if r.get("status") == "ok"]

    alle, flip, nach_n, alle_roh, alle_bau = [], [], {}, [], []
    groessen, groessen_bau = Counter(), Counter()
    n_flach, n_flach_gleich = 0, 0
    for r in ok:
        groessen.update({int(k): v for k, v in r["groessen"].items()})
        groessen_bau.update({int(k): v for k, v in r["groessen_bau"].items()})
        n_flach += r["flach_gegen_gefaltet"]
        n_flach_gleich += r["flach_gegen_gefaltet_gleich"]
        for e in r["eintraege"]:
            paar = (e["rmsd"], e["gleich"])
            if e.get("sessel_flip"):
                flip.append(paar)
            else:
                alle.append(paar)
                nach_n.setdefault(e["n"], []).append(paar)
                if not e.get("arom"):
                    alle_bau.append(paar)
                if e.get("rmsd_roh") is not None:
                    alle_roh.append((e["rmsd_roh"], e["gleich"]))

    dq, dth = [], []
    for r in ok:
        for e in r["rueck"]:
            dq.append(abs(e["q_ist"] - e["q_soll"]))
            if e["th_soll"] is not None:
                dth.append(abs(e["th_ist"] - float(e["th_soll"])))
    nb_pro_n = {}
    for r in ok:
        for e in r["nachbar"]:
            nb_pro_n.setdefault(e["n"], []).append(e["d"])

    zus = {
        "archiv": str(arch),
        "dateien_im_archiv": gesamt,
        "dateien_gezogen": len(dateien),
        "ringmax": args.ringmax,
        "status": dict(status),
        "systeme_mit_metallacyclus": len(ok),
        "metallacyclen_gesamt": sum(r["n_mc"] for r in ok),
        "metallacyclen_nach_groesse": dict(sorted(groessen.items())),
        "metallacyclen_nach_groesse_OHNE_GANZ_AROMATISCHE": dict(
            sorted(groessen_bau.items())),
        "Q_boden_des_praedikats": _FOLD_FP_QMIN,
        "alle_faltungskandidaten": _tafel(
            alle, "Metallacyclus-Faltungskandidat gegen Ausgangsframe",
            "Faltungskandidaten"),
        "alle_faltungskandidaten_WIE_DER_BAU_SIE_SIEHT": _tafel(
            alle_bau, ("dieselbe Messung, aber OHNE die ausser dem Metall ganz "
                       "aromatischen Chelatringe -- die Ringmenge, die "
                       "`_fold_mc_rings` tatsaechlich baut"),
            "Faltungskandidaten"),
        "alle_faltungskandidaten_ROHGRAPH": _tafel(
            alle_roh, "dasselbe, aber Teilbaeume ueber FCC._bonds (Vorgaengerlesart)",
            "Faltungskandidaten"),
        "nach_ringgroesse": {
            str(k): _tafel(v, f"Metallacyclus, Ringgroesse {k}", "Faltungskandidaten")
            for k, v in sorted(nach_n.items())},
        "sessel_gegen_gegensessel": _tafel(
            flip, "Sessel gegen Gegensessel (Metallacyclus)", "gerade Ringe"),
        "P2_ruecklesetest": {
            "was": "|Q_abgelesen - Q_gesetzt| bzw. |theta_abgelesen - theta_gesetzt|",
            "dQ": _stat(dq), "dtheta_grad": _stat(dth)},
        "P3_toleranz": {
            "was": ("CP-Abstand BENACHBARTER Aequatorkandidaten des Erzeugers, "
                    "rueckgelesen -- gegen die Toleranz 180/max(8,2n)"),
            "je_ringgroesse": {
                str(k): dict(_stat(v), tol=round(180.0 / max(8, 2 * k), 3),
                             unter_tol=int(sum(1 for x in v
                                               if x < 180.0 / max(8, 2 * k))))
                for k, v in sorted(nb_pro_n.items())}},
        "P2b_flach_gegen_gefaltet": {
            "was": ("Paare, bei denen GENAU EINER unter dem Q-Boden liegt -- dort "
                    "urteilt _cp_abstand ueber ein bedeutungsloses theta/phi"),
            "nenner": n_flach,
            "davon_als_GLEICH_geurteilt": n_flach_gleich,
            "pct": round(100.0 * n_flach_gleich / n_flach, 2) if n_flach else None},
    }
    print(json.dumps(zus, indent=2, ensure_ascii=False))
    if args.output:
        Path(args.output).write_text(json.dumps(zus, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
