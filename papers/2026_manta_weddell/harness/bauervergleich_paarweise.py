#!/usr/bin/env python3
"""bauervergleich_paarweise.py -- FF-frei gegen Legacy AUF DEMSELBEN SYSTEM.

DIE FALLE, gegen die dieses Werkzeug gebaut ist: FF-frei und Legacy bauen im
Champion VERSCHIEDENE Systeme (die Kappe `decompose.py:1019` schiebt die grossen
Liganden per Konstruktion zu Legacy).  Ein roher Mittelwertvergleich misst die
SYSTEMSCHWERE, nicht den Bauer.  Deshalb wird hier ausschliesslich PAARWEISE
verglichen: zwei Laeufe auf DEMSELBEN Pool, und zwar nach dem BAUERWECHSEL
zwischen Arm A und Arm B.

Der Bauer je Frame kommt aus `bauer_je_frame_klassifikation.py` (zwei unabhaengige
Proben, Etikett + Metall auf Atomindex 0, in allen Archiven zu 100,00 % einig).
Die KONTROLLGRUPPE -- Systeme, deren Bauer sich NICHT geaendert hat -- laeuft
immer mit: sie ist der Rauschboden (Nichtdeterminismus, Augenversion).

Groessenband: `results/kappe_reichweite_roh_n6000.json` traegt je System den
Armvektor (denticity, nheavy, is_eta, rigid_planar) aus dem Pass mit offenen
Kappen.  Daraus kommt der Kappenbedarf je System -- die Achse, nach der
stratifiziert wird.  Die Regel wird aus `kappe_reichweite_je_schalter` IMPORTIERT,
nicht abgeschrieben.

NUR LESEN.  Kein Bau, kein Auge.

    /opt/delfin311/bin/python harness/bauervergleich_paarweise.py A_LABEL B_LABEL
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


import json
import os
import sys
from collections import Counter, defaultdict

_HIER = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, _HIER)
_R = _paper_path("MANTA2/results", workspace=True)

# +1 = hoeher ist besser, -1 = niedriger ist besser
BOOL_ACHSEN = [("ccdc_isomer_realized", +1), ("poly_match", +1),
               ("ccdc_backbone_realized", +1), ("manifold_clean", +1),
               ("topo_correct_frame", +1), ("arrangement_complete", +1)]
NUM_ACHSEN = [("poly_cshm_vs_ccdc", -1), ("ccdc_backbone_frac", +1),
              ("isomer_coverage_pct", +1), ("n_isomers_built", +1),
              ("best_frame_gate", -1), ("frame0_rmsd", -1),
              ("broken_frac", -1), ("hart_frac", -1),
              ("n_frames", +1), ("n_broken_frames", -1), ("n_hard_frames", -1)]


def _zeilen(label):
    p = os.path.join(_R, f"rows_{label}.json")
    if not os.path.exists(p):
        return {}
    d = {}
    for r in json.load(open(p)):
        nf = r.get("n_frames") or 0
        # ⚠ `n_hard_frames` ist NICHT in jeder Zeile gesetzt (29.08.2026): auf aelteren
        #   und auf abgebrochenen Laeufen fehlt es, und `None / nf` warf einen TypeError,
        #   der den GANZEN Zensus abbrach -- nicht nur die eine Zeile.  Ein fehlender Wert
        #   ist `None`, genau wie bei nf == 0; das ist kein Nullwert und darf keiner werden.
        nh = r.get("n_hard_frames")
        r["hart_frac"] = (nh / nf) if (nf and isinstance(nh, (int, float))
                                       and not isinstance(nh, bool)) else None
        rc = r.get("refcode")
        if isinstance(rc, str):
            d[rc] = r
    return d


def _bauer(label):
    p = os.path.join(_R, f"bauer_frames_archive_{label}.json")
    if not os.path.exists(p):
        sys.exit(f"fehlt: {p} -- erst bauer_je_frame_klassifikation.py laufen lassen")
    return json.load(open(p))


def _klasse(v):
    if v is None:
        return "-"
    ff, n = v["ff_lab"], v["n"]
    return "FF" if ff == n else ("LG" if ff == 0 else "MIX")


def _kappenbedarf_tabelle():
    try:
        from kappe_reichweite_je_schalter import _kappenbedarf
        d = json.load(open(os.path.join(_R, "kappe_reichweite_roh_n6000.json")))
    except Exception as e:
        print(f"  (Kappenbedarf nicht verfuegbar: {e})")
        return {}
    out = {}
    for rc, v in d["offen"].items():
        if v.get("klasse") != "ok":
            continue
        rm, rch, rh = _kappenbedarf(v["arme"], v["pfad"])
        out[rc] = {"mono": rm, "chel": rch, "hapto": rh,
                   "max": max(rm, rch, rh), "pfad": v["pfad"],
                   "cn_geom": v.get("cn_geom")}
    return out


def _paarstat(paare, key, richtung):
    """(n, mittel_A, mittel_B, B_besser, B_schlechter) ueber alle Paare mit beiden Werten."""
    a, b, bes, sch = [], [], 0, 0
    for ra, rb in paare:
        va, vb = ra.get(key), rb.get(key)
        if va is None or vb is None:
            continue
        va, vb = float(va), float(vb)
        a.append(va)
        b.append(vb)
        if vb * richtung > va * richtung:
            bes += 1
        elif vb * richtung < va * richtung:
            sch += 1
    if not a:
        return None
    return (len(a), sum(a) / len(a), sum(b) / len(b), bes, sch)


def _gepoolt(paare, zaehler, nenner):
    """FRAMEGEWICHTETE Rate sum(zaehler)/sum(nenner) -- NICHT der Mittelwert der
    System-Quotienten.  Der Unterschied ist hier keine Feinheit: der FF-freie Bauer
    liefert im Median 2 Frames, Legacy 19; ein Mittelwert ueber System-Quotienten
    gewichtet dann ein 2-Frame-System so schwer wie ein 300-Frame-System."""
    za = zb = na = nb = 0
    for ra, rb in paare:
        if ra.get(zaehler) is None or rb.get(zaehler) is None:
            continue
        if not ra.get(nenner) or not rb.get(nenner):
            continue
        za += ra[zaehler]
        zb += rb[zaehler]
        na += ra[nenner]
        nb += rb[nenner]
    if not na or not nb:
        return None
    return (za, na, za / na, zb, nb, zb / nb)


def _block(titel, paare):
    print(f"\n--- {titel}   (Paare mit Augen-Zeile in BEIDEN Armen: {len(paare)}) ---")
    if not paare:
        return
    print(f"    {'Achse':<24}{'n':>6}{'Arm A':>12}{'Arm B':>12}"
          f"{'B besser':>10}{'B schlechter':>13}{'Sieger':>8}")
    for key, ri in BOOL_ACHSEN + NUM_ACHSEN:
        r = _paarstat(paare, key, ri)
        if not r:
            continue
        n, ma, mb, bes, sch = r
        v = "B" if bes > sch else ("A" if sch > bes else "=")
        pfeil = "hoch=gut" if ri > 0 else "tief=gut"
        print(f"    {key:<24}{n:>6}{ma:>12.4f}{mb:>12.4f}{bes:>10}{sch:>13}{v:>8}"
              f"   ({pfeil})")
    print(f"    {'-- FRAMEGEWICHTET (Nenner = alle Frames beider Arme) --':<60}")
    for z, nn in (("n_broken_frames", "n_frames"), ("n_hard_frames", "n_frames"),
                  ("n_duplicate_frames", "n_frames"), ("n_decoord_frames", "n_frames"),
                  ("n_isomers_built", "n_isomers_theory")):
        r = _gepoolt(paare, z, nn)
        if not r:
            continue
        za, na, qa, zb, nb, qb = r
        print(f"    {z + '/' + nn:<38} A {za:>7}/{na:<7} = {100*qa:6.2f} %"
              f"   |   B {zb:>7}/{nb:<7} = {100*qb:6.2f} %")


def main() -> int:
    A, B = sys.argv[1], sys.argv[2]
    za, zb = _zeilen(A), _zeilen(B)
    ba, bb = _bauer(A), _bauer(B)
    kb = _kappenbedarf_tabelle()

    alle = set(ba) | set(bb)
    uebergang = Counter()
    gruppen = defaultdict(list)
    for rc in sorted(alle):
        ka, kbz = _klasse(ba.get(rc)), _klasse(bb.get(rc))
        uebergang[(ka, kbz)] += 1
        gruppen[(ka, kbz)].append(rc)

    print(f"A = {A}     B = {B}")
    print(f"Archiv-Systeme: A {len(ba)}  B {len(bb)}   gemeinsam {len(set(ba)&set(bb))}")
    print(f"Augen-Zeilen  : A {len(za)}  B {len(zb)}   gemeinsam {len(set(za)&set(zb))}")
    print("\n=== BAUERWECHSEL (FF=nur FF-frei, LG=nur Legacy, MIX=beide Bauer im System) ===")
    print(f"    {'A -> B':<14}{'Systeme':>9}{'davon mit Zeilen in BEIDEN':>29}"
          f"{'Frames A':>11}{'Frames B':>11}")
    for (ka, kbz), n in sorted(uebergang.items(), key=lambda x: -x[1]):
        rcs = gruppen[(ka, kbz)]
        mz = sum(1 for rc in rcs if rc in za and rc in zb)
        fa = sum(ba[rc]["n"] for rc in rcs if rc in ba)
        fb = sum(bb[rc]["n"] for rc in rcs if rc in bb)
        print(f"    {ka+' -> '+kbz:<14}{n:>9}{mz:>29}{fa:>11}{fb:>11}")

    def paare_von(schluessel, filt=None):
        out = []
        for k in schluessel:
            for rc in gruppen.get(k, ()):
                if rc in za and rc in zb and (filt is None or filt(rc)):
                    out.append((za[rc], zb[rc]))
        return out

    # JEDE Uebergangsklasse mit genug Paaren bekommt einen eigenen Block; welche
    # davon "der Vergleich" ist, haengt vom Laufpaar ab und wird nicht vorgeraten.
    with_rows = sorted(((sum(1 for rc in gruppen[k] if rc in za and rc in zb), k)
                        for k in gruppen), reverse=True)
    for n, k in with_rows:
        if n < 15:
            continue
        _block(f"UEBERGANG  A={k[0]}  ->  B={k[1]}", paare_von([k]))

    wechsel = [k for k in gruppen if k[0] == "LG" and k[1] in ("FF", "MIX")]
    if not any(sum(1 for rc in gruppen[k] if rc in za and rc in zb) >= 15
               for k in wechsel):
        # kein Legacy->FF-Wechsel: dann ist die FF-tragende Seite die interessante
        wechsel = [k for k in gruppen if "FF" in k or "MIX" in k]

    if kb:
        for feld, baender, titel in (
                ("max", [(0, 8), (8, 10), (10, 12), (12, 16), (16, 19), (19, 10 ** 9)],
                 "GROESSTES nheavy/denticity ueber ALLE Arme"),
                ("chel", [(0, 8), (8, 10), (10, 12), (12, 10 ** 9)],
                 "CHELAT-Arme (denticity>=2)  <- die Achse von CHELATE_BACKBONE"),
                ("mono", [(0, 8), (8, 12), (12, 16), (16, 19), (19, 10 ** 9)],
                 "MONODENTATE Arme  <- die Achse von MONO_REACH_18")):
            print(f"\n=== STRATIFIKATION DER WECHSLER NACH {titel} ===")
            for lo, hi in baender:
                p = paare_von(wechsel, lambda rc, lo=lo, hi=hi, f=feld:
                              rc in kb and lo < kb[rc][f] <= hi)
                if len(p) >= 5:
                    _block(f"{feld}-Bedarf in ({lo}, {hi}]", p)
        ohne = paare_von(wechsel, lambda rc: rc not in kb)
        print(f"\n    (ohne Kappenbedarf-Eintrag, d.h. nicht in pool_6000: {len(ohne)} Paare)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
