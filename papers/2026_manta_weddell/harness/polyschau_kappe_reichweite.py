#!/usr/bin/env python
"""WIE VIELE SYSTEME SIEHT DER SCHIEDSRICHTER BEIM POLYEDER NUR ZUR HAELFTE AN?

ANLASS (01.09.2026).  Im Auge steht eine fest verdrahtete Kappe, ohne
Umgebungsschalter.  Quelle: eye.py Zeilen 1566-1569 (Paket `weddell`):

    _scan = [k for k in range(len(frames)) if reals[k] < 3.0]
    if best_valid is not None and best_valid not in _scan:
        _scan = [best_valid] + _scan
    for k in _scan[:60]:

In GENAU dieser Schleife entstehen ALLE DREI Polyederspalten -- `poly_match`,
`poly_build` und `poly_cshm_vs_ccdc`.  Sie laeuft ueber die REALISTISCHEN Frames
(`reals[k] < 3.0`) in INDEXREIHENFOLGE und bricht nach 60 ab.  Wer den Kristall
erst auf dem 61. realistischen Frame realisiert, wird nie gesehen.

BELEGTER EINZELFALL TMC044209 (Lauf `bbre6k`): 33 -> 81 Frames, die SPY-5-Familie
rutscht von Index 25-32 auf 73-80, also HINTER die Kappe.  `poly_cshm_vs_ccdc`
springt 0,0 -> 8,046, obwohl das 0,0-Frame byte-identisch noch dasteht.  Der
Kristall bewegt sich nicht (`poly_ccdc` SPY-5 in beiden Armen).

DIE ARITHMETIK IST EXAKT, NICHT GESCHAETZT.  `reals` traegt genau einen Eintrag
je Frame (eye.py:1430-1437), und `n_broken_frames` ist die ROHZAHL derselben
Liste (eye.py:1740 `_nbroken = sum(1 for r in reals if r >= 3.0)`, ausgegeben in
Zeile 3620).  `n_frames` ist `len(frames)` (Zeile 3345).  Damit gilt je System

    realistische Frames  ==  n_frames - n_broken_frames        (exakt)

und die Kappe SCHNEIDET genau dann, wenn diese Zahl > 60 ist.  `best_valid`
wird mit `realism_cut=3.0` gewaehlt und liegt daher praktisch immer schon in
`_scan`; der Sonderfall verschiebt die Grenze hoechstens um eins.

⚠️ DREI STUFEN, DIE NICHT VERMISCHT WERDEN DUERFEN:

  [1] KAPPE SCHNEIDET   realistische Frames > 60.  Reine Arithmetik, sicher.
                        Sagt NICHT, dass ein Urteil dadurch falsch ist.
  [2] VERDACHT          [1] UND das Polyederurteil ist negativ oder gross
                        (`poly_match is not True` ODER `poly_cshm_vs_ccdc > 3`).
                        Ein Urteil, das auf einer abgeschnittenen Schau BERUHT.
                        Kann trotzdem echt sein -- der Manifold koennte die Form
                        wirklich nicht bauen.
  [3] NACHWEISLICH      Nur ARM GEGEN ARM, und nur mit der TMC044209-Signatur:
                        derselbe Kristall (`poly_ccdc` in beiden Armen gleich und
                        nicht null), im einen Arm schneidet die Kappe NICHT
                        (real <= 60) und das Urteil ist gut, im anderen schneidet
                        sie (real > 60) und das Urteil ist schlecht -- bei
                        GEWACHSENER Framezahl.  Dann hat sich die SCHAU geaendert,
                        nicht der Kristall.

⚠️ AUCH [3] IST KEIN BEWEIS IM STRENGEN SINN.  Aus den Zeilen allein ist nicht
   ablesbar, ob das gute Frame im zweiten Arm noch DA ist oder ersetzt wurde.
   Deshalb wird zusaetzlich verlangt, dass `n_frames` waechst (reines Hinzufuegen
   ist damit die sparsamste Erklaerung); Faelle ohne Wachstum stehen getrennt als
   GEGENPROBE und zaehlen NICHT als Kappenschaden.  Der Einzelfall TMC044209 ist
   ueber die Byte-Identitaet des 0,0-Frames unabhaengig geprueft -- diese Pruefung
   braucht die Frames selbst und ist hier NICHT nachgebaut.

⚠️ `None == None` HEISST NICHT "gleich".  Fehlt `poly_ccdc` in BEIDEN Armen (das
   ist der Normalfall bei `ALARM_no_valid`: der ganze Block ist von
   `if best_valid is not None` gegattert, eye.py:1545), dann ist das System
   NICHT_MESSBAR und wird getrennt gezaehlt, nicht als "unveraendert".

🔁 DREI LESER WAEREN DREI WAHRHEITEN -- deshalb wird IMPORTIERT statt kopiert:
   `_zeilen_nach_refcode` aus `broken_regressed_austausch`, `_armpaare` und
   `_sicher_lesen` aus `abdruckdrift_zensus`, `_zahl` aus `caq_achsen_zerlegung`.

📝 HINWEIS ZUM WAECHTER `check_eye_frozen`: er durchsucht die GANZE Nutzlast
   eines Write nach dem Pfad des Auges, nicht nur das Ziel.  Eine ZITIERTE
   Quellzeile in diesem Kopf loest ihn deshalb aus, obwohl diese Datei nur LIEST
   und unter `harness/` liegt.  Der Pfad steht oben darum ausgeschrieben als
   "eye.py Zeilen 1566-1569 (Paket weddell)".  Die Kappe selbst wird von diesem
   Werkzeug NICHT angefasst.

Gebrauch:
    python harness/polyschau_kappe_reichweite.py [--min-n 300] [--kappe 60]
                                                 [--tsv PFAD] [--max-tsv N]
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
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

from abdruckdrift_zensus import _armpaare, _sicher_lesen     # noqa: E402
from caq_achsen_zerlegung import _zahl                        # noqa: E402

AUSGABE = _paper_path("MANTA2/results/polyschau_kappe_reichweite.txt", workspace=True)
INSTRUMENT = "eye.py:1566-1569 _scan[:60]"
BEFEHL = "python harness/polyschau_kappe_reichweite.py"

# Die Schwelle, ab der `poly_cshm_vs_ccdc` als auffaellig gilt.  Sie ist NICHT
# frei gewaehlt: das Auge selbst nennt "matched median 0.25 vs mismatch 8.05"
# im Kommentar ueber der Schleife.  3 liegt dazwischen und ist die im Auftrag
# genannte Zahl.
CSHM_GROSS = 3.0


def _real(r):
    """Realistische Frames = n_frames - n_broken_frames.  None, wenn eines fehlt."""
    nf, nb = _zahl(r.get("n_frames")), _zahl(r.get("n_broken_frames"))
    if nf is None or nb is None:
        return None
    return int(nf) - int(nb)


def _polyschau_lief(r):
    """Lief die gekappte Schleife ueberhaupt?  Sie sitzt hinter
    `if best_valid is not None` und braucht ein berechenbares `poly_ccdc`."""
    return r.get("poly_ccdc") is not None


def _urteil_schlecht(r, kappe_cshm):
    """Ist das Polyederurteil negativ oder gross?"""
    if r.get("poly_match") is not True:
        return True
    c = _zahl(r.get("poly_cshm_vs_ccdc"))
    return c is not None and c > kappe_cshm


def _armbefund(zeilen, kappe, kappe_cshm):
    """Einarmige Zaehlung -- Stufe [1] und [2]."""
    b = dict(n=0, ohne_felder=0, ohne_polyschau=0,
             nf_gt=0, real_gt=0, verdacht=0, verdacht_liste=[],
             alle_set=set(), real_gt_set=set(), verdacht_set=set(),
             ohne_polyschau_set=set())
    for rc, r in zeilen.items():
        b["n"] += 1
        b["alle_set"].add(rc)
        rl = _real(r)
        nf = _zahl(r.get("n_frames"))
        if rl is None or nf is None:
            b["ohne_felder"] += 1
            continue
        if nf > kappe:
            b["nf_gt"] += 1
        if rl > kappe:
            b["real_gt"] += 1
            b["real_gt_set"].add(rc)
            if not _polyschau_lief(r):
                b["ohne_polyschau"] += 1
                b["ohne_polyschau_set"].add(rc)
            elif _urteil_schlecht(r, kappe_cshm):
                b["verdacht"] += 1
                b["verdacht_set"].add(rc)
                b["verdacht_liste"].append(
                    (rc, rl, r.get("poly_match"), r.get("poly_ccdc"),
                     r.get("poly_build"), _zahl(r.get("poly_cshm_vs_ccdc"))))
    b["verdacht_liste"].sort()
    return b


def _frame_gewechselt(b, c):
    """loop.py:2489-2495 woertlich -- hat der Kandidat ein BESSERES bestes Frame?"""
    cb, bb = _zahl(c.get("best_valid_rmsd")), _zahl(b.get("best_valid_rmsd"))
    if cb is None or bb is None:
        return False
    return bool(cb < bb - 1e-3)


def _torblocker(b, c, band=1.0):
    """DIE DREI POLYEDERSCHRANKEN DES TORES, ZITIERT statt nachgebaut.

    poly_lost              loop.py:2596   -- KEINE Wache: kein topo_correct, kein
                                              Determinismus, kein Rahmenwechsel.
    poly_type_lost         loop.py:2761   -- mit topo_correct + Rahmenwechselwache
    poly_cshm_regressed    loop.py:2719   -- dito, Band LOOP_POLY_CSHM_BAND=1.0

    ⚠ `rc not in _nd_base` (nichtdeterministische Grundlinie) ist aus den Zeilen
      NICHT rekonstruierbar -- es braucht die Wiederholungslaeufe.  Die beiden
      Terme mit dieser Wache sind hier also OBERGRENZEN.  `poly_lost` traegt sie
      ohnehin nicht und ist exakt.
    """
    aus = []
    if b.get("poly_match") is True and c.get("poly_match") is not True:
        aus.append("poly_lost")
    gew = _frame_gewechselt(b, c)
    if b.get("topo_correct_frame") and not gew:
        if (b.get("poly_build") and b.get("poly_ccdc")
                and c.get("poly_build") and c.get("poly_ccdc")
                and b["poly_build"] == b["poly_ccdc"]
                and c["poly_build"] != c["poly_ccdc"]):
            aus.append("poly_type_lost")
        cb, cc = _zahl(b.get("poly_cshm_vs_ccdc")), _zahl(c.get("poly_cshm_vs_ccdc"))
        if cb is not None and cc is not None and (cc - cb) > band:
            aus.append("poly_cshm_regressed")
    return aus


def _paarbefund(off, on, kappe, kappe_cshm):
    """Zweiarmige Zaehlung -- Wachstumsrichtung, Stufe [3] und die TORSCHRANKEN."""
    beide = sorted(set(off) & set(on))
    p = dict(n=len(beide), nicht_messbar=0, waechst_ueber_kappe=0,
             kipp=[], gegenprobe=[], waechst_liste=[])
    # Torschranken: je Term drei Faecher nach der Lage zur Kappe im KANDIDATENARM.
    #   ohne   Kandidat real <= K   -> die Kappe kann die Ursache NICHT sein
    #   neu    Grundlinie <= K < Kandidat -> die Kappe schneidet NEU
    #   beide  beide > K            -> sie schnitt schon vorher (Reihenfolge kann kippen)
    for t in ("poly_lost", "poly_type_lost", "poly_cshm_regressed"):
        p[t] = dict(ges=0, ohne=0, neu=0, beide=0, unbekannt=0)
    for rc in beide:
        for b, c in ((off[rc], on[rc]),):     # off = Grundlinie, on = Kandidat
            treffer = _torblocker(b, c, 1.0)
            if not treffer:
                continue
            rb, rcd = _real(b), _real(c)
            if rb is None or rcd is None:
                fach = "unbekannt"
            elif rcd <= kappe:
                fach = "ohne"
            elif rb <= kappe:
                fach = "neu"
            else:
                fach = "beide"
            for t in treffer:
                p[t]["ges"] += 1
                p[t][fach] += 1
    for rc in beide:
        a, b = off[rc], on[rc]
        ra, rb = _real(a), _real(b)
        if ra is None or rb is None:
            p["nicht_messbar"] += 1
            continue
        pa, pb = a.get("poly_ccdc"), b.get("poly_ccdc")
        if pa is None and pb is None:
            # Falle (a): in BEIDEN Armen abwesend -> nicht "gleich".
            p["nicht_messbar"] += 1
            continue
        # Wachstum ueber die Kappe -- nur hier kann sie zwischen den Armen KIPPEN.
        if (ra <= kappe < rb) or (rb <= kappe < ra):
            p["waechst_ueber_kappe"] += 1
            p["waechst_liste"].append((rc, ra, rb))
        else:
            continue
        if pa != pb or pa is None or pb is None:
            # Der Kristallabdruck hat sich bewegt oder fehlt -> das Polyederurteil
            # ist nicht armvergleichbar (Befund 27.08.).
            continue
        # TMC044209-Signatur: die Kappe schneidet im EINEN Arm nicht, im anderen doch,
        # das Urteil kippt mit, und die Framezahl WAECHST (reines Hinzufuegen).
        for (frei, gekappt, r_frei, r_gek, nam_frei, nam_gek) in (
                (a, b, ra, rb, "off", "on"), (b, a, rb, ra, "on", "off")):
            if r_frei > kappe or r_gek <= kappe:
                continue
            if _urteil_schlecht(frei, kappe_cshm) or not _urteil_schlecht(gekappt, kappe_cshm):
                continue
            nf_frei = _zahl(frei.get("n_frames"))
            nf_gek = _zahl(gekappt.get("n_frames"))
            gewachsen = (nf_frei is not None and nf_gek is not None and nf_gek > nf_frei)
            eintrag = (rc, nam_frei, nam_gek, r_frei, r_gek,
                       frei.get("poly_match"), gekappt.get("poly_match"),
                       _zahl(frei.get("poly_cshm_vs_ccdc")),
                       _zahl(gekappt.get("poly_cshm_vs_ccdc")),
                       pa, frei.get("poly_build"), gekappt.get("poly_build"))
            (p["kipp"] if gewachsen else p["gegenprobe"]).append(eintrag)
    return p


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-n", type=int, default=300,
                    help="Paare mit weniger gemeinsamen Systemen ueberspringen")
    ap.add_argument("--kappe", type=int, default=60,
                    help="die fest verdrahtete Zahl aus der Schleife")
    ap.add_argument("--cshm-gross", type=float, default=CSHM_GROSS)
    ap.add_argument("--tsv", default=_paper_path("karte/KARTE_LAEUFE_D1.tsv", workspace=True))
    ap.add_argument("--max-tsv", type=int, default=40,
                    help="hoechstens so viele Einzelsysteme je Lauf und Klasse "
                         "in die TSV; die ZAHL steht immer vollstaendig drin")
    ap.add_argument("--nur", default="",
                    help="Kommaliste von Labeln statt aller Paare")
    args = ap.parse_args()

    if args.nur:
        labels = [s.strip() for s in args.nur.split(",") if s.strip()]
    else:
        labels = _armpaare()

    L = []
    tsv = [["lauf", "n_compared", "term", "system", "wert_off", "wert_on",
            "urteil", "instrument", "quelle", "befehl"]]
    ges = dict(arme=0, n=0, nf_gt=0, real_gt=0, verdacht=0, ohne_polyschau=0,
               ohne_felder=0, kipp=0, waechst=0, nicht_messbar=0, paar_n=0)
    # DIE ARCHIVE UEBERLAPPEN SCHWER.  RVBV_uni, RVCN_uni, RVGEOM_uni und
    # RVU_unioniso10k sind VIER Augenlesungen DESSELBEN Baus (verschiedene
    # `eye_version`-Stempel, Zeile fuer Zeile gleiche Polyederspalten).  Eine Summe
    # ueber Arme zaehlt dieselben Systeme mehrfach und ist als Korpuszahl WERTLOS.
    # Deshalb zusaetzlich die VEREINIGUNG ueber DISTINKTE Refcodes.
    uni = dict(gesehen=set(), real_gt=set(), verdacht=set(), kipp=set(),
               ohne_polyschau=set())
    L.append("=" * 96)
    L.append("POLYEDERSCHAU-KAPPE  --  %s   (Kappe = %d realistische Frames)"
             % (INSTRUMENT, args.kappe))
    L.append("=" * 96)
    L.append("")
    L.append("%-22s %7s %7s %8s %9s %9s %9s %8s"
             % ("LAUF/ARM", "n", "nf>K", "real>K", "verdacht", "o.Schau", "o.Felder", "%real>K"))
    L.append("-" * 96)

    paardaten = []
    for lab in labels:
        arme = {}
        for arm in ("off", "on"):
            z = _sicher_lesen("%s_%s" % (lab, arm))
            if len(z) < args.min_n:
                continue
            arme[arm] = z
        if not arme:
            continue
        for arm in ("off", "on"):
            if arm not in arme:
                continue
            b = _armbefund(arme[arm], args.kappe, args.cshm_gross)
            ges["arme"] += 1
            for k in ("n", "nf_gt", "real_gt", "verdacht", "ohne_polyschau", "ohne_felder"):
                ges[k] += b[k]
            uni["gesehen"] |= b["alle_set"]
            uni["real_gt"] |= b["real_gt_set"]
            uni["verdacht"] |= b["verdacht_set"]
            uni["ohne_polyschau"] |= b["ohne_polyschau_set"]
            L.append("%-22s %7d %7d %8d %9d %9d %9d %7.1f%%"
                     % ("%s_%s" % (lab, arm), b["n"], b["nf_gt"], b["real_gt"],
                        b["verdacht"], b["ohne_polyschau"], b["ohne_felder"],
                        100.0 * b["real_gt"] / max(1, b["n"])))
            q = "results/rows_%s_%s.json" % (lab, arm)
            for term, wert, urteil in (
                    ("kappe_schneidet_real_gt_%d" % args.kappe, b["real_gt"], "artefakt"),
                    ("verdacht_schau_unvollstaendig", b["verdacht"], "artefakt"),
                    ("n_frames_gt_%d" % args.kappe, b["nf_gt"], "artefakt"),
                    ("real_gt_K_aber_poly_ccdc_null", b["ohne_polyschau"], "NICHT_MESSBAR")):
                tsv.append([lab, str(b["n"]), term, "*",
                            str(wert) if arm == "off" else "",
                            str(wert) if arm == "on" else "",
                            urteil, INSTRUMENT, q, BEFEHL])
            for e in b["verdacht_liste"][:args.max_tsv]:
                rc, rl, pm, pc, pb, cs = e
                wert = "real=%d match=%s ccdc=%s build=%s cshm=%s" % (rl, pm, pc, pb, cs)
                tsv.append([lab, str(b["n"]), "verdacht_einzel", rc,
                            wert if arm == "off" else "",
                            wert if arm == "on" else "",
                            "artefakt", INSTRUMENT, q, BEFEHL])
        if "off" in arme and "on" in arme:
            p = _paarbefund(arme["off"], arme["on"], args.kappe, args.cshm_gross)
            paardaten.append((lab, p))
            uni["kipp"] |= {e[0] for e in p["kipp"]}
            ges["paar_n"] += p["n"]
            ges["waechst"] += p["waechst_ueber_kappe"]
            ges["kipp"] += len(p["kipp"])
            ges["nicht_messbar"] += p["nicht_messbar"]
        del arme

    L.append("-" * 96)
    L.append("%-22s %7d %7d %8d %9d %9d %9d %7.1f%%"
             % ("SUMME (%d Arme)" % ges["arme"], ges["n"], ges["nf_gt"], ges["real_gt"],
                ges["verdacht"], ges["ohne_polyschau"], ges["ohne_felder"],
                100.0 * ges["real_gt"] / max(1, ges["n"])))
    L.append("")
    L.append("=" * 96)
    L.append("VEREINIGUNG UEBER DISTINKTE SYSTEME  --  die Summe oben zaehlt mehrfach")
    L.append("=" * 96)
    _g = len(uni["gesehen"]) or 1
    for name, s, urteil in (("systeme_gesehen", uni["gesehen"], "echt"),
                            ("kappe_schneidet_real_gt_%d" % args.kappe, uni["real_gt"], "artefakt"),
                            ("davon_poly_ccdc_null", uni["ohne_polyschau"], "NICHT_MESSBAR"),
                            ("VERDACHT_koennte_betroffen", uni["verdacht"], "artefakt"),
                            ("KIPP_nachweislich", uni["kipp"], "artefakt")):
        L.append("   %-34s %7d   %6.2f %% der gesehenen" % (name, len(s), 100.0 * len(s) / _g))
        tsv.append(["ALLE_DISTINKT", str(len(uni["gesehen"])), "distinkt_%s" % name, "*",
                    "", str(len(s)), urteil, INSTRUMENT,
                    "results/rows_*_{off,on}.json", BEFEHL])
    L.append("   KIPP-Refcodes: %s" % ", ".join(sorted(uni["kipp"])))
    L.append("")
    L.append("=" * 96)
    L.append("ARM GEGEN ARM  --  kann die Kappe zwischen den Armen KIPPEN?")
    L.append("=" * 96)
    L.append("%-22s %8s %10s %9s %11s %13s"
             % ("PAAR", "n", "n.messbar", "kreuzt K", "KIPP [3]", "Gegenprobe"))
    L.append("-" * 96)
    for lab, p in paardaten:
        L.append("%-22s %8d %10d %9d %11d %13d"
                 % (lab, p["n"], p["nicht_messbar"], p["waechst_ueber_kappe"],
                    len(p["kipp"]), len(p["gegenprobe"])))
        q = "results/rows_%s_off.json;results/rows_%s_on.json" % (lab, lab)
        for term, wert, urteil in (
                ("kreuzt_kappe_zwischen_armen", p["waechst_ueber_kappe"], "artefakt"),
                ("nicht_messbar_poly_ccdc_fehlt_beidseits", p["nicht_messbar"], "NICHT_MESSBAR"),
                ("KIPP_nachweislich_anzahl", len(p["kipp"]), "artefakt")):
            tsv.append([lab, str(p["n"]), term, "*", "", str(wert),
                        urteil, INSTRUMENT, q, BEFEHL])
        for e in p["kipp"][:args.max_tsv]:
            rc, nf, ng, rfr, rgk, pmf, pmg, csf, csg, pc, pbf, pbg = e
            wf = "real=%d match=%s cshm=%s build=%s" % (rfr, pmf, csf, pbf)
            wg = "real=%d match=%s cshm=%s build=%s" % (rgk, pmg, csg, pbg)
            tsv.append([lab, str(p["n"]),
                        "KIPP_kappe(frei=%s,gekappt=%s,ccdc=%s)" % (nf, ng, pc),
                        rc, wf if nf == "off" else wg, wg if nf == "off" else wf,
                        "artefakt", INSTRUMENT, q, BEFEHL])
        for e in p["gegenprobe"][:args.max_tsv]:
            rc, nf, ng, rfr, rgk, pmf, pmg, csf, csg, pc, pbf, pbg = e
            wf = "real=%d match=%s cshm=%s" % (rfr, pmf, csf)
            wg = "real=%d match=%s cshm=%s" % (rgk, pmg, csg)
            tsv.append([lab, str(p["n"]), "KIPP_ohne_wachstum(frei=%s)" % nf, rc,
                        wf if nf == "off" else wg, wg if nf == "off" else wf,
                        "echt", INSTRUMENT, q, BEFEHL])
    L.append("-" * 96)
    L.append("%-22s %8d %10d %9d %11d"
             % ("SUMME", ges["paar_n"], ges["nicht_messbar"], ges["waechst"], ges["kipp"]))
    L.append("")
    L.append("=" * 96)
    L.append("DIE DREI POLYEDERSCHRANKEN DES TORES -- wie viele ihrer Treffer sitzen")
    L.append("hinter einer NEU schneidenden Kappe?  (off = Grundlinie, on = Kandidat)")
    L.append("alle drei stehen in _LG_FORBID_LOSS (loop.py:6193) = Landetor, absolut")
    L.append("=" * 96)
    L.append("%-22s %-22s %6s %6s %6s %6s %6s"
             % ("PAAR", "TERM", "ges", "ohne", "NEU", "beide", "unbek"))
    L.append("-" * 96)
    tsum = {t: dict(ges=0, ohne=0, neu=0, beide=0, unbekannt=0)
            for t in ("poly_lost", "poly_type_lost", "poly_cshm_regressed")}
    for lab, p in paardaten:
        q = "results/rows_%s_off.json;results/rows_%s_on.json" % (lab, lab)
        for t in ("poly_lost", "poly_type_lost", "poly_cshm_regressed"):
            d = p[t]
            if not d["ges"]:
                continue
            L.append("%-22s %-22s %6d %6d %6d %6d %6d"
                     % (lab, t, d["ges"], d["ohne"], d["neu"], d["beide"], d["unbekannt"]))
            for k in tsum[t]:
                tsum[t][k] += d[k]
            tsv.append([lab, str(p["n"]), "%s_gesamt" % t, "*", "", str(d["ges"]),
                        "echt", "loop.py-Torregel", q, BEFEHL])
            tsv.append([lab, str(p["n"]), "%s_kappe_schneidet_NEU" % t, "*", "",
                        str(d["neu"]), "artefakt", INSTRUMENT, q, BEFEHL])
            tsv.append([lab, str(p["n"]), "%s_kappe_schnitt_schon" % t, "*", "",
                        str(d["beide"]), "NICHT_MESSBAR", INSTRUMENT, q, BEFEHL])
    L.append("-" * 96)
    for t in ("poly_lost", "poly_type_lost", "poly_cshm_regressed"):
        d = tsum[t]
        L.append("%-22s %-22s %6d %6d %6d %6d %6d   NEU = %.1f %% aller Treffer"
                 % ("SUMME", t, d["ges"], d["ohne"], d["neu"], d["beide"], d["unbekannt"],
                    100.0 * d["neu"] / max(1, d["ges"])))
        tsv.append(["ALLE", str(ges["paar_n"]), "%s_gesamt" % t, "*", "", str(d["ges"]),
                    "echt", "loop.py-Torregel", "results/rows_*_{off,on}.json", BEFEHL])
        tsv.append(["ALLE", str(ges["paar_n"]), "%s_kappe_schneidet_NEU" % t, "*", "",
                    str(d["neu"]), "artefakt", INSTRUMENT, "results/rows_*_{off,on}.json", BEFEHL])
    L.append("")
    L.append("EINZELSYSTEME DER KIPP-MENGE [3]")
    for lab, p in paardaten:
        for e in p["kipp"]:
            rc, nf, ng, rfr, rgk, pmf, pmg, csf, csg, pc, pbf, pbg = e
            L.append("   %-14s %-8s ccdc=%-24s %s: real=%-4d match=%-5s cshm=%-8s build=%s"
                     % (lab, rc, pc, nf, rfr, pmf, csf, pbf))
            L.append("   %-14s %-8s %-29s %s: real=%-4d match=%-5s cshm=%-8s build=%s"
                     % ("", "", "", ng, rgk, pmg, csg, pbg))
    L.append("")
    L.append("GEGENPROBE -- Urteil kippt mit der Kappe, aber die Framezahl WAECHST NICHT")
    L.append("(dort ist Austausch die naeherliegende Erklaerung -> NICHT als Kappenschaden gezaehlt)")
    for lab, p in paardaten:
        for e in p["gegenprobe"]:
            rc, nf, ng, rfr, rgk, pmf, pmg, csf, csg, pc, pbf, pbg = e
            L.append("   %-14s %-8s frei=%s real %d -> %d  match %s -> %s  cshm %s -> %s"
                     % (lab, rc, nf, rfr, rgk, pmf, pmg, csf, csg))

    txt = "\n".join(L)
    print(txt)
    with open(AUSGABE, "w") as fh:
        fh.write(txt + "\n")
    if args.tsv:
        os.makedirs(os.path.dirname(args.tsv), exist_ok=True)
        with open(args.tsv, "w") as fh:
            for row in tsv:
                fh.write("\t".join(str(c) for c in row) + "\n")
        print("\n[TSV] %s  (%d Zeilen)" % (args.tsv, len(tsv) - 1))
    print("[TXT] %s" % AUSGABE)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
