#!/usr/bin/env python
"""WIE VIELE ABGELEHNTE KANDIDATEN SIND AM ABDRUCK GESCHEITERT, NICHT AM BAU?

ANLASS (27.08.2026 abends).  `find_isomer_coverage.py:1087` waehlt die
Koordinationszahl als Mehrheitsentscheid ueber ALLE Frames, auch kaputte -- und
diese Zahl legt fest, wie der KRISTALL gelesen wird
(`_isomer_fp_of_frame(..., cn)` -> `_find_donors(cn_cap=cn)`).

Auf `unioniso10k` gemessen: von 8 `ccdc_isomer_lost` tragen SIEBEN einen
VERAENDERTEN Kristallabdruck.  Der Kristall aendert sich nie -- nur der Bau.

DIESE MESSUNG STELLT DIE FRAGE FUER ALLE GESPEICHERTEN ARMPAARE:
    Wie oft feuert der HARTE Vollstaendigkeitsboden auf einem System, dessen
    Kristallabdruck sich zwischen den Armen geaendert hat?

DAS URTEIL PRO SYSTEM, ohne Ermessensspielraum:
    ccdc_isomer_lost  :=  Grundlinie `ccdc_isomer_realized is True`
                          UND Kandidat `is not True`   (die Regel aus loop.py)
    INSTRUMENT        :=  ccdc_isomer_lost UND `ccdc_isomer_fp` OFF != ON
    ECHT              :=  ccdc_isomer_lost UND Abdruck IDENTISCH

⚠️ WAS DAS NICHT SAGT.  „Instrument" heisst hier NUR: die beiden Arme haben
   verschiedene Fragen beantwortet, also ist dieser eine Term nicht
   interpretierbar.  Es heisst NICHT, dass der Kandidat gut ist -- ein Lauf kann
   an fuenf anderen Toren scheitern.  Und es heisst NICHT, dass der Bau in
   Ordnung ist: verschwundene Frames („ADD, never replace") sind ein anderer,
   echter Fehler, den diese Messung nicht sieht.

⚠️ UND EIN ABDRUCK, DER `null` WIRD, zaehlt hier als VERAENDERT.  Das ist der
   ehrliche Fall: `null` heisst „nicht berechenbar", nicht „nicht gebaut" -- die
   Unterscheidung steht seit dem 01.08. im Detektor.

🔁 Der Zeilenleser wird aus `broken_regressed_austausch` IMPORTIERT statt neu
   geschrieben -- er existierte schon, und zwei Leser waeren zwei Wahrheiten.

Gebrauch:  python harness/abdruckdrift_zensus.py [--min-n 100]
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

from broken_regressed_austausch import _zeilen_nach_refcode   # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)
AUSGABE = os.path.join(ERG, "abdruckdrift_zensus.txt")


def _armpaare():
    """Alle Label, zu denen BEIDE Arme als rows-Datei vorliegen."""
    paare = []
    for name in sorted(os.listdir(ERG)):
        if not (name.startswith("rows_") and name.endswith("_off.json")):
            continue
        label = name[len("rows_"):-len("_off.json")]
        if os.path.isfile(os.path.join(ERG, "rows_%s_on.json" % label)):
            paare.append(label)
    return paare


def _sicher_lesen(label):
    """Zeilen eines Arms; leeres dict statt Absturz, damit ein kaputtes Paar
    den ganzen Zensus nicht kippt."""
    try:
        d = _zeilen_nach_refcode(label)
    except Exception:
        return {}
    return {k: v for k, v in d.items() if k}


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-n", type=int, default=100,
                    help="Paare mit weniger gemeinsamen Systemen nur zaehlen, "
                         "nicht einzeln ausweisen")
    # ── EINZELSYSTEME, UNABHAENGIG VOM ISOMERBODEN (01.09.2026) ─────────────────
    # ANLASS: `bbre6k` sperrt auf TMC211423/TMC085227/TMC044209, hat aber NULL
    # `ccdc_isomer_lost` -- er taucht in der Tabelle oben deshalb gar nicht auf.
    # Die Frage "hat sich der Abdruck dort bewegt?" war mit diesem Werkzeug nicht
    # stellbar, obwohl es genau das Feld liest.
    # ⚠ Das ist eine ANDERE Frage als die der Tabelle: dort geht es um Systeme,
    #   die den harten Boden reissen; hier um beliebige Systeme, deren TOR sich
    #   bewegt hat.  Ein Abdruckwechsel ist auch hier kein Beweis, dass der Term
    #   falsch liegt -- er zeigt nur, dass die BEZUGSGROESSE nicht konstant war.
    ap.add_argument("--paar", default="",
                    help="genau EIN Armpaar (Label ohne _off/_on), z.B. bbre6k")
    ap.add_argument("--systeme", default="",
                    help="Kommaliste von Refcodes; zeigt den Abdruck je System, "
                         "auch wenn der harte Boden dort gar nicht feuert")
    # ── BELIEBIGE FELDER, ARM GEGEN ARM (01.09.2026) ───────────────────────────
    # ANLASS: "welcher DETEKTOR feuert auf TMC085227 und TMC211423?"  Die Augenzeile
    # traegt ueber 300 Felder je System -- `fv_types`, `root_types`, `core_*`,
    # `torn_ligand_*` --, aber kein Werkzeug las sie paarweise.  Statt einen
    # dritten Leser zu bauen, bekommt dieser hier die Felderliste.
    # ⚠ ABWESEND BLEIBT ABWESEND: fehlt ein Feld in BEIDEN Armen, steht dort
    #   "NICHT IN DEN ZEILEN" und NICHT "gleich" -- dieselbe Trennung wie oben.
    ap.add_argument("--felder", default="",
                    help="Kommaliste von Feldnamen, die je System Arm gegen Arm "
                         "gezeigt werden (statt der Abdruckspalten)")
    args = ap.parse_args()

    if args.felder:
        if not (args.paar and args.systeme):
            print("[FEHLER] --felder braucht --paar und --systeme", file=sys.stderr)
            return 2
        off = _sicher_lesen("%s_off" % args.paar)
        on = _sicher_lesen("%s_on" % args.paar)
        if not off or not on:
            print("[FEHLER] Zeilen fuer %s nicht lesbar" % args.paar, file=sys.stderr)
            return 2
        felder = [f.strip() for f in args.felder.split(",") if f.strip()]
        print("=" * 78)
        print("FELDER ARM GEGEN ARM  --  %s_off -> %s_on" % (args.paar, args.paar))
        print("=" * 78)
        for rc in [s.strip() for s in args.systeme.split(",") if s.strip()]:
            print("── %s" % rc)
            if rc not in off or rc not in on:
                print("   NICHT IN BEIDEN ARMEN")
                continue
            for fd in felder:
                a, b = off[rc].get(fd), on[rc].get(fd)
                if a is None and b is None:
                    print("   %-28s NICHT IN DEN ZEILEN" % fd)
                elif a == b:
                    print("   %-28s %s   (gleich)" % (fd, str(a)[:70]))
                else:
                    print("   %-28s %s" % (fd, str(a)[:150]))
                    print("   %-28s   -> %s" % ("", str(b)[:150]))
        return 0

    if args.systeme:
        if not args.paar:
            print("[FEHLER] --systeme braucht --paar", file=sys.stderr)
            return 2
        off = _sicher_lesen("%s_off" % args.paar)
        on = _sicher_lesen("%s_on" % args.paar)
        if not off or not on:
            print("[FEHLER] Zeilen fuer %s nicht lesbar" % args.paar, file=sys.stderr)
            return 2
        print("=" * 78)
        print("ABDRUCK JE SYSTEM  --  %s_off -> %s_on" % (args.paar, args.paar))
        print("=" * 78)
        # ⚠ ABWESEND IST NICHT GLEICH (01.09.2026, im eigenen Werkzeug sofort
        #   wiederholt).  `None == None` liest sich als "unveraendert" und ist in
        #   Wahrheit "nicht gemessen".  Genau daran ist heute Vormittag schon
        #   `isomers_lost_zensus` gescheitert; hier steht die Trennung von Anfang an.
        #   GEMESSEN: `cn` und `geom_key` stehen in KEINER Augenzeile (0 Treffer in
        #   rows_bbre6k_* und rows_mirrleg6k_*).  Die Spalten bleiben trotzdem
        #   stehen -- sie sagen dann ehrlich "NICHT IN DEN ZEILEN" statt zu schweigen.
        def _feld(a, b):
            if a is None and b is None:
                return "NICHT IN DEN ZEILEN", None
            if a == b:
                return str(a), False
            return "%s->%s" % (a, b), True

        print("  %-10s %-20s %-20s %-10s %s"
              % ("Refcode", "cn", "geom_key", "realis.", "Urteil"))
        _bewegt = _gleich = _unmessbar = 0
        for rc in [s.strip() for s in args.systeme.split(",") if s.strip()]:
            if rc not in off or rc not in on:
                print("  %-10s NICHT IN BEIDEN ARMEN" % rc)
                continue
            s_cn, _ = _feld(off[rc].get("cn"), on[rc].get("cn"))
            s_gk, _ = _feld(off[rc].get("geom_key"), on[rc].get("geom_key"))
            s_re, _ = _feld(off[rc].get("ccdc_isomer_realized"),
                            on[rc].get("ccdc_isomer_realized"))
            s_fp, d_fp = _feld(off[rc].get("ccdc_isomer_fp"), on[rc].get("ccdc_isomer_fp"))
            if d_fp is None:
                urteil = "⚠ ABDRUCK NICHT IN DEN ZEILEN -- nicht messbar"; _unmessbar += 1
            elif d_fp:
                urteil = "ABDRUCK BEWEGT"; _bewegt += 1
            else:
                urteil = "Abdruck GLEICH"; _gleich += 1
            print("  %-10s %-20s %-20s %-10s %s" % (rc, s_cn[:20], s_gk[:20], s_re[:10], urteil))
        print("")
        print("  bewegt %d · gleich %d · NICHT MESSBAR %d" % (_bewegt, _gleich, _unmessbar))
        if _unmessbar:
            print("  ⛔ Wo der Abdruck NICHT IN DEN ZEILEN steht, ist dies eine")
            print("     NULLMESSUNG -- kein Beleg fuer und keiner gegen die These.")
        print("  ⚠️ 'Abdruck gleich' heisst NICHT 'der Sperrterm hat recht' und")
        print("     'bewegt' heisst NICHT 'er hat unrecht'.  Die Messung sagt nur,")
        print("     ob die BEZUGSGROESSE zwischen den Armen konstant war.")
        return 0

    zeilen = []
    zeilen.append("=" * 78)
    zeilen.append("ABDRUCKDRIFT -- feuert der HARTE Boden auf veraenderten Kristallabdruecken?")
    zeilen.append("=" * 78)
    zeilen.append("")
    zeilen.append("  %-24s %6s %7s %6s %6s %6s" %
                  ("Label", "n_gem", "drift", "LOST", "instr", "echt"))
    zeilen.append("  " + "-" * 64)

    ges_lost = ges_instr = ges_echt = ges_drift = ges_n = 0
    klein = 0
    betroffen = []

    for label in _armpaare():
        off = _sicher_lesen("%s_off" % label)
        on = _sicher_lesen("%s_on" % label)
        if not off or not on:
            continue
        gemein = set(off) & set(on)
        if not gemein:
            continue
        drift = instr = echt = 0
        wer_instr = []
        for rc in gemein:
            fo = off[rc].get("ccdc_isomer_fp")
            fn = on[rc].get("ccdc_isomer_fp")
            if fo != fn:
                drift += 1
            # die Regel aus loop.py, woertlich
            if off[rc].get("ccdc_isomer_realized") is True and \
               on[rc].get("ccdc_isomer_realized") is not True:
                if fo != fn:
                    instr += 1
                    wer_instr.append(rc)
                else:
                    echt += 1
        lost = instr + echt
        ges_n += len(gemein)
        ges_lost += lost
        ges_instr += instr
        ges_echt += echt
        ges_drift += drift
        if len(gemein) < args.min_n:
            klein += 1
            continue
        if lost or drift:
            zeilen.append("  %-24s %6d %7d %6d %6d %6d%s" %
                          (label, len(gemein), drift, lost, instr, echt,
                           "   <- Boden NUR Instrument" if lost and echt == 0 else ""))
        if lost and echt == 0:
            betroffen.append((label, len(gemein), lost, sorted(wer_instr)[:6]))

    zeilen.append("  " + "-" * 64)
    zeilen.append("  %-24s %6d %7d %6d %6d %6d" %
                  ("SUMME (alle Paare)", ges_n, ges_drift, ges_lost,
                   ges_instr, ges_echt))
    zeilen.append("  (%d Paare unter --min-n %d nur in der Summe)"
                  % (klein, args.min_n))
    zeilen.append("")

    def _pz(a, b):
        return "%.1f %%" % (100.0 * a / b) if b else "n/a"

    zeilen.append("=" * 78)
    zeilen.append("URTEIL")
    zeilen.append("=" * 78)
    zeilen.append("  Von %d `ccdc_isomer_lost` ueber ALLE gespeicherten Armpaare stehen"
                  % ges_lost)
    zeilen.append("     %d (%s) auf einem VERAENDERTEN Kristallabdruck"
                  % (ges_instr, _pz(ges_instr, ges_lost)))
    zeilen.append("     %d (%s) auf einem UNVERAENDERTEN -- die echten Verluste"
                  % (ges_echt, _pz(ges_echt, ges_lost)))
    zeilen.append("  Abdruckdrift insgesamt: %d von %d Systemvergleichen (%s)"
                  % (ges_drift, ges_n, _pz(ges_drift, ges_n)))
    zeilen.append("")
    if betroffen:
        zeilen.append("  🎯 LAEUFE, DEREN HARTER BODEN AUSSCHLIESSLICH AUF DRIFT STEHT")
        zeilen.append("     (dort ist der Term nicht interpretierbar -- NICHT: dort ist")
        zeilen.append("      der Kandidat gut.  Andere Tore koennen weiter blockieren.)")
        for label, n, lost, wer in sorted(betroffen, key=lambda x: -x[2]):
            zeilen.append("     %-24s n=%-6d LOST=%-3d  %s"
                          % (label, n, lost, ", ".join(wer)))
    else:
        zeilen.append("  Kein Lauf haengt AUSSCHLIESSLICH an Drift.")
    zeilen.append("")
    zeilen.append("  🔴 NACHGEPRUEFT, UND DAS ERGEBNIS IST ERNUECHTERND -- ZWEI DER OBIGEN")
    zeilen.append("     LAEUFE MIT HEUTIGEM CODE GEGENGELESEN (27.08. 19:0x):")
    zeilen.append("       gk10kb  n=908  cap 2:0  mean +2,652  ->  NEUN weitere Sperrterme")
    zeilen.append("               (isomers_lost 40 · Ligand gerissen 11 · Pucker 5 ·")
    zeilen.append("                Rueckgrat 26 · Stereokonfig 4 · Polyeder 2)")
    zeilen.append("       msig1k  n=482  cap 8:10 mean +0,521  ->  ZWOELF weitere Sperrterme")
    zeilen.append("               (Ligandenqualitaet 73 · gerissen 42 · Polyeder 9 ·")
    zeilen.append("                poly-Typ 6 · tier2 18)")
    zeilen.append("     ⇒ 'Boden NUR Instrument' heisst NICHT 'landet'.  Beide sind TORE,")
    zeilen.append("       die Frames ENTFERNEN -- ihr Isomerboden ist unlesbar, ihr Urteil")
    zeilen.append("       steht trotzdem.  Diese Liste ist ein DIAGNOSEWERKZEUG, keine")
    zeilen.append("       Landeliste.  Der Nutzen der Reparatur ist, dass Verdikte LESBAR")
    zeilen.append("       werden -- nicht, dass Kandidaten bestehen.")
    zeilen.append("")
    zeilen.append("  ⚠️ Diese Messung sieht NUR den Isomerboden.  Verschwundene Frames")
    zeilen.append("     (Bruch von 'ADD, never replace') sind ein anderer, echter Fehler")
    zeilen.append("     und tauchen hier NICHT auf.")
    zeilen.append("  ⚠️ Und sie liest gespeicherte Zeilen, also das Instrument von damals.")
    zeilen.append("     Ein Verdikt bleibt erst nach `--compare` mit heutigem Code gueltig.")

    text = "\n".join(zeilen)
    print(text)
    try:
        with open(AUSGABE, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUSGABE)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
