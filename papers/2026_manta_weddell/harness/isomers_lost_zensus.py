#!/usr/bin/env python
"""HAELT DAS MUSTER?  `n_isomers_built` auf ALLEN Systemen statt auf dreien.

ANLASS (28.08.2026).  `TMC003722`, `TMC146793` und `TMC040568` verlieren laut Tor
Koordinationsisomere -- und zeigen dabei etwas, das als Schaden unmoeglich ist:

    TMC003722   n_frames  5 -> 40    isomers_built 1 -> 0   theory 12 -> 2
    TMC146793   n_frames  7 -> 21    isomers_built 2 -> 0   theory  3 -> 7
    TMC040568   n_frames  3 -> 15    isomers_built 2 -> 0   theory  3 -> 6

Der Manifold WAECHST um das Fuenf- bis Achtfache, kein einziges Basis-Etikett
fehlt (nachgezaehlt), `topo_correct_frame` bleibt in beiden Armen `true` -- und
die gebauten Isomere fallen auf NULL.  Man kann nicht 35 Frames hinzufuegen und
dabei WENIGER Isomere bauen.  Bei `TMC040568` ist der Mechanismus sichtbar:
`modal_metal_CN` springt 4 -> 5, waehrend Bau und Kristall beide auf 4 stehen --
die neuen Frames kippen die Mehrheitswahl, und der Fingerabdruck schneidet
Donoren mit genau diesem `cn`.

⚠️ DREI SYSTEME SIND KEIN MUSTER.  Diese Messung fragt es auf dem ganzen Paar.

🔁 DER ETIKETTLESER WIRD IMPORTIERT, nicht neu geschrieben -- zwei Leser waeren
   zwei Wahrheiten.  (Es gibt bereits eine dritte, verschachtelte Fassung in
   `broken_regressed_austausch.main`; die ist nicht importierbar und bleibt, wo
   sie ist.  Der `check_exists_first`-Hook hat auf sie hingewiesen.)

DIE GEGENPROBE, ohne die die Zahl nichts wert waere: waechst der Manifold bei den
GEWINNERN (mehr Isomere) genauso oft?  Wenn ja, ist Wachstum kein Erklaerer,
sondern nur haeufig -- genau so ist mir am 28.08. frueh die Hapto-These gestorben.

⚠️ WAS DIESE MESSUNG NICHT SAGT.  Sie zeigt Zusammenhang, nicht Ursache -- AUSSER
   bei der Etikettprobe.  Fehlt kein Basis-Etikett, ist nichts verschwunden, und
   dann KANN der Verlust nicht im Bau liegen.  Das ist der harte Teil.

Gebrauch:  python harness/isomers_lost_zensus.py ARM_A ARM_B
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
from broken_regressed_austausch import _zeilen_nach_refcode     # noqa: E402
from union_additiv_zensus import _etikett_multiset              # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)


def _pz(a, b):
    return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("arm_a"); ap.add_argument("arm_b")
    ap.add_argument("--archiv-off", default="archive_unioniso10k_off")
    ap.add_argument("--archiv-on", default="archive_unioniso10k_on")
    # ⚠️ Die Archivvorgabe ist `unioniso10k`, die Arme sind FREI waehlbar.  Wer nur
    #    die Arme umstellt, laesst die Etikettprobe auf einem FREMDEN Paar laufen --
    #    sie findet die Refcodes dort und meldet trotzdem eine Zahl (01.09.2026 mir
    #    selbst passiert).  Deshalb warnt die Zeile unten, wenn Arm und Archiv nicht
    #    zusammenpassen; die Aggregate aus den Rows bleiben davon unberuehrt.
    ap.add_argument("--namen", action="store_true",
                    help="Tabelle der VERLIERER je System: gebaut/Frames/Theorie/CN "
                         "in beiden Armen -- ohne sie sieht man nur die Summe.")
    args = ap.parse_args()

    for _arm, _arc in ((args.arm_a, args.archiv_off), (args.arm_b, args.archiv_on)):
        if _arm.rsplit("_", 1)[0] not in _arc:
            print("[WARNUNG] Arm %s wird gegen Archiv %s geprueft -- passt das "
                  "nicht zusammen, ist die ETIKETTPROBE wertlos (die Aggregate "
                  "aus den Rows nicht)." % (_arm, _arc), file=sys.stderr)

    A = _zeilen_nach_refcode(args.arm_a)
    B = _zeilen_nach_refcode(args.arm_b)
    both = sorted(set(A) & set(B))
    if not both:
        print("KEIN Schnitt.", file=sys.stderr)
        return 2

    def g(d, k):
        v = d.get(k)
        return v if isinstance(v, (int, float)) else None

    verl, gew, gleich, ohne = [], [], 0, 0
    for rc in both:
        a, b = A[rc], B[rc]
        ia, ib = g(a, "n_isomers_built"), g(b, "n_isomers_built")
        if ia is None or ib is None:
            ohne += 1
            continue
        satz = (rc, ia, ib, g(a, "n_frames"), g(b, "n_frames"),
                g(a, "n_isomers_theory"), g(b, "n_isomers_theory"),
                g(a, "modal_metal_CN"), g(b, "modal_metal_CN"))
        if ib < ia:
            verl.append(satz)
        elif ib > ia:
            gew.append(satz)
        else:
            gleich += 1

    def _wuchs(m):
        return sum(1 for s in m if s[3] is not None and s[4] is not None and s[4] > s[3])

    def _theo(m):
        return sum(1 for s in m if s[5] is not None and s[6] is not None and s[6] != s[5])

    def _cn(m):
        return sum(1 for s in m if s[7] is not None and s[8] is not None and s[8] != s[7])

    L = ["=" * 78,
         "HAELT DAS MUSTER?  n_isomers_built ueber das ganze Paar",
         "   %s  ->  %s" % (args.arm_a, args.arm_b),
         "=" * 78, "",
         "  Systeme im Schnitt          %6d" % len(both),
         "  ohne Isomerzahl             %6d" % ohne,
         "  unveraendert                %6d" % gleich,
         "  VERLIERER (weniger Isomere) %6d" % len(verl),
         "  GEWINNER  (mehr Isomere)    %6d" % len(gew), "",
         "=" * 78,
         "DIE GEGENUEBERSTELLUNG -- eine Zahl ohne Gegenrichtung ist keine",
         "=" * 78,
         "  %-28s %14s %14s" % ("", "VERLIERER", "GEWINNER")]
    for name, fn in (("Manifold GEWACHSEN", _wuchs),
                     ("Theoriesatz VERAENDERT", _theo),
                     ("CN-Wahl GEKIPPT", _cn)):
        L.append("  %-28s %6d %s %6d %s"
                 % (name, fn(verl), _pz(fn(verl), len(verl)),
                    fn(gew), _pz(fn(gew), len(gew))))
    if args.namen and verl:
        # Die Summe sagt WIE VIELE, nicht WELCHE.  Zwei Verlierer koennen
        # dieselbe Zahl und verschiedene Wurzeln haben: kippt der CN, greift
        # `DELFIN_EYE_CN_VOTE_VALID_ONLY`; bleibt er stehen und die Theorie
        # bewegt sich trotzdem, ist es eine ZWEITE Wurzel und der Schalter
        # hilft dort nicht.  Ohne diese Spalte ist das nicht unterscheidbar.
        # DRITTE WURZEL, Code gelesen 01.09.2026: der Theoriesatz kommt NICHT aus
        # einer Abstimmung, sondern aus EINEM Frame -- `find_isomer_coverage.py:1212`
        # `spec_idx = next(k for k in range(n_frames) if ... len(donors_list[k]) == cn)`,
        # also der ERSTE Frame mit voller CN, ohne Gueltigkeitstor.  Aus ihm folgen
        # `groups0` und damit Zaehnigkeiten und Donoretiketten (:1276).  Wandert
        # `denticities` bei KONSTANTEM CN, hat der Spec-Frame gewechselt -- und das
        # ist weder von `CN_VOTE_VALID_ONLY` noch von `GEOM_VOTE_VALID_ONLY` erreichbar.
        L += ["", "  VERLIERER EINZELN  (gebaut | Frames | Theorie | CN | Zaehnigkeiten)",
              "  %-9s %9s %11s %11s %9s  %s"
              % ("Refcode", "gebaut", "Frames", "Theorie", "CN", "Wurzel")]
        for rc, ia, ib, fa, fb, ta, tb, ca, cb in sorted(verl):
            _cn_kippt = (ca is not None and cb is not None and ca != cb)
            _th_bewegt = (ta is not None and tb is not None and ta != tb)
            _da, _db = A[rc].get("denticities"), B[rc].get("denticities")
            _spec_weg = (_da is not None and _db is not None and _da != _db)
            if _cn_kippt:
                _w = "CN-Wahl"
            elif _spec_weg:
                _w = "SPEC-FRAME (Zaehnigkeit %s->%s)" % (_da, _db)
            elif (A[rc].get("geometry") != B[rc].get("geometry")
                    and A[rc].get("geometry") is not None):
                # `geom_key` ist der DRITTE Frame-Entscheid (`_pick_geometry`, :1259).
                # Bei gleicher CN und gleicher Zaehnigkeit aendert allein er den
                # Erwartungssatz -- T-4 und SP-4 tragen verschieden viele Isomere.
                _w = "GEOMETRIE (%s->%s)" % (A[rc].get("geometry"), B[rc].get("geometry"))
            elif _th_bewegt:
                _w = "Theorie ohne CN, Zaehnigkeit und Geometrie"
            else:
                _w = "weder noch"
            L.append("  %-9s %4s->%-4s %5s->%-5s %5s->%-5s %4s->%-4s  %s"
                     % (rc, ia, ib, fa, fb, ta, tb, ca, cb, _w))
        # DIE GEGENPROBE, DIE DAS AUGE SELBST VORSIEHT (eye.py:3715):
        #   "Faellt `n_isomers_built`, waehrend `n_isomers_realized_distinct` STEIGT,
        #    ist nichts verschwunden: der erwartete Satz hat sich bewegt."
        # `n_isomers_built` ist |realisiert ∩ ERWARTET| (find_isomer_coverage.py:1367),
        # also durch den wandernden Erwartungssatz GEFILTERT.
        # `n_isomers_realized_distinct` ist die UNGEFILTERTE Zahl aller gebauten
        # Fingerabdruecke.  Haelt sie, waehrend `built` faellt, misst der Sperrterm
        # die Erwartung und nicht den Bau.
        # 🔴 DER NENNER HAT ZWEI QUELLEN (eye.py, 01.09.2026 gelesen):
        #     :1701  status ok   n_iso  = icov["n_realized_in_expected"]   Isomerdetektor
        #     :1709  sonst       n_iso  = cc["n_built_distinct"]           ANDERER Zaehler
        #                        n_theory = cc["n_theory"]                 ANDERE Theorie
        #   `n_isomers_realized_distinct` kommt dagegen IMMER aus `icov` (:1688).
        #   Steht `gebaut` groesser als `realisiert alle`, ist das kein Widerspruch,
        #   sondern der Beweis, dass die beiden Zahlen aus VERSCHIEDENEN Quellen
        #   stammen -- und `dedup_method` sagt, aus welcher.  Kippt es zwischen den
        #   Armen, wechselt der Nenner die Quelle, und der Sprung hat mit Chemie
        #   nichts zu tun.  `loop.py:_iso_cov_pair` filtert genau darauf
        #   ("wo das Auge nicht entdoppeln konnte, ist es die ROHE Framezahl").
        L += ["", "  WELCHE QUELLE ZAEHLT?  (gebaut | realisiert-alle | dedup_method)",
              "  %-9s %14s %14s  %s" % ("Refcode", "gebaut", "realis. alle",
                                        "dedup_method off -> on")]
        for rc, ia, ib, *_ in sorted(verl):
            ra, rb = A[rc].get("n_isomers_realized_distinct"), B[rc].get("n_isomers_realized_distinct")
            da, db = A[rc].get("dedup_method"), B[rc].get("dedup_method")
            marke = "   <== QUELLE KIPPT" if da != db else ""
            L.append("  %-9s %6s->%-6s %6s->%-6s  %s -> %s%s"
                     % (rc, ia, ib, ra, rb, da, db, marke))
        # Der Erwartungssatz SELBST, nicht seine Groesse.  `expected_fingerprints`
        # sagt WELCHE Isomere dazukamen; `donor_elems`/`donor_types` kommen beide
        # aus dem Spec-Frame (:1236, :1231) und sind feiner als `denticities` --
        # gleiche Zaehnigkeit bei anderen Donoren ist moeglich und wird hier sichtbar.
        L += ["", "  WAS AM ERWARTUNGSSATZ ANDERS IST"]
        for rc, ia, ib, fa, fb, ta, tb, ca, cb in sorted(verl):
            _ea = set(A[rc].get("expected_fingerprints") or [])
            _eb = set(B[rc].get("expected_fingerprints") or [])
            # ⚠️ FEHLT das Feld in BEIDEN Armen, ist `None == None` wahr und liest
            #    sich als "GLEICH" -- eine Bestaetigung, die nie gemessen wurde.
            #    Diese Felder schreibt der Isomer-Detektor in seinen `rec`, die
            #    Augen-ZEILE fuehrt sie nicht.  Also: fehlend != gleich.
            def _vgl(k):
                _x, _y = A[rc].get(k), B[rc].get(k)
                if _x is None and _y is None:
                    return "NICHT IN DEN ZEILEN"
                return "GLEICH" if _x == _y else "%s->%s" % (_x, _y)
            L.append("  %-9s Donoren %s  Etiketten %s"
                     % (rc, _vgl("donor_elems"), _vgl("donor_types")))
            if not _ea and not _eb:
                L.append("            (Erwartungssatz nicht in den Zeilen)")
                continue
            _neu, _weg = sorted(_eb - _ea), sorted(_ea - _eb)
            L.append("            NEU %s" % (", ".join(map(str, _neu)) or "-"))
            L.append("            WEG %s" % (", ".join(map(str, _weg)) or "-"))
    L += ["", "=" * 78,
          "DER HARTE BELEG: ist bei den VERLIERERN etwas VERSCHWUNDEN?",
          "=" * 78]
    add = ums = unles = 0
    ums_namen = []
    for s in verl:
        rc = s[0]
        mo = _etikett_multiset(os.path.join(ERG, args.archiv_off, rc + ".xyz"))
        mn = _etikett_multiset(os.path.join(ERG, args.archiv_on, rc + ".xyz"))
        if mo is None or mn is None:
            unles += 1
            continue
        if sum(max(0, c - mn[k]) for k, c in mo.items()) == 0:
            add += 1
        else:
            ums += 1
            ums_namen.append(rc)
    ok = add + ums
    L.append("  Verlierer mit lesbaren Archiven   %5d  (nicht lesbar %d)" % (ok, unles))
    L.append("  davon STRENG ADDITIV (nichts weg) %5d   %s" % (add, _pz(add, ok)))
    L.append("  davon mit fehlenden Etiketten     %5d   %s" % (ums, _pz(ums, ok)))
    if ums_namen:
        L.append("    %s" % ", ".join(sorted(ums_namen)[:14]))
    L += ["", "=" * 78, "URTEIL", "=" * 78]
    if not verl:
        L.append("  Keine Verlierer -- der Term feuert auf diesem Paar nicht.")
    else:
        wv = _wuchs(verl) / len(verl)
        wg = (_wuchs(gew) / len(gew)) if gew else None
        L.append("  Verlierer auf Wachstum   %s" % _pz(_wuchs(verl), len(verl)))
        if wg is not None:
            L.append("  Gewinner  auf Wachstum   %s   <- die GEGENPROBE" % _pz(_wuchs(gew), len(gew)))
        L.append("")
        if ok and add / ok >= 0.9:
            L.append("  🔴 BEI %s DER VERLIERER FEHLT KEIN EINZIGES BASIS-ETIKETT." % _pz(add, ok))
            L.append("     Nichts ist verschwunden, der Manifold ist streng groesser -- und")
            L.append("     trotzdem zaehlt das Auge WENIGER Isomere.  Ein Verlust, bei dem")
            L.append("     nichts verlorengeht, sitzt in der ZAEHLUNG, nicht im Bau.")
        elif ok:
            L.append("  ⚠️ Nur %s der Verlierer sind streng additiv -- bei den uebrigen IST" % _pz(add, ok))
            L.append("     etwas verschwunden.  Dort misst der Term echten Schaden.")
        if wg is not None and abs(wv - wg) <= 0.15:
            L += ["", "  ⚠️ ABER WACHSTUM ERKLAERT NICHTS: Verlierer und Gewinner sitzen",
                  "     gleich oft darauf.  Es ist haeufig, nicht ursaechlich."]
    L += ["", "  ⚠️ Zusammenhang, nicht Ursache -- ausser bei der Etikettprobe: fehlt kein",
          "     Basis-Etikett, KANN der Verlust nicht im Bau liegen."]

    # ── DER NENNER, AUFGESCHLUESSELT NACH POLYEDER ──────────────────────────────
    # WOZU (01.09.2026).  `n_expected` ist im Mehrpolyeder-Zweig eine SUMME:
    #     find_isomer_coverage.py:1525-1532
    #         n_expected = 0
    #         for _g in _exp_by:  n_expected += _cap_by[_g]
    # Klassifiziert ein neu angehaengtes Frame in ein WEITERES Polyeder, waechst
    # der Nenner um dessen ganze Isomerzahl -- ohne dass sich am Molekuel etwas
    # aendert.  Das ist die konkrete Stelle hinter "die Theoriezahl wandert".
    # ⚠️ `polyhedra_considered` und `per_polyhedron` stehen im `rec` des Detektors
    #    und erreichen die AUGENZEILE NICHT (0 Vorkommen in den rows).  Deshalb
    #    wird der Detektor hier direkt gerufen, statt Zeilen zu lesen.
    if args.namen and verl:
        L2 = ["", "=" * 78, "DER NENNER JE POLYEDER (Detektor direkt gerufen)", "=" * 78]
        try:
            sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
            sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))
            from pathlib import Path as _P
            import find_isomer_coverage as _FIC
            for rc, *_ in sorted(verl):
                zeile = []
                for _arm, _arc in ((args.arm_a, args.archiv_off), (args.arm_b, args.archiv_on)):
                    p = _P(ERG) / _arc / (rc + ".xyz")
                    if not p.is_file():
                        zeile.append("(Archiv fehlt)")
                        continue
                    try:
                        r = _FIC.analyse_complex(p)
                    except Exception as exc:
                        zeile.append("FEHLER %s" % type(exc).__name__)
                        continue
                    zeile.append("exp=%s  poly=%s  je=%s"
                                 % (r.get("n_expected"),
                                    ",".join(r.get("polyhedra_considered") or []) or "-",
                                    {k: v.get("expected") for k, v in
                                     (r.get("per_polyhedron") or {}).items()}))
                L2.append("  %-9s OFF %s" % (rc, zeile[0] if zeile else "?"))
                L2.append("  %-9s ON  %s" % ("", zeile[1] if len(zeile) > 1 else "?"))
        except Exception as exc:
            L2.append("  [nicht ausgefuehrt] %s: %s" % (type(exc).__name__, exc))
        L += L2

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "isomers_lost_zensus_%s_%s.txt" % (args.arm_a, args.arm_b))
    try:
        open(ziel, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
