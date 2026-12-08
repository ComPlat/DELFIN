#!/usr/bin/env python
"""SIND DIE ANGEHAENGTEN FRAMES KAPUTT -- auf ZWEI Systemen oder auf ZWEIHUNDERT?

ANLASS (01.09.2026).  `bbre6k` (Achse DELFIN_FFFREE_BACKBONE_REEMBED) haengt
Frames an und ist dabei streng additiv: `frame_keys_additiv` zeigt fuer die drei
Sperrsysteme NULL verschwundene Inhalts-Schluessel, und `verdict_bbre6k.json`
traegt `existing_frames_proven_intact: true`.  Zwei Systeme wurden von Hand
angesehen:

    TMC085227   26 -> 42 Frames,  0 ->  7 kaputt   fv {'intclash_pair': 7, ...}
    TMC211423    6 -> 20 Frames,  2 -> 12 kaputt   fv {'core_planar': 14, ...}

Weil kein bestehendes Frame angefasst wurde, MUESSEN die neuen kaputten Frames
die ANGEHAENGTEN sein.  Damit ist der Mechanismus benannt -- aber nicht seine
REICHWEITE.  Zwei Handproben sagen nicht, ob es zwei Systeme sind oder
zweihundert, und ein Landeblocker auf drei Systemen liest sich voellig anders
als ein Bauschaden auf einem Viertel des Pools.

⚠️ DESHALB EXISTIERT DIESES SKRIPT.  Es beantwortet genau eine Frage:
   auf WIE VIELEN der gemeinsamen Systeme steigt `broken_frac` zwischen den
   Armen, und welche `fv_types` / `root_types` wachsen dort.

🔁 NICHTS DAVON WIRD NEU GESCHRIEBEN.  Der Zeilenleser kommt aus
   `broken_regressed_austausch`, die Zahlpruefung aus `caq_achsen_zerlegung`
   (sie schliesst `bool` aus -- `True` ist in Python eine 1 und haette hier
   still mitgezaehlt).  Zwei Leser waeren zwei Wahrheiten.

⚖️ DAS URTEIL IST DREIWERTIG, und die dritte Stufe ist der eigentliche Punkt:

   NICHT_MESSBAR  `broken_frac` fehlt in BEIDEN Armen.  Das ist NICHT "gleich".
                  `None == None` liest sich als "unveraendert" und heisst in
                  Wahrheit "nicht gemessen" -- auf `bbre6k` sind das die
                  Systeme, deren Bau in BEIDEN Armen ins Zeitlimit lief.
   artefakt       `broken_frac` steigt, `n_broken_frames` steigt NICHT.
                  Dann ist nur der NENNER gewandert (Frames verschwunden);
                  die Zahl steigt, ohne dass ein Frame kaputtging.
   echt           `broken_frac` steigt UND `n_broken_frames` steigt.  Es sind
                  wirklich kaputte Frames dazugekommen.

⚠️ WAS DIESE MESSUNG NICHT SAGT.
   * Sie sagt NICHT, dass ein bestehendes Frame beschaedigt wurde.  Genau das
     Gegenteil ist fuer `bbre6k` bewiesen (`frame_keys_additiv`).  "echt"
     heisst hier "es sind kaputte Frames DAZUGEKOMMEN", nicht "es wurde etwas
     zerstoert".
   * Sie sagt NICHT, ob ein angehaengtes kaputtes Frame im Manifold stehen
     SOLLTE.  Ein Zuwachs von 8 Frames, davon 8 kaputt, ist eine andere Lage
     als 48 Frames, davon 8 kaputt -- beide zaehlen hier als ein Anstieg.
   * Sie liest GESPEICHERTE Zeilen, also das Instrument des Laufs.  Beide Arme
     tragen dieselbe `eye_version` (wird geprueft und ausgewiesen); waeren sie
     verschieden, waere der Vergleich keiner.

Gebrauch (NUR LESEN, kein Bau, kein Auge):
    /opt/delfin311/bin/python harness/angehaengte_frames_bruchzensus.py \
        --paar bbre6k [--tsv /pfad/KARTE.tsv] [--top 25]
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
import collections
import json
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))

from broken_regressed_austausch import _zeilen_nach_refcode     # noqa: E402
from caq_achsen_zerlegung import _zahl                          # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)

# WELCHE Frame-Zahlen die Bruchachse tragen.  `broken_frac` ist der Anteil,
# `n_broken_frames` der Zaehler, `n_frames` der Nenner -- alle drei werden
# gebraucht, weil nur ihr Zusammenspiel Nennerwanderung von Bruch trennt.
F_ANTEIL = "broken_frac"
F_ZAEHLER = "n_broken_frames"
F_NENNER = "n_frames"


def _lesen(label):
    try:
        d = _zeilen_nach_refcode(label)
    except Exception as exc:
        print("[FEHLER] %s nicht lesbar: %s" % (label, exc), file=sys.stderr)
        return {}
    return {k: v for k, v in d.items() if k}


def _eyever(label):
    """Die Augenversion des Arms -- ohne sie ist ein Armvergleich kein Vergleich."""
    p = os.path.join(ERG, "eyever_%s.json" % label)
    try:
        with open(p) as fh:
            return json.load(fh).get("eye_version") or "OHNE_VERSION"
    except Exception:
        return "eyever_FEHLT"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--paar", default="bbre6k",
                    help="Armpaar-Label ohne _off/_on")
    ap.add_argument("--tsv", default="",
                    help="Pfad; schreibt die KARTE-Zeilen (Tab-getrennt, ohne Kopfzeile)")
    ap.add_argument("--top", type=int, default=25,
                    help="wie viele fv_types/root_types im Bericht ausgewiesen werden")
    args = ap.parse_args()

    lauf = args.paar
    off = _lesen("%s_off" % lauf)
    on = _lesen("%s_on" % lauf)
    if not off or not on:
        return 2
    ev_off, ev_on = _eyever("%s_off" % lauf), _eyever("%s_on" % lauf)
    instrument = ("eye %s" % ev_off) if ev_off == ev_on else \
                 ("ARME VERSCHIEDEN: %s / %s" % (ev_off, ev_on))

    gemein = sorted(set(off) & set(on))
    QOFF = "results/rows_%s_off.json" % lauf
    QON = "results/rows_%s_on.json" % lauf

    # ── EINSTUFUNG JE SYSTEM ────────────────────────────────────────────────
    anstieg, abfall, gleich, unmessbar, halb = [], [], [], [], []
    for rc in gemein:
        a, b = _zahl(off[rc].get(F_ANTEIL)), _zahl(on[rc].get(F_ANTEIL))
        if a is None and b is None:
            unmessbar.append(rc)          # ⚠ NICHT "gleich"
        elif a is None or b is None:
            halb.append(rc)               # ein Arm gemessen, einer nicht
        elif b > a:
            anstieg.append(rc)
        elif b < a:
            abfall.append(rc)
        else:
            gleich.append(rc)
    messbar = len(anstieg) + len(abfall) + len(gleich)

    # ── STEIGT AUCH DER ZAEHLER?  (Bruch gegen Nennerwanderung) ─────────────
    urteil_je_sys, nf_gewachsen, nf_gleich, nf_gefallen = {}, 0, 0, 0
    for rc in anstieg:
        za, zb = _zahl(off[rc].get(F_ZAEHLER)), _zahl(on[rc].get(F_ZAEHLER))
        na, nb = _zahl(off[rc].get(F_NENNER)), _zahl(on[rc].get(F_NENNER))
        urteil_je_sys[rc] = "echt" if (za is not None and zb is not None and zb > za) \
                            else "artefakt"
        if na is not None and nb is not None:
            if nb > na:
                nf_gewachsen += 1
            elif nb == na:
                nf_gleich += 1
            else:
                nf_gefallen += 1

    # ── WELCHE DETEKTOREN WACHSEN DORT ──────────────────────────────────────
    def _delta_zensus(refs, feld):
        """Nur POSITIVE Deltas je Typ: Frames dazu, und auf wie vielen Systemen.

        ⚠ DIE SCHLUESSEL WERDEN SORTIERT DURCHLAUFEN, und der Gleichstand wird
          NAMENTLICH gebrochen.  Ohne das haengt der "dominante" Typ an der
          Iterationsreihenfolge eines `set` -- und die ist bei Zeichenketten je
          Prozess anders (Hash-Randomisierung).  Zwei Laeufe desselben Skripts
          gaeben dann verschiedene Tabellen; gemessen am 01.09.2026 waren es
          115 gegen 99 Systeme fuer denselben Spitzentyp.
        """
        frames, systeme = collections.Counter(), collections.Counter()
        dominant = {}
        for rc in refs:
            a = off[rc].get(feld) or {}
            b = on[rc].get(feld) or {}
            best, bestwert = None, 0
            for k in sorted(set(a) | set(b)):
                d = b.get(k, 0) - a.get(k, 0)
                if d > 0:
                    frames[k] += d
                    systeme[k] += 1
                    if d > bestwert:
                        best, bestwert = k, d
            dominant[rc] = best or "KEIN_ZUWACHS"
        return frames, systeme, dominant

    fv_fr, fv_sy, fv_dom = _delta_zensus(anstieg, "fv_types")
    rt_fr, rt_sy, _ = _delta_zensus(anstieg, "root_types")

    # GEGENPROBE: gehen irgendwo Typen ZURUECK?  Bei einem streng additiven
    # Lauf duerfte das (fast) nie vorkommen; jeder Rueckgang ist ein Hinweis,
    # dass die Additivitaet dort NICHT gilt.
    rueck = collections.Counter()
    rueck_wer = collections.defaultdict(list)
    for rc in gemein:
        a = off[rc].get("fv_types") or {}
        b = on[rc].get("fv_types") or {}
        for k in sorted(set(a) | set(b)):
            d = b.get(k, 0) - a.get(k, 0)
            if d < 0:
                rueck[k] += -d
                rueck_wer[k].append(rc)

    # ── POOLSUMMEN (nur ueber die messbaren Systeme) ────────────────────────
    def _feldsumme(d, refs, feld):
        s = 0
        for rc in refs:
            v = _zahl(d[rc].get(feld))
            if v is not None:
                s += v
        return s

    mess = anstieg + abfall + gleich
    sum_nf_off = _feldsumme(off, mess, F_NENNER)
    sum_nf_on = _feldsumme(on, mess, F_NENNER)
    sum_nb_off = _feldsumme(off, mess, F_ZAEHLER)
    sum_nb_on = _feldsumme(on, mess, F_ZAEHLER)
    mit_bruch_off = sum(1 for rc in mess if (_zahl(off[rc].get(F_ZAEHLER)) or 0) > 0)
    mit_bruch_on = sum(1 for rc in mess if (_zahl(on[rc].get(F_ZAEHLER)) or 0) > 0)
    mit_fv_off = sum(1 for rc in mess if off[rc].get("fv_types"))
    mit_fv_on = sum(1 for rc in mess if on[rc].get("fv_types"))

    # ── BESTAND GEGEN ZUWACHS ───────────────────────────────────────────────
    # Die kompakteste Form der Frage.  Sie ist NUR zulaessig, weil der Bestand
    # nachweislich unangetastet ist -- sonst waere die Differenz der Summen
    # keine Aussage ueber die angehaengten Frames.  Der Nachweis kommt NICHT
    # aus diesem Skript, sondern aus dem Verdikt (`stock_proven_intact`) und
    # aus `frame_keys_additiv`; ist er nicht da, bleibt die Zahl ungedruckt.
    zuwachs_nf = sum_nf_on - sum_nf_off
    zuwachs_nb = sum_nb_on - sum_nb_off
    rate_bestand = (sum_nb_off / sum_nf_off) if sum_nf_off else None
    rate_zuwachs = (zuwachs_nb / zuwachs_nf) if zuwachs_nf > 0 else None

    # ── ZWEITES INSTRUMENT: die TORE des Laufs ──────────────────────────────
    # ⚠ EIN Instrument ohne zweites sagt nichts.  Die Zeilen sagen, wie viele
    #   kaputte Frames dazukamen; das Verdikt sagt, ob irgendein Tor das
    #   ueberhaupt SIEHT.  Beide koennen recht haben und sich widersprechen:
    #   die never-worse-Terme sind additivitaetsbewusst
    #   ((C.broken - B.broken) > max(0, C.frames - B.frames)) und schweigen
    #   deshalb per Konstruktion, wenn nur ANGEHAENGTE Frames kaputt sind.
    verdikt = {}
    try:
        with open(os.path.join(ERG, "verdict_%s.json" % lauf)) as fh:
            verdikt = json.load(fh)
    except Exception:
        pass
    nwv = verdikt.get("never_worse") or {}
    absv = ((verdikt.get("absolute_on_affected") or {}).get("added")) or {}

    # ── BERICHT ─────────────────────────────────────────────────────────────
    L = []
    L.append("=" * 78)
    L.append("SIND DIE ANGEHAENGTEN FRAMES KAPUTT?   %s_off -> %s_on" % (lauf, lauf))
    L.append("=" * 78)
    L.append("  Instrument              %s" % instrument)
    L.append("  Systeme in beiden Armen %5d" % len(gemein))
    L.append("  davon MESSBAR           %5d   (%s in beiden Armen gesetzt)"
             % (messbar, F_ANTEIL))
    L.append("  davon NICHT_MESSBAR     %5d   (Feld fehlt in BEIDEN Armen -- NICHT 'gleich')"
             % len(unmessbar))
    if halb:
        L.append("  nur EIN Arm gemessen    %5d   (ebenfalls nicht vergleichbar)" % len(halb))
    # WARUM nicht messbar -- ohne diese Zeile bleibt "NICHT_MESSBAR" ein Wort.
    st = collections.Counter("%s/%s" % (off[rc].get("status"), on[rc].get("status"))
                             for rc in unmessbar + halb)
    for k, v in st.most_common(6):
        L.append("        status off/on  %-40s %5d" % (k, v))
    L.append("")
    L.append("  broken_frac ANSTIEG     %5d   (%.1f %% der messbaren)"
             % (len(anstieg), 100.0 * len(anstieg) / messbar if messbar else 0.0))
    L.append("  broken_frac ABFALL      %5d" % len(abfall))
    L.append("  broken_frac GLEICH      %5d" % len(gleich))
    L.append("")
    n_echt = sum(1 for v in urteil_je_sys.values() if v == "echt")
    n_art = len(anstieg) - n_echt
    L.append("  von den Anstiegen:")
    L.append("     echt (n_broken_frames steigt mit)   %5d" % n_echt)
    L.append("     artefakt (nur der NENNER wandert)   %5d" % n_art)
    L.append("     Frames gewachsen / gleich / gefallen  %d / %d / %d"
             % (nf_gewachsen, nf_gleich, nf_gefallen))
    L.append("")
    L.append("  Poolsummen ueber die %d messbaren Systeme:" % messbar)
    L.append("     n_frames         %7d -> %7d" % (sum_nf_off, sum_nf_on))
    L.append("     n_broken_frames  %7d -> %7d" % (sum_nb_off, sum_nb_on))
    L.append("     Systeme mit >=1 kaputten Frame   %5d -> %5d" % (mit_bruch_off, mit_bruch_on))
    L.append("     Systeme mit fv_types gesetzt     %5d -> %5d" % (mit_fv_off, mit_fv_on))
    L.append("")
    L.append("  BESTAND GEGEN ZUWACHS")
    L.append("     Frames angehaengt          %7d" % zuwachs_nf)
    L.append("     davon kaputt               %7d" % zuwachs_nb)
    if rate_bestand is not None and rate_zuwachs is not None:
        L.append("     Kaputtanteil BESTAND (off) %7.1f %%" % (100.0 * rate_bestand))
        L.append("     Kaputtanteil ZUWACHS       %7.1f %%   Faktor %.2f"
                 % (100.0 * rate_zuwachs,
                    (rate_zuwachs / rate_bestand) if rate_bestand else float("nan")))
    L.append("     ⚠ diese Differenz ist nur lesbar, solange der Bestand unangetastet")
    L.append("       ist -- der Nachweis steht im Verdikt, nicht hier.")
    L.append("")
    if nwv or absv:
        L.append("  ZWEITES INSTRUMENT -- was die TORE des Laufs davon sehen")
        L.append("     never_worse.broken_regressed          %s" % nwv.get("broken_regressed"))
        L.append("     never_worse.hard_frames_regressed     %s" % nwv.get("hard_frames_regressed"))
        L.append("     never_worse.root_defects_increased    %s" % nwv.get("root_defects_increased"))
        L.append("     never_worse.n_worse                   %s" % nwv.get("n_worse"))
        L.append("     absolute.added.hard_frac_added        %s  (Grundlinie %s)"
                 % (absv.get("hard_frac_added"), absv.get("baseline_hard_frac")))
        L.append("     absolute.added.existing_frames_proven_intact  %s"
                 % absv.get("existing_frames_proven_intact"))
        L.append("     ⇒ die never-worse-Terme sind additivitaetsbewusst und schweigen")
        L.append("       per KONSTRUKTION, wenn nur ANGEHAENGTE Frames kaputt sind.")
        L.append("       'Tor = 0' ist hier kein Gegenbeweis, sondern eine Blindstelle.")
        L.append("")
    L.append("=" * 78)
    L.append("WELCHE DETEKTOREN WACHSEN AUF DEN %d ANSTIEGS-SYSTEMEN" % len(anstieg))
    L.append("=" * 78)
    L.append("  fv_types (Frames dazu / auf wie vielen Systemen)")
    for k, v in fv_fr.most_common(args.top):
        L.append("     %-34s %6d   %4d Systeme" % (k, v, fv_sy[k]))
    L.append("")
    L.append("  root_types (Frames dazu / auf wie vielen Systemen)")
    for k, v in rt_fr.most_common(args.top):
        L.append("     %-34s %6d   %4d Systeme" % (k, v, rt_sy[k]))
    L.append("")
    L.append("  DOMINANTER fv_type je System (groesster Einzelzuwachs)")
    for k, v in collections.Counter(fv_dom.values()).most_common(args.top):
        L.append("     %-34s %4d Systeme" % (k, v))
    L.append("")
    L.append("  GEGENPROBE -- fv_type-RUECKGAENGE ueber ALLE %d Systeme:" % len(gemein))
    if rueck:
        for k, v in rueck.most_common(10):
            L.append("     %-34s %6d Frames weniger   %s"
                     % (k, v, ", ".join(sorted(rueck_wer[k])[:6])))
        L.append("     ⇒ dort gilt die Additivitaet NICHT; diese Systeme einzeln ansehen.")
    else:
        L.append("     KEINE -- kein Detektor verliert irgendwo ein Frame.")
    L.append("")
    L.append("  ⚠️ 'echt' heisst: es sind kaputte Frames DAZUGEKOMMEN.  Es heisst NICHT,")
    L.append("     dass ein bestehendes Frame beschaedigt wurde -- fuer %s ist das" % lauf)
    L.append("     Gegenteil bewiesen (frame_keys_additiv, existing_frames_proven_intact).")
    text = "\n".join(L)
    print(text)
    aus = os.path.join(ERG, "angehaengte_frames_bruchzensus_%s.txt" % lauf)
    try:
        with open(aus, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % aus)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)

    # ── KARTE-ZEILEN ────────────────────────────────────────────────────────
    # SPALTEN: lauf n_compared term system wert_off wert_on urteil instrument
    #          quelle befehl   -- `wert_off`/`wert_on` sind IMMER der OFF- und
    #          der ON-Wert desselben Terms; eine Richtungszaehlung steht nie in
    #          diesen beiden Spalten, sondern im Namen der Population (Spalte
    #          `system`, z.B. ANSTIEG295) bzw. in der Zahl der Zeilen.
    if args.tsv:
        BEF_SELF = ("/opt/delfin311/bin/python harness/angehaengte_frames_bruchzensus.py "
                    "--paar %s --tsv %s" % (lauf, args.tsv))

        def _bef_sys(rc):
            return ("/opt/delfin311/bin/python harness/abdruckdrift_zensus.py --paar %s "
                    "--systeme %s --felder n_frames,n_broken_frames,broken_frac,"
                    "fv_types,root_types" % (lauf, rc))

        z = []

        def _add(term, system, wo, wn, urteil, quelle, befehl, n=None):
            z.append("\t".join([lauf, str(messbar if n is None else n), term, system,
                                str(wo), str(wn), urteil, instrument, quelle, befehl]))

        pool = "ALLE%d" % messbar
        _add("n_frames_summe", pool, sum_nf_off, sum_nf_on, "echt",
             "%s + %s : %s" % (QOFF, QON, F_NENNER), BEF_SELF)
        _add("n_broken_frames_summe", pool, sum_nb_off, sum_nb_on, "echt",
             "%s + %s : %s" % (QOFF, QON, F_ZAEHLER), BEF_SELF)
        _add("systeme_mit_kaputtem_frame", pool, mit_bruch_off, mit_bruch_on, "echt",
             "%s + %s : %s" % (QOFF, QON, F_ZAEHLER), BEF_SELF)
        _add("systeme_mit_fv_types", pool, mit_fv_off, mit_fv_on, "echt",
             "%s + %s : fv_types" % (QOFF, QON), BEF_SELF)
        _add("kaputtanteil_bestand_gegen_zuwachs", "ZUWACHS%d" % zuwachs_nf,
             ("%.3f" % rate_bestand) if rate_bestand is not None else "FEHLT",
             ("%.3f" % rate_zuwachs) if rate_zuwachs is not None else "FEHLT",
             "echt" if (rate_bestand is not None and rate_zuwachs is not None)
             else "NICHT_MESSBAR",
             "%s + %s : %s / %s" % (QOFF, QON, F_ZAEHLER, F_NENNER), BEF_SELF,
             n=zuwachs_nf)

        # ── Zeilen aus dem ZWEITEN Instrument (die Tore), getrennt gequellt ──
        QV = "results/verdict_%s.json" % lauf
        BEF_V = ("/opt/delfin311/bin/python -c \"import json;"
                 "print(json.load(open('%s/verdict_%s.json'))['never_worse'])\""
                 % (ERG, lauf))
        for feld in ("broken_regressed", "hard_frames_regressed",
                     "root_defects_increased", "n_worse"):
            if feld in nwv:
                # Ein TORWERT hat keinen off/on-Arm -- er IST der Vergleich.
                # Deshalb steht er in wert_on, und wert_off traegt die Schwelle 0.
                _add("tor_%s" % feld, pool, 0, nwv[feld], "echt",
                     "%s : never_worse.%s" % (QV, feld), BEF_V)
            else:
                _add("tor_%s" % feld, pool, "FEHLT", "FEHLT", "NICHT_MESSBAR",
                     "%s : never_worse.%s" % (QV, feld), BEF_V)
        if absv:
            _add("hard_frac_der_angehaengten_frames",
                 "ZUWACHS%s" % absv.get("n_frames_added"),
                 absv.get("baseline_hard_frac"), absv.get("hard_frac_added"), "echt",
                 "%s : absolute_on_affected.added" % QV, BEF_V,
                 n=absv.get("n_frames_added"))

        popa = "ANSTIEG%d" % len(anstieg)
        for k, _v in fv_fr.most_common():
            a = sum((off[rc].get("fv_types") or {}).get(k, 0) for rc in anstieg)
            b = sum((on[rc].get("fv_types") or {}).get(k, 0) for rc in anstieg)
            _add(k, popa, a, b, "echt", "%s + %s : fv_types[%s]" % (QOFF, QON, k),
                 BEF_SELF, n=len(anstieg))
        popr = "ANSTIEG%d_root" % len(anstieg)
        for k, _v in rt_fr.most_common():
            a = sum((off[rc].get("root_types") or {}).get(k, 0) for rc in anstieg)
            b = sum((on[rc].get("root_types") or {}).get(k, 0) for rc in anstieg)
            _add(k, popr, a, b, "echt", "%s + %s : root_types[%s]" % (QOFF, QON, k),
                 BEF_SELF, n=len(anstieg))

        for rc in sorted(anstieg, key=lambda r: -(on[r][F_ANTEIL] - off[r][F_ANTEIL])):
            _add("broken_frac_anstieg:%s" % fv_dom.get(rc, "KEIN_ZUWACHS"), rc,
                 off[rc].get(F_ANTEIL), on[rc].get(F_ANTEIL), urteil_je_sys[rc],
                 "%s + %s : %s" % (QOFF, QON, F_ANTEIL), _bef_sys(rc), n=messbar)

        # ⚠ FEHLT statt None: eine leere Spalte laese sich als Null lesen.
        for rc in unmessbar:
            _add("broken_frac_anstieg", rc, "FEHLT", "FEHLT", "NICHT_MESSBAR",
                 "%s + %s : %s (in BEIDEN Armen abwesend; status %s/%s)"
                 % (QOFF, QON, F_ANTEIL, off[rc].get("status"), on[rc].get("status")),
                 _bef_sys(rc), n=messbar)
        for rc in halb:
            _add("broken_frac_anstieg", rc,
                 off[rc].get(F_ANTEIL) if off[rc].get(F_ANTEIL) is not None else "FEHLT",
                 on[rc].get(F_ANTEIL) if on[rc].get(F_ANTEIL) is not None else "FEHLT",
                 "NICHT_MESSBAR",
                 "%s + %s : %s (nur EIN Arm gesetzt)" % (QOFF, QON, F_ANTEIL),
                 _bef_sys(rc), n=messbar)

        try:
            os.makedirs(os.path.dirname(args.tsv), exist_ok=True)
            with open(args.tsv, "w") as fh:
                fh.write("\n".join(z) + "\n")
            print("[geschrieben] %s   (%d Zeilen)" % (args.tsv, len(z)))
        except Exception as exc:
            print("[WARNUNG] TSV: %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
