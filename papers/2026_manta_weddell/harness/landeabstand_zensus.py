#!/usr/bin/env python
"""WIE NAH WAR DIE KAMPAGNE WIRKLICH AN EINER LANDUNG?

ANLASS (Nutzer, 28.08.2026): *„viele sind doch nur ganz knapp nicht gelandet,
oder?"* -- eine Behauptung mit Nenner, also messbar statt erinnerbar.

DIE MESSUNG.  Jedes `verdict_*.json` traegt `landing_gate.blocked_by`, eine LISTE
der Terme, die die Landung verhindert haben.  Gezaehlt wird ihre LAENGE.

⚠️ ABER EINE KLEINE BLOCKERZAHL IST NOCH KEINE NAEHE.  Ein Lauf auf 44 Systemen
   kann gar nicht landen -- `sample_below_5000` und `affected_below_100` sind
   selbst Blocker, und sie sind mit einer groesseren Stichprobe zu heilen, nicht
   mit besserer Konstruktion.  Deshalb wird JEDER Lauf in zwei Zahlen zerlegt:

       SACHLICHE Blocker   Terme ueber Konstruktion/Qualitaet
       FORMALE  Blocker    sample_below_5000, affected_below_100,
                           historic_ref_not_set, historic_unmeasurable, ...

   ⇒ "Knapp dran" heisst: WENIGE SACHLICHE Blocker UND eine Stichprobe, die
     gross genug ist.  Alles andere ist eine Sonde, kein Landekandidat.

⚠️ WAS DIESE MESSUNG NICHT SAGT.  Sie liest die Verdikte, WIE SIE GESCHRIEBEN
   WURDEN.  Viele stammen von einem aelteren Instrument (Zeitlimit-Abzug,
   n_intersection, HIST6K und die Herkunftsreparatur kamen spaeter).  Die Zahlen
   sind damit eine MOMENTAUFNAHME der Verdikte, keine Aussage darueber, wie
   dieselben Laeufe heute gelesen wuerden.  Genau das steht im Ergebnis dabei.

Gebrauch:  python harness/landeabstand_zensus.py [--min-stichprobe 5000]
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
import glob
import json
import os

ERG = _paper_path("MANTA2/results", workspace=True)

# Terme, die NICHTS ueber die Konstruktion sagen -- sie sagen etwas ueber den
# UMFANG der Messung oder ueber eine fehlende Referenz.
#
# ⚠️ KORRIGIERT 31.08.2026: `affected_below_` STAND HIER UND GEHOERT NICHT HIERHER.
#    Die Begruendung oben ("mit einer groesseren Stichprobe zu heilen") gilt fuer
#    `sample_below_` -- fuer `affected_below_` gilt sie NICHT.  `affected` ist die
#    Zahl der Systeme, die der Mechanismus ueberhaupt anfasst; sie haengt an seiner
#    REICHWEITE, nicht am Pool.  Ein Hebel mit 0,77 % Reichweite hat auf 6000
#    Systemen 44 betroffene und auf 10000 immer noch 77 -- die Schwelle 100 bleibt
#    unerreicht.  Das ist eine Aussage ueber den HEBEL, nicht ueber die Messung.
#
#    Der Fehler war nicht harmlos: `stereoff6k` erschien dadurch als der EINZIGE
#    landefaehige Lauf mit <= 3 sachlichen Blockern -- also als das, was der
#    Kampagne am naechsten an eine Landung kam.  Sein Tor sagt aber
#    `affected_ok: false, n_affected: 44`.  Er kann nicht landen, und der Zensus
#    hat den Grund weggeraeumt, statt ihn zu zeigen.
FORMAL = ("sample_below_", "historic_ref_not_set",
          "historic_unmeasurable", "compared_below_", "n_compared_below")

# Eigene Klasse: nicht Konstruktion, aber auch nicht Formsache.
REICHWEITE = ("affected_below_",)


def _formal(term):
    return any(term.startswith(p) or p in term for p in FORMAL)


def _reichweite(term):
    return any(term.startswith(p) or p in term for p in REICHWEITE)


def _stichprobe(v):
    """Groesse der geurteilten Menge -- der Reihe nach das, was da ist."""
    for pfad in (("landing_gate", "sample", "n_compared"),
                 ("landing_gate", "sample", "n_pool"),
                 ("never_worse", "n_compared"),
                 ("never_worse", "n_intersection")):
        cur = v
        for k in pfad:
            if not isinstance(cur, dict) or k not in cur:
                cur = None
                break
            cur = cur[k]
        if isinstance(cur, int):
            return cur
    return None


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--min-stichprobe", type=int, default=5000,
                    help="ab welcher Stichprobe ein Lauf ueberhaupt landen KANN")
    args = ap.parse_args()

    zeilen = []
    for f in sorted(glob.glob(os.path.join(ERG, "verdict_*.json"))):
        try:
            v = json.load(open(f))
        except Exception:
            continue
        lg = v.get("landing_gate") or {}
        bl = lg.get("blocked_by")
        if not isinstance(bl, list) or not bl:
            continue
        lab = os.path.basename(f)[len("verdict_"):-len(".json")]
        sach = [t for t in bl if not _formal(t) and not _reichweite(t)]
        form = [t for t in bl if _formal(t)]
        reich = [t for t in bl if _reichweite(t)]
        # Die betroffene Zahl direkt aus dem Tor, nicht aus dem Termtext geraten.
        naff = ((lg.get("sample") or {}).get("n_affected"))
        zeilen.append((len(sach), _stichprobe(v), lab, sach, form, reich, naff))

    if not zeilen:
        print("Keine Verdikte mit Blockerliste gefunden.")
        return 2

    # ⚠️ LANDEFAEHIG BRAUCHT BEIDES (korrigiert 31.08.).  Bis heute pruefte diese
    #    Zeile nur die Stichprobe.  Das Tor verlangt aber auch `n_affected >= 100`,
    #    und dieser Term ist KEINE Formsache -- er beschreibt die Reichweite des
    #    Hebels.  `stereoff6k` stand deshalb als einziger "landefaehiger" Lauf mit
    #    <= 3 sachlichen Blockern da, obwohl sein Tor `affected_ok: false` sagt.
    gross = [z for z in zeilen
             if (z[1] or 0) >= args.min_stichprobe and not z[5]]
    reichw = [z for z in zeilen
              if (z[1] or 0) >= args.min_stichprobe and z[5]]
    klein = [z for z in zeilen if (z[1] or 0) < args.min_stichprobe]

    L = []
    L.append("=" * 78)
    L.append("WIE NAH WAR DIE KAMPAGNE AN EINER LANDUNG?")
    L.append("=" * 78)
    L.append("")
    L.append("  Verdikte mit Blockerliste        %4d" % len(zeilen))
    L.append("  Stichprobe >= %-5d UND Reichweite  %4d   <- ueberhaupt landefaehig"
             % (args.min_stichprobe, len(gross)))
    L.append("  Stichprobe gross, REICHWEITE zu klein %4d   <- Hebel zu schmal"
             % len(reichw))
    L.append("  Stichprobe kleiner               %4d   <- Sonden, koennen NICHT landen"
             % len(klein))
    L.append("")
    L.append("=" * 78)
    L.append("DIE LANDEFAEHIGEN, nach SACHLICHEN Blockern (formale abgezogen)")
    L.append("=" * 78)
    if gross:
        L.append("  %-24s %8s %6s  %s" % ("LAUF", "n", "sachl", "Terme"))
        for z in sorted(gross):
            L.append("  %-24s %8s %6d  %s"
                     % (z[2], z[1], z[0], ", ".join(z[3])[:52] or "-"))
    else:
        L.append("  KEINER.  Kein Verdikt ist zugleich gross genug UND breit genug.")
    L.append("")
    L.append("=" * 78)
    L.append("GROSSE STICHPROBE, ABER REICHWEITE UNTER 100 -- der Hebel ist zu schmal")
    L.append("=" * 78)
    L.append("  %-24s %8s %6s %6s  %s"
             % ("LAUF", "n", "betrf", "sachl", "Terme"))
    for z in sorted(reichw)[:16]:
        L.append("  %-24s %8s %6s %6d  %s"
                 % (z[2], z[1], z[6] if z[6] is not None else "?", z[0],
                    ", ".join(z[3])[:44] or "-"))
    if len(reichw) > 16:
        L.append("  ... und %d weitere" % (len(reichw) - 16))
    L.append("")
    L.append("=" * 78)
    L.append("DIE KNAPPEN, DIE ES NICHT SIND: <=3 sachliche Blocker, aber zu klein")
    L.append("=" * 78)
    _knapp = [z for z in klein if z[0] <= 3]
    L.append("  %-24s %8s %6s  %s" % ("LAUF", "n", "sachl", "Terme"))
    for z in sorted(_knapp)[:14]:
        L.append("  %-24s %8s %6d  %s"
                 % (z[2], z[1] if z[1] is not None else "?", z[0],
                    ", ".join(z[3])[:52] or "-"))
    L.append("  ... %d von %d kleinen Laeufen haben <=3 sachliche Blocker"
             % (len(_knapp), len(klein)))
    L.append("")
    L.append("=" * 78)
    L.append("URTEIL")
    L.append("=" * 78)
    if not gross:
        L.append("  🔴 KEIN Verdikt ist zugleich GROSS GENUG, BREIT GENUG und knapp.")
        L.append("     Die niedrigen Blockerzahlen stehen auf SONDEN oder auf Hebeln,")
        L.append("     die zu wenige Systeme anfassen -- beides kann nicht landen,")
        L.append("     egal wie sauber es ist.")
        L.append("     ⇒ 'viele waren knapp dran' haelt der Messung NICHT stand.")
    else:
        _nah = [z for z in gross if z[0] <= 3]
        L.append("  landefaehig UND <=3 sachliche Blocker: %d von %d"
                 % (len(_nah), len(gross)))
        for z in sorted(_nah):
            L.append("     %-22s n=%-7s betroffen=%-6s %d sachlich: %s"
                     % (z[2], z[1], z[6], z[0], ", ".join(z[3])))
    L.append("")
    L.append("  ⚠️ MOMENTAUFNAHME DER VERDIKTE, nicht der Laeufe.  Viele wurden mit")
    L.append("     einem AELTEREN Instrument geschrieben -- Zeitlimit-Abzug,")
    L.append("     n_intersection, HIST6K und die Herkunftsreparatur kamen spaeter.")
    L.append("     Wie dieselben Laeufe HEUTE gelesen wuerden, sagt nur `--compare`.")

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "landeabstand_zensus.txt")
    try:
        with open(ziel, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
