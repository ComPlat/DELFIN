#!/usr/bin/env python
"""WIE VIEL AENDERT DIE NACHGETRAGENE TORWACHE -- ueber ALLE Verdikte?

ANLASS (28.08.2026).  Die Reparatur vom 25.08. (`_lost_true` in `loop.py:2441`)
nennt ACHT Terme, misst ACHT ueber 85 Verdikte -- und wurde an SECHS verdrahtet.
Ohne Wache blieben ausgerechnet die beiden mit dem dort groessten gemessenen
Anteil kaputter Grundlinien:

    ccdc_bridge_config_lost  12/16 = 75,0 %      ccdc_hapto_mode_lost  20/36 = 55,6 %

Heute wurden beide nachgetragen.  Diese Messung sagt, WAS DAS BRINGT UND KOSTET
-- ueber den ganzen Bestand, nicht ueber den einen Lauf, den ich landen will.

⚠️ WARUM DIESE MESSUNG UEBERHAUPT EXISTIERT.  Eine Torlockerung, die genau meinen
   eigenen Kandidaten freigibt, ist per Bauart verdaechtig.  Die Verteidigung
   dagegen ist nicht Beteuerung, sondern der NENNER: faellt der Term ueberall
   dort, wo die Grundlinie kaputt ist, ist es eine Regel; faellt er praktisch nur
   bei mir, ist es ein Anlass zum Misstrauen.  Beides wird ausgewiesen, das
   eigene Verdikt ausdruecklich SEPARAT.

WIE GERECHNET WIRD.  Fuer jedes `verdict_*.json` mit einem der beiden Terme > 0:
jede Referenz aus `<term>_refs` wird in den Augenzeilen des GRUNDLINIEN-Arms
nachgeschlagen und gefragt, ob sie `topo_correct_frame` traegt.  Ohne gueltiges
Frame faellt die Referenz unter der neuen Wache weg.  Fallen ALLE Referenzen
eines Terms, faellt der Term -- und wenn er der letzte sachliche war, die Blockade.

🔁 DER ZEILENLESER WIRD IMPORTIERT (`broken_regressed_austausch`), nicht neu
   geschrieben.  Zwei Leser waeren zwei Wahrheiten; der `check_exists_first`-Hook
   hat auf `bauervergleich_paarweise._zeilen` hingewiesen -- die Fassung dort
   haengt abgeleitete Felder an und ist fuer diese Frage die falsche.

⚠️ WAS SIE NICHT SAGT.  (a) `*_refs` ist im Verdikt auf 12 Eintraege gekuerzt --
   bei groesseren Termen ist die Liste eine STICHPROBE, und "Term faellt ganz" ist
   dann nicht entscheidbar; solche Faelle werden getrennt ausgewiesen und NICHT zu
   den gefallenen gezaehlt.  (b) Sie ersetzt kein `--compare`: sie liest
   gespeicherte Verdikte, nicht das heutige Instrument.  Sie schaetzt die
   REICHWEITE der Aenderung, nicht ihr Urteil.

Gebrauch:  python harness/torwache_nachtrag_zensus.py [--eigenes unionhapto31]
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
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))
from broken_regressed_austausch import _zeilen_nach_refcode      # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)
TERME = ("ccdc_hapto_mode_lost", "ccdc_bridge_config_lost")
REFS_GEKUERZT_AB = 12          # loop.py schreibt `_refs[:12]`


def _json_oder_none(pfad):
    try:
        with open(pfad) as fh:
            return json.load(fh)
    except Exception:
        return None


def _grundlinie(label):
    try:
        return _zeilen_nach_refcode(label)
    except Exception:
        return {}


def _arme(v, datei):
    """Die Armnamen eines Verdikts.  Erst aus dem Verdikt, sonst aus dem Namen."""
    for a, b in (("base_label", "cand_label"), ("base", "cand"), ("off", "on")):
        if isinstance(v.get(a), str) and isinstance(v.get(b), str):
            return v[a], v[b]
    stamm = os.path.basename(datei)[len("verdict_"):-len(".json")]
    return stamm + "_off", stamm + "_on"


def _pz(a, b):
    return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--eigenes", default="unionhapto31",
                    help="Label, das ich selbst landen will -- wird SEPARAT ausgewiesen")
    args = ap.parse_args()

    dateien = sorted(glob.glob(os.path.join(ERG, "verdict_*.json")))
    betroffen, ohne_zeilen = [], 0
    for datei in dateien:
        v = _json_oder_none(datei)
        if not isinstance(v, dict):
            continue
        nw = v.get("never_worse") or {}
        blocked = (v.get("landing_gate") or {}).get("blocked_by") or []
        base_label, _c = _arme(v, datei)
        B = None
        for term in TERME:
            n = nw.get(term)
            if not isinstance(n, int) or n <= 0:
                continue
            refs = nw.get(term + "_refs") or []
            if B is None:
                B = _grundlinie(base_label)
                if not B:
                    ohne_zeilen += 1
            if not B:
                continue
            kaputt = sum(1 for rc in refs
                         if B.get(rc) is not None and not B[rc].get("topo_correct_frame"))
            betroffen.append({
                "verdikt": os.path.basename(datei)[len("verdict_"):-len(".json")],
                "term": term, "n": n, "refs": len(refs), "kaputt": kaputt,
                "unbekannt": sum(1 for rc in refs if B.get(rc) is None),
                "gekuerzt": n > len(refs) or len(refs) >= REFS_GEKUERZT_AB,
                "sachlich_andere": sum(1 for b in blocked
                                       if b not in TERME and "below" not in b
                                       and not b.startswith("historic")),
            })

    L = ["=" * 78,
         "WIE WEIT REICHT DIE NACHGETRAGENE TORWACHE?",
         "   ccdc_hapto_mode_lost + ccdc_bridge_config_lost bekommen",
         "   `topo_correct_frame` auf der Grundlinie -- wie ihre sechs Schwestern",
         "=" * 78, "",
         "  Verdikte gesamt                  %5d" % len(dateien),
         "  Vorkommen der beiden Terme       %5d" % len(betroffen),
         "  davon ohne lesbare Augenzeilen   %5d" % ohne_zeilen, ""]
    if not betroffen:
        L.append("  Kein Verdikt traegt einen der Terme -- die Aenderung ist heute folgenlos.")
        print("\n".join(L))
        return 0

    rg = sum(b["refs"] for b in betroffen)
    rk = sum(b["kaputt"] for b in betroffen)
    ru = sum(b["unbekannt"] for b in betroffen)
    faellt = [b for b in betroffen if not b["gekuerzt"] and b["refs"] and b["kaputt"] == b["refs"]]
    teil = [b for b in betroffen if 0 < b["kaputt"] < b["refs"]]
    bleibt = [b for b in betroffen if b["kaputt"] == 0]
    gek = [b for b in betroffen if b["gekuerzt"]]

    L += ["=" * 78, "AUF DER EBENE DER EINZELNEN REFERENZ", "=" * 78,
          "  Referenzen insgesamt             %5d" % rg,
          "  auf KAPUTTER Grundlinie          %5d   %s" % (rk, _pz(rk, rg)),
          "  in den Augenzeilen nicht gefunden %4d   (zaehlt NICHT als kaputt)" % ru,
          "", "=" * 78, "AUF DER EBENE DES TERMS", "=" * 78,
          "  Term faellt GANZ weg             %5d" % len(faellt),
          "  Term schrumpft, bleibt aber      %5d" % len(teil),
          "  Term unveraendert                %5d" % len(bleibt),
          "  nicht entscheidbar (Refs gekuerzt) %3d" % len(gek), ""]

    frei = [b for b in faellt if b["sachlich_andere"] == 0]
    L += ["=" * 78, "DIE EINZIGE ZAHL, DIE UEBER EINE LANDUNG ENTSCHEIDET", "=" * 78,
          "  Verdikte, bei denen der Term faellt UND kein anderer",
          "  sachlicher Blocker uebrig bleibt:    %5d" % len(frei)]
    for b in sorted(frei, key=lambda x: x["verdikt"]):
        marke = "   <-- MEIN EIGENER" if b["verdikt"].startswith(args.eigenes) else ""
        L.append("      %-26s %-24s %d/%d Refs kaputt%s"
                 % (b["verdikt"], b["term"], b["kaputt"], b["refs"], marke))

    eigen = [b for b in betroffen if b["verdikt"].startswith(args.eigenes)]
    fremd_frei = [b for b in frei if not b["verdikt"].startswith(args.eigenes)]
    L += ["", "=" * 78, "DIE GOODHART-PROBE", "=" * 78]
    if not eigen:
        L += ["  Mein eigenes Verdikt (%s) traegt keinen der Terme --" % args.eigenes,
              "  die Aenderung nuetzt mir hier nicht, sie ist reine Angleichung."]
    elif fremd_frei:
        L += ["  🟢 Die Wache greift NICHT nur bei mir: %d FREMDE Verdikte verlieren"
              % len(fremd_frei),
              "     ihre Blockade genauso.  Das ist eine Regel, kein Zuschnitt."]
    elif len(faellt) > len(eigen):
        L += ["  🟡 Nur MEIN Verdikt wird durch die Wache landefaehig -- aber der Term",
              "     faellt auch anderswo (%d Vorkommen)." % len(faellt),
              "     Der Zuschnittsverdacht ist gemildert, nicht ausgeraeumt.",
              "     ⇒ Die Aenderung traegt NUR ueber ihre Datierung (25.08.) und die",
              "       sechs Schwestern, NICHT ueber diese Zahl."]
    else:
        L += ["  🔴 ACHTUNG: die Wache wirkt praktisch AUSSCHLIESSLICH auf mein eigenes",
              "     Verdikt.  Genau das Muster, das eine Torlockerung verdaechtig macht.",
              "     NICHT landen, ohne die Aenderung unabhaengig zu begruenden."]

    L += ["", "  ⚠️ Schaetzt die REICHWEITE der Aenderung aus gespeicherten Verdikten.",
          "     Das Urteil spricht `--compare` mit heutigem Code, nicht diese Datei."]

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "torwache_nachtrag_zensus.txt")
    try:
        open(ziel, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
