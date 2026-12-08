#!/usr/bin/env python
"""FEUERT `poly_type_lost`, OBWOHL DER MANIFOLD DIE KRISTALLFORM NOCH BAUT?

ANLASS (28.08.2026, Nachtrunde).  `poly_type_lost {TMC085180, TMC034834}` war der letzte
nie geoeffnete Sperrterm des Landepfads.  Aufgemacht:

    TMC085180   3 -> 22 Frames   poly_build  OC-6 Oktaeder     -> TPR-6 trig. Prisma
    TMC034834   2 -> 66 Frames   poly_build  SPY-5 quadr. Pyr. -> TBP-5 trig. Bipyr.
    beide:   poly_ccdc unveraendert  ·  poly_match = TRUE in BEIDEN Armen

DER BEFUND STEHT IM AUGE SELBST (`eye.py:1566-1587`).  Die Schleife rechnet ZWEI
Groessen ueber dieselben Frames:

    poly_match  = "IRGENDEIN realistischer Frame realisiert die Kristallform"  (:1584)
                  -> additiv sicher: Frames hinzufuegen kann es nur wahr machen
    poly_build  = "die Form des kristallNAECHSTEN EINEN Frames"                (:1583)
                  -> EINZELANKER: ein anderer naechster Frame, ein anderes Etikett

Und das Tor (`loop.py:2299`) liest **`poly_build`**, nicht `poly_match`.  Der
Kommentar bei :1560 nennt die Absicht woertlich -- *"The floor's INTENT is 'does
the manifold REALISE the crystal polyhedron?' ... no longer punishes adding the
right isomer"*, datiert 16.07. mit eigener Messung (3/1000). Die Absicht steht im
Baum, `poly_match` setzt sie um, das Tor greift auf das Anzeigefeld.

⚠️ ZWEI SYSTEME SIND KEIN NENNER.  Diese Messung fragt es ueber ALLE Verdikte mit
   beiden Zeilendateien.

DIE GEGENPROBE, ohne die die Zahl nichts wert waere: wie viele Sperrungen sind
ECHT, also `poly_match` faellt mit?  Bleibt der Term dort stehen, ist er kein
kaputter Term, sondern ein Term mit falschem Ableser -- ein Unterschied, der
ueber "reparieren" gegen "abschaffen" entscheidet.

⚠️ WAS SIE NICHT SAGT.  Sie liest gespeicherte Zeilen und rechnet den Term nach
   DERSELBEN Bedingung wie `loop.py:2299` -- aber sie ist nicht `--compare`.  Sie
   schaetzt die Reichweite einer moeglichen Aenderung, sie spricht kein Urteil.

Gebrauch:  python harness/polytyp_einzelanker_zensus.py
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

import glob
import json
import os
import sys

sys.path.insert(0, _paper_path("MANTA2/harness", workspace=True))
from broken_regressed_austausch import _zeilen_nach_refcode      # noqa: E402

ERG = _paper_path("MANTA2/results", workspace=True)


def _pz(a, b):
    return "%5.1f %%" % (100.0 * a / b) if b else "  n/a"


def main() -> int:
    treffer, echt, kein_verlust, unklar = [], [], [], []
    paare = 0
    for datei in sorted(glob.glob(os.path.join(ERG, "verdict_*.json"))):
        lab = os.path.basename(datei)[len("verdict_"):-len(".json")]
        try:
            with open(datei) as fh:
                v = json.load(fh)
        except Exception:
            continue
        if not isinstance(v, dict):
            continue
        if not isinstance((v.get("never_worse") or {}).get("poly_type_lost"), int):
            continue
        try:
            B = _zeilen_nach_refcode(lab + "_off")
            C = _zeilen_nach_refcode(lab + "_on")
        except Exception:
            continue
        if not B or not C:
            continue
        paare += 1
        # WORTGLEICH die Bedingung aus loop.py:2299 -- kein Nachbau nach Gefuehl.
        for rc, b in B.items():
            c = C.get(rc)
            if not c:
                continue
            if not (b.get("poly_build") and b.get("poly_ccdc")
                    and c.get("poly_build") and c.get("poly_ccdc")
                    and b.get("topo_correct_frame")):
                continue
            if b["poly_build"] != b["poly_ccdc"] or c["poly_build"] == c["poly_ccdc"]:
                continue
            satz = (lab, rc, b["poly_build"], c["poly_build"], c.get("poly_match"),
                    b.get("n_frames"), c.get("n_frames"))
            treffer.append(satz)
            if c.get("poly_match") is True:
                kein_verlust.append(satz)
            elif c.get("poly_match") is None:
                unklar.append(satz)
            else:
                echt.append(satz)

    L = ["=" * 78,
         "FEUERT `poly_type_lost`, OBWOHL DER MANIFOLD DIE KRISTALLFORM NOCH BAUT?",
         "   Tor liest `poly_build` (Einzelanker) -- `poly_match` (additiv) steht daneben",
         "=" * 78, "",
         "  Verdikt-Paare mit beiden Zeilendateien  %5d" % paare,
         "  Sperrungen insgesamt                    %5d" % len(treffer), ""]
    if not treffer:
        L.append("  Der Term feuert auf keinem lesbaren Paar -- heute folgenlos.")
        print("\n".join(L))
        return 0

    L += ["=" * 78, "DIE AUFTEILUNG -- und die Gegenrichtung steht daneben", "=" * 78,
          "  poly_match bleibt TRUE (nichts verloren)  %5d   %s"
          % (len(kein_verlust), _pz(len(kein_verlust), len(treffer))),
          "  poly_match faellt MIT (echter Verlust)    %5d   %s   <- die GEGENPROBE"
          % (len(echt), _pz(len(echt), len(treffer))),
          "  poly_match unbestimmt (None)             %5d   %s"
          % (len(unklar), _pz(len(unklar), len(treffer))), ""]

    L += ["=" * 78, "DIE FORMENPAARE, auf denen der Umschlag sitzt", "=" * 78]
    paarzaehler = {}
    for _l, _rc, ba, bb, _m, _f0, _f1 in treffer:
        k = "%s -> %s" % (ba, bb)
        paarzaehler[k] = paarzaehler.get(k, 0) + 1
    for k, n in sorted(paarzaehler.items(), key=lambda x: -x[1])[:10]:
        L.append("  %5d  %s" % (n, k))

    L += ["", "=" * 78, "WAECHST DER MANIFOLD DABEI?  (Einzelanker-Signatur)", "=" * 78]
    def _gew(m):
        return sum(1 for s in m if isinstance(s[5], int) and isinstance(s[6], int) and s[6] > s[5])
    L += ["  kein Verlust, Manifold gewachsen  %5d von %d   %s"
          % (_gew(kein_verlust), len(kein_verlust), _pz(_gew(kein_verlust), len(kein_verlust))),
          "  echter Verlust, Manifold gewachsen %5d von %d   %s   <- die GEGENPROBE"
          % (_gew(echt), len(echt), _pz(_gew(echt), len(echt)))]

    L += ["", "=" * 78, "URTEIL", "=" * 78]
    q = len(kein_verlust) / len(treffer)
    if q >= 0.9:
        L += ["  🔴 BEI %s DER SPERRUNGEN BAUT DER MANIFOLD DIE KRISTALLFORM WEITER."
              % _pz(len(kein_verlust), len(treffer)),
              "     Der Term ist nicht falsch -- sein ABLESER ist es.  `poly_match`",
              "     beantwortet dieselbe Frage additiv-sicher und liegt in derselben",
              "     Schleife.  ⇒ reparieren, nicht abschaffen."]
    elif q <= 0.3:
        L += ["  ✅ Die Sperrungen sind ueberwiegend ECHT -- der Einzelanker ist hier",
              "     kein tragendes Problem.  Die zwei Landefaelle bleiben Einzelfaelle."]
    else:
        L += ["  ⚠️ GEMISCHT (%s ohne Verlust).  Ein pauschaler Wechsel auf `poly_match`"
              % _pz(len(kein_verlust), len(treffer)),
              "     wuerde auch ECHTE Sperrungen aufheben.  Nicht ohne Einzelfallpruefung."]

    L += ["", "  ⚠️ Rechnet den Term aus gespeicherten Zeilen nach derselben Bedingung wie",
          "     `loop.py:2299`.  Sie schaetzt Reichweite -- das Urteil spricht `--compare`."]

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "polytyp_einzelanker_zensus.txt")
    try:
        open(ziel, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
