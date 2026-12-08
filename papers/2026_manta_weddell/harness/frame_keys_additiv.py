#!/usr/bin/env python
"""WURDE ETWAS ZERSTOERT ODER NUR ANGEHAENGT? -- auf INHALTSEBENE, nicht am Namen.

ANLASS (01.09.2026).  `mirrleg6k` ist der beste Landekandidat der Kampagne
(1639 betroffen, 8 Sperrer, cap 0:0, Isomere auf 48 Systemen GEWONNEN).  Zwei
seiner acht Sperrer, `TMC000003` und `TMC226271`, tragen GLEICH ZWEI Terme
(`hard_frames_regressed` und `ligand_quality_regressed`).

`broken_regressed_austausch.py` hat sie bis zur Etikettprobe gebracht:

    TMC000003   Frames +1  kaputt +2   Etiketten ANDERS (nur Basis 1, nur Kandidat 1)
    TMC226271   Frames +1  kaputt +2   Etiketten ANDERS (nur Basis 1, nur Kandidat 1)

Also AUSTAUSCH -- und dort endet jenes Werkzeug ausdruecklich, mit der richtigen
Warnung: *"Ein Austausch, der ein GUTES Frame durch ein kaputtes ersetzt, IST eine
Verschlechterung."*  Ein anderes ETIKETT sagt noch nicht, dass ein anderer
INHALT dasteht: wird derselbe Frame von `stereo_*` nach `mirror_*` umbenannt,
meldet die Etikettprobe "Austausch", obwohl sich kein Atom bewegt hat.

DAS TRENNENDE INSTRUMENT LIEGT SEIT DEM 28.08. IN DEN ZEILEN UND HATTE BIS HEUTE
KEINEN LESER.  `eye.py:3723` schreibt je System:

    frame_keys          sortierte Inhalts-Schluessel je Frame (Rundung 0,1)
    frame_keys_digest   Kurzabdruck derselben Liste
    frame_key_round     die Rundung, ohne die die Liste nicht interpretierbar ist

Der Kommentar dort nennt den Zweck woertlich: *"damit das Tor 'wurde etwas
ZERSTOERT?' von 'wurde etwas ANGEHAENGT?' unterscheiden kann, ohne Archive zu
lesen."*  Genau das tut diese Messung.

DAS URTEIL JE SYSTEM, ohne Ermessensspielraum:
    nur_basis == 0   ->  STRENG ADDITIV AM INHALT.  Kein Frame verschwunden,
                         keiner veraendert.  Was der Term dann meldet, ist eine
                         Aussage ueber die AUSWAHL, nicht ueber Zerstoerung.
    nur_basis  > 0   ->  INHALT WEG.  Der Term hat recht, hier ist etwas
                         verschwunden oder verschoben worden.

⚠️ WAS DIESE MESSUNG NICHT SAGT.  "Streng additiv" heisst NICHT "der Kandidat ist
   gut".  Angehaengte Frames koennen kaputt sein, und ein Manifold, der um lauter
   kaputte Frames waechst, ist schlechter geworden -- nur eben nicht durch
   ZERSTOERUNG.  Die Frage "sind die NEUEN Frames brauchbar" ist eine andere und
   wird hier nicht beantwortet.

⚠️ UND DIE RUNDUNG IST TEIL DES URTEILS.  Die Schluessel sind auf 0,1 A gerundet.
   Zwei Frames, die sich um weniger unterscheiden, sind hier GLEICH.  Wer feiner
   fragen will, braucht die Archive, nicht diese Spalte.

🔴 WAS `nur_basis > 0` NICHT AUFLOEST -- und das gehoert neben jede solche Zahl:
   ein fehlender Schluessel ist mit ZWEI Lagen vereinbar.
       (a) das Frame wurde ENTFERNT
       (b) das Frame wurde BEWEGT (> 0,1 A), sein Schluessel ist damit ein anderer
   Die Spalte allein trennt das nicht.  Fuer das Urteil ueber einen
   Verschlechterungs-Term ist es hier ausnahmsweise egal: BEIDE Lagen sind
   "ein bestehendes Frame wurde angefasst", und genau das behauptet der Term.
   Fuer die Frage "wieviele Frames hat der Manifold verloren" ist es NICHT egal --
   dort waere (b) kein Verlust.  Wer die Trennung braucht, muss die Archive lesen.
   Umgekehrt ist `nur_basis == 0` eindeutig: dann wurde KEIN Basis-Frame angefasst.

🔁 Der Zeilenleser wird aus `broken_regressed_austausch` IMPORTIERT, nicht neu
   geschrieben -- zwei Leser waeren zwei Wahrheiten.

Gebrauch:  python harness/frame_keys_additiv.py BASIS KANDIDAT [--systeme RC,RC]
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

ERG = _paper_path("MANTA2/results", workspace=True)


def _keys(zeile):
    """Die Inhalts-Schluessel eines Systems als Multiset-Zaehler.

    MULTISET, nicht Menge: zwei identische Frames sind zwei Frames.  Wer hier
    `set()` nimmt, sieht ein verschwundenes Duplikat nicht -- und genau das
    waere ein verlorener Konformer.
    """
    fk = zeile.get("frame_keys")
    if not isinstance(fk, list):
        return None
    aus = {}
    for k in fk:
        aus[str(k)] = aus.get(str(k), 0) + 1
    return aus


def _fehl(a, b):
    """Wieviele Vorkommen aus a fehlen in b (Multiset-Differenz)."""
    return sum(max(0, n - b.get(k, 0)) for k, n in a.items())


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("basis"); ap.add_argument("kandidat")
    ap.add_argument("--systeme", default="",
                    help="Kommaliste von Refcodes; leer = ALLE gemeinsamen")
    args = ap.parse_args()

    A = _zeilen_nach_refcode(args.basis)
    B = _zeilen_nach_refcode(args.kandidat)
    beide = sorted(set(A) & set(B))
    if args.systeme:
        wunsch = [s.strip() for s in args.systeme.split(",") if s.strip()]
        fehlend = [s for s in wunsch if s not in set(beide)]
        beide = [s for s in wunsch if s in set(beide)]
        if fehlend:
            print("[WARNUNG] nicht im Schnitt beider Arme: %s" % ", ".join(fehlend),
                  file=sys.stderr)
    if not beide:
        print("KEIN Schnitt.", file=sys.stderr)
        return 2

    L = ["=" * 78,
         "ZERSTOERT ODER ANGEHAENGT?  frame_keys-Multiset je System",
         "   %s  ->  %s" % (args.basis, args.kandidat),
         "=" * 78, ""]

    ohne = add = weg = 0
    zeilen = []
    for rc in beide:
        ka, kb = _keys(A[rc]), _keys(B[rc])
        if ka is None or kb is None:
            ohne += 1
            continue
        nur_a, nur_b = _fehl(ka, kb), _fehl(kb, ka)
        na, nb = sum(ka.values()), sum(kb.values())
        if nur_a == 0:
            add += 1
            urteil = "STRENG ADDITIV"
        else:
            weg += 1
            urteil = "INHALT WEG (%d)" % nur_a
        zeilen.append((rc, na, nb, nur_a, nur_b, urteil))

    if args.systeme or len(zeilen) <= 40:
        L.append("  %-9s %7s %7s %9s %9s  %s"
                 % ("Refcode", "Frames", "->", "nur Basis", "nur Kand", "Urteil"))
        for rc, na, nb, nur_a, nur_b, urteil in zeilen:
            L.append("  %-9s %7d %7d %9d %9d  %s" % (rc, na, nb, nur_a, nur_b, urteil))
        L.append("")

    ges = add + weg
    L += ["=" * 78, "URTEIL", "=" * 78,
          "  Systeme mit Schluesseln      %5d   (ohne Spalte %d)" % (ges, ohne),
          "  STRENG ADDITIV am Inhalt     %5d   %s"
          % (add, "%5.1f %%" % (100.0 * add / ges) if ges else "  n/a"),
          "  INHALT WEG                   %5d   %s"
          % (weg, "%5.1f %%" % (100.0 * weg / ges) if ges else "  n/a"), ""]
    if ges and weg == 0:
        L += ["  🔑 KEIN EINZIGER INHALTS-SCHLUESSEL IST VERSCHWUNDEN.",
              "     Kein Frame wurde entfernt und keiner veraendert (Rundung 0,1).",
              "     Was ein Verschlechterungs-Term hier meldet, ist eine Aussage",
              "     ueber die AUSWAHL oder die ZAEHLUNG -- nicht ueber Zerstoerung."]
    elif weg:
        L += ["  ⚠️ Auf %d System(en) fehlen Inhalts-Schluessel der Basis." % weg,
              "     Dort ist wirklich etwas weg; der Term hat auf diesen recht."]
    L += ["",
          "  ⚠️ 'Streng additiv' heisst NICHT 'gut': angehaengte Frames koennen",
          "     kaputt sein.  Diese Messung trennt ZERSTOERUNG von ZUWACHS,",
          "     sie bewertet den Zuwachs nicht."]

    text = "\n".join(L)
    print(text)
    ziel = os.path.join(ERG, "frame_keys_additiv_%s_%s.txt" % (args.basis, args.kandidat))
    try:
        open(ziel, "w").write(text + "\n")
        print("\n[geschrieben] %s" % ziel)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc, file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
