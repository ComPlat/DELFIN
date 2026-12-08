"""EIN GEBUENDELTES FLAG ISOLIEREN, OHNE EINEN NEUEN LAUF ZU FAHREN.

Wenn Lauf A mit `--on X` und Lauf B mit `--on X,Y` auf DEMSELBEN Pool gefahren
sind, dann ist der Vergleich ihrer ON-Arme die Wirkung von Y allein -- und ihre
OFF-Arme muessen byte-identisch sein, weil beide der nackte Champion sind.

    A_off  vs  B_off   ->  A/A-KONTROLLE.  Weichen sie ab, ist der ganze
                           Vergleich ungueltig (verschiedene Baeume, verschiedene
                           Vorgaben, verschiedener Instrumentenjahrgang).
    A_on   vs  B_on    ->  die Wirkung von Y, ISOLIERT.

Gebaut 03.09.2026 fuer pairgate6k (REEMBED+PAIR_GATE) gegen bbre6k (REEMBED).
Die Vorregistrierung von pairgate6k haengt an genau einer Zahl -- ob das Tor
ueberhaupt etwas verwirft -- und auf der 24er-Sonde war sie NULL.  Diese Datei
beantwortet das auf dem TEILBAU, Tage vor dem Verdikt.

⚠️ Der Teilbau ist eine ehrliche Teilmenge, kein Verdikt: er deckt die ersten
   ~71 % der Poolreihenfolge.  Systeme, die nur weiter hinten liegen, sind
   NICHT gemessen -- die Zeile sagt, wie viele das sind.
ℹ️ Gelesen wird mit `parse_multiframe_xyz`, dem KANONISCHEN Leser des Auges.
   `_strukturen` ist nur ein Schluesselzieher darauf, kein zweiter Zerleger --
   `harness/spiegel_isometrie.py` und `weddell/tools/h_geometry.py` haben je
   einen eigenen Leser, und genau das soll hier nicht ein drittes Mal passieren.

    python3 harness/flagisolation.py bbre6k pairgate6k [RC ...]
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

import hashlib
from collections import Counter
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "weddell/detectors"))
from find_isomer_coverage import parse_multiframe_xyz  # noqa: E402

R = Path(_paper_path("MANTA2/results", workspace=True))


def _md5(p):
    return hashlib.md5(p.read_bytes()).hexdigest()


def _strukturen(p, genau=True):
    """Strukturschluessel je Frame, reihenfolgefrei vergleichbar.

    ⚠️ VORGABE IST EXAKT.  Am 01.09. ist mir ein Befund an genau dieser Stelle
       gefallen: gerundet auf 3 Stellen verschmolzen TMC053006 9 -> 8 und TMC151948
       27 -> 26 Frames, und der engste Abstand zweier WIRKLICH verschiedener
       Basisframes war 5,5e-05 A -- unter jeder Rundungsbreite, die ich fuer
       harmlos gehalten hatte.  Wer hier rundet, kann "Framemenge identisch"
       drucken, wo Frames verschmolzen wurden.
    """
    if genau:
        return [tuple((a[0], a[1], a[2], a[3]) for a in atome)
                for _kopf, atome in parse_multiframe_xyz(p)]
    return [tuple((a[0], round(a[1], 4), round(a[2], 4), round(a[3], 4))
                  for a in atome)
            for _kopf, atome in parse_multiframe_xyz(p)]


def _arm(label, arm):
    d = R / ("archive_%s_%s" % (label, arm))
    return {p.stem: p for p in d.glob("*.xyz")} if d.is_dir() else {}


def _vergleich(A, B, la, lb, titel, tief):
    gem = sorted(set(A) & set(B))
    print("\n=== %s ===" % titel)
    print("%s n=%d   %s n=%d   gemeinsam n=%d   nur %s: %d   nur %s: %d"
          % (la, len(A), lb, len(B), len(gem), la, len(set(A) - set(B)),
             lb, len(set(B) - set(A))))
    if not gem:
        return []
    gleich, anders = [], []
    for rc in gem:
        (gleich if _md5(A[rc]) == _md5(B[rc]) else anders).append(rc)
    print("byte-identisch: %d von %d (%.2f %%)   abweichend: %d"
          % (len(gleich), len(gem), 100.0 * len(gleich) / len(gem), len(anders)))
    if not tief or not anders:
        return anders
    # WAS genau ist anders: Frames dazu, weg, oder nur getauscht?
    # ⚠️ MULTIMENGE, nicht Menge: `set()` schluckt Duplikate, und ein Lauf, der
    #    ein Frame ZWEIMAL statt einmal fuehrt, saehe damit identisch aus.
    zu = weg = nur_ordnung = mit_dubletten = 0
    weg_rcs = []
    for rc in anders:
        fa, fb = _strukturen(A[rc]), _strukturen(B[rc])
        ca, cb = Counter(fa), Counter(fb)
        if len(ca) != len(fa) or len(cb) != len(fb):
            mit_dubletten += 1
        if ca == cb:
            nur_ordnung += 1
        else:
            n_weg = sum((ca - cb).values())
            if sum((cb - ca).values()):
                zu += 1
            if n_weg:
                weg += 1
                weg_rcs.append((rc, len(fa), len(fb), n_weg))
    print("davon:  Frames NUR in %s (= %s hat sie ENTFERNT): %d" % (la, lb, weg))
    print("        Frames NUR in %s (= %s hat ANGEHAENGT):   %d" % (lb, lb, zu))
    print("        identische Framemenge, nur Reihenfolge/Format: %d" % nur_ordnung)
    print("        (Systeme mit Frame-Dubletten in einem der Arme: %d)"
          % mit_dubletten)
    if weg_rcs:
        print("  die entfernenden (rc, Frames %s -> %s, entfernt):" % (la, lb))
        for r in sorted(weg_rcs, key=lambda x: -x[3])[:12]:
            print("    %-8s %3d -> %3d   %d Frames weg" % r)
    return anders


def _netto(la, lb, nur=None):
    """HEILT DAS TOR SELEKTIV, ODER KASSIERT ES DEN MECHANISMUS GANZ?

    Der Unterschied entscheidet, ob das Tor zu breit ist:

        Vollkassierung   netto == 0 bei angehaengt > 0
                         -> der Lauf ist auf diesem System wieder der Champion.
                            Nie schlechter, aber auch nie besser: die Zeile
                            gewinnt dort NICHTS und kann den Term nur dadurch
                            loswerden, dass sie den Mechanismus aufgibt.
        Selektive Heilung  0 < netto < angehaengt
                         -> genau das, wofuer das Tor gebaut ist.

    Jeder Lauf wird gegen SEINEN EIGENEN off-Arm gerechnet -- die beiden
    off-Arme sind in 5 Systemen inhaltlich verschieden, ein gemeinsamer
    Nenner waere dort falsch.
    """
    Aoff, Aon = _arm(la, "off"), _arm(la, "on")
    Boff, Bon = _arm(lb, "off"), _arm(lb, "on")
    gem = sorted(set(Aoff) & set(Aon) & set(Boff) & set(Bon))
    if nur is not None:
        gem = [rc for rc in gem if rc in nur]
    print("\n=== HEILUNG ODER KASSIERUNG (alle vier Arme, n=%d) ===" % len(gem))
    kl = {"Tor still": [], "Vollkassierung": [], "selektive Heilung": [],
          "Tor entfernt mehr als der Mechanismus anhaengt": [],
          "Mechanismus haengt nichts an": []}
    for rc in gem:
        a0, a1 = Counter(_strukturen(Aoff[rc])), Counter(_strukturen(Aon[rc]))
        b0, b1 = Counter(_strukturen(Boff[rc])), Counter(_strukturen(Bon[rc]))
        angeh = sum((a1 - a0).values())
        netto = sum((b1 - b0).values())
        weg = sum((a1 - b1).values())
        z = (rc, angeh, netto, weg)
        if not angeh:
            kl["Mechanismus haengt nichts an"].append(z)
        elif not weg:
            kl["Tor still"].append(z)
        elif netto == 0:
            kl["Vollkassierung"].append(z)
        elif netto < angeh:
            kl["selektive Heilung"].append(z)
        else:
            kl["Tor entfernt mehr als der Mechanismus anhaengt"].append(z)
    for k, v in kl.items():
        print("%-48s %5d" % (k, len(v)))
    for k in ("selektive Heilung", "Vollkassierung",
              "Tor entfernt mehr als der Mechanismus anhaengt"):
        if kl[k]:
            print("\n  %s -- (rc, %s haengt an, netto bleibt, Tor entfernt):"
                  % (k, la))
            for r in sorted(kl[k], key=lambda x: -x[3])[:15]:
                print("    %-8s angehaengt %3d   netto %3d   entfernt %3d" % r)
    return kl


def _zuwachs(label, ziele):
    """JE SYSTEM: ist der Zuwachs neue Geometrie oder eine Kopie?

    Die Frage, die TMC044209 entscheidet.  Seine Polyeder-Mehrheit kippte bei
    "48 neue gegen 33 alte" Frames -- eine Kopie darf in einer Mehrheit aber
    nicht mitstimmen, sonst ist der Entscheid mit gefuellten Stimmzetteln
    gekippt.
    """
    Aoff, Aon = _arm(label, "off"), _arm(label, "on")
    print("\n=== ZUWACHS JE SYSTEM in %s ===" % label)
    print("%-8s %7s %7s %7s %7s %7s   %s"
          % ("rc", "off", "on", "neu", "davon", "Dubl.", "Urteil"))
    print("%-8s %7s %7s %7s %7s %7s"
          % ("", "Frames", "Frames", "Frames", "Kopien", "im on"))
    for rc in ziele:
        if rc not in Aoff or rc not in Aon:
            print("%-8s fehlt in einem Arm" % rc)
            continue
        f0, f1 = _strukturen(Aoff[rc]), _strukturen(Aon[rc])
        c0, c1 = Counter(f0), Counter(f1)
        neu = c1 - c0
        n_neu = sum(neu.values())
        # Eine "Kopie" ist ein neu angehaengtes Frame, dessen Geometrie im
        # off-Arm SCHON vorkam -- also kein neuer Punkt im Manifold.
        kopien = sum(v for k, v in neu.items() if k in c0)
        print("%-8s %7d %7d %7d %7d %7d   %s"
              % (rc, len(f0), len(f1), n_neu, kopien, len(f1) - len(c1),
                 "ZUWACHS IST NUR KOPIE" if n_neu and kopien == n_neu
                 else ("%d %% Kopien" % round(100.0 * kopien / n_neu)
                       if n_neu else "kein Zuwachs")))


def _dubletten(label):
    """EXAKTE DUBLETTEN JE ARM ZAEHLEN.

    Aufgefallen 03.09.2026 als Nebenbefund: beim Umstellen von Menge auf
    MULTImenge fiel mein eigener Befund ("792 Systeme nur umsortiert") -- und
    der Grund war, dass 805 von 1359 abweichenden Systemen exakte Dubletten
    fuehren.  Eine Dublette ist keine Geometrie mehr, aber sie zaehlt in
    `n_frames`, in jedem Bruch (`broken_frac`, `hart_frac`) und in jeder
    Mehrheitsabstimmung (cn, geom_key, poly_build) mit.

    ⚠️ Die Frage, die das entscheidet: stehen die Dubletten schon im CHAMPION
       (dann ist die Entdopplung selbst undicht) oder erst im ON-Arm (dann
       haengt der Mechanismus Kopien an und gewinnt eine Reichweite, die keine
       neue Geometrie ist)?
    """
    print("\n=== EXAKTE DUBLETTEN in %s ===" % label)
    for arm in ("off", "on"):
        A = _arm(label, arm)
        if not A:
            print("%-4s kein Archiv" % arm)
            continue
        n_sys = n_dub_sys = n_dub = n_frames = 0
        schlimmste = []
        for rc, p in A.items():
            f = _strukturen(p)
            c = Counter(f)
            d = len(f) - len(c)
            n_sys += 1
            n_frames += len(f)
            if d:
                n_dub_sys += 1
                n_dub += d
                schlimmste.append((rc, len(f), d))
        print("%-4s Systeme %d   Frames %d   mit Dubletten %d (%.1f %%)   "
              "Dublettenframes %d (%.2f %% aller Frames)"
              % (arm, n_sys, n_frames, n_dub_sys, 100.0 * n_dub_sys / max(1, n_sys),
                 n_dub, 100.0 * n_dub / max(1, n_frames)))
        for z in sorted(schlimmste, key=lambda x: -x[2])[:8]:
            print("      %-8s %3d Frames, davon %3d Dubletten" % z)


if __name__ == "__main__":
    la, lb = sys.argv[1], sys.argv[2]
    if "--zuwachs" in sys.argv:
        _zuwachs(la, [a for a in sys.argv[2:] if a.isupper() and len(a) >= 6])
        sys.exit(0)
    if "--dubletten" in sys.argv:
        _dubletten(la)
        sys.exit(0)
    if "--netto" in sys.argv:
        _netto(la, lb)
        sys.exit(0)
    if "--arme" in sys.argv:
        # DIE ARME EINES EINZIGEN LAUFS gegeneinander.  Beantwortet, auf wie
        # vielen Systemen das Auge ueberhaupt urteilt, OHNE dass sich die
        # Framemenge geaendert hat -- dort kann kein Sperrterm einen echten
        # Manifold-Unterschied meinen, nur eine Anker- oder Reihenfolgefolge.
        _vergleich(_arm(la, "off"), _arm(la, "on"), la + "_off", la + "_on",
                   "DIE BEIDEN ARME VON %s" % la, tief=True)
        sys.exit(0)
    ziele = sys.argv[3:]
    _vergleich(_arm(la, "off"), _arm(lb, "off"), la + "_off", lb + "_off",
               "A/A-KONTROLLE: beide sind der nackte Champion", tief=True)
    _vergleich(_arm(la, "on"), _arm(lb, "on"), la + "_on", lb + "_on",
               "ISOLIERTE WIRKUNG des zusaetzlichen Flags", tief=True)
    if ziele:
        print("\n=== die vorregistrierten Zielsysteme ===")
        Aon, Bon = _arm(la, "on"), _arm(lb, "on")
        for rc in ziele:
            if rc not in Bon:
                print("%-8s noch nicht in %s_on gebaut" % (rc, lb))
            elif rc not in Aon:
                print("%-8s fehlt in %s_on" % (rc, la))
            else:
                ca, cb = Counter(_strukturen(Aon[rc])), Counter(_strukturen(Bon[rc]))
                n_weg = sum((ca - cb).values())
                print("%-8s Frames %d -> %d   entfernt %d   angehaengt %d   %s"
                      % (rc, sum(ca.values()), sum(cb.values()), n_weg,
                         sum((cb - ca).values()),
                         "TOR HAT GEFEUERT" if n_weg else "Tor still"))
