"""WELCHES Frame unterscheidet sich, wenn die ETIKETTEN gleich sind?

Gebraucht 04.09.2026 fuer `torngatemini`/TMC170547: die Etikettenmengen beider
Arme waren zeichengleich und die FRAMEmengen nicht -- also traegt ein Frame
dieselbe Bezeichnung und andere Koordinaten.  Ein Etikettenvergleich (`diff`
ueber die Kopfzeilen) sieht das NICHT und meldet "kein Unterschied", wo einer
ist.  Genau daran waere mir der Befund entglitten.

ℹ️ Gelesen wird mit `parse_multiframe_xyz`, dem kanonischen Leser des Auges.
   Koordinaten EXAKT, keine Rundung -- am 03.09. hat mich eine Rundung auf 1e-4
   schon einen Befund gekostet.

    python3 harness/framediff.py <a.xyz> <b.xyz>
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "weddell/detectors"))
from find_isomer_coverage import parse_multiframe_xyz  # noqa: E402


def _nach_etikett(pfad):
    """Etikett -> Liste der Frame-Strukturen (ein Etikett kann mehrfach da sein)."""
    aus = {}
    for kopf, atome in parse_multiframe_xyz(Path(pfad)):
        teile = kopf.split()
        aus.setdefault(teile[-1] if teile else "", []).append(
            tuple((a[0], a[1], a[2], a[3]) for a in atome))
    return aus


if __name__ == "__main__":
    A, B = _nach_etikett(sys.argv[1]), _nach_etikett(sys.argv[2])
    print("Etiketten: A=%d  B=%d  gemeinsam=%d"
          % (len(A), len(B), len(set(A) & set(B))))
    n = 0
    for lab in sorted(set(A) | set(B)):
        a, b = A.get(lab, []), B.get(lab, [])
        if a != b:
            n += 1
            print("  UNTERSCHIED  %-50s A=%d  B=%d%s"
                  % (lab, len(a), len(b),
                     "   GLEICHE ANZAHL, ANDERE KOORDINATEN"
                     if len(a) == len(b) else ""))
    print("abweichende Etiketten: %d" % n)
