"""FEUERT DAS TOR AUF DEN SYSTEMEN, DIE ES HEILEN SOLL?

Die Vorregistrierung von pairgate6k sagt: das Tor muss TMC211423 und TMC085227
reparieren -- die zwei Systeme, an denen bbre6k haengt, weil BACKBONE_REEMBED
dort KAPUTTE Frames anhaengt (broken_frac 0,000 -> 0,167 und 0,333 -> 0,600,
Aufgabe #22).  Beide liegen auf Poolzeile 5750 und 4670 und sind noch nicht
gebaut.

Warten muss man darauf trotzdem nicht.  bbre6k hat seine Augenzeilen seit
01.09., also ist bekannt, WELCHE Systeme kaputte Frames dazubekommen haben --
und ob das Tor auf genau denen feuert, steht im Teilbau von pairgate6k.  Das
ist die bedingte Rate P(Tor feuert | Mechanismus haengt Kaputtes an), und sie
ist die eigentliche Vorhersage fuer TMC211423 und TMC085227.

⚠️ Eine unbedingte Rate waere hier irrefuehrend: das Tor feuert auf 12,6 % der
   Reichweite, aber die Sperrsysteme sind keine Zufallsstichprobe der
   Reichweite -- sie sind ausgewaehlt worden, WEIL dort Kaputtes ankam.
   Genau diese Bedingung muss in die Zahl.
ℹ️ Zeilen kommen aus `bauervergleich_paarweise._zeilen` (rechnet `hart_frac`
   schon fehlertolerant), Torklassen aus `flagisolation._netto`.  Kein
   zweiter Lader, kein zweiter Klassifizierer.

    python3 harness/torbedingt.py bbre6k pairgate6k
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bauervergleich_paarweise import _zeilen  # noqa: E402
from flagisolation import _netto  # noqa: E402

FEUERT = ("Vollkassierung", "selektive Heilung")


def _bf(r):
    """broken_frac, robust gegen fehlende Zeile und None."""
    if r is None:
        return None
    v = r.get("broken_frac")
    return float(v) if v is not None else None


def _bedingte_rate(menge, titel, tor):
    if not menge:
        print("%-46s n=0" % titel)
        return
    feuert = [z for z in menge if tor.get(z[0]) in FEUERT]
    print("%-46s n=%-5d Tor feuert in %d (%.1f %%)"
          % (titel, len(menge), len(feuert), 100.0 * len(feuert) / len(menge)))
    for z in sorted(feuert, key=lambda x: -(x[2] - x[1]))[:10]:
        print("      %-8s broken_frac %.3f -> %.3f   %s"
              % (z[0], z[1], z[2], tor[z[0]]))
    for z in sorted((y for y in menge if y not in feuert),
                    key=lambda x: -(x[2] - x[1]))[:10]:
        print("      %-8s broken_frac %.3f -> %.3f   TOR STILL"
              % (z[0], z[1], z[2]))


if __name__ == "__main__":
    la, lb = sys.argv[1], sys.argv[2]
    kl = _netto(la, lb)
    tor = {z[0]: k for k, v in kl.items() for z in v}

    Zoff, Zon = _zeilen(la + "_off"), _zeilen(la + "_on")
    print("\n=== Augenzeilen %s: off n=%d  on n=%d ===" % (la, len(Zoff), len(Zon)))

    schaden, sauber, ungemessen = [], [], []
    for rc in sorted(set(Zoff) & set(Zon)):
        a, b = _bf(Zoff[rc]), _bf(Zon[rc])
        if a is None or b is None:
            continue
        if b > a + 1e-9:
            (schaden if rc in tor else ungemessen).append((rc, a, b))
        elif rc in tor:
            sauber.append((rc, a, b))
    print("broken_frac STEIGT unter %s: %d im Teilbau messbar, %d ausserhalb\n"
          % (la, len(schaden), len(ungemessen)))

    _bedingte_rate(schaden, "BEDINGT: Mechanismus haengt Kaputtes an", tor)
    _bedingte_rate(sauber, "Gegenprobe: broken_frac steigt NICHT", tor)
    if ungemessen:
        print("\nnicht im Teilbau bzw. ohne Torklasse (Vorhersage offen), "
              "groesster Schaden zuerst:")
        for z in sorted(ungemessen, key=lambda x: -(x[2] - x[1]))[:10]:
            print("      %-8s broken_frac %.3f -> %.3f" % z)
