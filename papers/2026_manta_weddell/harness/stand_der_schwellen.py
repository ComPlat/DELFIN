#!/usr/bin/env python
"""WO STEHEN WIR? — die vier Nutzerschwellen an HEUTIGEN Zeilen gemessen.

ANLASS (Nutzer 27.08.2026): *„was sind unsere Durchbrueche jetzt, wir haben so
viel gemacht, da muss doch was bei rumgekommen sein."*

Die Frage verdient eine Zahl aus DATEN, nicht aus dem Gedaechtnis.  Die vier
Schwellen stehen seit dem 10.08. fest:

    1  FF-frei-Anteil                >= 60 %
    2  Selbstgate-Verwurf            <= 25 %
    3  harte Frames                  <  50 %
    4  FF-freie Isomerabdeckung      >  71,5 %   (fuers "Legacy raus")

⚠️ WAS DIESES SKRIPT NICHT KANN.  Eine rows-Datei traegt den ZUSTAND EINES
   LAUFS, nicht den Verlauf.  Sie sagt, wo wir HEUTE stehen -- ob sich das
   gegenueber Juli verbessert hat, sagt nur ein Vergleich ZWEIER Dateien, und
   dafuer muessen beide mit DEMSELBEN Auge gelesen sein.  Genau daran ist der
   historische Boden schon einmal gescheitert (18.08.).  Darum nimmt dieses
   Skript zwei Dateien entgegen und weist die Differenz getrennt aus.

⚠️ UND DER NENNER IST NICHT DER POOL.  Viele Spalten sind nur auf Systemen MIT
   Kristallreferenz definiert.  Jede Quote hier nennt ihren eigenen Nenner --
   sonst entsteht genau der Fehler vom 14.08. (Zensus auf dem falschen Nenner).

Gebrauch:  python harness/stand_der_schwellen.py <rows.json> [<vergleich.json>]
"""
import json
import sys


def _quote(rows, schluessel, pruef, name, L):
    """Anteil mit eigenem Nenner: gezaehlt wird nur, wo der Wert DA ist."""
    da = [r for r in rows if r.get(schluessel) is not None]
    if not da:
        L.append("  %-38s  nicht gemessen (Spalte fehlt)" % name)
        return None
    tr = [r for r in da if pruef(r.get(schluessel))]
    q = 100.0 * len(tr) / len(da)
    L.append("  %-38s  %6.2f %%   (%d von %d messbar, %d Zeilen gesamt)"
             % (name, q, len(tr), len(da), len(rows)))
    return q


def _mittel(rows, schluessel, name, L):
    w = [r[schluessel] for r in rows
         if isinstance(r.get(schluessel), (int, float))]
    if not w:
        L.append("  %-38s  nicht gemessen" % name)
        return None
    m = sum(w) / len(w)
    L.append("  %-38s  %6.3f     (Mittel ueber %d)" % (name, m, len(w)))
    return m


def _lies(pfad, L):
    rows = json.load(open(pfad))
    L.append("=" * 74)
    L.append("STAND  %s   (%d Zeilen)" % (pfad.split("/")[-1], len(rows)))
    L.append("=" * 74)
    w = {}
    L.append("")
    L.append("  --- VOLLSTAENDIGKEIT: hat der Manifold, was der Kristall zeigt? ---")
    w["iso"] = _quote(rows, "ccdc_isomer_realized", lambda v: v is True,
                      "Koordinationsisomer realisiert", L)
    w["puck"] = _quote(rows, "ccdc_pucker_realized", lambda v: v is True,
                       "Ringfaltung realisiert", L)
    w["bb"] = _quote(rows, "ccdc_backbone_realized", lambda v: v is True,
                     "Rueckgrat-Rotamer realisiert", L)
    w["arr"] = _quote(rows, "arrangement_complete", lambda v: v is True,
                      "Anordnung vollstaendig", L)
    w["inexp"] = _quote(rows, "ccdc_isomer_in_expected", lambda v: v is True,
                        "Kristall IM Erwartungsatz", L)
    L.append("")
    L.append("  --- DEFEKT: wie sauber sind die Frames? ---")
    w["broken"] = _mittel(rows, "broken_frac", "broken_frac (Anteil je System)", L)
    w["clean"] = _quote(rows, "manifold_clean", lambda v: v is True,
                        "Manifold ganz sauber", L)
    w["nohard"] = _quote(rows, "n_hard_frames", lambda v: v == 0,
                         "Systeme OHNE hartes Frame", L)
    # ---- JE FRAME, nicht je System.  Die Schwelle 3 ist eine FRAME-Quote. ----
    # ⚠️ ERSTE FASSUNG DIESES SKRIPTS HAT HIER GEMOGELT: sie hat `broken_frac`
    #    (Anteil kaputter Frames JE SYSTEM, ueber Systeme gemittelt) gegen die
    #    Schwelle "harte Frames < 50 %" gehalten.  Das sind DREI Unterschiede in
    #    einer Zeile: kaputt statt hart, je System statt je Frame, Mittel der
    #    Quoten statt Quote der Summen.  Genau so entsteht eine schoene Zahl,
    #    die nichts belegt -- die Regel dagegen heisst "Metrik nie gamebar".
    nf = sum(r.get("n_frames") or 0 for r in rows)
    nh = sum(r.get("n_hard_frames") or 0 for r in rows)
    nb = sum(r.get("n_broken_frames") or 0 for r in rows)
    L.append("")
    L.append("  --- JE FRAME (die Schwelle 3 ist eine FRAME-Quote) ---")
    if nf:
        w["hard_f"] = 100.0 * nh / nf
        w["broken_f"] = 100.0 * nb / nf
        L.append("  %-38s  %6.2f %%   (%d von %d Frames)"
                 % ("harte Frames", w["hard_f"], nh, nf))
        L.append("  %-38s  %6.2f %%   (%d von %d Frames)"
                 % ("kaputte Frames", w["broken_f"], nb, nf))
    L.append("")
    L.append("  --- DIE VIER SCHWELLEN (User 10.08.) ---")
    if w.get("hard_f") is not None:
        L.append("     3  harte Frames < 50 %%           %6.2f %%   %s"
                 % (w["hard_f"], "✅" if w["hard_f"] < 50 else "🔴"))
    L.append("     4  FF-FREIE Isomerabdeckung > 71,5 %% -- NICHT ableitbar:")
    L.append("        `ccdc_isomer_realized` steht hier ueber BEIDE Bauer")
    L.append("        (%s %% gesamt).  Die Schwelle meint den FF-freien Anteil"
             % (("%.1f" % w["iso"]) if w.get("iso") is not None else "?"))
    L.append("        allein; dafuer braucht es die Armzuordnung aus dem Baulog.")
    L.append("     1  FF-frei >= 60 %% und 2 Selbstgate <= 25 %% stehen NICHT in")
    L.append("        den rows -- sie kommen aus dem BAULOG, nicht aus dem Auge.")
    return w


def main() -> int:
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    L = []
    a = _lies(sys.argv[1], L)
    if len(sys.argv) > 2:
        L.append("")
        b = _lies(sys.argv[2], L)
        L.append("")
        L.append("=" * 74)
        L.append("DIFFERENZ  (nur gueltig, wenn BEIDE mit demselben Auge gelesen sind)")
        L.append("=" * 74)
        for k in sorted(set(a) | set(b)):
            if a.get(k) is not None and b.get(k) is not None:
                L.append("  %-10s  %8.3f -> %8.3f   (%+.3f)"
                         % (k, a[k], b[k], b[k] - a[k]))
    print("\n".join(L))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
