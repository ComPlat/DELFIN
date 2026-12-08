#!/usr/bin/env python
"""Selbsttest der #98-Reparatur in find_isomer_coverage._donor_cutoff.

Vier Pflichten, jede einzeln geprueft:

  T1  Vorgabe AUS ist BYTE-IDENTISCH.  Ueber alle Metall-x-Donor-Paare muss der
      Schnitt exakt derselbe sein wie vor der Aenderung.  Faellt T1, ist die
      Aenderung nicht additiv und darf nirgends hin.

  T2  Mit Schalter AN wird KEIN Schnitt kleiner.  Das ist die never-worse-
      Bedingung: ein kleinerer Schnitt koennte einen Donor verlieren und damit
      ein gematchtes Kristallisomer auf 'missing' drehen.

  T3  Der Fall TMC001133 geht auf: Cd-N 2,453 A wird erkannt, CN liest 6 statt 4.

  T4  C und H wachsen NICHT.  Sie sind die promisken Donoren -- C ist jedes
      Rueckgratatom, H waere auf dem Berichtspfad jedes Metallhydrid-H.  Waechst
      einer von beiden, ist der Deckel undicht.

Der Vergleichswert fuer T1/T2 wird aus der ALTEN Formel im Skript nachgebaut,
nicht aus dem Modul gelesen -- sonst wuerde die Aenderung sich selbst bestaetigen.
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

import importlib
import os
import sys

# Die vendorierten Kopien (_polya_isomer_count, _polyhedra) werden als
# TOP-LEVEL-Module importiert (find_isomer_coverage.py:108) -- also muss
# detectors/ SELBST auf dem Pfad liegen, nicht nur weddell/.
sys.path.insert(0, _paper_path("MANTA2/weddell/detectors", workspace=True))
sys.path.insert(0, _paper_path("MANTA2/weddell", workspace=True))

REF = 1.6


def _alte_formel(dc, covm, covr, tol, metall, donor):
    """Die Funktion, wie sie VOR der #98-Aenderung aussah."""
    r_excess = max(0.0, covm.get(metall, REF) - REF)
    fixed = dc.get(donor)
    if fixed is not None:
        return fixed + r_excess
    rm, rd = covm.get(metall), covr.get(donor)
    if rm is not None and rd is not None:
        return rm + rd + tol
    return 2.30 + r_excess


def _lade(schalter):
    os.environ["DELFIN_EYE_DONOR_CUT_COVALENT"] = schalter
    for name in list(sys.modules):
        if "find_isomer_coverage" in name or "_polyhedra" in name:
            del sys.modules[name]
    mod = importlib.import_module("detectors.find_isomer_coverage")
    ply = importlib.import_module("_polyhedra")
    return mod, ply


def main() -> int:
    fehler = 0
    try:
        mod, ply = _lade("0")
    except Exception as exc:
        print("🔴 Import scheitert: %s: %s" % (type(exc).__name__, exc))
        return 2

    metalle = sorted(mod.METALS)
    donoren = sorted(mod.DONOR_CUT)

    # ---------------- T1: Vorgabe AUS ist byte-identisch -------------------
    abw = []
    for m in metalle:
        r_exc = max(0.0, ply.COV.get(m, REF) - REF)
        for d in donoren:
            neu = mod._donor_cutoff(m, d, r_exc)
            alt = _alte_formel(mod.DONOR_CUT, ply.COV, mod._COV_R,
                               mod._DONOR_FALLBACK_TOL, m, d)
            if abs(neu - alt) > 1e-12:
                abw.append((m, d, alt, neu))
    n_paare = len(metalle) * len(donoren)
    print("T1  Vorgabe AUS byte-identisch      %d Paare, %d Abweichungen  %s"
          % (n_paare, len(abw), "✅" if not abw else "🔴"))
    if abw:
        fehler += 1
        for m, d, a, n in abw[:8]:
            print("      %s-%s  alt %.4f  neu %.4f" % (m, d, a, n))

    # ---------------- Schalter AN ------------------------------------------
    mod, ply = _lade("1")

    # ---------------- T2: nichts schrumpft ---------------------------------
    kleiner, groesser = [], []
    for m in metalle:
        r_exc = max(0.0, ply.COV.get(m, REF) - REF)
        for d in donoren:
            neu = mod._donor_cutoff(m, d, r_exc)
            alt = _alte_formel(mod.DONOR_CUT, ply.COV, mod._COV_R,
                               mod._DONOR_FALLBACK_TOL, m, d)
            if neu < alt - 1e-9:
                kleiner.append((m, d, alt, neu))
            elif neu > alt + 1e-9:
                groesser.append((m, d, neu - alt))
    print("T2  mit Schalter schrumpft nichts   %d kleiner, %d groesser      %s"
          % (len(kleiner), len(groesser), "✅" if not kleiner else "🔴"))
    if kleiner:
        fehler += 1
        for m, d, a, n in kleiner[:8]:
            print("      %s-%s  %.3f -> %.3f" % (m, d, a, n))

    # ---------------- T3: TMC001133 ------------------------------------------
    r_cd = max(0.0, ply.COV.get("Cd", REF) - REF)
    faelle = [("O", 2.161), ("O", 2.163), ("N", 2.163), ("N", 2.164),
              ("N", 2.453), ("N", 2.453)]
    cn = sum(1 for s, dd in faelle if dd < mod._donor_cutoff("Cd", s, r_cd))
    ok3 = (cn == 6)
    print("T3  TMC001133 Cd erkennt alle 6        CN = %d (Bau modal 6)        %s"
          % (cn, "✅" if ok3 else "🔴"))
    if not ok3:
        fehler += 1
        for s, dd in faelle:
            print("      Cd-%s %.3f  Schnitt %.3f"
                  % (s, dd, mod._donor_cutoff("Cd", s, r_cd)))

    # ---------------- T4: C und H wachsen nicht ---------------------------
    leck = []
    for m in metalle:
        r_exc = max(0.0, ply.COV.get(m, REF) - REF)
        for d in ("C", "H"):
            if d not in mod.DONOR_CUT:
                continue
            neu = mod._donor_cutoff(m, d, r_exc)
            alt = _alte_formel(mod.DONOR_CUT, ply.COV, mod._COV_R,
                               mod._DONOR_FALLBACK_TOL, m, d)
            if neu > alt + 1e-9:
                leck.append((m, d, alt, neu))
    print("T4  C und H wachsen NICHT           %d Lecks                     %s"
          % (len(leck), "✅" if not leck else "🔴"))
    if leck:
        fehler += 1
        for m, d, a, n in leck[:8]:
            print("      %s-%s  %.3f -> %.3f" % (m, d, a, n))

    print()
    if fehler:
        print("🔴 %d von 4 Pflichten gefallen -- die Aenderung darf NICHT laufen."
              % fehler)
        return 1
    print("✅ Alle vier Pflichten bestanden.")
    print("   ⚠️ Was hier NICHT geprueft ist: ob der groessere Schnitt am Korpus")
    print("      FALSCHE Donoren einsammelt.  Das entscheidet erst ein")
    print("      --revalidate/--compare, kein Selbsttest.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
