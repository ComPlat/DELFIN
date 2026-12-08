#!/usr/bin/env python
"""WELCHES RINGREGIME LAEUFT AUF DEM FF-FREIEN PFAD?  (26.08.2026)

FRAGE.  `converter_backend._config_template_mol` baut den Vorlagen-Mol, aus dem
`_ring_pucker.generate` seine Ringe liest (`GetRingInfo().AtomRings()`).  Die
M-D-Bindung wird dort in Zeile 371 als DATIVE gesetzt -- aber in der Richtung
`AddBond(0=Metall, Donor)`.  Alle vier anderen Aufrufstellen im Baum setzen sie
andersherum (`assemble_complex.py:172` mit dem Kommentar "donor->metal: preserves
donor valence/H").

WARUM DAS UEBER DIE RINGE ENTSCHEIDET.  Bei einer dativen Bindung traegt RDKit
den Valenzbeitrag beim ENDATOM.  Steht das Metall am Anfang, bekommt ihn der
DONOR -- ein neutraler dreibindiger N ginge auf Valenz 4, die Sanitisierung
stoppt bei SANITIZE_PROPERTIES, RingInfo bleibt uninitialisiert, und erst das
Guertel-`FastFindRings` liefert Ringe: NICHT-SSSR, mit dativen Bindungen, also
Metallacyclen statt Makrozyklus.  Steht der Donor am Anfang, laeuft die
Sanitisierung durch, RingInfo traegt den symmetrisierten SSSR -- und der zaehlt
dative Bindungen per Vorgabe NICHT mit (Signatur `GetSymmSSSR(mol,
includeDativeBonds=False, ...)` in RDKit 2025.09.6).  Dann steht das Metall in
KEINEM Ring, dafuer der volle kovalente Makrozyklus.

⚠ BEIDE REGIME SIND UNVOLLSTAENDIG -- das ist der Punkt.  Regime B sieht die
  Chelatringe und verliert den Makrozyklus; Regime A sieht den Makrozyklus und
  verliert jeden Metallacyclus.  Welches laeuft, entscheidet, WAS heute fehlt.

DIESES SKRIPT MISST, ES REPARIERT NICHTS.  Es beruehrt weder den Bauer noch das
Auge und aendert kein Verhalten.  Aufruf:

    /opt/delfin311/bin/python harness/dativ_regime.py
"""
import sys

from rdkit import Chem
from rdkit import RDLogger

RDLogger.DisableLog("rdApp.*")


def _pyridin_block():
    """Pyridin mit explizitem H, Donor ist das N (lokaler Index 0)."""
    m = Chem.MolFromSmiles("n1ccccc1")
    m = Chem.AddHs(m)
    for a in m.GetAtoms():
        if a.GetSymbol() == "N":
            return m, a.GetIdx()
    raise SystemExit("kein N im Testliganden")


def _baue(metal, richtung):
    """richtung 'M->D' ist die HEUTIGE Zeile 371, 'D->M' die aller anderen Stellen."""
    lig, d_local = _pyridin_block()
    rw = Chem.RWMol()
    rw.AddAtom(Chem.Atom(metal))
    base = rw.GetNumAtoms()
    rw.InsertMol(lig)
    d = base + d_local
    if richtung == "M->D":
        rw.AddBond(0, d, Chem.BondType.DATIVE)
    else:
        rw.AddBond(d, 0, Chem.BondType.DATIVE)
    mm = rw.GetMol()
    fehler = Chem.SanitizeMol(mm, catchErrors=True)
    return mm, fehler, d


def _ringbericht(mm, d):
    try:
        ri = mm.GetRingInfo()
        ringe = [tuple(r) for r in ri.AtomRings()]
    except Exception as e:
        return "RingInfo wirft %s" % type(e).__name__, []
    metall_in_ring = any(0 in r for r in ringe)
    return ("%d Ring(e), Metall in Ring: %s" % (len(ringe), "JA" if metall_in_ring else "nein")), ringe


def main():
    print("RDKit", Chem.rdBase.rdkitVersion)
    print()
    print("=== EIN DONOR, ZWEI BINDUNGSRICHTUNGEN ===")
    ergebnis = {}
    for richtung in ("M->D", "D->M"):
        mm, fehler, d = _baue("Fe", richtung)
        ok = (int(fehler) == 0)
        # Sanitisierung erneut, diesmal OHNE catchErrors, um den Grund zu sehen
        grund = ""
        if not ok:
            try:
                mm2, _f, _d = _baue("Fe", richtung)
                Chem.SanitizeMol(mm2)
            except Exception as e:
                grund = str(e)[:110]
        bericht, ringe = _ringbericht(mm, d)
        ergebnis[richtung] = ok
        print("  %-5s  sanitize=%-6s  %s" % (
            richtung, "OK" if ok else "STOPP", bericht))
        if grund:
            print("         Grund: %s" % grund)
        val = mm.GetAtomWithIdx(d)
        print("         Donor N: Valenz %d, explizite H %d, Ladung %+d"
              % (val.GetTotalValence(), val.GetTotalNumHs(), val.GetFormalCharge()))
    print()

    # ---- Der Makrozyklus-Fall: vier N an EINEM Metall, kovalent geschlossener Ring.
    # Porphin-artig verkuerzt: ein 12-Ring aus vier N und acht C, alle vier N ans Metall.
    print("=== MAKROZYKLUS: bleibt der grosse Ring in RingInfo? ===")
    kern = Chem.MolFromSmiles("N1CCNCCNCCNCC1")     # 12-Ring, vier N
    if kern is None:
        print("  Testring liess sich nicht bauen"); return 1
    kern = Chem.AddHs(kern)
    n_idx = [a.GetIdx() for a in kern.GetAtoms() if a.GetSymbol() == "N"]
    for richtung in ("M->D", "D->M"):
        rw = Chem.RWMol()
        rw.AddAtom(Chem.Atom("Ni"))
        base = rw.GetNumAtoms()
        rw.InsertMol(kern)
        for n in n_idx:
            if richtung == "M->D":
                rw.AddBond(0, base + n, Chem.BondType.DATIVE)
            else:
                rw.AddBond(base + n, 0, Chem.BondType.DATIVE)
        mm = rw.GetMol()
        fehler = Chem.SanitizeMol(mm, catchErrors=True)
        try:
            Chem.FastFindRings(mm)                  # der Guertel aus converter_backend:378
        except Exception:
            pass
        ringe = [tuple(r) for r in mm.GetRingInfo().AtomRings()]
        groessen = sorted(len(r) for r in ringe)
        gross = [g for g in groessen if g >= 9]
        mit_metall = sum(1 for r in ringe if 0 in r)
        print("  %-5s  sanitize=%-6s  Ringgroessen %s" % (
            richtung, "OK" if int(fehler) == 0 else "STOPP", groessen))
        print("         Makrozyklus (>=9): %s   Ringe mit Metall: %d"
              % (gross if gross else "KEINER", mit_metall))
    print()

    # ---- DIE ENTSCHEIDENDE FRAGE: UEBERSCHREIBT DER GUERTEL DAS ERGEBNIS?
    # `converter_backend.py:378` ruft `FastFindRings` BEDINGUNGSLOS, also auch dann,
    # wenn die Sanitisierung durchlief und RingInfo bereits den symmetrisierten SSSR
    # traegt.  Wenn FastFindRings dabei ueberschreibt, ist die Bindungsrichtung fuer
    # die RINGWAHRNEHMUNG folgenlos -- und der vom Schwarm vorgeschlagene Einzeiler
    # waere ein NULLEINGRIFF.  Das ist in beide Richtungen pruefbar.
    print("=== UEBERSCHREIBT DER GUERTEL FastFindRings DEN SSSR? ===")
    for richtung in ("M->D", "D->M"):
        rw = Chem.RWMol()
        rw.AddAtom(Chem.Atom("Ni"))
        base = rw.GetNumAtoms()
        rw.InsertMol(kern)
        for n in n_idx:
            if richtung == "M->D":
                rw.AddBond(0, base + n, Chem.BondType.DATIVE)
            else:
                rw.AddBond(base + n, 0, Chem.BondType.DATIVE)
        mm = rw.GetMol()
        fehler = Chem.SanitizeMol(mm, catchErrors=True)
        try:
            vorher = sorted(len(r) for r in mm.GetRingInfo().AtomRings())
            m_vorher = sum(1 for r in mm.GetRingInfo().AtomRings() if 0 in r)
        except Exception as e:
            vorher, m_vorher = "RingInfo nicht initialisiert (%s)" % type(e).__name__, -1
        Chem.FastFindRings(mm)
        nachher = sorted(len(r) for r in mm.GetRingInfo().AtomRings())
        m_nach = sum(1 for r in mm.GetRingInfo().AtomRings() if 0 in r)
        print("  %-5s sanitize=%-6s" % (richtung, "OK" if int(fehler) == 0 else "STOPP"))
        print("        VOR  dem Guertel: %s   mit Metall %s" % (vorher, m_vorher))
        print("        NACH dem Guertel: %s   mit Metall %d" % (nachher, m_nach))
        if vorher != nachher:
            print("        ⇒ der Guertel UEBERSCHREIBT")
        else:
            print("        ⇒ der Guertel aendert nichts")
    print()

    print("=== URTEIL ===")
    if ergebnis["M->D"] == ergebnis["D->M"]:
        print("  Die Richtung aendert die Sanitisierung NICHT -- die Vermutung des")
        print("  Schwarms faellt.  Das Ringregime hat eine andere Ursache.")
        return 0
    print("  Die Richtung ENTSCHEIDET ueber die Sanitisierung.")
    print("  Heutige Zeile converter_backend.py:371 ist 'M->D' -> sanitize %s"
          % ("OK" if ergebnis["M->D"] else "STOPP"))
    return 0


if __name__ == "__main__":
    sys.exit(main())
