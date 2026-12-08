#!/usr/bin/env python3
"""faltung_fp_mc_selbsttest.py -- LIEFERT DIE RINGABLEITUNG DIE RICHTIGEN RINGE?

Die Bau-Erweiterung leitet Chelatringe aus Donorpaaren und dem kuerzesten
LIGANDINTERNEN Weg ab.  Das ist eine Behauptung ueber Graphen, und sie wird hier
an Faellen geprueft, deren Antwort man aufschreiben kann, BEVOR man misst -- der
zweite Zeuge neben dem Zensus im Byte-Identitaets-Lauf.

Geprueft wird je Fall: Ringgroesse und ELEMENTKETTE.  Erwartet, VOR der Messung
aufgeschrieben:
    Ethylendiamin   N-C-C-N    -> M-N-C-C-N       Fuenfring
    Propylendiamin  N-C-C-C-N  -> M-N-C-C-C-N     Sechsring
    Acetylacetonat  O-C-C-C-O  -> M-O-C-C-C-O     Sechsring
    Acetat          O-C-O      -> M-O-C-O         Vierring
    Salicylaldimin  N=C-C(ar)-C(ar)-O -> Sechsring.  DER FALL, DEN
                    `_ring_pucker._is_puckerable` unter DELFIN_FFFREE_PUCKER_MC
                    ausdruecklich nennt: aromatische Phenolat-Kohlenstoffe im
                    Ring, und er faltet trotzdem -- an den M-D-Bindungen.
    Diethylentriamin  drei N   -> ZWEI Fuenfringe, NICHT DREI.  Das aeussere
                    Donorpaar laeuft ueber den mittleren Donor und ist die
                    Verkettung der beiden -- die Minimalitaetsregel.
    Bipyridin / Terpyridin     -> KEIN Ring, und das ist kein Fehler: der
                    Chelatring M-N-C-C-N ist ausser dem Metall VOLLSTAENDIG
                    aromatisch, also planar-starr.  `_is_puckerable` weist ihn
                    mit derselben Regel ab -- der Erzeuger faltet ihn nie, es
                    gibt dort also auch nichts zu retten.  Ein Fingerabdruck,
                    der ihn traegt, waere strenger als der Erzeuger.
    Monodentat / eta           -> gar kein Ring

DIESES SKRIPT BAUT KEINEN KOMPLEX und startet keinen Lauf.
"""
from __future__ import annotations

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
import sys
from pathlib import Path


FAELLE = [
    # (Name, Ligand-SMILES, Donor-Indizes lokal, erwartete Ketten)
    ("Ethylendiamin", "NCCN", [0, 3], ["Fe-N-C-C-N"]),
    ("Propylendiamin", "NCCCN", [0, 4], ["Fe-N-C-C-C-N"]),
    ("Acetylacetonat", "CC(=O)CC(C)=O", None, ["Fe-O-C-C-C-O"]),
    ("Acetat", "CC(=O)[O-]", None, ["Fe-O-C-O"]),
    ("Salicylaldimin", "[O-]c1ccccc1C=NC", [0, 8], ["Fe-O-C-C-C-N"]),
    ("Diethylentriamin", "NCCNCCN", [0, 3, 6],
     ["Fe-N-C-C-N", "Fe-N-C-C-N"]),
    ("Bipyridin (ganz arom.)", "c1ccnc(c1)-c1ccccn1", None, []),
    ("Terpyridin (ganz arom.)", "c1ccnc(c1)-c1cccc(n1)-c1ccccn1", None, []),
    ("Pyridin (monodentat)", "c1ccncc1", None, []),
]


def _donoren(mol, elemente=("N", "O", "S", "P")):
    """Alle Heteroatome mit freiem Elektronenpaar -- als grobe Donorliste fuer den
    Selbsttest.  Der Bau nimmt hier ``_canonical_arm_order``; worum es hier geht,
    ist die RINGABLEITUNG, nicht die Donorwahl."""
    return [a.GetIdx() for a in mol.GetAtoms() if a.GetSymbol() in elemente]


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--root", default=_paper_path("DELFIN_dev"))
    args = ap.parse_args()
    sys.path.insert(0, str(Path(args.root).resolve()))
    from rdkit import Chem
    from delfin.manta import assemble_complex as AC

    if not hasattr(AC, "_fold_mc_rings"):
        print("FEHLT: _fold_mc_rings ist in diesem Baum nicht vorhanden")
        return 2

    fehler = 0
    for name, smi, dons, erwartet in FAELLE:
        mol = Chem.AddHs(Chem.MolFromSmiles(smi))
        if dons is None:
            dons = _donoren(mol)
        syms = ["Fe"] + [a.GetSymbol() for a in mol.GetAtoms()]
        blocks = [(1, mol, dons)] if len(dons) >= 2 else [(1, mol, None)]
        ringe = AC._fold_mc_rings(blocks, syms, 0)
        ketten = ["-".join(syms[i] for i in r) for r in (ringe or [])]
        print("%-24s Donoren=%-12s Ringe=%d  %s"
              % (name, dons, len(ringe or []), ketten))
        if erwartet is not None and ketten != erwartet:
            print("   ⚠ ERWARTET %s" % (erwartet,))
            fehler += 1

    # eta-Ausschluss und Zahnigkeit 1: `_fold_mc_arms` muss None geben
    print()
    for lg, was in (({"is_eta": True, "denticity": 6,
                      "donor_local_idxs": [0, 1, 2, 3, 4, 5]}, "eta"),
                    ({"denticity": 1, "donor_local_idxs": [0]}, "monodentat"),
                    ({"denticity": 2, "donor_local_idxs": [0, 3]}, "bidentat")):
        print("_fold_mc_arms(%-11s) = %s" % (was, AC._fold_mc_arms(lg)))

    # ===== STELLE 2 (`_hapto_fold_rings`) DIREKT, weil der Korpus sie nicht liefert.
    # In den ersten 400 Zeilen von Batch.txt gibt es KEIN System mit eta-Ligand UND
    # Chelat-Coligand; die Byte-Batterie kann diese Verdrahtung darum nicht zum
    # Feuern bringen.  Statt das unerwaehnt zu lassen, wird sie hier mit einem von
    # Hand gebauten Zerlegungswoerterbuch aufgerufen -- dieselbe Funktion, echte
    # Eingabe, nur ohne Bau.  Erwartet: (eta6-Benzol + Ethylendiamin) -> GENAU EIN
    # Ring, der Chelatring Ru-N-C-C-N.  Das Benzol traegt keinen, weil es ganz
    # aromatisch ist, und die eta-Flaeche gibt per `_fold_mc_arms` gar keine Arme.
    print()
    benzol = Chem.MolFromSmiles("c1ccccc1")
    en = Chem.MolFromSmiles("NCCN")
    d = {"ligands": [
        {"mol": benzol, "is_eta": True, "eta_n": 6,
         "eta_local_idxs": [0, 1, 2, 3, 4, 5], "denticity": 6,
         "donor_local_idxs": [0, 1, 2, 3, 4, 5]},
        {"mol": en, "denticity": 2, "donor_local_idxs": [0, 3]},
    ]}
    syms = ["Ru"]
    for lg in d["ligands"]:                        # eta zuerst -- dieselbe Ordnung
        syms += [a.GetSymbol() for a in Chem.AddHs(lg["mol"]).GetAtoms()]
    r = AC._hapto_fold_rings(d, syms)
    ketten = ["-".join(syms[i] for i in x) for x in (r or [])]
    print("_hapto_fold_rings(eta6-Benzol + Ethylendiamin) = %s" % ketten)
    if ketten != ["Ru-N-C-C-N"]:
        print("   ⚠ ERWARTET ['Ru-N-C-C-N']  (Schalter DELFIN_FFFREE_DEDUP_FOLD_FP"
              " und ..._MC muessen dafuer auf 1 stehen)")
        fehler += 1

    print("\nFehler: %d" % fehler)
    return 1 if fehler else 0


if __name__ == "__main__":
    raise SystemExit(main())
