#!/usr/bin/env python
"""Was WUERDE die Torsionsbin-Aufzaehlung erreichen, wenn sie verdrahtet waere?

AUFGABE #17, Nutzerauftrag 27.08.: "set_torsion_bin Umkehrabbildung messen und
dann einreihen".

## ZUERST DER BEFUND, DER KEINEN POOL BRAUCHT

Die Umkehrabbildung EXISTIERT: `delfin/manta/conformer_enum.py` setzt jede
rotierbare Bindung deterministisch auf ein Bin (60/180/300 Grad) via
`rdMolTransforms.SetDihedralDeg` -- genau das, was `_ring_pucker._set_pucker`
fuer Ringe tut, nur fuer azyklische Bindungen.

AUFRUFSTELLEN GEZAEHLT (nicht Zeilen):
    conformer_enum.enumerate_conformers      1 Aufrufstelle
        -> assemble_complex.generate_complex_conformers:6246
    generate_complex_conformers              0 AUFRUFSTELLEN
        -> von NIEMANDEM gerufen, im ganzen Baum nicht, auch nicht im Auge

=> Die ganze Kette ist TOTER CODE.  Ihr eigener Docstring sagt es:
   "Demonstrates conformers-per-isomer" -- eine Vorfuehrung, nie verdrahtet.
   Die heutige Reichweite ist 0, und zwar per VERDRAHTUNG, nicht per Chemie.
   Dafuer braucht es keine Poolmessung.

## WAS DIESE MESSUNG DANN NOCH KLAERT

Die Frage, die ueber Bauen oder Nicht-Bauen entscheidet, ist eine andere:
WENN sie verdrahtet waere, wie viele Systeme haetten ueberhaupt etwas davon?

Gezaehlt wird mit `conformer_enum._rotatable_bonds` SELBST (importiert, nicht
nachgebaut): nicht-ringstaendige Einfachbindung, beide Atome mit >=2
Schwernachbarn -- terminale Methyl-/Halogendrehungen zaehlen also NICHT, weil
sie kein unterscheidbares Konformer erzeugen.

⚠️ OBERGRENZE, dreifach:
   (1) Gezaehlt wird auf dem SMILES, nicht auf der echten Bauvorlage.  Im
       Komplex ist ein Teil dieser Bindungen durch den Chelatschluss oder die
       Koordination festgelegt.
   (2) `MAX_ROT = 7` kappt in `enumerate_conformers` bei 7 Bindungen -- und zwar
       STILL (`refs = refs[:MAX_ROT]`).  Genau die stille Kappung, die der
       Bauer an anderer Stelle ausdruecklich verbietet.  Wer mehr hat, bekommt
       trotzdem nur 3^7 = 2187 Kombinationen.
   (3) Der Erzeuger ist MMFF/organisch und baut HOMOLEPTISCH (n Kopien EINES
       Liganden).  Heteroleptische Komplexe -- die Mehrheit -- kann er nicht.

⚠️ Und der Preis: 3^k waechst.  Bei k=7 sind es 2187 Startpunkte JE LIGAND,
   jeder mit MMFF-Optimierung und RMSD-Entdopplung gegen alle bisherigen.
   Die Verteilung von k ist deshalb wichtiger als der Mittelwert.

CCDC-abgeleitet -> Ausgabe nur unter agent_workspace.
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

import collections
import os
import sys

sys.path.insert(0, _paper_path("DELFIN_dev"))

try:
    from rdkit import Chem, RDLogger
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)
RDLogger.DisableLog("rdApp.*")

try:
    from delfin.manta.conformer_enum import _rotatable_bonds, MAX_ROT, TORSIONS
except Exception as exc:
    print("Import von conformer_enum scheitert: %s" % exc)
    sys.exit(2)

POOL = _paper_path("MANTA2/results/pool_6000.txt", workspace=True)
AUS = ("~/agent_workspace/MANTA2/results/"
       "torsionsbins_reichweite.txt")


def _mol(smi):
    m = Chem.MolFromSmiles(smi, sanitize=False)
    if m is None:
        return None
    try:
        m.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            m,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
    except Exception:
        return None
    return m


def main() -> int:
    if not os.path.exists(POOL):
        print("Pool fehlt: %s" % POOL)
        return 2
    zeilen_pool = []
    with open(POOL) as fh:
        for z in fh:
            z = z.strip()
            if not z or z.startswith("#"):
                continue
            # Format ist REFCODE|SMILES, NICHT durch Leerzeichen getrennt.
            # (Erst falsch angenommen -> Nenner 0; ein leerer Nenner sieht aus
            # wie "nichts gefunden" und ist der Fehler aus dem Register.)
            t = z.split("|", 1)
            if len(t) == 2:
                zeilen_pool.append((t[0].strip(), t[1].strip()))

    n_pool = len(zeilen_pool)
    n_ok = 0
    verteilung = collections.Counter()
    n_gekappt = 0
    summe_k = 0
    rotor_liste = []   # (k, refcode) je parsebarem System -> results/rotor_je_system.tsv (Poolbau P3)

    for _rc, smi in zeilen_pool:
        m = _mol(smi)
        if m is None:
            continue
        n_ok += 1
        try:
            rot = _rotatable_bonds(m)
        except Exception:
            continue
        k = len(rot)
        verteilung[k] += 1
        rotor_liste.append((k, _rc))
        summe_k += k
        if k > MAX_ROT:
            n_gekappt += 1

    mit = sum(v for k, v in verteilung.items() if k >= 1)
    ohne = verteilung.get(0, 0)

    def _pz(a, b):
        return "%5.2f %%" % (100.0 * a / b) if b else "  n/a"

    L = []
    L.append("=" * 70)
    L.append("TORSIONSBINS -- was WUERDE die Achse erreichen?  Pool %d" % n_pool)
    L.append("=" * 70)
    L.append("")
    L.append("🔴 HEUTIGE Reichweite: 0 -- und zwar per VERDRAHTUNG.")
    L.append("   conformer_enum.enumerate_conformers  1 Aufrufstelle")
    L.append("   generate_complex_conformers          0 AUFRUFSTELLEN")
    L.append("   Die Kette ist toter Code.  Kein Pool noetig, um das zu sehen.")
    L.append("")
    L.append("-" * 70)
    L.append("WENN sie verdrahtet waere (Obergrenze, auf dem SMILES gezaehlt):")
    L.append("-" * 70)
    L.append("  parsebar                       %5d von %d  %s"
             % (n_ok, n_pool, _pz(n_ok, n_pool)))
    L.append("  OHNE rotierbare Bindung        %5d          %s  <- Achse leer"
             % (ohne, _pz(ohne, n_ok)))
    L.append("  MIT >=1 rotierbarer Bindung    %5d          %s  <- die Reichweite"
             % (mit, _pz(mit, n_ok)))
    L.append("  ueber der stillen Kappe %d     %5d          %s"
             % (MAX_ROT, n_gekappt, _pz(n_gekappt, n_ok)))
    L.append("  Bindungen je System, Mittel    %5.2f" % (summe_k / n_ok if n_ok else 0))
    L.append("")
    L.append("  Verteilung k = rotierbare Bindungen (3^k Startpunkte je Ligand):")
    for k in sorted(verteilung):
        if k > 14:
            break
        L.append("     k=%-3d %5d Systeme   3^k = %d"
                 % (k, verteilung[k], 3 ** min(k, MAX_ROT)))
    rest = sum(v for k, v in verteilung.items() if k > 14)
    if rest:
        L.append("     k>14  %5d Systeme   (alle auf 3^%d gekappt)" % (rest, MAX_ROT))
    L.append("")
    L.append("=" * 70)
    L.append("LESART UND VORBEHALTE")
    L.append("=" * 70)
    L.append("  Liegt 'MIT >=1' ueber 100 von 6000, traegt die Achse -- aber die")
    L.append("  Zahl ist eine OBERGRENZE:")
    L.append("   (1) auf dem SMILES gezaehlt, nicht auf der Bauvorlage; im Komplex")
    L.append("       legt Chelatschluss und Koordination einen Teil fest")
    L.append("   (2) MAX_ROT=%d kappt STILL -- wer mehr hat, bekommt trotzdem nur" % MAX_ROT)
    L.append("       3^%d = %d Kombinationen" % (MAX_ROT, 3 ** MAX_ROT))
    L.append("   (3) der Erzeuger ist MMFF/organisch und baut HOMOLEPTISCH")
    L.append("       (n Kopien EINES Liganden) -- heteroleptisch kann er nicht")
    L.append("  Torsionsgitter: %s (Aufloesung 120 Grad)" % (TORSIONS,))
    L.append("")
    L.append("  ⇒ Die Zahl sagt, wie viele Systeme eine Torsionsachse HAETTEN.")
    L.append("    Sie sagt NICHT, dass dieser Erzeuger sie bedienen kann.")

    try:
        with open(os.path.join(os.path.dirname(AUS), "rotor_je_system.tsv"), "w") as fh:
            for k, rc in rotor_liste:
                fh.write("%d\t%s\n" % (k, rc))
    except Exception as exc:
        print("[WARNUNG] rotor_je_system: %s" % exc)
    text = "\n".join(L)
    print(text)
    try:
        with open(AUS, "w") as fh:
            fh.write(text + "\n")
        print("\n[geschrieben] %s" % AUS)
    except Exception as exc:
        print("\n[WARNUNG] %s" % exc)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
