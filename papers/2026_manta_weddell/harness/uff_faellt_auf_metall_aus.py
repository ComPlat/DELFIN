#!/usr/bin/env python
"""Faellt das UFF-Kraftfeld auf Metallen aus -- und toetet damit stille Faltungen?

WARUM DIESE MESSUNG
-------------------
`_ring_pucker._relax_hold_pucker` (:433) baut fuer JEDEN Faltungskandidaten ein
UFF-Kraftfeld:

    ff = AllChem.UFFGetMoleculeForceField(mol)
    if ff is None: return False
    ...
und die Aufrufstelle (:1129) lautet

    if not _relax_hold_pucker(m2, ring, frozen):
        continue            # <-- der Faltungszustand wird VERWORFEN

Es gibt an KEINER Stelle im Baum einen `UFFHasAllMoleculeParams`-Test
(geprueft 27.08.: 0 Treffer in delfin/manta/).  Wenn UFF fuer ein Metall keine
Parameter hat, ist die Folge also nicht ein schlechterer Relax, sondern ein
VERLORENER Zustand -- und zwar stumm.

Das faellt mit zwei bekannten Befunden zusammen:
  * #68  die Faltungsluecke betrifft zu 85 % den METALLACYCLUS
  * 26.08. Entdopplung rettete 97,66 % organisch, aber nur 70,50 % metallacyclisch

Diese Messung entscheidet, ob das Zufall ist oder derselbe Mechanismus.

WAS GEMESSEN WIRD
-----------------
Fuer jedes Metall, das im DELFIN-Korpus vorkommt: hat UFF Parameter?  Getestet
wird an einem minimalen Metallacyclus (M + 4 C zu einem Fuenfring), weil genau
das die Geometrie ist, die `_relax_hold_pucker` bekommt.

Drei Faelle werden unterschieden -- das ist der Kern, denn sie haben ganz
verschiedene Folgen:
  HAT_PARAMS   UFFHasAllMoleculeParams == True   -> Relax laeuft, Zustand lebt
  FF_NONE      Kraftfeld ist None/Ausnahme       -> Zustand wird VERWORFEN
  STILL_FALSCH HasAllParams False, FF aber da    -> Relax laeuft mit ERFUNDENEN
                                                    Parametern (am gefaehrlichsten:
                                                    kein Fehler, falsche Physik)

NENNER: die Metallliste kommt aus dem Korpus, nicht aus dem Periodensystem.
"""
import sys
import collections

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)

RDLogger.DisableLog("rdApp.*")

# Die Metalle, die im Korpus wirklich vorkommen -- Reihenfolge nach Haeufigkeit
# aus der Metallverteilung (19.08.: Ir 71,6 % auf der Haerteklasse).  Wer hier
# fehlt, wurde nicht gemessen; das ist der ehrliche Nenner dieser Messung.
METALLE = [
    "Ir", "Ru", "Rh", "Pd", "Pt", "Cu", "Zn", "Ni", "Co", "Fe", "Mn", "Cr",
    "Mo", "W", "Re", "Os", "Ag", "Au", "Cd", "Hg", "Ti", "Zr", "Hf", "V",
    "Nb", "Ta", "Sc", "Y", "La", "Ce", "Eu", "Gd", "Yb", "Lu", "Al", "Ga",
    "In", "Sn", "Pb", "Sb", "Bi", "Mg", "Ca", "Sr", "Ba", "Li", "Na", "K",
    "U", "Th",
]


def _metallacyclus(sym: str):
    """Minimaler Fuenfring M-C-C-C-C: genau die Geometrie, die der Falter sieht.

    Ohne explizite Valenzangabe lehnt RDKit viele Uebergangsmetalle ab; die
    eckige Klammer plus Ladung 0 laesst die Sanitisierung durch.
    """
    smi = "[%s]1CCCC1" % sym
    mol = Chem.MolFromSmiles(smi, sanitize=False)
    if mol is None:
        return None, "SMILES_ABGELEHNT"
    try:
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            mol,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
    except Exception as exc:
        return None, "SANITIZE_FEHLER:%s" % type(exc).__name__
    mol = Chem.AddHs(mol)
    try:
        if AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0:
            return None, "EMBED_FEHLER"
    except Exception as exc:
        return None, "EMBED_AUSNAHME:%s" % type(exc).__name__
    return mol, ""


def main() -> int:
    zaehler = collections.Counter()
    zeilen = []
    for sym in METALLE:
        mol, fehler = _metallacyclus(sym)
        if mol is None:
            zaehler["NICHT_BAUBAR"] += 1
            zeilen.append((sym, "NICHT_BAUBAR", fehler))
            continue

        try:
            hat = bool(AllChem.UFFHasAllMoleculeParams(mol))
        except Exception:
            hat = False

        ff = None
        ff_fehler = ""
        try:
            ff = AllChem.UFFGetMoleculeForceField(mol)
        except Exception as exc:
            ff_fehler = type(exc).__name__

        if ff is None:
            fall = "FF_NONE"          # -> `continue` im Falter: Zustand VERLOREN
        elif hat:
            fall = "HAT_PARAMS"       # -> alles gut
        else:
            fall = "STILL_FALSCH"     # -> Relax mit erfundenen Parametern
        zaehler[fall] += 1
        zeilen.append((sym, fall, ff_fehler))

    n = len(METALLE)
    print("=" * 68)
    print("UFF auf dem Metallacyclus -- Nenner %d Metalle aus dem Korpus" % n)
    print("=" * 68)
    for fall in ("HAT_PARAMS", "STILL_FALSCH", "FF_NONE", "NICHT_BAUBAR"):
        k = zaehler[fall]
        print("  %-14s %3d   %5.1f %%" % (fall, k, 100.0 * k / n if n else 0.0))
    print()
    for fall in ("FF_NONE", "STILL_FALSCH"):
        treffer = [s for s, f, _ in zeilen if f == fall]
        if treffer:
            print("  %s: %s" % (fall, " ".join(treffer)))
    print()
    if zaehler["FF_NONE"]:
        print("🔴 FF_NONE ist NICHT leer: fuer diese Metalle verwirft "
              "_ring_pucker:1129 JEDEN Faltungszustand -- stumm.")
    if zaehler["STILL_FALSCH"]:
        print("⚠️  STILL_FALSCH ist NICHT leer: hier laeuft der Relax mit "
              "erfundenen Parametern.  Kein Fehler, falsche Physik.")
    if not zaehler["FF_NONE"] and not zaehler["STILL_FALSCH"]:
        print("✅ Keine der beiden Fallen greift -- die These ist WIDERLEGT, "
              "die Faltungsluecke am Metallacyclus hat eine andere Ursache.")
    print()
    print("⚠️ GRENZE DIESER MESSUNG: gemessen am MINIMALEN Metallacyclus ohne "
          "Donoratome und ohne Ladung.  Ein echtes System kann zusaetzlich "
          "scheitern, nie aber weniger.  Das hier ist eine UNTERGRENZE.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
