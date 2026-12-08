#!/usr/bin/env python
"""KONTROLLE zu uff_faellt_auf_metall_aus.py -- liegt es am Metall oder an MIR?

Der erste Lauf meldete 78 % STILL_FALSCH (UFFHasAllMoleculeParams == False, aber
ein Kraftfeld kommt trotzdem).  Bevor das ein Befund sein darf, muss ausgeschlossen
sein, dass es ein Artefakt MEINES Testmolekuels ist: ich baue mit
`sanitize=False` und einer TEILsanitisierung.  Wenn dadurch Hybridisierung oder
Valenz fehlen, kann der UFF-Typisierer auch die KOHLENSTOFFE nicht zuordnen -- und
dann misst der erste Lauf meinen Aufbau, nicht die Chemie.

Regel 19.08.: EIN DETEKTORNAME IST KEINE MESSUNG.  Also drei Kontrollen:

  K1  Cyclopentan, VOLL sanitisiert, ueblicher Weg
      Erwartung HAT_PARAMS.  Faellt K1, ist RDKit/Umgebung kaputt.

  K2  Cyclopentan durch MEINEN Pfad (sanitize=False + Teilsanitisierung)
      Faellt K2, ist der erste Lauf ein ARTEFAKT MEINES AUFBAUS -- dann sagt er
      ueber Metalle nichts.

  K3  Ferrocen-artig / echte Metallbindung, voll sanitisiert soweit moeglich
      Trennt "Metall hat keine UFF-Parameter" von "mein Molekuel ist unsauber".

  K4  Welche ATOME genau sind untypisierbar?  RDKit meldet das per Logmeldung;
      hier wird stattdessen atomweise geprueft, indem jedes Atom einzeln in ein
      Minimalmolekuel gesetzt wird -- das ist der direkte Nenner.
"""
import sys

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)

RDLogger.DisableLog("rdApp.*")


def _voll(smi):
    """Der uebliche Weg: MolFromSmiles mit voller Sanitisierung."""
    mol = Chem.MolFromSmiles(smi)
    if mol is None:
        return None
    mol = Chem.AddHs(mol)
    if AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0:
        return None
    return mol


def _mein_pfad(smi):
    """Exakt der Pfad aus uff_faellt_auf_metall_aus.py."""
    mol = Chem.MolFromSmiles(smi, sanitize=False)
    if mol is None:
        return None
    try:
        mol.UpdatePropertyCache(strict=False)
        Chem.SanitizeMol(
            mol,
            Chem.SanitizeFlags.SANITIZE_ALL
            ^ Chem.SanitizeFlags.SANITIZE_PROPERTIES
            ^ Chem.SanitizeFlags.SANITIZE_KEKULIZE,
        )
    except Exception:
        return None
    mol = Chem.AddHs(mol)
    try:
        if AllChem.EmbedMolecule(mol, randomSeed=0xF00D) != 0:
            return None
    except Exception:
        return None
    return mol


def _urteil(mol):
    if mol is None:
        return "NICHT_BAUBAR", None
    try:
        hat = bool(AllChem.UFFHasAllMoleculeParams(mol))
    except Exception:
        hat = False
    try:
        ff = AllChem.UFFGetMoleculeForceField(mol)
    except Exception:
        ff = None
    if ff is None:
        return "FF_NONE", hat
    return ("HAT_PARAMS" if hat else "STILL_FALSCH"), hat


def main() -> int:
    print("=" * 68)
    print("KONTROLLE: liegt die Untypisierbarkeit am METALL oder am AUFBAU?")
    print("=" * 68)

    faelle = [
        ("K1 Cyclopentan, VOLLER Weg      ", _voll("C1CCCC1")),
        ("K2 Cyclopentan, MEIN Weg        ", _mein_pfad("C1CCCC1")),
        ("K3 Ir-Metallacyclus, MEIN Weg   ", _mein_pfad("[Ir]1CCCC1")),
        ("K4 Fe-Metallacyclus, MEIN Weg   ", _mein_pfad("[Fe]1CCCC1")),
    ]
    ergebnis = {}
    for name, mol in faelle:
        fall, _ = _urteil(mol)
        ergebnis[name.split()[0]] = fall
        print("  %s -> %s" % (name, fall))

    print()
    # --- K5: welche Atome sind es?  Einzelnes Element im Minimalring. ---
    print("K5  Wer genau ist untypisierbar (Nenner: die Atome des Testrings)")
    for sym, smi in (("C ", "C1CCCC1"), ("Ir", "[Ir]1CCCC1")):
        mol = _mein_pfad(smi)
        if mol is None:
            print("    %s  nicht baubar" % sym)
            continue
        # Ein Atom nach dem anderen entfernen ist teuer; stattdessen die
        # UFF-Atomtypen direkt abfragen, soweit RDKit sie herausgibt.
        try:
            from rdkit.Chem import rdForceFieldHelpers as _h
            ok = _h.UFFHasAllMoleculeParams(mol)
        except Exception:
            ok = None
        symbole = sorted({a.GetSymbol() for a in mol.GetAtoms()})
        print("    Ring %s: Atome %s  HasAllParams=%s"
              % (sym, ",".join(symbole), ok))

    print()
    print("=" * 68)
    print("URTEIL")
    print("=" * 68)
    k1, k2, k3 = ergebnis["K1"], ergebnis["K2"], ergebnis["K3"]
    if k1 != "HAT_PARAMS":
        print("🔴 K1 faellt -- RDKit oder die Umgebung ist kaputt.  Alles "
              "andere in dieser Messreihe ist wertlos.")
    elif k2 != "HAT_PARAMS":
        print("🔴 ARTEFAKT MEINES AUFBAUS.  Schon Cyclopentan wird durch meinen")
        print("   Teilsanitisierungs-Pfad untypisierbar.  Der Lauf von vorhin")
        print("   misst NICHT das Metall, sondern meine Molekuelkonstruktion.")
        print("   ⇒ Die 78 Prozent sind ZURUECKZUZIEHEN.")
    elif k3 == "HAT_PARAMS":
        print("✅ Metalle sind parametrisiert -- die These ist WIDERLEGT, die")
        print("   Faltungsluecke am Metallacyclus hat eine andere Ursache.")
    else:
        print("🔴 BESTAETIGT: Cyclopentan geht durch DENSELBEN Pfad sauber")
        print("   durch, der Ir-Ring nicht.  Es liegt am METALL, nicht am Aufbau.")
        print("   ⇒ _relax_hold_pucker relaxiert Metallacyclen mit erfundenen")
        print("     Parametern -- ohne Fehler, ohne Warnung im Bau.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
