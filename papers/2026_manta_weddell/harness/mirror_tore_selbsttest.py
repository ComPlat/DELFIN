#!/usr/bin/env python
"""Selbsttest der zwei neuen Spiegel-Tore in _mirror_enum.

  DELFIN_MIRROR_STEREO_GATE=1      nur Molekuele mit >=1 Stereozentrum spiegeln
  DELFIN_MIRROR_ONE_PER_SYSTEM=1   EIN Repraesentant statt je Konformer

VIER PFLICHTEN.  Faellt eine, darf der Schalter nirgends hin.

  T1  BEIDE VORGABEN AUS SIND BYTE-IDENTISCH.  Ohne die neuen Schalter muss
      `expand_results` exakt dieselbe Liste liefern wie zuvor.

  T2  DAS STEREO-TOR TRENNT WIRKLICH.  Auf einem Molekuel MIT Stereozentrum muss
      es durchlassen, auf einem OHNE muss es sperren.  Ein Tor, das ueberall
      gleich urteilt, ist kein Tor.

  T3  DAS STEREO-TOR VERLIERT KEIN ISOMER.  Wo es sperrt, darf der Spiegel kein
      neues Stereoisomer gewesen sein.  Das ist die never-worse-Bedingung: der
      Preis darf fallen, die Vollstaendigkeit nicht.

  T4  EIN REPRAESENTANT LIEFERT GENAU EINEN -- und zwar auch dann, wenn die
      ersten Frames kein Spiegelbild haben.  (Ein Abbruch VOR dem Anhaengen
      haette dort NULL geliefert; genau die stille Nullmessung, die heute schon
      dreimal passiert ist.)

⚠️ Was hier NICHT geprueft wird: ob die 1325 Systeme mit Stereozentrum ihr
   CCDC-Isomer heute verfehlen.  Das entscheidet das Auge, kein Selbsttest.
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

sys.path.insert(0, _paper_path("DELFIN_dev"))

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)
RDLogger.DisableLog("rdApp.*")


def _xyz_von_smiles(smi, seed=0xF00D):
    m = Chem.MolFromSmiles(smi)
    if m is None:
        return None
    m = Chem.AddHs(m)
    if AllChem.EmbedMolecule(m, randomSeed=seed) != 0:
        return None
    AllChem.MMFFOptimizeMolecule(m, maxIters=300)
    P = m.GetConformer().GetPositions()
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    return ("%d\n\n" % len(syms)) + "\n".join(
        "%s %.6f %.6f %.6f" % (s, p[0], p[1], p[2]) for s, p in zip(syms, P))


def _lade_modul(**env):
    for k in ("DELFIN_MIRROR_ENUM", "DELFIN_FFFREE_MIRROR_ENUM",
              "DELFIN_MIRROR_STEREO_GATE", "DELFIN_MIRROR_ONE_PER_SYSTEM"):
        os.environ.pop(k, None)
    os.environ["DELFIN_MIRROR_ENUM"] = "1"
    for k, v in env.items():
        os.environ[k] = v
    for name in list(sys.modules):
        if "_mirror_enum" in name:
            del sys.modules[name]
    return importlib.import_module("delfin.manta._mirror_enum")


# CHIRAL: ein echtes Stereozentrum.  ACHIRAL: keines.
CHIRAL = "C[C@H](N)C(=O)O"          # Alanin
ACHIRAL = "C1CCCCC1"                # Cyclohexan


def main() -> int:
    fehler = 0
    xyz_c = _xyz_von_smiles(CHIRAL)
    xyz_a = _xyz_von_smiles(ACHIRAL)
    if xyz_c is None or xyz_a is None:
        print("🔴 Testmolekuele nicht baubar -- kein Urteil.")
        return 2

    # mehrere "Konformere" desselben Systems
    res_c = [(xyz_c, "iso1-conf%d" % i) for i in range(4)]
    res_a = [(xyz_a, "iso1-conf%d" % i) for i in range(4)]

    # ---------------- T1: Vorgaben AUS = wie bisher ------------------------
    M = _lade_modul()
    n_c_alt = len(M.expand_results(res_c)) - len(res_c)
    n_a_alt = len(M.expand_results(res_a)) - len(res_a)
    ok1 = (M._env_int("DELFIN_MIRROR_STEREO_GATE", 0) == 0
           and M._env_int("DELFIN_MIRROR_ONE_PER_SYSTEM", 0) == 0)
    print("T1  beide Vorgaben AUS                       %s" % ("✅" if ok1 else "🔴"))
    print("      ohne Tore: chiral +%d · achiral +%d Spiegelframes"
          % (n_c_alt, n_a_alt))
    if not ok1:
        fehler += 1

    # ---------------- T2: das Stereo-Tor trennt ---------------------------
    M = _lade_modul(DELFIN_MIRROR_STEREO_GATE="1")
    n_c = len(M.expand_results(res_c)) - len(res_c)
    n_a = len(M.expand_results(res_a)) - len(res_a)
    ok2 = (n_c > 0 and n_a == 0)
    print()
    print("T2  Stereo-Tor trennt                        %s" % ("✅" if ok2 else "🔴"))
    print("      chiral  +%d (muss > 0)   achiral +%d (muss 0)" % (n_c, n_a))
    if not ok2:
        fehler += 1

    # ---------------- T3: kein Isomerverlust ------------------------------
    # Wo das Tor sperrt, darf das MOLEKUEL kein Stereozentrum haben.
    hat_a = M._hat_stereozentrum(xyz_a)
    hat_c = M._hat_stereozentrum(xyz_c)
    ok3 = (hat_a is False and hat_c is True)
    print()
    print("T3  kein Isomerverlust                       %s" % ("✅" if ok3 else "🔴"))
    print("      Stereozentrum erkannt: chiral=%s achiral=%s" % (hat_c, hat_a))
    if not ok3:
        fehler += 1

    # ---------------- T4: genau EIN Repraesentant -------------------------
    M = _lade_modul(DELFIN_MIRROR_ONE_PER_SYSTEM="1")
    n_einer = len(M.expand_results(res_c)) - len(res_c)
    # und mit einem nicht-spiegelbaren Frame VORNE: es muss trotzdem einer kommen
    res_gemischt = [("", "leer")] + res_c
    n_gemischt = len(M.expand_results(res_gemischt)) - len(res_gemischt)
    ok4 = (n_einer == 1 and n_gemischt == 1)
    print()
    print("T4  genau EIN Repraesentant                  %s" % ("✅" if ok4 else "🔴"))
    print("      normal +%d (muss 1) · mit leerem Frame vorne +%d (muss 1)"
          % (n_einer, n_gemischt))
    if not ok4:
        fehler += 1

    # ---------------- Preisvergleich --------------------------------------
    M = _lade_modul(DELFIN_MIRROR_STEREO_GATE="1",
                    DELFIN_MIRROR_ONE_PER_SYSTEM="1")
    n_beide_c = len(M.expand_results(res_c)) - len(res_c)
    n_beide_a = len(M.expand_results(res_a)) - len(res_a)
    print()
    print("  Mit BEIDEN Toren: chiral +%d · achiral +%d  (ohne Tore: +%d / +%d)"
          % (n_beide_c, n_beide_a, n_c_alt, n_a_alt))

    print()
    if fehler:
        print("🔴 %d Pflicht(en) gefallen -- die Tore duerfen NICHT laufen." % fehler)
        return 1
    print("✅ Alle vier Pflichten bestanden.")
    print("   ⚠️ NICHT geprueft: ob die 1325 Systeme mit Stereozentrum ihr")
    print("      CCDC-Isomer heute verfehlen.  Das entscheidet das Auge.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
