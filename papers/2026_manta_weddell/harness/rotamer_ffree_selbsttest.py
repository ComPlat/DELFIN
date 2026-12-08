#!/usr/bin/env python
"""Selbsttest der FF-freien Torsionsaufzaehlung (Aufgabe #17).

BEFUND 27.08.: `_rotamer_diversity.apply_if_enabled` hatte GENAU EINE
Aufrufstelle, und die lag im LEGACY-Schwanz (`smiles_converter.py:35799`).
Der FF-freie Komplexpfad bekam NULL Torsionsaufzaehlung -- dieselbe Bauform wie
am 10.08. ("drei additive Module laufen nur auf Legacy"), nur in dieser Richtung.

⚠️ UND DIESES MODUL IST DER RICHTIGE MECHANISMUS FUER #17, nicht
`conformer_enum.py`.  Der dortige Setzer hat 0 Aufrufstellen, kappt STILL bei 7
rotierbaren Bindungen und baut HOMOLEPTISCH.  Dieser hier:
  * DOFs aus dem MOLEKUELGRAPHEN, nie aus SMILES
  * Koordinationsbindungen (M-Donor) ausgeschlossen
  * M-D-INVARIANTE mit Toleranz DELFIN_5L_T6_ROTAMER_MD_TOL (0,05 A)
  * arbeitet auf dem FERTIGEN Frame -- also der echten Bauvorlage

VIER PFLICHTEN:

  T1  VORGABE AUS IST BYTE-IDENTISCH.  `apply_if_enabled` muss die Eingabe
      unveraendert als Einerliste zurueckgeben.

  T2  MIT SCHALTER KOMMEN FRAMES DAZU -- und die Zahl haengt an K.

  T3  DIE M-D-INVARIANTE HAELT.  In jedem erzeugten Frame duerfen sich die
      Metall-Donor-Abstaende um hoechstens die Toleranz aendern.  Das ist die
      never-worse-Bedingung: ein Rotamer, das die Koordination bricht, ist kein
      Konformer, sondern ein kaputter Frame.

  T4  BINDET DIE KAPPE?  K=3 heisst AUSWAEHLEN nach Energie, nicht aufzaehlen.
      Der Test zeigt es -- eine stille Kappung liest sich hinterher wie "mehr
      gab es nicht".

⚠️ Modellsystem, kein Korpuslauf.  Zeigt, OB der Pfad traegt -- nicht, wie viel
   er am Pool bringt.  Das entscheidet der A/B.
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

import numpy as np

sys.path.insert(0, _paper_path("DELFIN_dev"))

try:
    from rdkit import Chem, RDLogger
    from rdkit.Chem import AllChem
except Exception as exc:                                    # pragma: no cover
    print("RDKit fehlt: %s" % exc)
    sys.exit(2)
RDLogger.DisableLog("rdApp.*")

_METALLE = {"Ir", "Ru", "Rh", "Pd", "Pt", "Fe", "Co", "Ni", "Cu", "Zn", "Cd"}


def _testkomplex_als_xyz():
    """Ein Metallkomplex mit rotierbaren Armen -- Zn mit zwei NMe2-Ethylarmen."""
    smi = "CN(C)CC[N]([Zn])CCN(C)C"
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
    m = Chem.AddHs(m)
    try:
        if AllChem.EmbedMolecule(m, randomSeed=0xF00D) != 0:
            return None
        AllChem.MMFFOptimizeMolecule(m, maxIters=400)
    except Exception:
        pass
    P = m.GetConformer().GetPositions()
    syms = [a.GetSymbol() for a in m.GetAtoms()]
    # ⚠️ HEADERLOS -- genau wie `converter_backend._xyz` es erzeugt.  Mein erster
    #    Anlauf schrieb "%d\n\n" davor und T2 fiel: `_parse_delfin_xyz` erkennt
    #    den Zaehlkopf nur, wenn die KOMMENTARZEILE nicht leer ist (`:178` rechnet
    #    `len(raw_lines) - 2`, aber `:165` hat leere Zeilen schon entfernt).  Das
    #    ist ein LATENTER Fehler -- die Pipeline liefert headerlos, er feuert dort
    #    also nicht.  Er feuert bei jedem, der Standard-XYZ mit leerem Kommentar
    #    hereingibt, so wie ich.
    return "\n".join(
        "%-4s %12.6f %12.6f %12.6f" % (s, p[0], p[1], p[2])
        for s, p in zip(syms, P))


def _koordinationssphaere(xyz):
    """Alle Metall-Schweratom-Abstaende unter 2,8 A."""
    zeilen = [z.split() for z in xyz.strip().splitlines() if z.strip()]
    syms = [z[0] for z in zeilen]
    P = np.array([[float(z[1]), float(z[2]), float(z[3])] for z in zeilen])
    aus = {}
    for i, s in enumerate(syms):
        if s not in _METALLE:
            continue
        for j, t in enumerate(syms):
            if j == i or t == "H":
                continue
            d = float(np.linalg.norm(P[i] - P[j]))
            if d < 2.8:
                aus[(i, j)] = d
    return aus


def _modul_mit_schaltern(**env):
    for k in ("DELFIN_5L_T6_ROTAMER_DIVERSITY", "DELFIN_5L_T6_ROTAMER_K"):
        os.environ.pop(k, None)
    for k, v in env.items():
        os.environ[k] = v
    for name in list(sys.modules):
        if "_rotamer_diversity" in name:
            del sys.modules[name]
    return importlib.import_module("delfin.manta._rotamer_diversity")


def main() -> int:
    fehler = 0
    xyz = _testkomplex_als_xyz()
    if xyz is None:
        print("🔴 Testkomplex nicht baubar -- kein Urteil.")
        return 2
    md0 = _koordinationssphaere(xyz)
    print("  Testkomplex: %d Atome, %d Metall-Donor-Kontakte unter 2,8 A"
          % (len(xyz.strip().splitlines()), len(md0)))
    print()

    # ---------------- T1 ---------------------------------------------------
    M = _modul_mit_schaltern()
    aus = M.apply_if_enabled(xyz)
    ok1 = (len(aus) == 1 and aus[0] == xyz)
    print("T1  Vorgabe AUS ist byte-identisch            %s  (%d Frames)"
          % ("✅" if ok1 else "🔴", len(aus)))
    if not ok1:
        fehler += 1

    # ---------------- T2 ---------------------------------------------------
    M = _modul_mit_schaltern(DELFIN_5L_T6_ROTAMER_DIVERSITY="1",
                             DELFIN_5L_T6_ROTAMER_K="3")
    an3 = M.apply_if_enabled(xyz)
    M = _modul_mit_schaltern(DELFIN_5L_T6_ROTAMER_DIVERSITY="1",
                             DELFIN_5L_T6_ROTAMER_K="6")
    an6 = M.apply_if_enabled(xyz)
    ok2 = (len(an3) > 1)
    print("T2  mit Schalter kommen Frames dazu           %s  (K=3 -> %d · K=6 -> %d)"
          % ("✅" if ok2 else "🔴", len(an3), len(an6)))
    if not ok2:
        fehler += 1

    # ---------------- T3: M-D-Invariante -----------------------------------
    tol = 0.05
    schlimmste = 0.0
    verletzt = 0
    for f in an6[1:]:
        md = _koordinationssphaere(f)
        for k, d0 in md0.items():
            d1 = md.get(k)
            if d1 is None:
                verletzt += 1
                continue
            schlimmste = max(schlimmste, abs(d1 - d0))
            if abs(d1 - d0) > tol + 1e-9:
                verletzt += 1
    ok3 = (verletzt == 0)
    print("T3  M-D-Invariante haelt (Toleranz %.2f A)    %s  "
          "(groesste Abweichung %.4f A, %d Verletzungen)"
          % (tol, "✅" if ok3 else "🔴", schlimmste, verletzt))
    if not ok3:
        fehler += 1

    # ---------------- T4: bindet die Kappe? --------------------------------
    bindet = (len(an6) > len(an3))
    print("T4  Kappe K bindet und ist sichtbar           %s"
          % ("⚠ JA" if bindet else "nein"))
    if bindet:
        print("      K=3 liefert %d, K=6 liefert %d Frames.  Die Vorgabe K=3"
              % (len(an3), len(an6)))
        print("      WAEHLT nach Energie AUS, sie zaehlt nicht auf -- und was")
        print("      WAEHLT, hat in dieser Kampagne noch nie gelandet.")
    else:
        print("      Auf diesem Modell bindet sie nicht -- am Korpus kann sie es.")

    print()
    if fehler:
        print("🔴 %d Pflicht(en) gefallen -- der Pfad darf NICHT laufen." % fehler)
        return 1
    print("✅ Alle Pflichten bestanden.")
    print("   ⚠️ Modellsystem, kein Korpuslauf.  Zeigt, OB der Pfad traegt --")
    print("      nicht, wie viel er am Pool bringt.  Das entscheidet der A/B.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
