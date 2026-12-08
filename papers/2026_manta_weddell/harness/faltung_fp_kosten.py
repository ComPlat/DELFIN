#!/usr/bin/env python3
"""faltung_fp_kosten.py -- die ZWEI FALLEN des Faltungs-Fingerabdrucks, gemessen.

Der Fingerabdruck soll das Praedikat der Entdopplung im Bau verschaerfen:

    rmsd < thr        ->        rmsd < thr  UND  gleicher Faltungs-Fingerabdruck

Zwei Dinge duerfen dabei nicht ANGENOMMEN werden:

  (a) RINGIMPORT.  Ein Import von ``delfin.manta._ring_pucker`` in
      ``delfin.manta.assemble_complex`` koennte zirkulaer sein.  Gemessen wird das,
      indem beide Reihenfolgen in je einem FRISCHEN Interpreter versucht werden --
      eine Zirkularitaet zeigt sich nur, wenn das zuerst geladene Modul das andere
      mitten im eigenen Laden anfordert.

  (b) KOSTEN.  Eine Cremer-Pople-Auswertung je Ring je Frame in einer
      Entdopplungsschleife kann quadratisch werden.  Gemessen werden die Stueck-
      kosten von ``_cp_theta_phi`` und -- als Gegenprobe -- die von TFD
      (``_tfd``), dem Instrument, das der Faltungserzeuger fuer sich selbst
      benutzt.  Dazu die WORST-CASE-Paarzahl der drei Entdopplungsstellen, damit
      aus Stueckkosten eine Gesamtzahl wird.

DIESES SKRIPT MISST NUR.  Es baut nichts, es aendert nichts, es startet keinen
Bau- oder Augenlauf.

Aufruf:  /opt/delfin311/bin/python harness/faltung_fp_kosten.py
"""
from __future__ import annotations

import json
import subprocess
import sys
import time
from pathlib import Path

PY = "/opt/delfin311/bin/python"

# ---------------------------------------------------------------- (a) Ringimport
_PROBE = str(Path(__file__).with_name("faltung_fp_importprobe.py"))


def ringimport() -> dict:
    """Beide Ladereihenfolgen in je einem FRISCHEN Interpreter, plus die Frage,
    wen ``_ring_pucker`` beim Laden ueberhaupt mitzieht.  Der Probelauf liegt in
    einer EIGENEN DATEI -- an einen Interpreter wird kein Programmtext uebergeben."""
    out = {}
    for modus in ("rp_zuerst", "ac_zuerst", "mitgezogen"):
        r = subprocess.run([PY, _PROBE, modus],
                           capture_output=True, text=True, timeout=900)
        out[modus] = {
            "rc": r.returncode,
            "stdout": r.stdout.strip(),
            "stderr": r.stderr.strip().splitlines()[-3:] if r.stderr.strip() else [],
        }
    return out


# --------------------------------------------------------------------- (b) Kosten
def _rdkit_ligand(smiles: str):
    from rdkit import Chem
    from rdkit.Chem import AllChem
    m = Chem.AddHs(Chem.MolFromSmiles(smiles))
    AllChem.EmbedMolecule(m, randomSeed=0xF00D)
    return m


def kosten(n_wdh: int = 2000) -> dict:
    import numpy as np
    from delfin.manta._ring_pucker import _cp_theta_phi, _cp_abstand, _tfd

    res: dict = {}

    # -- CP je Ring: reine Stueckkosten, ueber echte Ringgroessen
    for n in (5, 6, 7):
        P = np.asarray(
            [[np.cos(2 * np.pi * j / n), np.sin(2 * np.pi * j / n),
              0.25 * (-1) ** j] for j in range(n)], float)
        ring = list(range(n))
        t0 = time.perf_counter()
        for _ in range(n_wdh):
            _cp_theta_phi(P, ring)
        dt = (time.perf_counter() - t0) / n_wdh
        res[f"cp_theta_phi_n{n}_us"] = round(dt * 1e6, 3)

    a, b = (0.5, 90.0, 12.0), (0.5, 180.0, 300.0)
    t0 = time.perf_counter()
    for _ in range(n_wdh):
        _cp_abstand(a, b)
    res["cp_abstand_us"] = round((time.perf_counter() - t0) / n_wdh * 1e6, 3)

    # -- TFD: die Gegenprobe.  Zwei Konformere EINER Mol, wie _tfd_distinct sie sieht.
    try:
        from rdkit import Chem
        from rdkit.Chem import AllChem
        m = _rdkit_ligand("C1CCCCC1c1ccccc1OCC")          # Cyclohexyl-Phenyl-Ether
        m2 = Chem.Mol(m)
        AllChem.EmbedMultipleConfs(m2, numConfs=2, randomSeed=0xBEEF)
        res["tfd_mol_atome"] = int(m2.GetNumAtoms())
        n_tfd = 200
        t0 = time.perf_counter()
        for _ in range(n_tfd):
            _tfd(m2, 0, 1)
        res["tfd_paar_us"] = round((time.perf_counter() - t0) / n_tfd * 1e6, 3)
    except Exception as e:                                # pragma: no cover
        res["tfd_paar_us"] = f"FEHLER {e!r}"

    # -- Worst case Paarzahlen der drei Stellen (aus dem Quelltext abgelesen)
    #    :3294  assemble_heteroleptic_ensemble  MAX_EVAL=64 Kombos x n_frames<=6 gehalten
    #    :5377  assemble_from_config            MAX_EVAL=64 x n_frames<=6
    #    :3959  _dedup_builds                   max_builds*3 = 180 Kandidaten, alle gehalten
    res["worst_case"] = {
        ":3294 Kandidaten": 64, ":3294 gehalten_max": 6, ":3294 Paare": 64 * 6,
        ":5377 Kandidaten": 64, ":5377 gehalten_max": 6, ":5377 Paare": 64 * 6,
        ":3959 Kandidaten": 180, ":3959 gehalten_max": 60, ":3959 Paare": 180 * 60,
    }
    # Fingerabdruck EINMAL je Frame (zwischengespeichert) statt einmal je PAAR:
    res["auswertungen_je_stelle"] = {
        "cp_je_frame_zwischengespeichert": {
            ":3294": 64, ":5377": 64, ":3959": 180},
        "cp_je_paar_naiv": {
            ":3294": 64 * 6 * 2, ":5377": 64 * 6 * 2, ":3959": 180 * 60 * 2},
    }
    return res


def main() -> int:
    bericht = {"ringimport": ringimport(), "kosten": kosten()}
    print(json.dumps(bericht, indent=2, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
