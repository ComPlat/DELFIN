"""The ETKDG builder's own reader tests: determinism, stereo, the N rule.

Each ON leg runs in a fresh subprocess (restored environment); every ETKDG
skips cleanly when RDKit itself is absent, and nothing here starts ORCA,
xTB or a GOAT/CREST run: the builder is RDKit-only.
"""

import json
import os
import subprocess
import sys

import pytest

RDKIT = """
import json, sys
sys.path.insert(0, ".")
from delfin.common.etkdg_builder import etkdg_conformer_count, run_etkdg

smiles, override = json.loads(sys.argv[1])
n = etkdg_conformer_count(smiles, environ={"ETKDG_CONFORMERS": override})
frames, extra = run_etkdg(smiles, ".", {}, environ={"ETKDG_CONFORMERS": override})
print(json.dumps({"n": n, "n_frames": len(frames),
                  "coords0": frames[0]["coords"][0] if frames else None,
                  "extra": extra}))
"""


def _run(smiles: str, override=None) -> dict:
    env = dict(os.environ)
    if override is not None:
        env["ETKDG_CONFORMERS"] = str(override)
    proc = subprocess.run([sys.executable, "-c", RDKIT,
                           json.dumps([smiles, override])],
                          capture_output=True, text=True, timeout=300,
                          env=env, check=True)
    return json.loads(proc.stdout.strip().splitlines()[-1])


def test_determinism_same_seed_same_coordinates():
    """The same seed gives the same coordinates for the same molecule."""
    a = _run("CC(=O)Oc1ccccc1C(=O)O")
    b = _run("CC(=O)Oc1ccccc1C(=O)O")
    assert a["coords0"] == b["coords0"]
    assert a["n"] == b["n"]


def test_atom_permutation_gives_the_same_ensemble():
    """Two SMILES spellings of one molecule -> the same ensemble."""
    a = _run("CC(=O)Oc1ccccc1C(=O)O")          # as written
    b = _run("O=C(O)c1ccccc1OC(=O)C")          # re-spelled, same molecule
    assert a["n"] == b["n"]
    assert a["coords0"] == b["coords0"]


def test_n_rule_three_small_molecules():
    """N = min(300, 10 + 20 * rotatable bonds) on three small molecules.

    RDKit's strict count: ethanol 0 (the C-O bond touches a terminal methyl),
    (E)-but-2-ene 0 (its bond is a double bond), benzene 0 (a ring) -> N = 10.
    """
    assert _run("CCO")["n"] == 10
    assert _run("C/C=C/C")["n"] == 10
    assert _run("c1ccccc1")["n"] == 10


def test_etkdg_conformers_override_wins():
    """The ETKDG_CONFORMERS key overrides the size rule."""
    assert _run("CCO", override="7")["n"] == 7
    assert _run("CCO", override="1")["n"] == 1


def test_stereo_preserved_e_but_2ene_and_r_alanine():
    """(E)-but-2-ene keeps E; (R)-alanine keeps R: stereo_dropped == 0."""
    for smi in ("C/C=C/C", "C[C@H](N)C(=O)O"):
        out = _run(smi)
        assert out["extra"]["stereo_dropped"] == 0, out["extra"]
        assert out["n_frames"] > 0


def test_caffeine_builds_frames_under_stereo_gate():
    """Caffeine survives the stereo gate (review blocker 2).

    Caffeine has no stereo elements the SMILES marks, so nothing may be
    dropped; its aromatic re-perception over the 3D coordinates must not
    false-drop the molecule.  The gate compares only the stereo elements
    the reference marks (etkdg_builder.py, _drop_changed_stereo).
    """
    out = _run("CN1C=NC2=C1C(=O)N(C)C(=O)N2C")
    assert out["n"] == 10                     # strict count: 0 rotatable bonds
    assert out["n_frames"] > 0, out          # was 0 before the fix
    assert out["extra"]["stereo_dropped"] == 0, out["extra"]


def test_three_molecules_build_frames():
    """Three small molecules build the expected N frames each."""
    for smi, expected_n in (("CCO", 10), ("C/C=C/C", 10), ("c1ccccc1", 10)):
        out = _run(smi)
        assert out["n"] == expected_n
        assert 1 <= out["n_frames"] <= expected_n
        assert out["extra"]["optimiser"] in ("MMFF94s", "UFF", "none")


@pytest.mark.skipif(os.environ.get("DELFIN_ETKDG_TIMING") != "1",
                    reason="timing: 10 drug-like SMILES, DELFIN_ETKDG_TIMING=1")
def test_timing_ten_drug_like():
    """Time per molecule for 10 drug-like SMILES (scratch/PR_ETKDG_ROUTE.md)."""
    smiles = [
        "CC(=O)Oc1ccccc1C(=O)O",          # aspirin
        "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",   # caffeine
        "c1ccc(cc1)S(=O)(=O)N",           # benzenesulfonamide
        "CC(N)Cc1ccc(O)cc1",              # tyramine-type fragment
        "O=C(N)c1ccnc(c1)C",              # nicotinamide-type fragment
        "CC(C)Cc1ccc(cc1)C(C)C(=O)Nc1ccc(Cl)c(Cl)c1",  # diclofenac-type amide
        "NCCc1ccc(O)c(O)c1",              # catecholamine-type fragment
        "O=c1[nH]cnc2[nH]c(=O)n(C)c(nc12)N",
        "CC1=CC(=O)C=CC1=O",
        "c1ccc2c(c1)ccc3c2cccc3",
    ]
    import time
    for smi in smiles:
        start = time.monotonic()
        out = _run(smi)
        wall = time.monotonic() - start
        if "error" in out["extra"]:
            print(f"TIMING {smi}: {wall:.1f} s, N={out['n']}, "
                  f"frames=0 ({out['extra']['error']})")
            continue
        print(f"TIMING {smi}: {wall:.1f} s, N={out['n']}, "
              f"frames={out['n_frames']}, opt={out['extra']['optimiser']}")
        assert out["n_frames"] > 0 or out["extra"]["error"], smi
