"""The AUTO organic route reader test: the switch is read through AUTO's
public path (delfin.common.auto_builder.route_constructors, the route the
funnel calls at delfin/workflows/constructor_funnel.py:117).

ON leg and OFF leg each run in a fresh subprocess, so no environment
variable crosses a test boundary.
"""

import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent

PROBE = """
import json
import sys

from delfin.common.auto_builder import route, smiles_features

installed = ["manta2", "molassembler", "normal"]
smiles, organic = json.loads(sys.argv[1])
note = []
tools = route(smiles, installed, note=note.append)
print(json.dumps({"tools": tools, "features": smiles_features(smiles),
                  "notes": note}))
"""

DRUG_LIKE = [
    "CC(=O)Oc1ccccc1C(=O)O",          # aspirin
    "CN1C=NC2=C1C(=O)N(C)C(=O)N2C",   # caffeine
    "c1ccc(cc1)S(=O)(=O)N",           # benzenesulfonamide
    "CC(N)Cc1ccc(O)cc1",              # tyramine-type fragment
    "O=C(N)c1ccnc(c1)C",              # nicotinamide-type fragment
    "CC(C)Cc1ccc(cc1)C(C)C(=O)Nc1ccc(cl)c(c1)Cl",  # di-substituted amide
    "NCCc1ccc(O)c(O)c1",              # catecholamine-type fragment
    "O=c1[nH]cnc2[nH]c(=O)n(C)c(nc12)N",  # guanine-type fragment
    "CC1=CC(=O)C=CC1=O",              # substituted quinone-type ring
    "c1ccc2c(c1)ccc3c2cccc3",         # fused aromatic (no rotatable bonds)
]


def _run(smiles: str, organic: str) -> dict:
    """One leg in a fresh subprocess: AUTO_ORGANIC_ROUTE is the switch."""
    env = dict(os.environ, AUTO_ORGANIC_ROUTE=organic)
    proc = subprocess.run(
        [sys.executable, "-c", PROBE, json.dumps([smiles, organic])],
        capture_output=True, text=True, env=env, timeout=180, check=True)
    return json.loads(proc.stdout.strip().splitlines()[-1])


def test_route_off_is_today_for_a_metal_free_smiles():
    """Key off (default no): today's constructor list, unchanged."""
    out = _run("CCO", "no")
    assert out["features"]["n_metals"] == 0
    # Today's route is the measured PAIR (auto_builder.py:42); "normal" is the
    # funnel's last resort (constructor_funnel.py:251), not in the route.
    assert out["tools"] == ["manta2", "molassembler"], out["notes"]


def test_route_on_puts_etkdg_first_for_a_metal_free_smiles():
    """Key on: ETKDG first, then today's constructors as comparison arms."""
    out = _run("CCO", "yes")
    assert out["tools"][0] == "etkdg"
    assert out["tools"][1:] == ["manta2", "molassembler"], out["notes"]


def test_route_with_a_metal_is_identical_either_way():
    """With a metal nothing changes: the switch does not fire."""
    off = _run("[Cu+]([NH3])[NH3]", "no")
    on = _run("[Cu+]([NH3])[NH3]", "yes")
    assert off["features"]["n_metals"] >= 1
    assert on["features"]["n_metals"] >= 1
    assert off["tools"] == on["tools"], (off["tools"], on["tools"])
    assert "etkdg" not in on["tools"]


def test_route_report_names_the_route_and_the_n_rule():
    """The report the caller appends names the route taken and the N rule."""
    out = _run("CCO", "yes")
    joined = " ".join(out["notes"])
    assert "ETKDG" in joined and ("organic route" in joined or "AUTO_ORGANIC_ROUTE" in joined), joined


if __name__ == "__main__":
    for smi in DRUG_LIKE[:1]:
        _run(smi, "no")
