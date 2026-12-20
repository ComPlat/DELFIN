"""GUPPY = geometry, OCCUPIER = spin: the spin carry is a report, never a hand-over.

User decision 18.12.2026, after the OCCUPIER archive study (3,795 runs):
no multiplicity list, order, pruning or broken-symmetry hint crosses from
GUPPY or the constructor funnel into OCCUPIER.  OCCUPIER keeps its own
parity-based sequences and selection rules.  Plain GFN2 -- what GUPPY runs --
put a too-low multiplicity first in 53 % of 300 systems, and as a pruner it
would have dropped OCCUPIER's winner in 13 %.

MANTA_SPIN_CARRY (#1295) used to put the carried multiplicities into the run
config (``_manta_spin_candidates``) and into every branch.json.  Nothing read
them, but a value handed on is a value someone will read.  It is advisory
now: GUPPY/spin_carry.json says so about itself, and nothing else carries it.
"""

from __future__ import annotations

import json
from pathlib import Path

import delfin
import delfin.guppy_sampling as sampling
import delfin.manta._gfnff_rank as ranking
from delfin.common.control_validator import CONTROL_FIELD_SPECS

PACKAGE = Path(delfin.__file__).resolve().parent
KCAL = 1.0 / sampling._KCAL_PER_HARTREE


def _package_sources():
    for path in sorted(PACKAGE.rglob("*.py")):
        yield path, path.read_text(encoding="utf-8", errors="ignore")


def test_no_module_hands_spin_candidates_on_in_the_config():
    carriers = [str(p.relative_to(PACKAGE)) for p, text in _package_sources()
                if "_manta_spin_candidates" in text or '"carried_spins"' in text]
    assert carriers == []


def test_the_spin_carry_keys_say_they_are_advisory():
    specs = {spec.name: spec for spec in CONTROL_FIELD_SPECS}
    for key in ("MANTA_SPIN_CARRY", "MANTA_SPIN_WINDOW"):
        assert specs[key].help.startswith("Advisory, OCCUPIER does not read it."), key


def test_spin_carry_json_says_it_is_advisory_and_the_funnel_hands_nothing_on(
        monkeypatch, tmp_path):
    table = {(1, 1): 0.0, (1, 3): -5.0}

    def synthetic_screen(block, *, charge=0, uhf=0, method="gfn2", solvent="", **_kw):
        return table[(1, uhf + 1)]

    def synthetic_xtb_opt(inp, out, working_dir=None, isolate=True, **_kw):
        text = Path(inp).read_text(encoding="utf-8")
        header, *body = text.split("*xyz", 1)[1].splitlines()
        rows = [r for r in body if r.strip() and r.strip() != "*"]
        work = Path(working_dir) if working_dir else Path(inp).parent
        (work / "XTB.xyz").write_text(f"{len(rows)}\nx\n" + "\n".join(rows) + "\n",
                                      encoding="utf-8")
        energy = -100.0 + table[(1, int(header.split()[1]))] * KCAL
        Path(out).write_text(f"FINAL SINGLE POINT ENERGY {energy:.12f}\n", encoding="utf-8")
        return True

    def no_global_manager():
        raise RuntimeError("no global manager in this test")

    monkeypatch.setattr(ranking, "available", lambda *a, **k: True)
    monkeypatch.setattr(ranking, "gfnff_energy", synthetic_screen)
    monkeypatch.setattr(sampling, "run_orca", synthetic_xtb_opt)
    monkeypatch.setattr(sampling, "get_global_manager", no_global_manager)

    frame = [(1, ["Ni 0.000000 0.000000 0.000000", "O 0.000000 0.000000 2.000000"],
              "iso1", "isomer")]
    workdir = tmp_path / "GUPPY"
    outcome = {}
    assert sampling.run_funnel(
        frame, smiles="", resolved_charge=0, mol_template=None,
        input_file=tmp_path / "in.txt", runs=1, pal=2, maxcore=500, parallel_jobs=1,
        method="XTB2", output_file=workdir / "GUPPY_try.xyz", workdir=workdir, seed=1,
        allow_partial=True, multiplicities=[1, 3], refine="none", spin_carry=2,
        spin_window_kcal=25.0, outcome=outcome) == 0
    report = json.loads((workdir / "spin_carry.json").read_text(encoding="utf-8"))
    assert "OCCUPIER does not read it" in report["advisory"]
    assert [c["multiplicity"] for c in report["carried"]] == [3, 1]
    assert "carried_spins" not in outcome
