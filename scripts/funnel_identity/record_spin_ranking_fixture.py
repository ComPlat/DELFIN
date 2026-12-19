"""Run a 3d d6 and a 3d d7 complex through the MANTA funnel at several
multiplicities with real xTB (GFN2 screen through the xtb binary, GFN2-xTB
optimisations through ORCA) and record everything the ranking sees.

This is the real-world example behind
tests/test_guppy_ranks_frames_within_a_multiplicity.py
(tests/fixtures/guppy_spin_ranking/): the CONTROL route runs for real --
MANTA builds, the gfn2 screen scores every (frame, multiplicity) pair, ORCA
optimises every pair (MANTA_SCREEN_KEEP=all, MANTA_REFINE=none).  Every start
frame, every screen single point and every optimisation result is recorded,
so the test replays the same physics on every machine, ORCA or not.

Run it once with origin/main on PYTHONPATH and once with the branch to see
what each version hands on (JOB_ROOT/<molecule>/start.txt and
GUPPY/guppy_run_summary.json); --write-fixture writes the recording into
tests/fixtures/guppy_spin_ranking/<molecule>.json.

    PYTHONPATH=<delfin> python -B scripts/funnel_identity/record_spin_ranking_fixture.py \
        JOB_ROOT [MOLECULE ...] [--keep N] [--write-fixture]
"""

from __future__ import annotations

import hashlib
import json
import logging
import subprocess
import sys
import threading
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from run_cases import _filled_template  # noqa: E402

REPO = Path(__file__).resolve().parents[2]
FIXTURES = REPO / "tests" / "fixtures" / "guppy_spin_ranking"

#: name -> (SMILES, charge, multiplicities).  Both are weak-field 3d
#: complexes with a high-spin ground state, where the GFN2 low-spin bias the
#: OCCUPIER archive study measured (18.12.2026) matters.
MOLECULES = {
    "fe2_d6_tetraammine_dichloro": ("Cl[Fe+2](Cl)([NH3])([NH3])([NH3])[NH3]", 0, "1 3 5"),
    "co2_d7_tetraammine_dichloro": ("Cl[Co+2](Cl)([NH3])([NH3])([NH3])[NH3]", 0, "2 4"),
}

_LOCK = threading.Lock()


def _block_key(block: str) -> str:
    return hashlib.sha256(block.encode("utf-8")).hexdigest()


def _install_recorders(record: dict) -> None:
    import delfin.guppy_sampling as sampling
    import delfin.manta._gfnff_rank as ranking

    real_run_funnel = sampling.run_funnel
    real_run_orca = sampling.run_orca
    real_energy = ranking.gfnff_energy

    def recording_funnel(start_geometries, **kwargs):
        record["frames"] = [{"run_idx": int(idx), "coords": list(coords),
                             "label": label, "source": source}
                            for idx, coords, label, source in start_geometries]
        record["resolved_charge"] = int(kwargs["resolved_charge"])
        return real_run_funnel(start_geometries, **kwargs)

    def recording_screen(block, **kwargs):
        value = real_energy(block, **kwargs)
        with _LOCK:
            record["screen"].append({"block_sha256": _block_key(block),
                                     "uhf": int(kwargs.get("uhf", 0)),
                                     "method": kwargs.get("method"),
                                     "kcal_mol": value})
        return value

    def recording_xtb_opt(inp, out, working_dir=None, isolate=True, **kw):
        ok = real_run_orca(inp, out, working_dir=working_dir, isolate=isolate, **kw)
        text = Path(inp).read_text(encoding="utf-8")
        head, rows = text.split("*xyz", 1)
        header, *body = rows.splitlines()
        multiplicity = int(header.split()[1])
        start = [r for r in body if r.strip() and r.strip() != "*"]
        entry = {"multiplicity": multiplicity, "start_rows": start, "ok": bool(ok),
                 "keywords": head.splitlines()[0]}
        xyz = Path(working_dir or Path(inp).parent) / "XTB.xyz"
        if ok and xyz.exists():
            entry["energy_eh"] = sampling._extract_total_energy_eh(Path(out))
            entry["optimised_rows"] = [r for r in xyz.read_text(encoding="utf-8")
                                       .splitlines()[2:] if r.strip()]
        with _LOCK:
            record["xtb_opt"].append(entry)
        return ok

    sampling.run_funnel = recording_funnel
    sampling.run_orca = recording_xtb_opt
    ranking.gfnff_energy = recording_screen


def _versions() -> dict:
    def first_line(cmd):
        try:
            res = subprocess.run(cmd, capture_output=True, text=True, timeout=60)
        except Exception:                           # noqa: BLE001
            return None
        for line in (res.stdout + res.stderr).splitlines():
            if "version" in line.lower():
                return line.strip()
        return None
    return {"xtb": first_line(["xtb", "--version"])}


def run_one(job_root: Path, name: str, keep: str, write_fixture: bool) -> dict:
    from delfin.common.manta_settings import apply_construction_env
    from delfin.config import read_control_file
    from delfin.workflows import pipeline
    import delfin

    smiles, charge, mults = MOLECULES[name]
    job = job_root / name
    job.mkdir(parents=True, exist_ok=True)
    overrides = {"PAL": "8", "MANTA_SCREEN": "gfn2", "MANTA_SCREEN_KEEP": keep,
                 "MANTA_MULTIPLICITIES": mults, "MANTA_OPT": "xtb",
                 "MANTA_REFINE": "none", "MANTA_REFINE_TOPK": "0"}
    control = job / "CONTROL.txt"
    control.write_text(_filled_template("MANTA", charge, overrides), encoding="utf-8")
    (job / "input.txt").write_text(smiles + "\n", encoding="utf-8")

    record = {"molecule": name, "smiles": smiles, "charge": charge,
              "multiplicities": [int(m) for m in mults.split()],
              "screen_method": "gfn2", "opt_method": "XTB2 (GFN2-xTB through ORCA)",
              "tools": _versions(), "frames": [], "screen": [], "xtb_opt": []}
    _install_recorders(record)
    handler = logging.FileHandler(job / "run.log", mode="w", encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(levelname)s %(name)s %(message)s"))
    root = logging.getLogger()
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    try:
        config = read_control_file(str(control))
        apply_construction_env(config)
        pipeline.normalize_input_file(config, control)
    finally:
        root.removeHandler(handler)
        handler.close()

    summary = json.loads((job / "GUPPY" / "guppy_run_summary.json").read_text(encoding="utf-8"))
    decision = {"delfin": str(Path(delfin.__file__).resolve().parent),
                "winner": summary["winner"],
                "continues_at_multiplicity": summary.get("continues_at_multiplicity"),
                "best_by_multiplicity": summary.get("best_by_multiplicity"),
                "optimised_pairs": [r["label"] for r in summary["ranking"]]}
    (job / "decision.json").write_text(json.dumps(decision, indent=2) + "\n", encoding="utf-8")
    if write_fixture:
        FIXTURES.mkdir(parents=True, exist_ok=True)
        record["screen"].sort(key=lambda e: (e["block_sha256"], e["uhf"]))
        record["xtb_opt"].sort(key=lambda e: (e["multiplicity"], e["start_rows"]))
        (FIXTURES / f"{name}.json").write_text(json.dumps(record, indent=1) + "\n",
                                                encoding="utf-8")
    return decision


def main(argv) -> int:
    args = [a for a in argv if not a.startswith("--")]
    keep = "all"
    if "--keep" in argv:
        keep = argv[argv.index("--keep") + 1]
        args.remove(keep)
    job_root = Path(args[0]).resolve()
    names = args[1:] or list(MOLECULES)
    for name in names:
        decision = run_one(job_root, name, keep, "--write-fixture" in argv)
        print(json.dumps({name: decision}, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
