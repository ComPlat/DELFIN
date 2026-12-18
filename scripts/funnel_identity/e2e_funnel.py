"""Real end-to-end run of the CONTROL construction step (no fakes).

Fills the CONTROL template like ``run_cases.py`` does, with the overrides
given on the command line, and runs read_control_file -> normalize_input_file
for real: the builders, the WEDDELL selection and the xTB stages through
ORCA.  The job folder keeps every file the run writes (SELECT/, GUPPY/,
start.txt, guppy_settings.json, run.log).

    PYTHONPATH=<delfin> python -B scripts/funnel_identity/e2e_funnel.py JOB MOLECULE KEY=VALUE ...

MOLECULE is a fixture name of run_cases.py (cisplatin, co_tetraammine_dichloro).
"""

from __future__ import annotations

import json
import logging
import sys
import time
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

from run_cases import MOLECULES, _filled_template  # noqa: E402


def main(argv) -> int:
    from delfin.common.manta_settings import apply_construction_env
    from delfin.config import read_control_file
    from delfin.workflows import pipeline

    job = Path(argv[1]).resolve()
    smiles, charge = MOLECULES[argv[2]]
    overrides = dict(arg.split("=", 1) for arg in argv[3:])
    mode = overrides.pop("smiles_converter", "AUTO")
    overrides.setdefault("PAL", "4")
    job.mkdir(parents=True, exist_ok=True)
    control = job / "CONTROL.txt"
    control.write_text(_filled_template(mode, charge, overrides), encoding="utf-8")
    (job / "input.txt").write_text(smiles + "\n", encoding="utf-8")

    handler = logging.FileHandler(job / "run.log", mode="w", encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(asctime)s %(levelname)s %(name)s %(message)s"))
    root = logging.getLogger()
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    start = time.time()
    config = read_control_file(str(control))
    apply_construction_env(config)
    pipeline.normalize_input_file(config, control)
    seconds = time.time() - start
    keys = ("_preset_fills", "_manta_spin_candidates", "_guppy_goat_completed",
            "smiles_converter", "SELECTION", "MANTA_OPT", "MANTA_SCREEN_ORDER")
    record = {"seconds": round(seconds, 1), **{k: config.get(k) for k in keys}}
    (job / "e2e_result.json").write_text(json.dumps(record, indent=2, default=str) + "\n",
                                         encoding="utf-8")
    print(json.dumps(record, indent=2, default=str))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
