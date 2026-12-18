"""Build the MANTA frame fixtures the funnel identity harness replays.

Public textbook complexes only (cisplatin, the tetraammine-dichloro-cobalt(III)
cation); no crystal-structure data.  Run once with the DELFIN under test on
PYTHONPATH; the frames are written as multi-frame xyz files next to this script.

    PYTHONPATH=<worktree> python -B scripts/funnel_identity/make_fixtures.py
"""

from __future__ import annotations

import os
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIXTURES = {
    "cisplatin": "[Pt](Cl)(Cl)([NH3])[NH3]",
    "co_tetraammine_dichloro": "Cl[Co+3](Cl)([NH3])([NH3])([NH3])[NH3]",
}


def build_fixture(name: str, smiles: str) -> int:
    from delfin.cli_manta import construction_env
    from delfin.common.manta_build import build_isomers_isolated

    env = construction_env("champion")
    kwargs = {"max_isomers": 100000, "collapse_label_variants": False,
              "quality_mode": "fast", "apply_uff": True, "deterministic": True,
              "include_binding_mode_isomers": True}
    results, error = build_isomers_isolated(smiles, kwargs, timeout=1800, env=env)
    if error or not results:
        print(f"{name}: build failed: {error}")
        return 1
    out = HERE / f"{name}.xyz"
    with out.open("w", encoding="utf-8") as handle:
        for xyz_text, label in results:
            rows = [ln.rstrip() for ln in xyz_text.splitlines() if ln.strip()]
            handle.write(f"{len(rows)}\n{label or ''}\n" + "\n".join(rows) + "\n")
    print(f"{name}: {len(results)} frames -> {out.name}")
    return 0


def main() -> int:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    status = 0
    for name, smiles in FIXTURES.items():
        status |= build_fixture(name, smiles)
    return status


if __name__ == "__main__":
    sys.exit(main())
