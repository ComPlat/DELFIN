"""Measure `python -X importtime -c 'import numpy'` under the thread pins a
member's environment can carry, versus with them removed.

Run from the worktree root:  PYTHONPATH=. python3 experiments/member-startup-numpy.py
Prints one JSON object (including the ``delfin`` this run imported, so the
measurement names the tree it measured); the numbers are quoted in the sibling
2026-12-04-member-startup-numpy.md.

Population: this host, 384 cores, load ~19-24 during the run. The BLAS in this
interpreter is OpenBLAS (``numpy.__config__``: USE_OPENMP=, MAX_THREADS=2,
NO_AFFINITY=1), so the thread count is what its pool is sized from.

The cage itself is NOT exercised here: ``branch_cage.argv``'s bwrap refuses on
this host (loopback RTM_NEWADDR, permission denied), and the script says so in
its output rather than reporting a cage number it did not measure. The
environment the cage hands the command IS measured: ``cage_env`` is what
``branch_cage.scrub_env`` produces, so a run "in the member's environment" is
one whose pins are exactly what the cage would pass.
"""
from __future__ import annotations

import json
import os
import statistics
import subprocess
import sys
import tempfile
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

CODE = "import numpy"
#: The agent's own start-up call: the entry point a swarm member runs
#: (``-m delfin.agent.cli chat``) imports this module before argparse. The
#: second measurement is the one that answers "how long is a member's start".
AGENT = "import delfin.agent.cli"
N = 9
PINS = ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS",
        "NUMEXPR_NUM_THREADS")


def _ms(env: dict, code: str = CODE, repeat: int = N, prefix=()) -> float:
    """Median wall time (ms) of one start of ``code``.

    Wall time, not a parse of ``importtime``: the question is how long the
    member's start takes, and the number a parse would give can be read wrong
    (a self line carries its subtree, a child line does not).
    """
    times = []
    for _ in range(repeat):
        t0 = time.monotonic()
        subprocess.run([*prefix, sys.executable, "-X", "importtime", "-c", code],
                       env=env, cwd=str(ROOT), capture_output=True, text=True)
        times.append((time.monotonic() - t0) * 1000.0)
    return round(statistics.median(times), 1)


def _base(**override) -> dict:
    """os.environ with the thread pins removed, then ``override`` applied."""
    env = {k: v for k, v in os.environ.items() if k not in PINS}
    env.update({k: str(v) for k, v in override.items()})
    return env


def main() -> int:
    import delfin
    from delfin.agent.swarm import branch_cage
    out: dict = {
        "cores": os.cpu_count(),
        "affinity": len(os.sched_getaffinity(0)),
        "python": sys.version.split()[0],
        "numpy": __import__("numpy").__version__,
        "delfin": delfin.__file__,
        "runs_per_case": N,
        "inherited_pins": {k: os.environ.get(k) for k in PINS if k in os.environ},
    }
    cases = {
        "unpinned": _base(),
        "pin1": _base(OPENBLAS_NUM_THREADS=1, OMP_NUM_THREADS=1, MKL_NUM_THREADS=1),
        "pin2": _base(OPENBLAS_NUM_THREADS=2, OMP_NUM_THREADS=2, MKL_NUM_THREADS=2),
        "pin4": _base(OPENBLAS_NUM_THREADS=4, OMP_NUM_THREADS=4, MKL_NUM_THREADS=4),
    }
    # The environment a caged command is given, which is the product's own
    # filter: what the member's start actually inherits today.
    cage_env = branch_cage.scrub_env({}, None, dict(os.environ))
    cases["cage_env"] = {k: v for k, v in {**dict(os.environ), **cage_env}.items()}
    out["cage_env_pins"] = {k: cage_env.get(k) for k in PINS if k in cage_env}
    out["ms_import_numpy"] = {name: _ms(env) for name, env in cases.items()}
    # The whole start of the agent a member runs, on the two cores the member's
    # scope allows (CPUQuota=200%): that is the case the defect was seen in.
    out["ms_import_agent_cli"] = {
        name: _ms(env, AGENT, repeat=3, prefix=["taskset", "-c", "0,1"])
        for name, env in cases.items()}
    # The cage argv itself: does bwrap run here?
    home = tempfile.mkdtemp(prefix="g2-cage-home-")
    try:
        argv = branch_cage.argv([sys.executable, "-c", "pass"], worktree=str(ROOT),
                                home=home, cwd=str(ROOT), env=cage_env)
        r = subprocess.run(argv, capture_output=True, text=True)
        out["cage_runs"] = r.returncode == 0
        if r.returncode:
            out["cage_error"] = (r.stderr or "").strip().splitlines()[:1]
    except Exception as exc:                       # report, never fake
        out["cage_runs"] = False
        out["cage_error"] = f"{type(exc).__name__}: {exc}"
    print(json.dumps(out, indent=1))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
