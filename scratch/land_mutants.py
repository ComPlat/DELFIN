"""Replicate the land check's exact mutant selection on this branch.

Uses landcheck.mutants() to pick the same 25 one-line mutants of the
changed lines, applies each in place (restoring the original afterwards),
runs tests/test_compaction_survival_report.py, and reports survivors.
"""
from __future__ import annotations

import subprocess
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
TEST = "tests/test_compaction_survival_report.py"


def main() -> int:
    sys.path.insert(0, str(ROOT))
    from delfin.agent.swarm import landcheck as lc

    mutants = lc.mutants(ROOT, "origin/main", "HEAD")
    print(f"chosen={len(mutants)}")
    originals: dict[str, bytes] = {}
    survived = []
    try:
        for m in mutants:
            path = ROOT / m["file"]
            if path not in originals:
                originals[path] = path.read_bytes()
            data = originals[path]
            mutated = data[:m["start"]] + m["new"].encode("utf-8") + data[m["end"]:]
            path.write_bytes(mutated)
            r = subprocess.run(
                [sys.executable, "-m", "pytest", TEST, "-q",
                 "-p", "no:cacheprovider", "--timeout=180", "-x"],
                cwd=str(ROOT), capture_output=True, text=True, timeout=300)
            status = "KILLED" if r.returncode != 0 else "SURVIVED"
            print(f"{status} {m['file']}:{m['line']} {m['kind']}")
            if r.returncode == 0:
                survived.append(f"{m['file']}:{m['line']} {m['kind']}")
            path.write_bytes(data)
    finally:
        for path, data in originals.items():
            path.write_bytes(data)
    print(f"survivors={len(survived)}: {survived}")
    return 1 if survived else 0


if __name__ == "__main__":
    raise SystemExit(main())
