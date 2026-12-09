#!/usr/bin/env python3
"""Run the repository-wide invariant suites in budget-sized batches.

The host's process budget (8192 MB) kills a whole-suite pytest run because
tests/_package_ast.py's shared parse cache balloons across 200+ files.
This runner walks the file list in small batches, prints one line per batch
(passed/failed/skipped), and a totals line at the end. Failures are named so
they can be compared with a base control.

Usage: python3 scratch/run_invariant_batches.py <listfile> [batch_size]
"""
import subprocess
import sys
from pathlib import Path

def main() -> int:
    listfile = sys.argv[1]
    batch = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    root = Path(__file__).resolve().parent.parent
    files = [l.strip() for l in Path(listfile).read_text().splitlines() if l.strip()]
    batches = [files[i:i + batch] for i in range(0, len(files), batch)]
    tot_pass = tot_fail = tot_skip = 0
    failed_files: dict[str, int] = {}
    for idx, batch_files in enumerate(batches):
        args = ["python3", "-m", "pytest", "-q", "--timeout=300",
                "-p", "no:cacheprovider"] + [root / "tests" / f for f in batch_files]
        proc = subprocess.run(args, cwd=root, capture_output=True, text=True)
        out = proc.stdout + proc.stderr
        last = out.strip().splitlines()[-1] if out.strip() else ""
        # pytest's summary line: "N failed, M passed, K skipped"
        import re
        counts = {"passed": 0, "failed": 0, "skipped": 0}
        for m in re.finditer(r"(\d+) (passed|failed|skipped)", last):
            counts[m.group(2)] = int(m.group(1))
        tot_pass += counts["passed"]
        tot_fail += counts["failed"]
        tot_skip += counts["skipped"]
        print(f"batch {idx:02d} ({len(batch_files)} files): {counts['passed']} passed, "
              f"{counts['failed']} failed, {counts['skipped']} skipped")
        if counts["failed"]:
            for line in out.splitlines():
                if line.startswith("FAILED"):
                    print(f"    {line.split('::')[0].split('/')[-1]}")
                    name = line.split("::")[0].split("/")[-1]
                    failed_files[name] = failed_files.get(name, 0) + 1
    print(f"\nTOTAL: {tot_pass} passed, {tot_fail} failed, {tot_skip} skipped "
          f"over {len(files)} files in {len(batches)} batches")
    if failed_files:
        print("\nfiles with failures (batch occurrences):")
        for name, n in sorted(failed_files.items(), key=lambda kv: -kv[1]):
            print(f"  {n:2d}  {name}")
    return 0

if __name__ == "__main__":
    sys.exit(main())
