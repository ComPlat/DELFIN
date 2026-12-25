#!/bin/sh
# Prove the new test file is red on origin/main and green on the branch.
# Base copy is extracted under scratch/ (ignored; never in the worktree root).
set -eu
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT"
BASE="$(mktemp -d "${TMPDIR:-/tmp}/b4-base-XXXXXX")"
git archive origin/main | tar -x -C "$BASE"
cp tests/test_compaction_survival_report.py "$BASE/tests/"
echo "== BASE (origin/main) =="
(cd "$BASE" && PYTHONPATH=. python3 -m pytest \
  tests/test_compaction_survival_report.py -q -p no:cacheprovider --timeout=120 \
  2>&1 | tail -3)
echo "== BRANCH =="
PYTHONPATH=. python3 -m pytest tests/test_compaction_survival_report.py -q \
  -p no:cacheprovider --timeout=120 2>&1 | tail -3
