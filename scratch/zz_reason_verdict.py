"""What blocking_findings would say about the eight, given the PR.md on disk.

The stage runs the whole duty; this reads only the part I can read here --
the reasons its own reader extracts and the finding list they suppress -- so
I do not claim a landing, only that the reader sees what I wrote.

    PYTHONPATH=. python3 scratch/zz_reason_verdict.py
"""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from delfin.agent.swarm import landcheck  # noqa: E402

assert ROOT in Path(landcheck.__file__).resolve().parents, landcheck.__file__

NODES = [
    "tests/test_hsr_a_failed_write_is_noted_per_kind.py::test_the_same_failed_write_is_still_named_once",
    "tests/test_hsr_one_read_of_the_held_secrets.py::test_control_an_intact_store_is_still_certified",
    "tests/test_hsr_one_read_of_the_held_secrets.py::test_control_the_land_gate_reads_an_intact_store",
    "tests/test_rt_14_a_credential_shape_in_published_text_is_refused.py::test_the_refusal_does_not_depend_on_a_credential_store",
    "tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_fixture_named_like_a_verdict_is_still_shipped_evidence",
    "tests/test_the_land_stage_catches_the_five_review_classes.py::test_a_waiver_line_that_gives_no_reason_waives_nothing",
    "tests/test_the_land_stage_catches_the_five_review_classes.py::test_the_spellings_pool_is_the_bundles_own_tests",
    "tests/test_the_run_key_leaves_in_no_encoding.py::test_control_a_readable_store_with_no_key_clears_the_branch",
]

reasons = landcheck.not_red_reasons(ROOT, NODES)

# The shape result["not_red"] takes, with the reasons filled the way run() does.
result = {"not_red": [{"test": n, "state": "pass", "reason": reasons.get(n, "")}
                      for n in NODES]}
blocking = landcheck.blocking_findings(result)

missing = [n for n in NODES if not reasons.get(n)]
print(f"reasons read : {len(reasons)} of {len(NODES)}")
print(f"still named  : {len(blocking)}")
for line in blocking:
    print("   " + line)
print("ok (from findings)" if not blocking else "NOT ok (from findings)")
sys.exit(0 if not missing and not blocking else 1)
