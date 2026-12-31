"""A referenced dependency that is MISSING must not vanish from the fingerprint.

The ``<dep>:missing`` marker keeps a job whose referenced dependency is absent
from sharing a digest with one that references no dependency at all; without
the marker the two collide and a recalc could skip a job whose input now
names a file that is gone.

Red on origin/main?  The marker predates this package's change (main already
writes ``{dep_id}:missing``), so this control passes on BOTH base and branch
-- it pins an existing invariant of compute_fingerprint that the new content
hash must keep, and it kills the mutant that drops the marker.
"""
from pathlib import Path

from delfin.smart_recalc import compute_fingerprint


def _write(tmp_path, text):
    tmp_path.mkdir(parents=True, exist_ok=True)
    inp = tmp_path / "job.inp"
    inp.write_text(text)
    return inp


def test_a_missing_dependency_is_hashed_not_silent(tmp_path):
    with_dep = _write(tmp_path, "! HF\n* xyzfile 0 1 missing.xyz\n")
    without = _write(tmp_path / "other", "! HF\n")
    assert compute_fingerprint(with_dep, extra_deps=[]) != compute_fingerprint(without, extra_deps=[])
