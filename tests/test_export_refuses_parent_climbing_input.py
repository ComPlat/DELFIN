"""A provenance input naming a path that leaves the run folder is refused.

Mutation target: `delfin/repro_bundle.py` `_store_file`'s containment
check (`".." in parts`). Without this test the mutant survives: no test
drove export with a parent-climbing input path.

Red on the base for the SAME reason: on origin/main the flat exporter
has no containment refusal — it stores whatever the provenance lists,
so the refusal this test asserts does not happen there.
"""

import json
from pathlib import Path

from delfin.provenance_record import build_record, write_record


def _make_escape_run(tmp_path: Path) -> Path:
    """A finished run whose provenance names a parent-climbing input."""
    run = tmp_path / "run_escape"
    run.mkdir()
    (run / "sub").mkdir()
    (run / "sub" / "mol.xyz").write_text(
        "2\nwater\nO 0 0 0\nH 0 0 0.96\n")
    (run / "mol.xyz").write_text(
        "3\nwater\nO 0 0 0\nH 0 0 0.96\nH 0 0.96 0\n")
    (run / "CONTROL.txt").write_text(
        "method=orca\ninput_file=sub/mol.xyz\ncharge=0\nmultiplicity=1\n")
    (run / "input.inp").write_text(
        "! B3LYP\n* xyz 0 1\nO 0 0 0\n*\n")
    (run / "output.out").write_text(
        "FINAL SINGLE POINT ENERGY -76.41356789\n")
    (run / "run.sh").write_text("#!/bin/bash\norca input.inp > output.out\n")
    record = build_record(run)
    # A hostile/edited provenance entry: the path climbs out of the run.
    record["input_files"].append({"path": "../outside.xyz", "sha256": "bb"})
    write_record(record, run)
    return run


def test_export_refuses_a_parent_climbing_input_path(tmp_path):
    import pytest

    run = _make_escape_run(tmp_path)
    from delfin import repro_bundle
    bundle = tmp_path / "bundle_escape"
    with pytest.raises(RuntimeError, match="leaves the run folder"):
        repro_bundle.export_bundle(run, bundle)
    # All-or-nothing: no bundle is written when an input is refused.
    assert not bundle.exists() or not any((bundle / "inputs").rglob("*")), (
        "a bundle that read outside the run folder must never be written")
