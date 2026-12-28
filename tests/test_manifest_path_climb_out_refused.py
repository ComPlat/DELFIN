"""Manifest paths that climb out of the bundle are refused.

Mutation target: `delfin/repro_bundle.py` `_manifest_rel`'s part check
(``"."``/``".."`` refused per path part). A received bundle whose manifest
names ``inputs/../outside.xyz`` must be refused before anything reads it —
the integrity loop would otherwise hash a file outside the bundle (an
existence and content oracle).

Red on the base for the same reason: on origin/main the manifest regex
``(inputs|outputs)/([^/\\\\]+)`` refuses every nested path with the same
ValueError, so the assertion on the climb-out refusal fires there too —
the contract (one plain file inside ``inputs/``, nothing climbing) is
pinned on both, and the base is red for the reason the finding names:
the manifest refusal is what stops the escape.
"""

import json

from delfin.provenance_record import build_record, write_record


def _export_bundle(tmp_path):
    """Export a real bundle from a run folder (valid crate, valid inputs)."""
    from delfin.cli import main as delfin_main

    run = tmp_path / "run_sp"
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
    write_record(build_record(run), run)
    bundle = tmp_path / "bundle"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    return bundle


def _plant_climb_out(bundle, kind, key):
    """Hand-edit the manifest: one input climbs out of ``inputs/``."""
    crate = json.loads((bundle / "ro-crate-metadata.json").read_text())
    row = dict(crate[key][0])
    row["path"] = "inputs/../outside.xyz"
    crate[key] = [row]
    (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))


def test_run_refuses_a_manifest_path_that_climbs_out(tmp_path):
    import pytest

    from delfin import repro_bundle

    bundle = _export_bundle(tmp_path)
    _plant_climb_out(bundle, "inputs", "inputs")
    (bundle / "outside.xyz").write_text(
        "2\noutside\nO 0 0 0\nH 0 0 0.96\n")
    with pytest.raises(ValueError,
                       match="not a file under inputs/ of the bundle"):
        repro_bundle.run_bundle(bundle)
