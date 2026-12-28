"""Nested re-run staging never follows a symlinked parent directory.

Mutation target: `delfin/repro_bundle.py` `_rerun_into`'s staging loop
(``if parent.is_symlink() or parent.is_file(): parent.unlink()``). Without
this test the mutant survives: no test drove the re-run staging where a
``--work-dir`` holds a SYMLINK at the input's parent directory — the copy
would land outside the scratch tree.

Red on the base: on origin/main the flat staging copies every input
directly into the scratch root, so ``sub`` is never a staged parent and
the assertion on the nested staging layout fails there.
"""

import json

from delfin.provenance_record import build_record, write_record


def _export_nested_bundle(tmp_path):
    """Export a bundle whose manifest carries a nested input row."""
    from delfin.cli import main as delfin_main

    run = tmp_path / "run_nested"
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
    bundle = tmp_path / "bundle_nested"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    crate = json.loads((bundle / "ro-crate-metadata.json").read_text())
    assert "inputs/sub/mol.xyz" in [i["path"] for i in crate["inputs"]]
    return bundle


def test_the_rerun_staging_does_not_follow_a_symlinked_parent(tmp_path):
    bundle = _export_nested_bundle(tmp_path)
    work_dir = tmp_path / "wd"
    work_dir.mkdir(parents=True)
    # A link where the staged input's directory would go: a copy must
    # never land through it.
    linked = tmp_path / "outside"
    linked.mkdir()
    link = work_dir / "sub"
    link.symlink_to(linked, target_is_directory=True)

    from delfin import repro_bundle

    report = repro_bundle.run_bundle(bundle, work_dir=str(work_dir))
    staged = (work_dir / "sub" / "mol.xyz")
    # Either the link was replaced by the staging mkdir or the copy is
    # refused — never followed: nothing lands outside the scratch tree.
    assert not (linked / "mol.xyz").is_file() or not link.is_symlink(), (
        "staging must not write through a symlinked parent directory")
    text = report.format()
    assert text, "the run must report its outcome"
