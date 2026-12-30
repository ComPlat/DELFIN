"""A repro bundle keeps two inputs sharing a basename apart.

Two provenance input entries whose paths differ only by directory
(``sub/mol.xyz`` and ``mol.xyz``) were stored flat under ``inputs/`` by
basename, so one overwrote the other: the manifest listed ``inputs/mol.xyz``
twice with two different sha256 values and the integrity gate failed
forever.  The bundle stores each input under its run-relative path and the
manifest accepts nested input paths without letting one escape ``inputs/``.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path


def _make_run(tmp_path: Path) -> Path:
    from delfin.provenance_record import build_record, write_record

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
    return run


def _crate(bundle: Path) -> dict:
    return json.loads((bundle / "ro-crate-metadata.json").read_text())


def test_two_inputs_with_one_basename_are_stored_apart(tmp_path):
    """`delfin repro export` stores both inputs under distinct paths and
    the bundle's integrity check finds no tampered stored input.

    No program is run: ``resolve_program`` answers None, so ``run_bundle``
    stops after its integrity check and the scratch-copy step (a test that
    depends on a host's installed ``orca`` measures the host, not the
    code).
    """
    from delfin.cli import main as delfin_main
    from delfin.repro_bundle import run_bundle

    run = _make_run(tmp_path)
    bundle = tmp_path / "bundle"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    crate = _crate(bundle)
    by_name = {i["path"]: i for i in crate["inputs"]}
    assert "inputs/sub/mol.xyz" in by_name, sorted(by_name)
    assert "inputs/mol.xyz" in by_name, sorted(by_name)
    assert by_name["inputs/sub/mol.xyz"]["sha256"] != by_name["inputs/mol.xyz"]["sha256"]
    sub_bytes = (bundle / "inputs" / "sub" / "mol.xyz").read_bytes()
    top_bytes = (bundle / "inputs" / "mol.xyz").read_bytes()
    assert sub_bytes.startswith(b"2\n"), sub_bytes
    assert top_bytes.startswith(b"3\n"), top_bytes
    assert by_name["inputs/sub/mol.xyz"]["sha256"] == hashlib.sha256(sub_bytes).hexdigest()
    assert by_name["inputs/mol.xyz"]["sha256"] == hashlib.sha256(top_bytes).hexdigest()

    # The integrity gate reads both stored inputs and finds no mismatch.
    wd = tmp_path / "wd"
    rep = run_bundle(bundle, work_dir=wd, resolve_program=lambda _name: None)
    assert not any(c["verdict"] == "differs" for c in rep.checks), rep.checks
    assert not any("no longer matches its recorded sha256" in c["note"]
                   for c in rep.checks), rep.checks
    # The re-run scratch copy keeps the directory part, so neither input
    # overwrites the other there either.
    assert (wd / "sub" / "mol.xyz").read_text().startswith("2\n")
    assert (wd / "mol.xyz").read_text().startswith("3\n")
    assert delfin_main(["repro", "scan", str(bundle)]) == 0


def test_export_refuses_an_input_path_with_a_backslash(tmp_path):
    """A provenance input path carrying a backslash is refused at export;
    it never becomes a manifest path (the base stored it verbatim)."""
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    (run / "sub\\mol.xyz").write_text("2\nwater\nO 0 0 0\nH 0 0 0.96\n")
    rec = json.loads((run / "PROVENANCE.json").read_text())
    rec["input_files"] = [{"path": "sub\\mol.xyz", "sha256": "x"}]
    (run / "PROVENANCE.json").write_text(json.dumps(rec))
    bundle = tmp_path / "bundle_backslash"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 2
    assert not bundle.exists()


def test_export_refuses_two_provenance_entries_with_one_path(tmp_path):
    """The same stored path twice is refused, never silently overwritten."""
    from delfin.cli import main as delfin_main

    run = _make_run(tmp_path)
    rec = json.loads((run / "PROVENANCE.json").read_text())
    rec["input_files"].append({"path": "sub/mol.xyz", "sha256": "x"})
    (run / "PROVENANCE.json").write_text(json.dumps(rec))
    bundle = tmp_path / "bundle_dup"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 2
    assert not bundle.exists()
