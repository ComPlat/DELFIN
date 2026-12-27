"""Two provenance inputs, one basename: the bundle must keep both.

Red on the base for the reason each test names: ``export_bundle`` stores
inputs flat (``inputs_dir / src.name``), so a run whose PROVENANCE.json
lists ``sub/mol.xyz`` and ``mol.xyz`` — reachable because the provenance
writer dedupes by RELATIVE path (provenance_record._input_files) and
records CONTROL's ``input_file=`` verbatim — silently overwrites one
input with the other. The manifest then lists the same path twice with
two different sha256, and the bundle's integrity gate fails forever
("stored input no longer matches its recorded sha256").

Driven through the product entry point (``delfin cli repro export``,
``delfin.repro_bundle.load_bundle`` + run_bundle's integrity loop).
The control test passes on the base and after the fix.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path

_XYZ2 = "2\nwater fragment\nO 0 0 0.117\nH 0 0.757 -0.467\n"
_XYZ3 = "3\nwater\nO 0 0 0.117\nH 0 0.757 -0.467\nH 0 -0.757 -0.467\n"


def _crate(bundle: Path) -> dict:
    return json.loads((bundle / "ro-crate-metadata.json").read_text())


def _sha(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def _make_collision_run(tmp_path: Path) -> Path:
    """A finished run folder whose record lists two inputs with ONE basename."""
    from delfin.provenance_record import (PROVENANCE_FILE, SCHEMA_VERSION,
                                          build_record, write_record)

    run = tmp_path / "run_two"
    run.mkdir()
    (run / "sub").mkdir()
    (run / "CONTROL.txt").write_text(
        "method=xtb\ninput_file=sub/mol.xyz\ncharge=0\nmultiplicity=1\n")
    (run / "sub" / "mol.xyz").write_text(_XYZ2)
    (run / "mol.xyz").write_text(_XYZ3)
    (run / "output.log").write_text(
        " TOTAL ENERGY    -76.41356789 Eh\n")
    write_record(build_record(run), run)
    # Make sure the record lists BOTH spellings — CONTROL's input_file=
    # (sub/mol.xyz) and the top-level structure (mol.xyz), the same shapes
    # the provenance writer emits.
    rec = json.loads((run / PROVENANCE_FILE).read_text())
    assert rec["schema_version"] == SCHEMA_VERSION
    listed = {e["path"] for e in rec["input_files"]}
    assert {"sub/mol.xyz", "mol.xyz"} <= listed, listed
    return run


def test_two_inputs_one_basename_are_both_kept_and_hash_true(tmp_path):
    """`delfin repro export <result>` through the delfin CLI, on the base:
    export "succeeds" but stores one file over the other — the manifest
    lists 'inputs/mol.xyz' twice with two different sha256, and the first
    row's hash no longer describes the stored bytes: the integrity gate
    fails forever. Red here, for exactly that reason."""
    from delfin.cli import main as delfin_main

    run = _make_collision_run(tmp_path)
    bundle = tmp_path / "bundle"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    crate = _crate(bundle)
    in_rows = [i for i in crate["inputs"]
               if Path(i["path"]).name == "mol.xyz"]
    paths = [i["path"] for i in in_rows]
    assert len(paths) == 2 and len(set(paths)) == 2, (
        f"two inputs with one basename must be stored under two distinct "
        f"paths; the manifest lists: {paths}")

    # Each stored file keeps ITS OWN bytes (directory part preserved).
    sub = bundle / "inputs" / "sub" / "mol.xyz"
    top = bundle / "inputs" / "mol.xyz"
    assert sub.is_file() and sub.read_text() == _XYZ2, "nested input lost"
    assert top.is_file() and top.read_text() == _XYZ3, "top-level input lost"

    # The integrity gate the bundle lives by: every row's sha256 describes
    # the bytes at its own path — what run_bundle checks before anything
    # executes, and what failed forever on the base.
    for row in crate["inputs"]:
        assert _sha(bundle / row["path"]) == row["sha256"], row


def test_load_bundle_accepts_a_nested_input_path(tmp_path):
    """After the fix the reader admits ``inputs/sub/mol.xyz`` (still refusing
    escapes — that stays covered by the base suite). Base: load_bundle
    refuses the bundle its own export just wrote ('not a file directly
    under inputs/'), so this is red on the base too."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_collision_run(tmp_path)
    bundle = tmp_path / "bundle2"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    loaded = repro_bundle.load_bundle(bundle)
    by_name = sorted(r["path"] for r in loaded["crate"]["inputs"])
    assert "inputs/sub/mol.xyz" in by_name, by_name


def test_the_same_path_listed_twice_is_refused_not_overwritten(tmp_path):
    """A hand-edited record that lists ONE path twice (two fake hashes):
    export must refuse, not silently store the file once under two
    conflicting rows. Base: export succeeds with duplicate rows — red here."""
    from delfin.cli import main as delfin_main
    from delfin.provenance_record import PROVENANCE_FILE

    run = _make_collision_run(tmp_path)
    rec = json.loads((run / PROVENANCE_FILE).read_text())
    dupe = dict(rec["input_files"][0])
    rec["input_files"].append(dict(dupe, sha256="0" * 64))
    (run / PROVENANCE_FILE).write_text(json.dumps(rec))
    bundle = tmp_path / "bundle3"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 2
    assert not bundle.exists() or not (bundle / "ro-crate-metadata.json").is_file()


def test_the_rerun_stages_a_nested_input_where_the_command_finds_it(tmp_path):
    """A recorded command names plain files; the scratch copy must mirror
    the bundle layout (``inputs/sub/mol.xyz`` -> ``sub/mol.xyz``) so
    ``orca mol.xyz`` reads the bytes that WERE at ``mol.xyz`` and a nested
    input arrives at its own path too.

    Red on the base: its export stored inputs flat, so the manifest has no
    ``inputs/sub/mol.xyz`` row at all — one input's bytes are gone before
    any staging. On the branch this also pins the staging mkdir: without
    it, opening ``<work-dir>/sub/mol.xyz`` finds no parent directory.
    Nothing runs: ``resolve_program`` answers that no program is
    installed, and the refusal comes AFTER staging (the command check is
    the gate that would run it), so the staged files are host-independent.
    """
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_collision_run(tmp_path)
    bundle = tmp_path / "bundle_run"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    crate = _crate(bundle)
    paths = [i["path"] for i in crate["inputs"]]
    assert "inputs/sub/mol.xyz" in paths, (
        f"the nested input must be stored under its own path; manifest: "
        f"{paths}")
    # A runnable recorded command (same shape the suite's own tests set):
    # integrity and the reference gate must pass before staging is reached.
    crate["commands"] = ["orca mol.xyz > output.out"]
    (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))

    wd = tmp_path / "wd_nested"
    rep = repro_bundle.run_bundle(bundle, work_dir=str(wd),
                                  resolve_program=lambda name: None)
    # Nothing was allowed to run, and the report says so — but the inputs
    # were staged before that gate, mirrored at their run-relative paths.
    assert any(c["name"] == "command" for c in rep.checks), rep.checks
    staged_top = wd / "mol.xyz"
    staged_sub = wd / "sub" / "mol.xyz"
    assert staged_top.is_file() and staged_top.read_text() == _XYZ3, (
        "the flat input must stage at the scratch root")
    assert staged_sub.is_file() and staged_sub.read_text() == _XYZ2, (
        "the nested input must stage at sub/mol.xyz — the mkdir of its "
        "parent directory is the branch this protects")


# -- control: the flat run behaves exactly as on the base -------------------

def test_control_a_flat_run_exports_and_passes_its_integrity(tmp_path):
    """One input, top level: export, and every stored row's hash describes
    its bytes. PASSES on the base and after the fix — the tests above red
    for the collision, this one pins that ordinary bundles are unchanged."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = tmp_path / "run_flat"
    run.mkdir()
    (run / "CONTROL.txt").write_text(
        "method=xtb\ninput_file=mol.xyz\ncharge=0\nmultiplicity=1\n")
    (run / "mol.xyz").write_text(_XYZ3)
    (run / "output.log").write_text(" TOTAL ENERGY    -76.41356789 Eh\n")
    from delfin.provenance_record import build_record, write_record
    write_record(build_record(run), run)

    bundle = tmp_path / "bundle_flat"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    loaded = repro_bundle.load_bundle(bundle)
    for row in loaded["crate"]["inputs"]:
        assert row["path"].startswith("inputs/")
        assert _sha(bundle / row["path"]) == row["sha256"], row


def test_load_bundle_still_refuses_a_backslash_in_a_manifest_path(tmp_path):
    """A backslash is not a separator on Linux: 'inputs/a\\b' would be a
    file two spellings could disagree about. Base refused nested paths
    wholesale, so it refused this too; the fix opens nesting only to the
    safe form, and this stays refused. Red on the branch WITHOUT the
    explicit guard the fix added to _entries (green on the base by way of
    the blanket nesting refusal)."""
    from delfin import repro_bundle
    from delfin.cli import main as delfin_main

    run = _make_collision_run(tmp_path)
    bundle = tmp_path / "bundle_bs"
    assert delfin_main(["repro", "export", str(run), str(bundle)]) == 0
    crate = _crate(bundle)
    crate["inputs"].append({"path": "inputs/a\\b", "sha256": "0" * 64})
    (bundle / "ro-crate-metadata.json").write_text(json.dumps(crate))
    import pytest
    with pytest.raises(ValueError):
        repro_bundle.load_bundle(bundle)
