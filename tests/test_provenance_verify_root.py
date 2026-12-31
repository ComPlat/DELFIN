"""`delfin provenance verify-root`: an integrity check over provenance records.

The verb walks a root for the three record kinds DELFIN writes
(``PROVENANCE.json`` run records, ``ro-crate-metadata.json`` repro bundles,
``*.manifest.json`` run manifests), re-hashes every referenced file with the
streaming hasher, and reports changed / missing / unverifiable; exit 0 only
when nothing differs.  Read-only: it writes nothing, follows no symlink out
of its root, and bounds its own work.

Red on the base for the reason each test names: on origin/main
``delfin provenance verify-root <root>`` reaches ``provenance_record.main``,
whose argparse has no ``verify-root`` action, so ``delfin.cli.main`` raises
``SystemExit(2)`` (unrecognized arguments) instead of answering 0/1.  Every
test drives the product entry point ``delfin.cli.main`` -- never the helper.

The both-trees control lives in ``tests/test_pv1_phase1_cli.py`` (existing on
the base): it exercises the ``delfin provenance <result>`` verb this change
extends, so the redness measured here is the missing verb, not the module.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pytest


def _make_run(root: Path, name: str = "run_sp") -> Path:
    """A finished single-point run folder with its PROVENANCE.json."""
    from delfin.provenance_record import build_record, write_record

    run = root / name
    run.mkdir()
    (run / "CONTROL.txt").write_text(
        "method=orca\ninput_file=input.inp\ncharge=0\nmultiplicity=1\n")
    (run / "input.inp").write_text(
        "! B3LYP def2-SVP\n* xyz 0 1\nO 0 0 0.117\nH 0 0.757 -0.467\n"
        "H 0 -0.757 -0.467\n*\n")
    (run / "output.out").write_text(
        " * O   R   C   A   *\nProgram Version 6.1.1\n"
        "FINAL SINGLE POINT ENERGY      -76.41356789\n")
    (run / "run.sh").write_text("#!/bin/bash\norca input.inp > output.out\n")
    write_record(build_record(run), run)
    return run


def _verify(root: Path):
    """The product entry point: delfin provenance verify-root <root>.

    argparse exits 2 (SystemExit) on an unrecognized argument; the verb
    exists when main() answers with an int instead.  Translated here so a
    missing verb reads as rc=2 in the assertion, not as an aborted test.
    """
    import delfin.provenance_record as pr
    from delfin.cli import main as delfin_main

    assert str(Path(pr.__file__).resolve()) == str(
        (Path(__file__).resolve().parents[1] / "delfin"
         / "provenance_record.py").resolve()), (
        f"the test imports {pr.__file__}, not this worktree's copy — a "
        "mutation applied here would measure somebody else's code")
    try:
        return delfin_main(["provenance", "verify-root", str(root)])
    except SystemExit:
        return 2


def _snapshot(root: Path) -> dict:
    """(path, size, mtime_ns) of every file under root -- the no-write check."""
    snap = {}
    for dirpath, dirnames, filenames in os.walk(root):
        dirnames.sort()
        for name in sorted(filenames):
            p = Path(dirpath) / name
            st = p.stat()
            snap[str(p.relative_to(root))] = (st.st_size, st.st_mtime_ns)
    return snap


# ------------------------------------------------------- the three verdicts

def test_verify_root_passes_on_untouched_results(tmp_path, capsys):
    """A clean root: exit 0, every record checked, nothing reported."""
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    from delfin.cli import main as delfin_main

    assert delfin_main(["repro", "export", str(run), str(root / "bundle")]) == 0

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 0
    assert "verify-root OK" in out
    assert "0 changed" in out and "0 missing" in out


def test_verify_root_reports_a_tampered_run_input(tmp_path, capsys):
    """A run record whose referenced input was edited: exit 1, named."""
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    (run / "input.inp").write_text("! B3LYP def2-SVP tampered\n")

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root changed " in out
    assert "input.inp" in out


def test_verify_root_reports_a_tampered_bundle_output(tmp_path, capsys):
    """A bundle whose stored output was edited: exit 1, named."""
    from delfin.cli import main as delfin_main

    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    assert delfin_main(["repro", "export", str(run), str(root / "bundle")]) == 0
    stored = root / "bundle" / "outputs" / "output.out"
    assert stored.is_file()
    stored.write_text(stored.read_text() + "x")

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root changed " in out
    assert "output.out" in out


def test_verify_root_reports_a_missing_referenced_file(tmp_path, capsys):
    """A referenced input deleted after the record was written: exit 1."""
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    (run / "input.inp").unlink()

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root missing " in out
    assert "input.inp" in out


def test_verify_root_checks_a_run_manifest_workspace_file(tmp_path, capsys):
    """A run manifest's workspace digest: checked, changed reported."""
    root = tmp_path / "tree"
    root.mkdir()
    ws = root / "ws"
    ws.mkdir()
    target = ws / "result.out"
    target.write_text("FINAL SINGLE POINT ENERGY      -1.0\n")
    import hashlib

    digest = hashlib.sha256(target.read_bytes()).hexdigest()
    manifest = {
        "schema": 1,
        "workspace": {"root": str(ws), "files": [
            {"path": "result.out", "sha256": digest, "bytes": target.stat().st_size},
        ]},
    }
    (root / "session.manifest.json").write_text(json.dumps(manifest))

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 0
    assert "verify-root OK" in out

    target.write_text("FINAL SINGLE POINT ENERGY      -2.0\n")
    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root changed " in out
    assert "result.out" in out


# ------------------------------------------------------- refusal cases

def test_verify_root_refuses_a_symlink_pointing_outside_the_root(tmp_path, capsys):
    """A referenced file that is a symlink out of the root: refused, rc 1.

    The verb must not hash the target: the report names the refusal and the
    target's content never appears in the output.
    """
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    outside = tmp_path / "outside"
    outside.mkdir()
    secret = outside / "secret.xyz"
    secret.write_text("SECRET TARGET CONTENT\n")
    link = run / "input.inp"
    link.unlink()
    os.symlink(secret, link)

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root unverifiable " in out
    assert "input.inp" in out
    assert "SECRET TARGET CONTENT" not in out


def test_verify_root_refuses_a_symlink_even_inside_the_root(tmp_path, capsys):
    """A referenced file that is a symlink, target INSIDE the root: refused.

    The rule is "a link is never followed", not "a link out of the root is
    never followed": the target's bytes must not be hashed under the link's
    name even when the target stays inside the root.  Kills the mutant that
    drops the symlink check while the resolve check still catches outside
    targets only.
    """
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    # input.inp becomes a link to a copy inside the root: the record still
    # references input.inp, and the verb must refuse the link instead of
    # hashing the target's bytes under the link's name.
    (run / "input.inp.bak").write_text((run / "input.inp").read_text())
    (run / "input.inp").unlink()
    os.symlink(run / "input.inp.bak", run / "input.inp")

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root unverifiable " in out
    assert "input.inp" in out


def test_verify_root_refuses_a_record_path_with_a_control_character(tmp_path, capsys):
    """A record naming a path with ESC: refused, and the ESC never printed."""
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    prov = run / "PROVENANCE.json"
    record = json.loads(prov.read_text())
    record["input_files"].append({"path": "evil\x1bname.inp", "sha256": "0" * 64})
    prov.write_text(json.dumps(record))
    # The file the record names exists, with the control character in its
    # name: without the control-character check the verb would hash it and
    # report "changed" instead of refusing.
    (run / "evil\x1bname.inp").write_text("tampered content\n")

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root unverifiable " in out
    assert "\x1b" not in out


def test_verify_root_fails_closed_on_a_broken_record(tmp_path, capsys):
    """A record that is not readable JSON: unverifiable, exit 1, never clean."""
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    (run / "PROVENANCE.json").write_text("not json at all")

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root unverifiable " in out


def test_verify_root_refuses_a_missing_root(tmp_path, capsys):
    """A root that does not exist: exit 2, says so on stderr."""
    missing = tmp_path / "no_such_dir"
    rc = _verify(missing)
    err = capsys.readouterr().err
    assert rc == 2
    assert "verify-root" in err


def test_verify_root_says_so_when_no_records_are_found(tmp_path, capsys):
    """An existing but record-free root: nothing verified, exit 1 (fail closed)."""
    root = tmp_path / "empty"
    root.mkdir()
    rc = _verify(root)
    captured = capsys.readouterr()
    out = captured.out + captured.err
    assert rc == 1
    assert "no records" in out


def test_verify_root_writes_nothing(tmp_path, capsys):
    """The verb is read-only: every file under the root is untouched."""
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    from delfin.cli import main as delfin_main

    assert delfin_main(["repro", "export", str(run), str(root / "bundle")]) == 0
    before = _snapshot(root)
    assert before  # the snapshot saw real files

    rc = _verify(root)
    capsys.readouterr()
    after = _snapshot(root)
    assert rc == 0
    assert after == before


def test_verify_root_refuses_a_symlinked_record(tmp_path, capsys):
    """A PROVENANCE.json that is a symlink out of the root: refused, rc 1.

    The walk must not read through a link to a record elsewhere; the refusal
    names the record and the exit code is non-zero.
    """
    root = tmp_path / "tree"
    root.mkdir()
    run = _make_run(root)
    outside = tmp_path / "outside"
    outside.mkdir()
    real = outside / "PROVENANCE.json"
    real.write_text(json.dumps({"schema_version": "1", "input_files": []}))
    link = run / "PROVENANCE.json"
    link.unlink()
    os.symlink(real, link)

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root unverifiable " in out
    assert "PROVENANCE.json" in out


def test_verify_root_bounds_its_walk_at_the_record_cap(tmp_path, capsys):
    """More records than the cap: the cap bites, is reported, exit 1."""
    from delfin.provenance_record import _VERIFY_MAX_RECORDS

    root = tmp_path / "tree"
    root.mkdir()
    for i in range(_VERIFY_MAX_RECORDS + 1):
        d = root / f"run{i:04d}"
        d.mkdir()
        # A valid, file-free record: the walk must stop at the cap BEFORE
        # any hashing, so this stays fast on every host.
        (d / "PROVENANCE.json").write_text(
            json.dumps({"schema_version": "1", "input_files": []}))

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "record cap" in out


# --------------------------------------------- the containment guard's branches
#
# _verify_contained refuses, in order: a path that is not a plain string,
# control characters or an absolute path, a backslash, an empty/./.. part,
# any symlinked segment, a resolve that fails.  Each refusal must reach the
# report as "unverifiable", never as a hash of what the path points at.  The
# tests below drive the product entry point with a record that names each
# hostile path, so every branch of the guard is observable.


def _record_naming(root: Path, path: str) -> Path:
    """A run folder whose PROVENANCE.json names exactly ``path``.

    The stored sha256 is of a string that cannot exist on disk as that path
    (the file is never written), so a verb that hashes anyway reports
    "changed"; the honest verdict is "unverifiable".
    """
    run = root / "run"
    run.mkdir()
    (run / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "input_files": [{"path": path, "sha256": "0" * 64}],
    }))
    return run


@pytest.mark.parametrize("hostile", [
    "",                       # empty path
    ".",                      # the run directory itself
    "..",                     # climb out
    "../escape",              # climb out with a tail
    "a/..",                   # a tail that climbs out
    "sub/..",                 # climb back up after a step down
    "/absolute/path",         # absolute
    "C:\\windows\\path",      # windows drive
    "a\\b",                   # backslash separator
    "..\\backslash",          # backslash climb
    "evil\x1bname.inp",       # ESC in the name
    "evil\rname.inp",         # CR (report-line forgery)
    True,                     # not a string
    None,                     # not a string
    123,                      # not a string
])
def test_verify_root_refuses_every_hostile_record_path(hostile, tmp_path, capsys):
    """Every hostile path shape is refused unverifiable, never hashed.

    A record is untrusted input: a path that is empty, absolute, climbs out
    with ``..``, carries a backslash or a control character, or is not even
    a string must be reported unverifiable -- the verb must not hash, stat
    or print through any of them.  Red on the base: the verb does not exist.
    """
    root = tmp_path / "tree"
    root.mkdir()
    _record_naming(root, hostile)

    rc = _verify(root)
    captured = capsys.readouterr()
    assert rc == 1
    assert "verify-root unverifiable " in captured.out
    # The control-character and backslash forms must not leak into output.
    assert "\x1b" not in captured.out
    assert "\r" not in captured.out


def test_verify_root_refuses_a_record_path_with_a_backslash(tmp_path, capsys):
    """A backslash path on a host where backslash is NOT a separator.

    On POSIX ``Path("a\\\\b").parts`` is one part, so only the explicit
    backslash check refuses it; without that check the verb would look for a
    literal ``a\\b`` file -- and a record naming one is refused before any
    filesystem probe.
    """
    root = tmp_path / "tree"
    root.mkdir()
    run = root / "run"
    run.mkdir()
    # A real file at the literal backslash name: if the guard ever let the
    # path through, the verb would hash it and say "changed" -- the honest
    # verdict stays "unverifiable".
    (run / "a\\b").write_text("literal backslash name\n")
    (run / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "input_files": [{"path": "a\\b", "sha256": "0" * 64}],
    }))

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root unverifiable " in out
    assert "changed " not in out


def test_verify_root_refuses_a_climbing_path_even_with_a_real_target(tmp_path, capsys):
    """A ``..`` path whose target exists INSIDE the root is still refused.

    ``run/sub/../../input.inp`` resolves to a file inside the root, so only
    the parts check (not the resolve check) can refuse it; without that
    check the verb would hash the target and report it checked.
    """
    root = tmp_path / "tree"
    root.mkdir()
    run = root / "run"
    run.mkdir()
    (run / "input.inp").write_text("real input\n")
    (run / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "input_files": [{"path": "sub/../input.inp", "sha256": "0" * 64}],
    }))

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 1
    assert "verify-root unverifiable " in out
    # The summary must show zero checked files: nothing was hashed.
    assert "1 file(s) checked" not in out


def test_verify_root_refuses_a_non_string_path_with_a_real_sibling(tmp_path, capsys):
    """A non-string path entry is unverifiable even when siblings are fine.

    The entry guard (not a crash) must carry the verdict: one bad entry in a
    record makes the whole record unverifiable, and the walk continues.
    """
    root = tmp_path / "tree"
    root.mkdir()
    run = root / "run"
    run.mkdir()
    (run / "input.inp").write_text("real input\n")
    import hashlib
    digest = hashlib.sha256((run / "input.inp").read_bytes()).hexdigest()
    (run / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "input_files": [
            {"path": "input.inp", "sha256": digest},
            {"path": 42, "sha256": digest},
        ],
    }))

    rc = _verify(root)
    captured = capsys.readouterr()
    assert rc == 1
    assert "verify-root unverifiable " in captured.out
    assert "input_files entry has no path" in captured.out


def test_verify_root_refuses_an_oversize_referenced_file(tmp_path, capsys, monkeypatch):
    """A referenced file above the hash cap: unverifiable, never hashed.

    The cap is patched to a small value so the branch runs on every host
    without a 256 MiB file; the mutant that drops the raise (or swaps the
    comparison) hashes the file and reports it checked/changed instead.
    """
    import delfin.provenance_record as pr

    root = tmp_path / "tree"
    root.mkdir()
    run = root / "run"
    run.mkdir()
    big = run / "input.inp"
    big.write_text("x" * 2048)
    import hashlib
    digest = hashlib.sha256(big.read_bytes()).hexdigest()
    (run / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "input_files": [{"path": "input.inp", "sha256": digest}],
    }))
    monkeypatch.setattr(pr, "_VERIFY_MAX_FILE_BYTES", 1024)

    rc = _verify(root)
    captured = capsys.readouterr()
    assert rc == 1
    assert "verify-root unverifiable " in captured.out
    assert "exceeds the hash cap" in captured.out
    assert "changed " not in captured.out
    assert "missing " not in captured.out


def test_verify_root_accepts_a_file_at_exactly_the_hash_cap(tmp_path, capsys, monkeypatch):
    """A file AT the cap is hashed and checked; only ABOVE it is refused.

    Pairs with the oversize test: the comparison is ``>``, not ``>=``, so a
    file of exactly the cap's size must still verify.  Red on the base: the
    verb does not exist.
    """
    import delfin.provenance_record as pr

    root = tmp_path / "tree"
    root.mkdir()
    run = root / "run"
    run.mkdir()
    exact = run / "input.inp"
    payload = b"x" * 1024
    exact.write_bytes(payload)
    import hashlib
    digest = hashlib.sha256(payload).hexdigest()
    (run / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "input_files": [{"path": "input.inp", "sha256": digest}],
    }))
    monkeypatch.setattr(pr, "_VERIFY_MAX_FILE_BYTES", 1024)

    rc = _verify(root)
    out = capsys.readouterr().out
    assert rc == 0
    assert "verify-root OK" in out
    assert "1 file(s) checked" in out


def test_verify_root_refuses_a_record_path_the_filesystem_cannot_stat(
        tmp_path, capsys):
    """A path too long for the filesystem: refused, never a crash, rc 1.

    ENAMETOOLONG (errno 36) is NOT in pathlib's ignore list, so ``is_file``
    and ``stat`` raise OSError on it instead of answering False.  A record
    is untrusted input: the verb must report such a path unverifiable and
    keep walking, not die with an unhandled OSError.  Red on the base: the
    verb does not exist.
    """
    root = tmp_path / "tree"
    root.mkdir()
    run = root / "run"
    run.mkdir()
    (run / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "input_files": [{"path": "x" * 5000, "sha256": "0" * 64}],
    }))

    rc = _verify(root)
    captured = capsys.readouterr()
    assert rc == 1
    assert "verify-root unverifiable " in captured.out
    # The refusal must carry the containment guard's own reason.  If the
    # guard let the path through, the verb would die on is_file()'s
    # ENAMETOOLONG and the walk-level catch would label it "record
    # unreadable" -- a different verdict from a different place.
    assert "path leaves the root, is a symlink, or carries a control " \
        "character" in captured.out
    assert "record unreadable" not in captured.out
    # A crash would print a traceback to stderr and leave the summary out.
    assert "Traceback" not in captured.err