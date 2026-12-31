"""The reuse fingerprint covers the program version and dependency content.

Measured on origin/main 6a571ec0b: compute_fingerprint hashed the input text
and, per dependency, ``<path>:<size>:<mtime_ns>`` -- no program, no version.
A program upgrade (ORCA 6.1.1 -> 7.0.0, certain per the user decision of
2026-12-30) left every finished job skippable although its result was made by
another version, and a dependency file merely touched (new mtime, same bytes)
forced a re-run.

The tests drive the product entry point (cli_recalc's run_orca wrapper, what
cli.main installs) around a stubbed version reader; the version headers come
from tests/fixtures/orca_version_header/, verbatim ``orca -v`` excerpts.
"""

from __future__ import annotations

import json
import os
from pathlib import Path

from delfin import cli_recalc, orca, smart_recalc

FIXTURES = Path(__file__).parent / "fixtures" / "orca_version_header"

INPUT = """! PBE0 def2-SVP OPT
%moinp "S0.gbw"
%pal nprocs 4 end
%maxcore 2000
* xyzfile 0 1 S0.xyz
"""

GOOD_OUTPUT = (
    "* O R C A *\n"
    "Program Version 6.1.1  -  RELEASE   -\n"
    + "SCF done\n" * 5
    + "                             ****ORCA TERMINATED NORMALLY****\n"
)


def _stub_orca_version(monkeypatch, version_text: str) -> None:
    """Stub the ONE version reader (qm_runtime.orca_version_output) with a
    verbatim ``orca -v`` fixture; smart_recalc must call, never re-parse."""
    from delfin import qm_runtime

    text = (FIXTURES / version_text).read_text(encoding="utf-8")
    monkeypatch.setattr(qm_runtime, "orca_version_output", lambda *a, **k: text)
    # reset the process cache; raising=False keeps the helper usable where the
    # attribute does not exist yet (the base measurement)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)


def _job(tmp_path: Path) -> tuple[Path, Path]:
    job = tmp_path / "job"
    job.mkdir()
    (job / "S1.inp").write_text(INPUT)
    (job / "S0.gbw").write_bytes(b"\0" * 100)
    (job / "S0.xyz").write_text("1\n\nH 0 0 0\n")
    (job / "S1.out").write_text(GOOD_OUTPUT)
    return job / "S1.inp", job / "S1.out"


def _wrapper(monkeypatch, tmp_path: Path, rerun):
    """The wrapper cli.main installs (cli_recalc.setup_recalc_mode) around a
    fake ORCA, so the test drives the product entry point."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setenv("DELFIN_RECALC", "1")
    monkeypatch.setenv("DELFIN_SMART_RECALC", "1")
    monkeypatch.setattr(orca, "run_orca", rerun)
    wrappers, _ = cli_recalc.setup_recalc_mode()
    return wrappers["run_orca"]


# ---------------------------------------------------------------------------
# (a) A program version change makes a finished job run again.
# ---------------------------------------------------------------------------

def test_a_program_version_change_reruns_a_finished_job(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    smart_recalc.store_fingerprint(inp)

    calls = []

    def fake_rerun(inp_file, out_file, *args, **kwargs):
        calls.append((inp_file, out_file))
        Path(out_file).write_text(GOOD_OUTPUT.replace("6.1.1", "7.0.0"))
        # what the real run_orca does after a successful run (delfin/orca.py:
        # store_fingerprint beside the input)
        smart_recalc.store_fingerprint(Path(inp_file))
        return True

    run = _wrapper(monkeypatch, tmp_path, fake_rerun)
    # same version: the finished job is skipped
    assert run(str(inp), str(out)) is True
    assert calls == []

    # version 6.1.1 -> 7.0.0: the result was computed by another program
    _stub_orca_version(monkeypatch, "orca_7_0_0.txt")
    assert run(str(inp), str(out)) is True
    assert len(calls) == 1, "a version change must not be skipped"
    assert (inp.with_suffix(inp.suffix + ".fprint")).read_text().strip() \
        == smart_recalc.compute_fingerprint(inp)


# ---------------------------------------------------------------------------
# (b) Same version, dependency touched (mtime changed, content same): skipped.
# ---------------------------------------------------------------------------

def test_a_touched_dependency_with_the_same_content_is_still_skipped(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    smart_recalc.store_fingerprint(inp)

    calls = []

    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)
    os.utime(inp.parent / "S0.gbw", ns=(1, 1))  # mtime changed, bytes same

    assert run(str(inp), str(out)) is True
    assert calls == [], "a touched dependency with unchanged content is not a change"


def test_a_dependency_whose_content_changed_is_not_skipped(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    smart_recalc.store_fingerprint(inp)

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)
    (inp.parent / "S0.gbw").write_bytes(b"\0" * 101)  # same size class, new bytes

    assert run(str(inp), str(out)) is True
    assert len(calls) == 1, "changed dependency content must rerun the job"


# ---------------------------------------------------------------------------
# (c) Old sidecar (no version field): the provenance version decides.
# ---------------------------------------------------------------------------

def _old_sidecar(inp: Path) -> None:
    """Write the sidecar the previous DELFIN wrote (no version field)."""
    inp.with_suffix(inp.suffix + ".fprint").write_text(
        smart_recalc._pre_version_fingerprint(inp) + "\n", encoding="utf-8")


def _provenance(folder: Path, version: str) -> None:
    (folder / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "program": "orca",
        "program_version": version,
    }), encoding="utf-8")


def test_an_old_sidecar_with_the_same_recorded_version_is_skipped_once_and_upgraded(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    _old_sidecar(inp)
    _provenance(inp.parent, "6.1.1")

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    assert run(str(inp), str(out)) is True
    assert calls == [], "same version in the record: no mass recompute after deploying"
    assert (inp.with_suffix(inp.suffix + ".fprint")).read_text().strip() \
        == smart_recalc.compute_fingerprint(inp), "upgraded in place, once"
    upgraded = (inp.with_suffix(inp.suffix + ".fprint")).read_text().strip()

    # the second skip uses the new sidecar unchanged
    assert run(str(inp), str(out)) is True
    assert calls == []
    assert (inp.with_suffix(inp.suffix + ".fprint")).read_text().strip() == upgraded


def test_an_old_sidecar_with_a_different_recorded_version_reruns(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_7_0_0.txt")
    inp, out = _job(tmp_path)
    _old_sidecar(inp)
    _provenance(inp.parent, "6.1.1")  # the result was made by 6.1.1, 7.0.0 runs now

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    assert run(str(inp), str(out)) is True
    assert len(calls) == 1, "a differing recorded version is stale"


# ---------------------------------------------------------------------------
# (C) A program whose version cannot be read: version=unknown, never skipped
# against a fingerprint written with a known version.
# ---------------------------------------------------------------------------

def test_an_unreadable_version_is_stamped_unknown(tmp_path, monkeypatch):
    from delfin import qm_runtime

    monkeypatch.setattr(qm_runtime, "orca_version_output", lambda *a, **k: None)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)
    assert smart_recalc.program_version_stamp() == "program=orca version=unknown"


def test_unknown_version_reruns_a_job_skipped_under_a_known_version(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    smart_recalc.store_fingerprint(inp)

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    from delfin import qm_runtime

    monkeypatch.setattr(qm_runtime, "orca_version_output", lambda *a, **k: None)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)

    assert run(str(inp), str(out)) is True
    assert len(calls) == 1, "unknown version never skips against a known-version fingerprint"


def test_unknown_version_reruns_an_old_sidecar_with_a_known_recorded_version(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    _old_sidecar(inp)
    _provenance(inp.parent, "6.1.1")

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    from delfin import qm_runtime

    monkeypatch.setattr(qm_runtime, "orca_version_output", lambda *a, **k: None)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)

    assert run(str(inp), str(out)) is True
    assert len(calls) == 1, "unknown now vs known recorded is not a match"


# ---------------------------------------------------------------------------
# Control: the unchanged job is skipped on BOTH main and the branch.
# ---------------------------------------------------------------------------

def test_an_unchanged_job_is_skipped(tmp_path, monkeypatch):
    # CONTROL: passes on main and on the branch -- an unchanged job with an
    # unchanged input is skipped on both (uses only the API main has).
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    smart_recalc.store_fingerprint(inp)

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    assert run(str(inp), str(out)) is True
    assert calls == []