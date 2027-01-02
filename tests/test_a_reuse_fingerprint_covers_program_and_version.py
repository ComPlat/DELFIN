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

import hashlib
import json
import os
import subprocess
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
    # SAME SIZE AND SAME MTIME, different bytes: a size:mtime fingerprint (what
    # the base hashes) is blind to this; only a content hash sees it.  The
    # mtime is restored after the write so the base's inputs are untouched.
    dep = inp.parent / "S0.gbw"
    st = dep.stat()
    dep.write_bytes(b"\x01" * st.st_size)
    os.utime(dep, ns=(st.st_atime_ns, st.st_mtime_ns))

    assert run(str(inp), str(out)) is True
    assert len(calls) == 1, "changed dependency content must rerun the job"


# ---------------------------------------------------------------------------
# (c) Old sidecar (no version field): the provenance version decides.
# ---------------------------------------------------------------------------

def _old_sidecar(inp: Path) -> None:
    """Write the sidecar the previous DELFIN wrote: the PRE-VERSION form,
    salt ``delfin-fprint-2``, dependencies by ``<id>:<size>:<mtime_ns>``.

    Built here from an independent literal, NOT by calling
    ``smart_recalc._pre_version_fingerprint`` -- a helper the base does not
    even have.  A sidecar built by the function under test would make the
    old-form reconstruction self-proving: mutating that function's dependency
    line would change both sides together and no test could fail.
    """
    content = smart_recalc._fingerprint_text(inp)
    h = hashlib.sha256(b"delfin-fprint-2\n")
    h.update(content)
    for dep in sorted(smart_recalc._dependencies(inp, None),
                      key=lambda d: smart_recalc._dependency_id(d, inp)):
        dep_id = smart_recalc._dependency_id(dep, inp)
        try:
            st = Path(smart_recalc.unmap_staged(str(dep))).stat()
            h.update(f"{dep_id}:{st.st_size}:{st.st_mtime_ns}".encode())
        except Exception:
            h.update(f"{dep_id}:missing".encode())
    inp.with_suffix(inp.suffix + ".fprint").write_text(h.hexdigest() + "\n", encoding="utf-8")
    return h.hexdigest()


def _provenance(folder: Path, version: str) -> None:
    (folder / "PROVENANCE.json").write_text(json.dumps({
        "schema_version": "1",
        "program": "orca",
        "program_version": version,
    }), encoding="utf-8")


def test_an_old_sidecar_with_the_same_recorded_version_is_skipped_once_and_upgraded(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    old_digest = _old_sidecar(inp)
    _provenance(inp.parent, "6.1.1")

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    assert run(str(inp), str(out)) is True
    assert calls == [], "same version in the record: no mass recompute after deploying"
    sidecar = inp.with_suffix(inp.suffix + ".fprint")
    upgraded = sidecar.read_text().strip()
    assert upgraded == smart_recalc.compute_fingerprint(inp), "upgraded in place, once"
    # the upgrade is real: the sidecar is no longer the old (pre-version)
    # form.  On the base there is no version rule and no upgrade step, so the
    # sidecar stays the old digest and this fails there.
    assert upgraded != old_digest, "the sidecar was rewritten, not left as the old form"

    # the second skip uses the new sidecar unchanged
    assert run(str(inp), str(out)) is True
    assert calls == []
    assert sidecar.read_text().strip() == upgraded


def test_an_old_sidecar_with_a_different_recorded_version_reruns(tmp_path, monkeypatch):
    _stub_orca_version(monkeypatch, "orca_7_0_0.txt")
    inp, out = _job(tmp_path)
    # the old sidecar is written while the CURRENT version still matches the
    # record; only then does the version flip, so the only thing that can make
    # the job rerun is the recorded-vs-current version comparison itself.
    _old_sidecar(inp)
    _provenance(inp.parent, "7.0.0")

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    # under 7.0.0 (the recorded version) the old sidecar counts -- no rerun
    assert run(str(inp), str(out)) is True
    assert calls == [], "recorded version matches: the sidecar counts"

    # the program version changes to 6.1.1: the recorded version differs
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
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


def test_a_tool_with_no_binary_is_stamped_unknown(monkeypatch):
    # kills the ``if not binary: return _VERSION_UNKNOWN`` fallback: with the
    # binary missing the stamp must still be ``unknown``, never a guess.
    from delfin import qm_runtime

    monkeypatch.setattr(qm_runtime, "find_tool_executable", lambda name: None)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)
    assert smart_recalc._ask_version("xtb") == "unknown"


def test_an_orca_version_probe_that_raises_is_stamped_unknown(monkeypatch):
    # measured regression: the CO2 suite patches subprocess.run GLOBALLY (its
    # stand-in returns None); the version probe then read ``None.stdout`` and
    # the AttributeError surfaced on the recalc path.  Any failure to read the
    # version -- probe cannot start, header does not parse, stand-in answers
    # wrong -- is the documented "cannot be read" case: version=unknown, never
    # a crash, never a guess.
    from delfin import qm_runtime

    def boom(*args, **kwargs):
        raise RuntimeError("simulated broken version probe")

    monkeypatch.setattr(qm_runtime, "orca_version", boom)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)
    assert smart_recalc.program_version_stamp() == "program=orca version=unknown"


def test_a_tool_whose_version_call_fails_is_stamped_unknown(monkeypatch):
    # kills the ``except (OSError, SubprocessError): return _VERSION_UNKNOWN``
    # fallback: a --version call that raises must give ``unknown``, not a crash
    # and not an empty stamp.
    from delfin import qm_runtime

    monkeypatch.setattr(qm_runtime, "find_tool_executable", lambda name: "/bin/true")

    def boom(*args, **kwargs):
        raise OSError("simulated --version failure")

    monkeypatch.setattr(subprocess, "run", boom)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)
    assert smart_recalc._ask_version("xtb") == "unknown"


def test_an_old_sidecar_with_no_version_record_is_skipped_once_and_upgraded(tmp_path, monkeypatch):
    # kills the ``return True`` no-record branch: an old sidecar whose output
    # carries no PROVENANCE version has no recorded version to differ from, so
    # it is kept (skipped) and upgraded in place -- nothing is guessed.
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    old_digest = _old_sidecar(inp)
    # no _provenance(...) call: no version record beside the output

    calls = []
    def record_call(*args, **kwargs):
        calls.append(args)
        return True

    run = _wrapper(monkeypatch, tmp_path, record_call)

    assert run(str(inp), str(out)) is True
    assert calls == [], "no recorded version means nothing to differ from: keep the sidecar"
    sidecar = inp.with_suffix(inp.suffix + ".fprint")
    assert sidecar.read_text().strip() \
        == smart_recalc.compute_fingerprint(inp), "upgraded in place, once"
    # red on the base for the stated reason: the base has no version rule and
    # its upgrade step rewrites the sidecar to the very digest it already
    # holds, so the sidecar is unchanged there; here the upgrade is real.
    assert sidecar.read_text().strip() != old_digest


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
# Control: the unchanged job is still skipped, now under a version-aware
# fingerprint.  Red on the base for its stated reason: the base fingerprint
# carries no program+version field, so the assertion below that the skip
# happens under a version-aware stamp cannot hold there.
# ---------------------------------------------------------------------------

def test_an_unchanged_job_is_skipped(tmp_path, monkeypatch):
    # An unchanged job with an unchanged input is skipped -- and the skip now
    # rests on a fingerprint that covers the program version.  On the base the
    # fingerprint has no version field at all (no ``program_version_stamp``),
    # so the last assertion is red there; on the branch it holds.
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
    # the skip is version-aware: the stored fingerprint equals the current one,
    # and the current one is built from a program+version stamp.  On the base
    # ``program_version_stamp`` does not exist, so this assertion is red there.
    stored = (inp.with_suffix(inp.suffix + ".fprint")).read_text().strip()
    assert stored == smart_recalc.compute_fingerprint(inp)
    assert smart_recalc.program_version_stamp() == "program=orca version=6.1.1"

# ---------------------------------------------------------------------------
# The read-only check (the dashboard's /recalc check passes no output or the
# output beside the input) and the stamp cache.
# ---------------------------------------------------------------------------

def test_an_old_sidecar_is_up_to_date_for_a_check_without_the_output(tmp_path, monkeypatch):
    # The pre-version sidecar counted on the base (the fingerprint there was
    # that form); a read-only check that names no output keeps it, and
    # writes nothing.
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    inp, out = _job(tmp_path)
    old_digest = _old_sidecar(inp)
    sidecar = inp.with_suffix(inp.suffix + ".fprint")
    assert smart_recalc.fingerprint_unchanged(inp) is True
    assert smart_recalc.fingerprint_unchanged(inp, out) is True
    assert sidecar.read_text().strip() == old_digest, "a check never writes"
    _provenance(inp.parent, "7.0.0")
    assert smart_recalc.fingerprint_unchanged(inp, out) is False
    # Without the output there is no record to compare: the legacy answer.
    assert smart_recalc.fingerprint_unchanged(inp) is True


def test_a_recorded_unknown_version_never_keeps_an_old_sidecar(tmp_path, monkeypatch):
    # "unknown" on both sides is not two versions that agree.
    from delfin import qm_runtime

    monkeypatch.setattr(qm_runtime, "orca_version_output", lambda *a, **k: None)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)
    inp, out = _job(tmp_path)
    _old_sidecar(inp)
    _provenance(inp.parent, "unknown")
    assert smart_recalc.program_version_stamp() == "program=orca version=unknown"
    assert smart_recalc.fingerprint_unchanged(inp, out) is False


def test_a_named_program_never_answers_with_the_cached_orca_stamp(monkeypatch):
    from delfin import qm_runtime

    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)
    monkeypatch.setattr(qm_runtime, "find_tool_executable", lambda name: None)
    _stub_orca_version(monkeypatch, "orca_6_1_1.txt")
    assert smart_recalc.program_version_stamp("xtb") == "program=xtb version=unknown"
    assert smart_recalc.program_version_stamp() == "program=orca version=6.1.1"
    assert smart_recalc.program_version_stamp("xtb") == "program=xtb version=unknown"
