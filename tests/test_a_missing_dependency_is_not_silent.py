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


def test_ask_version_takes_first_nonblank_line(monkeypatch, tmp_path):
    """Mutant kill for smart_recalc.py:673 (negate_condition on ``if line``).

    The mutant flips the blank-line skip in ``_ask_version``'s ``--version``
    loop, so a tool that prints a blank line before its version answers with
    an empty string instead of the version line.  This test asserts the exact
    value: the FIRST NON-BLANK line, not the first line and not a blank.
    Red on origin/main: ``_ask_version`` and ``program_version_stamp`` do not
    exist there (no ``program=`` term in the fingerprint), so the helper import
    raises -- this file is new on the branch.
    """
    from delfin import smart_recalc

    class _FakeDone:
        stdout = "\n7.0.0-RELEASE\n"
        stderr = ""

    import subprocess as _subprocess

    def _fake_run(*args, **kwargs):
        return _FakeDone()

    def _fake_find(name):
        return "/usr/bin/fake-tool"

    monkeypatch.setattr("subprocess.run", _fake_run)
    monkeypatch.setattr("delfin.qm_runtime.find_tool_executable", _fake_find)
    monkeypatch.setattr(smart_recalc, "_PROGRAM_STAMP", None, raising=False)
    assert smart_recalc._ask_version("xtb") == "7.0.0-RELEASE"
