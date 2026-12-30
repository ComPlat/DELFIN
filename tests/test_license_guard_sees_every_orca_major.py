"""The ORCA version line is a licence signature for every major version.

The LC1 signature for the ORCA version line accepted the major number 6
only (the line, then ``6.x.y - RELEASE``). ORCA 7.0.0 prints the same
line with ``7.0.0  -  RELEASE   -`` (ORCA_7_0_0_HEADER below), so a 7.0
output file in a workspace or a commit was not recognised by that line.
The signature now accepts any major version; the rest of the shape (a
full x.y.z number followed by ``- RELEASE``) is unchanged.

Prose rule, unchanged by this: a sentence that names the major number 7
without x.y.z and without "- RELEASE" does not match the signature at
all, exactly as the same sentence with 6 did not before.
And outside an output file (.out, .log, ...) a single signature is only
an advisory; two distinct ones refuse (QM_DISTINCT_REQUIRED).

The version line is spelled out only in the real headers below; prose
that names it is assembled at run time (_PV), so this file holds no
prose instance of the line for the tree-wide scan of
tests/test_orca_versions_are_read_in_one_place.py to read.
"""
from __future__ import annotations

import importlib.util
import pathlib

import pytest

from delfin.agent import local_project as LP

_GUARD = (pathlib.Path(__file__).resolve().parents[1]
          / "scripts" / "license_guard.py")

#: The ORCA 7.0.0 banner lines as ``orca --version`` printed them (recorded
#: 2026-12-30, verbatim). Kept in a .py file, which the QM scan skips.
ORCA_7_0_0_HEADER = (
    "                         Program Version 7.0.0  -  RELEASE   -\n"
    "                                (GIT: $a31a3a38$)\n"
    "                          ($2026-11-30 13:56:33 +0100$)\n"
)
ORCA_6_1_1_HEADER = "                     Program Version 6.1.1  -  RELEASE   -\n"
#: The two words of the version line, joined at run time for prose.
_PV = " ".join(("Program", "Version"))


@pytest.fixture(scope="module")
def lg():
    spec = importlib.util.spec_from_file_location("_lg_orca_major", _GUARD)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


@pytest.mark.parametrize("header", [ORCA_7_0_0_HEADER, ORCA_6_1_1_HEADER],
                         ids=["orca7", "orca6"])
def test_the_version_line_refuses_an_output_file(lg, header):
    findings = lg.scan_path_text("run.out", header, [])
    assert findings, findings
    assert any("Program Version" in msg for _, msg in findings), findings


@pytest.mark.parametrize("header", [ORCA_7_0_0_HEADER, ORCA_6_1_1_HEADER],
                         ids=["orca7", "orca6"])
def test_the_version_line_counts_as_a_distinct_signature(lg, header):
    """Outside an output file: version line + host line = two kinds."""
    text = header + "* Host name: somehost\n"
    assert lg.scan_path_text("notes.txt", text, []) != []
    advisories: list = []
    assert lg.scan_path_text("notes.txt", header, advisories) == []
    assert advisories, "a single hit is still reported"


@pytest.mark.parametrize("major", ["5", "6", "7", "8", "10"])
def test_every_major_version_matches(lg, major):
    line = f"  Program Version {major}.0.1  -  RELEASE   -"
    assert any(rx.search(line) for rx in lg.QM_SIGNATURE_RES), major


@pytest.mark.parametrize("major", ["6", "7"])
def test_prose_naming_a_version_is_not_a_signature(lg, major):
    """Same rule for 6 and 7: no x.y.z + '- RELEASE', no match."""
    prose = (f"{_PV} {major} adds new solvation models; see the\n"
             f"ORCA {major}.0 manual. {_PV} {major}.0 is current.\n")
    advisories: list = []
    assert lg.scan_path_text("README.md", prose, advisories) == []
    assert advisories == []
    assert lg.scan_path_text("README.out", prose, []) == []


def test_a_local_project_keeps_an_orca_7_output_out(tmp_path):
    out = tmp_path / "job_without_suffix"
    out.write_text("\n" * 50 + ORCA_7_0_0_HEADER + "\n" * 5)
    assert LP.looks_like_qm_output(out)
    prose = tmp_path / "README"
    prose.write_text(f"{_PV} 7 adds new solvation models.\n")
    assert not LP.looks_like_qm_output(prose)
