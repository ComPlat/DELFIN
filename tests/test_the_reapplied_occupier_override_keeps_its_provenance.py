"""A post-OCCUPIER override reapplication keeps the override provenance.

``--recalc --occupier-override`` applies the override before the OCCUPIER
phase, and reapplies it afterwards -- because OCCUPIER itself rewrites
``OCCUPIER.txt`` and would drop the override.  The reapplication must leave
the file with the ``(Manual Override Applied: ...)`` marker and the retagged
``FINAL SINGLE POINT ENERGY`` listing, the same shape the pre-OCCUPIER
application guarantees.

Measured at the product entry point (``delfin.cli.main``, fake ``orca``): when
the post-OCCUPIER rewrite was an inline copy of the mechanism, it wrote the
bare ``Preferred Index:`` line back and lost the marker and the retag -- the
reapplied override was silent about itself.

``run_occuper_phase`` is replaced with a stand-in that succeeds and rewrites
``OCCUPIER.txt`` the way the OCCUPIER phase does (bare index, no override
marker), so ``main`` reaches the reapplication block for real.  No ORCA is
installed or executed.
"""
from __future__ import annotations

import os
import stat
from pathlib import Path

import pytest

from delfin import cli
from delfin.config import set_control_value
from delfin.define import TEMPLATE

OCCUPIER_TXT = """Method: PBE0 def2-SVP
Charge: 0
---------------------
FINAL SINGLE POINT ENERGY (1)   = -1.000 (H) <-- PREFERRED VALUE
multiplicity 1
--------------------------------------------------------------
FINAL SINGLE POINT ENERGY (2)   = -0.900 (H)
multiplicity 1, BrokenSym 1,1
--------------------------------------------------------------

LOWEST FINAL SINGLE POINT ENERGY: -1.000 (H)

(Selection: tolerance, APmethod 2, dev_max none, precision=3, epsilon=0.0005)
(Preferred Index: 1)
(Electron number: is_even)
"""


def _workspace(root: Path) -> Path:
    """A calc folder with one finished OCCUPIER stage the override reapplies to."""
    root.mkdir(parents=True, exist_ok=True)
    (root / "input.txt").write_text("1\nH2\nH 0.0 0.0 0.0\n", encoding="utf-8")
    (root / "initial.xyz").write_text("1\nH2\nH 0.0 0.0 0.0\n", encoding="utf-8")

    control = TEMPLATE
    for key, value in (("charge", "0"), ("solvent", "water"), ("method", "OCCUPIER"),
                       ("implicit_solvation_model", "CPCM"), ("PAL", "1"),
                       ("maxcore", "1000"), ("calc_initial", "yes"),
                       ("oxidation_steps", ""), ("reduction_steps", ""), ("smiles", "")):
        control = set_control_value(control, key, value)
    (root / "CONTROL.txt").write_text(control, encoding="utf-8")

    occ = root / "initial_OCCUPIER"
    occ.mkdir(exist_ok=True)
    (occ / "OCCUPIER.txt").write_text(OCCUPIER_TXT, encoding="utf-8")
    (occ / "input.xyz").write_text("1\nH2\nH 0.0 0.0 0.0\n", encoding="utf-8")

    (root / "initial.inp").write_text("! PBE0 def2-SVP\n* xyz 0 1\nH 0 0 0\n*\n", encoding="utf-8")
    (root / "initial.out").write_text(
        "* O R C A *\nProgram Version 6.1.1\n" + "SCF done\n" * 50
        + "                             ****ORCA TERMINATED NORMALLY****\n",
        encoding="utf-8",
    )
    return root


@pytest.fixture
def fake_orca(tmp_path, monkeypatch):
    """A stand-in ORCA on PATH so no ORCA is installed or executed."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    fake = bindir / "orca"
    fake.write_text("#!/usr/bin/env bash\necho 'orca: stand-in'\nexit 0\n",
                    encoding="utf-8")
    fake.chmod(fake.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP)
    monkeypatch.setenv("PATH", str(bindir) + os.pathsep + os.environ["PATH"])
    from delfin import qm_runtime
    qm_runtime.clear_resolver_cache()
    yield fake
    qm_runtime.clear_resolver_cache()


def test_the_reapplied_override_keeps_its_marker_and_retag(
    tmp_path, fake_orca, monkeypatch
):
    """Green with the fold; RED at origin/main.

    On origin/main the post-OCCUPIER reapplication is an inline copy that
    writes the bare ``Preferred Index:`` line -- the override marker and the
    FSPE retag are lost after OCCUPIER rewrote the file.  With the fold, the
    reapplication is the same one mechanism the pre-OCCUPIER application
    uses, so the file records the override.
    """
    ws = _workspace(tmp_path / "ws")
    occ_path = ws / "initial_OCCUPIER" / "OCCUPIER.txt"

    def fake_occuper_phase(ctx):
        """The OCCUPIER phase ran and rewrote OCCUPIER.txt from its own run.

        This is the file state the reapplication block exists for: OCCUPIER
        produced its own report (its own preferred choice, entry 1, no
        override marker), silently discarding the override applied before the
        phase ran.  The reapplication must put the override back.
        """
        occ_path.write_text(OCCUPIER_TXT, encoding="utf-8")
        return True

    # The lazy loader is idempotent: loading FIRST, then patching, means
    # main() keeps the stand-in instead of the loader re-importing over it.
    cli._load_full_cli_dependencies()
    monkeypatch.setattr(cli, "run_occuper_phase", fake_occuper_phase, raising=False)

    here = os.getcwd()
    os.chdir(ws)
    try:
        exit_code = cli.main(
            ["--recalc", "--occupier-override", "initial_OCCUPIER=2", str(ws)])
    finally:
        os.chdir(here)

    # Control (passes on both): the run reached the reapplication block and
    # the override took -- the Preferred Index line carries the override.
    content = occ_path.read_text(encoding="utf-8")
    assert exit_code == 0, "the forced recalc must succeed"
    assert "(Preferred Index: 2)" in content, (
        "the override must reach the file: Preferred Index must be reapplied")

    # The change under test: provenance survives the reapplication, with the
    # right tag on the right entry -- a rewrite that swaps the two tags is
    # still wrong even though both strings appear.
    assert "(Manual Override Applied: Index 2" in content, (
        "the reapplied override must carry its marker; on main the inline "
        "rewrite wrote the bare index and lost the marker")
    fspe_2 = [ln for ln in content.splitlines()
              if ln.startswith("FINAL SINGLE POINT ENERGY (2)")]
    assert fspe_2 and fspe_2[0].rstrip().endswith("<-- OVERRIDE"), (
        "the entry the override forces must carry <-- OVERRIDE on its own "
        "line; a swapped retag proves the tag is not bound to the index")
    fspe_1 = [ln for ln in content.splitlines()
              if ln.startswith("FINAL SINGLE POINT ENERGY (1)")]
    assert fspe_1 and fspe_1[0].rstrip().endswith("<-- was PREFERRED (pre-override)"), (
        "the originally preferred entry must stay flagged as the pre-override "
        "preferred value")


def test_an_unreadable_occupier_file_fails_the_override(
    tmp_path, fake_orca, monkeypatch
):
    """GREEN on the branch; RED on origin/main for the named reason.

    ``_rewrite_occupier_preferred_index`` must answer
    ``_OCC_REWRITE_READ_FAILED`` when OCCUPIER.txt cannot be read, and
    ``_apply_occupier_overrides`` must carry that refusal into a nonzero
    exit. On origin/main neither the function nor the result constants
    exist -- the test is red there because the contract is missing, not
    because the file reads.
    """
    ws = _workspace(tmp_path / "ws")
    occ_path = ws / "initial_OCCUPIER" / "OCCUPIER.txt"

    # The override cannot read the file it must rewrite: no read permission.
    occ_path.chmod(occ_path.stat().st_mode & ~stat.S_IRUSR & ~stat.S_IRGRP & ~stat.S_IROTH)

    # The lazy loader is idempotent: loading FIRST, then patching, means
    # main() keeps the stand-in instead of the loader re-importing over it.
    cli._load_full_cli_dependencies()

    here = os.getcwd()
    os.chdir(ws)
    try:
        exit_code = cli.main(
            ["--recalc", "--occupier-override", "initial_OCCUPIER=2", str(ws)])
    finally:
        os.chdir(here)

    assert exit_code != 0, (
        "an unreadable OCCUPIER.txt must fail the override: the caller "
        "cannot report success for a rewrite that never read the file")
    rewrite = cli._rewrite_occupier_preferred_index(
        occ_path, 2, "initial_OCCUPIER", "test")
    assert rewrite == cli._OCC_REWRITE_READ_FAILED, (
        f"the rewrite must report READ_FAILED on an unreadable file, "
        f"got {rewrite!r}: a mutant returning ok on read failure lets the "
        "override pretend it applied")


def test_the_rewrite_reports_a_failed_read_as_read_failed(tmp_path):
    """The result-code contract the caller's refusal branch relies on.

    ``_apply_occupier_overrides`` answers ``_OCC_REWRITE_READ_FAILED`` with
    ``ok = False`` and skips the artifact refresh for that folder.  That
    branch only fires when the rewrite reports the failed read as
    ``_OCC_REWRITE_READ_FAILED`` -- a rewrite that reports ``ok`` on a read
    it never made would turn the caller's refusal branch into dead code.
    """
    occ_path = tmp_path / "initial_OCCUPIER" / "OCCUPIER.txt"
    occ_path.parent.mkdir(parents=True, exist_ok=True)
    occ_path.write_text(OCCUPIER_TXT, encoding="utf-8")
    occ_path.chmod(occ_path.stat().st_mode & ~stat.S_IRUSR & ~stat.S_IRGRP & ~stat.S_IROTH)

    result = cli._rewrite_occupier_preferred_index(
        occ_path, 2, "initial_OCCUPIER", "test")
    assert result == cli._OCC_REWRITE_READ_FAILED, (
        "a rewrite that could not read the file must report the failure: "
        "the caller refuses the override on this code")


def test_the_original_preferred_capture_chain_retags_the_right_entry(tmp_path):
    """The capture chain behind ``original_preferred`` is load-bearing.

    Three ways the rewrite can learn which entry WAS preferred, each with a
    distinct observable retag:

    * the FSPE ``<-- PREFERRED VALUE`` tag (cli.py, ``_orig_marker`` branch),
    * the ``Preferred Index:`` line fallback (``original_preferred is None``
      branch, ``_orig_idx_match``),
    * neither -- then no ``was PREFERRED`` retag may fire at all.

    A mutant that negates any of the three conditions retags the wrong
    entry, or none; these assertions name the exact retag each source must
    produce so every negation changes the outcome.
    """
    # Scenario 1: FSPE tag present AND the Preferred Index line disagrees
    # (line says 2, tag says 1).  Only the FSPE-tag capture gives
    # ``original_preferred = 1``; skipping it makes the fallback answer 2 and
    # the wrong entry carries the ``was PREFERRED`` retag.
    tagged = OCCUPIER_TXT.replace("(Preferred Index: 1)", "(Preferred Index: 2)")
    occ_path = tmp_path / "disagreement" / "OCCUPIER.txt"
    occ_path.parent.mkdir(parents=True, exist_ok=True)
    occ_path.write_text(tagged, encoding="utf-8")

    result = cli._rewrite_occupier_preferred_index(
        occ_path, 3, "disagreement", "test")
    assert result == cli._OCC_REWRITE_OK
    out = occ_path.read_text(encoding="utf-8")
    assert "(1)   = -1.000 (H) <-- was PREFERRED (pre-override)" in out, (
        "the FSPE tag names entry 1 as originally preferred -- a rewrite "
        "that retags entry 2 instead took the fallback over the tag")
    assert "(Manual Override Applied: Index 3" in out
    assert "(Preferred Index: 3)" in out
    # Entry 2 is neither the override target nor the original preferred:
    # the retag must leave it bare.  A mutant that flips the capture chain
    # moves the "was PREFERRED" tag onto entry 2 -- this line catches that.
    assert "(2)   = -0.900 (H)\nmultiplicity 1, BrokenSym 1,1" in out

    # Scenario 2: FSPE tag absent -- the Preferred Index line is the only
    # source.  Skipping the fallback capture (or dropping its result) leaves
    # ``original_preferred`` unset, and the ``was PREFERRED`` retag never
    # fires even though the file says which entry was preferred before.
    untagged = OCCUPIER_TXT.replace(
        "FINAL SINGLE POINT ENERGY (1)   = -1.000 (H) <-- PREFERRED VALUE",
        "FINAL SINGLE POINT ENERGY (1)   = -1.000 (H)")
    occ_path2 = tmp_path / "tagless" / "OCCUPIER.txt"
    occ_path2.parent.mkdir(parents=True, exist_ok=True)
    occ_path2.write_text(untagged, encoding="utf-8")

    result2 = cli._rewrite_occupier_preferred_index(
        occ_path2, 3, "tagless", "test")
    assert result2 == cli._OCC_REWRITE_OK
    out2 = occ_path2.read_text(encoding="utf-8")
    assert "(1)   = -1.000 (H) <-- was PREFERRED (pre-override)" in out2, (
        "without an FSPE tag the Preferred Index line is the only record of "
        "the original choice -- a rewrite that skips the fallback capture "
        "loses the retag silently")
