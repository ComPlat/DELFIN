"""``discover`` reads the real ORCA 6 layouts, not a near-miss of them.

Every test here consumes a file under
``tests/fixtures/gibbs_profile/synthetic/orca6/`` (written by that folder's
``build.py``, invented numbers, licence-guard marker on line 1) and asserts
the behaviour the maintainer review of PR #1121 asked for, against a real
output's wording rather than a convenient one:

1. G, T and the entropy model come from ONE thermochemistry block.
2. Method and basis come from ORCA 6's ``|  1> ! ...`` echo.
3. Charge and multiplicity come from ``Total Charge .... 0`` /
   ``Multiplicity ....  1``.
4. A run that did not converge, or never reached ``ORCA TERMINATED
   NORMALLY``, keeps no Gibbs energy.
5. ``imag_mode`` carries the displacement of the imaginary mode, in the atom
   order of ``xyz``, ready for the dashboard's animation.

Each test names the failure it would have caught without its fix; the
"red-before" evidence for the two-temperature case is in ``scratch/PR.md``.
"""
from __future__ import annotations

from pathlib import Path

import pytest

from delfin.gibbs_profile.discover import discover, read_record
from delfin.gibbs_profile.types import Kind

BASE = (Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic"
        / "orca6")

#: The two G values of the two-temperature fixture (Eh), as written there.
G_298 = -114.50231
G_373 = -114.49876


#: folder -> its output file name, spelled out so a renamed fixture fails
#: here instead of being found by a guessed pattern.
FIXTURES = {
    "two_temperatures": "two_temp.out",
    "unconverged": "unconverged.out",
    "cation": "cation.out",
    "saddle": "saddle.out",
}


def record(folder: str, **kwargs):
    """The record of one committed fixture, read from its own folder."""
    path = BASE / folder / FIXTURES[folder]
    return read_record(path, BASE / folder, **kwargs)


# ------------------------------------------------- 1. one block, one T
def test_the_last_block_is_taken_when_the_caller_names_no_temperature():
    """G, T and the entropy model all belong to the 373.15 K block.

    Red before the fix: the reader took the FIRST ``Temperature`` line
    (298.15 K) and the LAST ``Final Gibbs free energy`` (-114.49876 Eh), so
    the record claimed G(373.15 K) was a 298.15 K value.
    """
    r = record("two_temperatures")
    assert r.temperature_k == pytest.approx(373.15)
    assert r.g_eh == pytest.approx(G_373)


def test_the_route_temperature_picks_its_own_block():
    """At 298.15 K the record carries G(298.15 K), not the later block."""
    r = record("two_temperatures", temperature_k=298.15)
    assert r.temperature_k == pytest.approx(298.15)
    assert r.g_eh == pytest.approx(G_298)


def test_every_temperature_the_output_printed_is_reported():
    r = record("two_temperatures")
    joined = " ".join(r.warnings)
    assert "298.15 K" in joined and "373.15 K" in joined, r.warnings


def test_a_route_temperature_the_output_lacks_leaves_g_empty():
    """350 K is not in the output: no G, and a note naming both numbers."""
    r = record("two_temperatures", temperature_k=350.0)
    assert r.g_eh is None
    joined = " ".join(r.warnings)
    assert "350" in joined and "373.15" in joined, r.warnings


def test_discover_passes_the_route_temperature_down():
    """The public entry point takes the same temperature as ``read_record``."""
    records = discover(BASE / "two_temperatures", temperature_k=298.15)
    (r,) = records
    assert r.temperature_k == pytest.approx(298.15)
    assert r.g_eh == pytest.approx(G_298)


def test_the_entropy_model_is_the_one_of_the_chosen_block():
    """The cation fixture used plain RRHO; the record says so.

    Red before the fix's sibling bug: the block's own wording was not what
    was read, so a qRRHO block and an RRHO block were indistinguishable.
    """
    assert record("cation").entropy_model == "RRHO"
    assert record("two_temperatures").entropy_model == "qRRHO"


# --------------------------------------- 2. the level of theory from the echo
def test_the_method_and_basis_come_from_the_orca6_input_echo():
    """ORCA 6 prints ``|  1> ! wB97X-D4 def2-TZVP Opt Freq``.

    Red before the fix: the regex was anchored on a line starting with ``!``,
    which no real ORCA 6 output has, so method and basis were empty for
    every real record.
    """
    r = record("two_temperatures")
    assert r.method == "wB97X-D4"
    assert r.basis == "def2-TZVP"


def test_a_solvation_keyword_of_the_echo_is_read_wherever_it_sits():
    r = record("cation")
    assert r.solvation == "CPCM(water)"


# ------------------------------------------------ 3. charge and multiplicity
def test_the_charge_of_a_cation_is_read_as_a_number():
    """``Total Charge           Charge          ....    1``.

    Red before the fix: the charge regex expected dots straight after
    ``Charge``, and ORCA 6 puts the second column's label there.
    """
    r = record("cation")
    assert r.charge == 1
    assert r.multiplicity == 2
    assert "+1" in r.formula


def test_a_neutral_species_reads_charge_zero_not_none():
    """``None`` and ``0`` are different answers: neutral is a value."""
    r = record("unconverged")
    assert r.charge == 0
    assert r.multiplicity == 1


# ----------------------------------------------------- 4. convergence, ending
def test_a_converged_opt_reads_its_banner():
    """``**** THE OPTIMIZATION HAS CONVERGED ****`` is the real wording.

    Red before the fix: the pattern wanted ``OPTIMIZATION CONVERGED``, so
    ``converged`` was ``None`` for every real output.
    """
    r = record("saddle")
    assert r.converged is True


def test_an_unconverged_run_keeps_no_gibbs_energy():
    """ORCA's gave-up line: the record stays, its G does not."""
    r = record("unconverged")
    assert r.converged is False
    assert r.g_eh is None
    assert any("did not converge" in w for w in r.warnings)


# ------------------------------------------------------ 5. the TS animation
def test_the_imaginary_mode_displacement_is_read_for_the_animation():
    """3N components in the atom order of ``xyz``, unscaled.

    Red before the fix: ``imag_mode`` was never filled, so the dashboard's
    Play button was disabled for every transition state.
    """
    r = record("saddle")
    assert r.kind is Kind.TS
    assert r.imag_cm == pytest.approx((-512.40,))
    n_atoms = len(r.xyz.strip().splitlines()) - 2
    assert len(r.imag_mode) == 3 * n_atoms
    # the fixture's largest component, as printed: a mass-weighted,
    # normalised direction carries no length unit, so nothing scales it
    assert max(abs(v) for v in r.imag_mode) == pytest.approx(0.18, abs=1e-9)
    # the direction is kept, not sorted away: the first component is negative
    assert r.imag_mode[0] < 0 < r.imag_mode[1]


def test_a_minimum_has_no_imaginary_mode_displacement():
    assert record("two_temperatures").imag_mode == ()


def test_an_output_without_a_modes_table_warns_and_stays_empty():
    """A truncated table is a fact about the output, not a vector to invent."""
    text = (BASE / "saddle" / "saddle.out").read_text(encoding="utf-8")
    cut = text.split("NORMAL MODES")[0] + "ORCA TERMINATED NORMALLY\n"
    tmp = Path(__file__).parent / "fixtures" / "gibbs_profile" / "synthetic"
    target = tmp / "orca6" / "saddle" / "_cut_probe.out"
    try:
        target.write_text(cut, encoding="utf-8")
        r = read_record(target, target.parent)
        assert r.imag_mode == ()
        assert any("NORMAL MODES" in w for w in r.warnings), r.warnings
    finally:
        target.unlink(missing_ok=True)


# -------------------------------------------- the fixtures stay honest
def test_every_fixture_declares_itself_synthetic_on_line_one():
    """LICENSE_GUARD.md rule family 2: no real ORCA output ships here."""
    marker = ("# SYNTHETIC test fixture written for DELFIN "
              "-- not ORCA output")
    found = sorted(BASE.rglob("*.out"))
    assert found, "no fixtures found under the orca6 folder"
    for path in found:
        first = path.read_text(encoding="utf-8").splitlines()[0]
        assert first == marker, f"{path.name}: first line is {first!r}"


def test_the_fixtures_match_what_the_writer_produces_today(tmp_path):
    """The committed bytes are what the shared writer makes now.

    The fixtures are generated, not hand-edited: a layout change in
    ``orca_text.orca_output`` that nobody regenerated would leave a fixture
    describing a format no reader expects. The writer's output is rebuilt
    into ``tmp_path`` and compared -- the repository is never written to.
    """
    import subprocess
    import sys

    repo = Path(__file__).resolve().parent.parent
    run = subprocess.run(
        [sys.executable, str(BASE / "build.py"), str(tmp_path)],
        check=True, capture_output=True, text=True,
        env={"PYTHONPATH": str(repo), "PATH": "/usr/bin:/bin"})
    assert run.returncode == 0, run.stderr
    rebuilt = {p.relative_to(tmp_path): p.read_bytes()
               for p in tmp_path.rglob("*.out")}
    committed = {p.relative_to(BASE): p.read_bytes()
                 for p in BASE.rglob("*.out")}
    assert set(rebuilt) == set(committed), (
        f"built {sorted(rebuilt)} vs committed {sorted(committed)}")
    for name in committed:
        assert rebuilt[name] == committed[name], (
            f"{name} differs from what build.py writes: regenerate it")
