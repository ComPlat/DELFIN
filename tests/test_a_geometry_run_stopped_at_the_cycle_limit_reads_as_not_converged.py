"""A geometry run stopped at the cycle limit must read as NOT converged.

ORCA 6.1.1 (manual 4.1.12) prints, when the optimiser exhausts its cycle
limit, the mixed-case warning::

    The optimization did not converge but reached the maximum number
    of optimization cycles.

INSTEAD of the ``THE OPTIMIZATION HAS CONVERGED`` banner -- and the run
still ends with ``ORCA TERMINATED NORMALLY``. The warning was recognised
nowhere that reads convergence case-sensitively:

* ``delfin.orca_read._GEOMETRY_FAILED_PATTERNS`` held upper-case
  patterns only and ``_geometry_converged_text`` compared without case
  folding, so ``read(..., GEOMETRY_CONVERGED)`` answered ``None``;
* ``delfin.api.parse_orca_output`` duplicated those upper-case literals
  and set ``opt_converged = None``;
* ``delfin.agent.result_critic._job_kind`` never saw the optimisation at
  all when its tail carried only the warning, so ``_check_geometry``
  returned no finding and the run scored clean.

Each test below carries its own marker text (not an imported pattern
list): on the base the warning is simply missed, so every test for the
warning is red there for exactly this reason. The controls pin the
behaviour that must not change: the upper-case failure banner, the
converged banner, and a text with no verdict at all.

The pattern list is one: ``delfin.reporting.delfin_collector`` and
``delfin.gibbs_profile.discover`` import it from ``delfin.orca_read`` and
must keep working -- a dedicated test walks every entry of the list
through all three readers.
"""

from __future__ import annotations

from pathlib import Path

import pytest

from delfin import api, orca_read
from delfin.agent import result_critic as rc

_TERM = "****ORCA TERMINATED NORMALLY****\n"
_ENERGY = "FINAL SINGLE POINT ENERGY     -1234.567890\n"

#: The manual's cycle-limit warning, verbatim, mixed case (6.1.1, 4.1.12).
_CYCLE_LIMIT = (
    "                    The optimization did not converge but reached "
    "the maximum number\n"
    "                    of optimization cycles. Please check your "
    "results very carefully.\n"
)
_CONVERGED = (
    "GEOMETRY OPTIMIZATION CYCLE   12\n"
    "                    ***********************HURRAY************"
    "******\n"
    "                    ***     THE OPTIMIZATION HAS CONVERGED    ***\n"
)
_UPPER_FAILED = "                    OPTIMIZATION DID NOT CONVERGE\n"
_NO_VERDICT = "                    CARTESIAN GRADIENT\n"


def _run(tmp_path: Path, body: str, name: str = "job") -> Path:
    (tmp_path / f"{name}.out").write_text(_TERM + _ENERGY + body)
    return tmp_path


# ---------------------------------------------------------- the reader


def test_cycle_limit_warning_reads_as_not_converged(tmp_path):
    """red on main: read(GEOMETRY_CONVERGED) answered None for the warning."""
    _run(tmp_path, _CYCLE_LIMIT)
    r = orca_read.read(tmp_path, "job", orca_read.Quantity.GEOMETRY_CONVERGED)
    assert r.value is False, f"got {r.value!r} ({r.note})"


def test_cycle_limit_warning_through_the_public_api(tmp_path):
    """red on main: parse_orca_output left opt_converged None."""
    _run(tmp_path, _CYCLE_LIMIT)
    parsed = api.parse_orca_output(str(tmp_path / "job.out"))
    assert parsed.opt_converged is False


@pytest.mark.parametrize("body", [_UPPER_FAILED])
def test_upper_case_failure_still_not_converged(tmp_path, body):
    """CONTROL (green on main too): the old upper-case banner is unchanged."""
    _run(tmp_path, body)
    r = orca_read.read(tmp_path, "job", orca_read.Quantity.GEOMETRY_CONVERGED)
    assert r.value is False
    assert api.parse_orca_output(
        str(tmp_path / "job.out")).opt_converged is False


def test_converged_banner_still_converged(tmp_path):
    """CONTROL (green on main too): the converged banner is unchanged."""
    _run(tmp_path, _CONVERGED)
    r = orca_read.read(tmp_path, "job", orca_read.Quantity.GEOMETRY_CONVERGED)
    assert r.value is True
    assert api.parse_orca_output(
        str(tmp_path / "job.out")).opt_converged is True


def test_text_without_any_verdict_stays_unknown(tmp_path):
    """CONTROL (green on main too): no verdict is None, never False."""
    _run(tmp_path, _NO_VERDICT)
    r = orca_read.read(tmp_path, "job", orca_read.Quantity.GEOMETRY_CONVERGED)
    assert r.value is None
    assert api.parse_orca_output(
        str(tmp_path / "job.out")).opt_converged is None


def test_a_restarted_run_is_judged_by_its_last_verdict(tmp_path):
    """Control on the converged-last case; the warning-last case is the fix.

    A restarted optimisation prints one verdict per pass. Converged last
    was True on main (done outranked everything) and stays True; the
    warning printed last must decide False -- on main any done banner
    anywhere returned True regardless of order.
    """
    _run(tmp_path, _CYCLE_LIMIT + "\n# --- restart pass ---\n" + _CONVERGED,
         "conv")
    assert orca_read.read(tmp_path, "conv",
                          orca_read.Quantity.GEOMETRY_CONVERGED).value is True
    _run(tmp_path, _CONVERGED + "\n# --- restart pass ---\n" + _CYCLE_LIMIT,
         "fail")
    assert orca_read.read(tmp_path, "fail",
                          orca_read.Quantity.GEOMETRY_CONVERGED).value is False


# ------------------------------------------------------------- the critic


def test_critic_flags_the_cycle_limit_run(tmp_path):
    """red on main: the critic saw no optimisation in this output at all.

    The tail carries the warning but no cycle headers, so _job_kind
    missed 'opt', _check_geometry returned [] and the run had no geometry
    finding. It must report geom-not-converged.
    """
    out = tmp_path / "stopped.out"
    out.write_text(_TERM + _ENERGY + _CYCLE_LIMIT +
                   "VIBRATIONAL FREQUENCIES\n")
    crits = rc.critique_output(out)
    codes = {c.rule for c in crits}
    assert "geom-not-converged" in codes, codes
    flag = next(c for c in crits if c.rule == "geom-not-converged")
    assert "opt" in dict(flag.evidence).get("kinds", "")


def test_critic_control_converged_run_still_ok(tmp_path):
    """CONTROL (green on main too): converged run keeps geom-converged."""
    out = tmp_path / "ok.out"
    out.write_text(_TERM + _ENERGY + _CONVERGED)
    codes = {c.rule for c in rc.critique_output(out)}
    assert "geom-converged" in codes


# ------------------------------------------------- one list, all readers


def test_every_failed_pattern_is_recognised_by_every_reader(tmp_path):
    """The shared list: every entry reads as not-converged everywhere.

    delfin_collector imports the same list, and its verdict parser must
    agree with orca_read's for each entry -- no second, weaker
    vocabulary. The manual's mixed-case warning is included verbatim as
    an extra case, which is what the fix adds: on main the reader
    answers None for it while answering False for the upper-case banners.
    """
    from delfin.orca_read import _GEOMETRY_FAILED_PATTERNS
    from delfin.reporting.delfin_collector import parse_optimization_converged

    for body in (*_GEOMETRY_FAILED_PATTERNS, _CYCLE_LIMIT):
        _run(tmp_path, body + "\n", "entry")
        assert orca_read.read(tmp_path, "entry",
                              orca_read.Quantity.GEOMETRY_CONVERGED).value \
            is False, body
        assert parse_optimization_converged(
            _TERM + _ENERGY + body) is False, body


# ------------------------------------------------- the Gibbs profile


_FIXTURE = (Path(__file__).resolve().parent / "fixtures" / "gibbs_profile"
            / "synthetic" / "orca6" / "unconverged" / "unconverged.out")
_RUN_DONE = "                             ***  OPTIMIZATION RUN DONE  ***\n"


def test_discover_reads_the_warning_before_run_done_as_not_converged(tmp_path):
    """red on main: discover took the LAST matching word, and ORCA prints
    ``OPTIMIZATION RUN DONE`` after the cycle-limit warning, so the stopped
    optimisation read as converged and its G entered the profile as a
    state. Discover now asks orca_read's one reading, which lets an
    explicit negative outrank the phase marker.
    """
    from delfin.gibbs_profile.discover import discover

    text = _FIXTURE.read_text()
    marker = "of optimization cycles.\n"
    assert text.count(marker) == 1
    (tmp_path / "stopped.out").write_text(
        text.replace(marker, marker + _RUN_DONE))
    (record,) = discover(tmp_path)
    assert record.converged is False, record.warnings
    assert record.g_eh is None
    assert any("g_eh=None" in w for w in record.warnings)


def test_discover_control_run_done_after_a_converged_banner(tmp_path):
    """CONTROL (green on main too): the converged banner followed by the
    phase marker stays converged with its G."""
    from delfin.gibbs_profile.discover import discover

    text = _FIXTURE.read_text()
    marker = next(ln for ln in text.splitlines(keepends=True)
                  if "The optimization did not converge" in ln)
    (tmp_path / "done.out").write_text(text.replace(
        marker, "                    ***     THE OPTIMIZATION HAS CONVERGED"
                "    ***\n" + _RUN_DONE))
    (record,) = discover(tmp_path)
    assert record.converged is True, record.warnings
    assert record.g_eh is not None
