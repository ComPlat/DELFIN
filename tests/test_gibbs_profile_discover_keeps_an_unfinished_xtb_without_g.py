"""An xtb output that did not finish or did not converge keeps no Gibbs energy.

read_record's contract (delfin/gibbs_profile/discover.py, module docstring):
an output that did not terminate normally, did not converge or has no Gibbs
energy is kept with ``g_eh=None`` and a warning. The ORCA branch kept it;
the xtb branch only warned and kept the ``TOTAL FREE ENERGY`` of a run cut
off before ``normal termination of xtb`` -- a number that prices a
geometry the run never finished with.

xtb prints the termination line on stderr; a stdout-only output ends with
`` * finished run on``, which counts as the end of a finished run unless
an abnormal-termination line or a failed optimisation is present.

The fixture is the committed real xtb output (LGPL, tests/fixtures/
energy_profile/xtb_BH3.out.gz), edited in ``tmp_path`` only.
"""
from __future__ import annotations

import gzip
from pathlib import Path

import pytest

from delfin.gibbs_profile.discover import discover

BH3 = Path(__file__).parent / "fixtures" / "energy_profile" / "xtb_BH3.out.gz"
BH3_G = -2.731781942554


def _bh3_text() -> str:
    return gzip.open(BH3, "rt").read()


def test_the_finished_xtb_run_keeps_its_gibbs_energy(tmp_path):
    (tmp_path / "BH3.out").write_text(_bh3_text())
    (record,) = discover(tmp_path)
    assert record.g_eh == pytest.approx(BH3_G, abs=1e-8)
    assert record.converged is None
    # the real end marker is read: a finished run is not warned as cut off
    assert not any("did not end normally" in w for w in record.warnings)


def _without(text: str, *phrases: str) -> str:
    return "\n".join(line for line in text.splitlines()
                     if not any(p in line for p in phrases))


def test_an_xtb_run_with_neither_end_marker_keeps_no_gibbs(tmp_path):
    text = _bh3_text()
    assert "normal termination of xtb" in text
    assert " * finished run on" in text
    cut = _without(text, "normal termination of xtb", "finished run on")
    (tmp_path / "BH3.out").write_text(cut)
    (record,) = discover(tmp_path)
    assert record.program == "xtb"
    assert record.g_eh is None
    assert any("did not end normally" in w for w in record.warnings)
    assert any("g_eh=None" in w for w in record.warnings)
    # kept, not dropped: the electronic energy is still read
    assert record.e_eh is not None


def test_an_xtb_run_that_ended_abnormally_keeps_no_gibbs(tmp_path):
    # "abnormal termination of xtb" contains "normal termination of xtb":
    # a substring test read it as a normal end and kept G without a word.
    text = _bh3_text().replace("normal termination of xtb",
                               "abnormal termination of xtb")
    assert "abnormal termination of xtb" in text
    (tmp_path / "BH3.out").write_text(text)
    (record,) = discover(tmp_path)
    assert record.g_eh is None
    assert any("abnormal termination" in w for w in record.warnings)
    assert any("g_eh=None" in w for w in record.warnings)


def test_an_xtb_stdout_only_output_keeps_its_gibbs_energy(tmp_path):
    # xtb writes the termination line to stderr; "xtb mol.xyz > out" keeps
    # stdout only, which ends with " * finished run on <date>".
    stdout_only = _without(_bh3_text(), "normal termination of xtb")
    assert " * finished run on" in stdout_only
    (tmp_path / "BH3.out").write_text(stdout_only)
    (record,) = discover(tmp_path)
    assert record.g_eh == pytest.approx(BH3_G, abs=1e-8)
    assert not any("did not end normally" in w for w in record.warnings)
    assert not any("g_eh=None" in w for w in record.warnings)


def test_an_xtb_optimisation_that_failed_keeps_no_gibbs(tmp_path):
    text = _bh3_text()
    marker = "*** GEOMETRY OPTIMIZATION CONVERGED AFTER 4 ITERATIONS ***"
    assert marker in text
    failed = text.replace(marker, "*** FAILED TO CONVERGE GEOMETRY OPTIMIZATION ***")
    (tmp_path / "BH3.out").write_text(failed)
    (record,) = discover(tmp_path)
    assert record.converged is False
    assert record.g_eh is None
    assert any("not converge" in w for w in record.warnings)
