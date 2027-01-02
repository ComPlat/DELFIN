"""The CREST termination marker matches what a real CREST prints.

Fixture ``tests/fixtures/crest_real/h2o_quick_CREST.out``: the stdout+stderr of
a real CREST 3.0.2 run (``crest h2o.xyz --quick -T 2``, water, exit 0). One
stated edit: line 51, the echoed command line, names ``crest`` instead of the
absolute install path of the host it ran on. CREST is LGPL-3.0; its output
may ship (LICENSE_GUARD.md).

The truncated case is the same file cut by a reproducible edit: every line
from the termination line on is dropped (what a killed or still-running CREST
leaves behind).

RED on origin/main: ``crest_terminated_normally`` does not exist there, so
the import fails.
"""
from pathlib import Path

from delfin.agent.run_evidence import crest_terminated_normally

FIXTURE = Path(__file__).parent / "fixtures" / "crest_real" / "h2o_quick_CREST.out"


def _lines() -> list[str]:
    return FIXTURE.read_text(encoding="utf-8").splitlines(keepends=True)


def test_the_real_crest_output_is_accepted():
    assert crest_terminated_normally(FIXTURE) is True


def test_the_real_output_cut_before_its_last_line_is_refused(tmp_path):
    lines = _lines()
    end = next(i for i, line in enumerate(lines)
               if line.strip() == "CREST terminated normally.")
    cut = tmp_path / "CREST.out"
    cut.write_text("".join(lines[:end]), encoding="utf-8")
    assert crest_terminated_normally(cut) is False


def test_the_real_output_under_a_large_head_is_still_read_at_its_tail(tmp_path):
    # the tail window: a long run's output keeps its marker at the end
    big = tmp_path / "CREST.out"
    big.write_text(" padding line\n" * 50000 + "".join(_lines()), encoding="utf-8")
    assert crest_terminated_normally(big) is True
