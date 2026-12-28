"""The module doc must name only the programs a bundle really re-runs.

Red on the base for the reason it names: ``delfin.repro_bundle``'s module
docstring says ``run`` re-runs "installed xtb/crest/orca", but
``delfin.repro_command.RERUN_PROGRAMS`` is ``("xtb", "orca")`` — crest is
deliberately excluded (repro_command.py, the scope note above the tuple:
crest takes binary paths on its command line, so its recorded command can
never be admitted). The doc promises a program the code always refuses, so
the text is what is wrong (the code's exclusion is the safety property and
stays); the control test pins that refusal.
"""
from __future__ import annotations

import re


def test_module_doc_lists_exactly_the_admitted_programs():
    """Base: the docstring names crest, RERUN_PROGRAMS does not hold it."""
    import delfin.repro_bundle as repro_bundle
    from delfin.repro_command import RERUN_PROGRAMS

    m = re.search(r"installed ([A-Za-z/]+)", repro_bundle.__doc__ or "")
    assert m, "the module doc's program enumeration is gone"
    named = set(m.group(1).split("/"))
    assert named == set(RERUN_PROGRAMS), (
        f"the module doc lists {sorted(named)} as re-runnable, but "
        f"repro_command admits only {sorted(RERUN_PROGRAMS)}")


def test_control_crest_is_still_refused_by_name():
    """The promise is corrected in the text, not by widening the gate: a
    crest command stays refused. PASSES on the base and after the fix."""
    import pytest

    from delfin import repro_command

    with pytest.raises(repro_command.CommandRefused) as exc:
        repro_command.parse("crest input.ine")
    assert "crest" in str(exc.value)
