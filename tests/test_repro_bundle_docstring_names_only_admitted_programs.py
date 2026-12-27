"""The repro module docstring names exactly the programs a bundle may re-run.

``delfin.repro_bundle``'s module docstring promised "installed xtb/crest/orca"
while ``delfin.repro_command.RERUN_PROGRAMS`` admits only xtb and orca (crest
takes binary paths on its command line and is refused by name).  A reader of
the module must not be told that a crest bundle can be re-run.
"""
from __future__ import annotations

import re


def _admitted_listed_in_docstring() -> set[str]:
    import delfin.repro_bundle as rb

    doc = rb.__doc__ or ""
    m = re.search(r"installed\s+([^\s,;]+)", doc)
    assert m, "module docstring no longer names the admitted programs"
    return set(m.group(1).split("/"))


def test_module_docstring_lists_only_the_admitted_rerun_programs():
    from delfin import repro_command

    listed = _admitted_listed_in_docstring()
    assert listed == set(repro_command.RERUN_PROGRAMS), (
        f"docstring lists {sorted(listed)}; RERUN_PROGRAMS is "
        f"{sorted(repro_command.RERUN_PROGRAMS)}")


def test_a_crest_command_is_still_refused_by_parse():
    """Control: the code really refuses crest, so the docstring is the wrong
    side of the mismatch."""
    from delfin import repro_command

    try:
        repro_command.parse("crest mol.xyz")
    except repro_command.CommandRefused as exc:
        assert "crest" in str(exc)
    else:
        raise AssertionError("crest was admitted by repro_command.parse")
