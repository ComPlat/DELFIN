"""Every writer still writes, byte for byte, the inputs recorded for each relativity value.

The goldens in ``tests/fixtures/relativity_golden/`` were written by
``tests/support/relativity_golden.py`` on the commit that introduced them,
before the relativity work changed any code: the classic, OCCUPIER, ESD,
OPI, Fukui, thermodynamics and CO2 writers under relativity none, ZORA,
X2C, DKH and DKH2 for eight small systems. A later change that alters one
of these inputs must regenerate that golden in the same pull request and
list it with its reason in ``EXPECTED_CHANGES.md``; any other difference
is a regression of a CONTROL that already ran.
"""

from __future__ import annotations

import importlib.util

from tests.support import relativity_golden as rg

_HAVE_OPI = importlib.util.find_spec("opi") is not None


def _first_difference(old: str, new: str) -> str:
    old_lines, new_lines = old.splitlines(), new.splitlines()
    for number, (a, b) in enumerate(zip(old_lines, new_lines), 1):
        if a != b:
            return f"line {number}: golden {a!r} / now {b!r}"
    return f"golden has {len(old_lines)} lines, now {len(new_lines)}"


def _is_opi(path: str) -> bool:
    return path.split("/")[3] in rg.OPI_WRITERS


def test_every_writer_writes_the_golden_inputs():
    written = rg.write_every_golden_case(skip_opi=not _HAVE_OPI)
    goldens = rg.read_goldens()
    if not _HAVE_OPI:
        goldens = {k: v for k, v in goldens.items() if not _is_opi(k)}
    assert set(written) == set(goldens), (
        f"not written: {sorted(set(goldens) - set(written))[:5]}; "
        f"no golden: {sorted(set(written) - set(goldens))[:5]}")
    differ = [f"{path}: {_first_difference(goldens[path], written[path])}"
              for path in sorted(written) if written[path] != goldens[path]]
    assert not differ, f"{len(differ)} inputs changed:\n" + "\n".join(differ[:20])


def test_the_matrix_covers_every_value_system_and_writer():
    stems = {stem for stem, *_rest in rg.golden_cases()}
    for relativity in rg.RELATIVITIES:
        for system in rg.SYSTEMS:
            for writer in rg.WRITERS:
                if writer == "co2":
                    continue
                assert f"template/{relativity}/{system}/{writer}" in stems
    files = rg.read_goldens()
    assert all(any(path.startswith(stem + "/") for path in files) for stem in stems)
