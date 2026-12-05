"""Every command and test path the package's docs name is one that really runs.

Measured on the base (draft #1051): ``docs/design/chemdarwin.md`` told a reader
to type ``delfin-agent chemdarwin run ...`` and ``delfin/chemdarwin/cli.py`` and
``__init__.py`` repeated it, but ``delfin-agent chemdarwin`` offers only
``{oracle,bench}`` -- the documented command exits 2 with "invalid choice: 'run'".
The working verb is ``delfin chemdarwin run``. ``__init__.py`` also sent a
contributor to ``tests/test_chemdarwin_foundation.py``, which does not exist (the
suite is ``tests/test_chemdarwin_conformance.py``).

A colleague driving this foundation on day one copies the command out of the
doc. So the test does exactly that: it reads the documented command out of the
markdown and runs it through the console script the doc names. Nothing is
hard-coded here that the doc also states -- the doc is the input, so an edit
that breaks the example fails this test.

RED ON THE BASE: the documented command is `delfin-agent chemdarwin run`, and
the agent entry point refuses `run`. GREEN after: the doc names
`delfin chemdarwin run`, which writes the record.

No chemistry, no binary, no network: the oracle in the documented command is
`qed`, an RDKit descriptor.
"""

from __future__ import annotations

import re
import shlex
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
DESIGN = REPO / "docs" / "design" / "chemdarwin.md"

#: What the doc's first word means, in the code that answers it.  Only entry
#: points that exist as console scripts are listed; a doc naming anything else
#: fails here, which is the point.
ENTRY_POINTS = {
    "delfin": "delfin.main:main",
    "delfin-agent": "delfin.agent.cli:main",
}


def _documented_command() -> list[str]:
    """The command in the doc's "The one working path" section, as argv."""
    text = DESIGN.read_text(encoding="utf-8")
    section = text.split("## The one working path", 1)
    assert len(section) == 2, "the design doc lost its 'The one working path' section"
    fenced = re.search(r"```[a-z]*\n(.*?)```", section[1], re.S)
    assert fenced, "the section no longer carries a fenced command"
    first = fenced.group(1).strip().splitlines()[0].strip()
    return shlex.split(first)


def _entry_point_for(argv: list[str]):
    """The callable the console script named by *argv[0]* runs."""
    name = argv[0]
    assert name in ENTRY_POINTS, (
        f"the doc's command starts with {name!r}, which is not a console script "
        f"of this project (known: {sorted(ENTRY_POINTS)})"
    )
    module_name, _, attribute = ENTRY_POINTS[name].partition(":")
    module = __import__(module_name, fromlist=["__name__"])
    return getattr(module, attribute)


def test_the_documented_command_points_at_a_real_entry_point():
    """The first word of the documented command is a console script we ship.

    pyproject.toml binds those names; this asserts the doc uses one of them
    rather than a helper module a person cannot type.
    """
    argv = _documented_command()
    assert argv[0] in ENTRY_POINTS, argv[0]


def test_the_documented_command_runs(tmp_path):
    """The documented command, verbatim, writes a run record and exits 0.

    Placeholders are substituted only where the doc uses one. Fails on the base
    with ``SystemExit: 2`` from the agent entry point, which has no ``run`` verb.
    """
    argv = [str(tmp_path) if token in ("DIR", "<dir>") else token
            for token in _documented_command()]
    entry = _entry_point_for(argv)

    code = entry(argv[1:])

    assert code == 0, f"the documented command exited {code}"
    record = tmp_path / "run.json"
    assert record.is_file(), (
        f"the documented command wrote no run.json under {tmp_path}; "
        f"it ran {argv[1:]}"
    )


def test_every_test_path_named_in_the_package_docstring_exists():
    """A docstring that sends a contributor to a test file names a real one.

    Fails on the base, where ``delfin/chemdarwin/__init__.py`` named
    ``tests/test_chemdarwin_foundation.py``; the suite it describes is
    ``tests/test_chemdarwin_conformance.py``.
    """
    import delfin.chemdarwin as package

    docstring = package.__doc__ or ""
    named = re.findall(r"tests/test_[A-Za-z0-9_]+\.py", docstring)
    assert named, "the package docstring names no test file; nothing to check"
    missing = [rel for rel in named if not (REPO / rel).is_file()]
    assert not missing, (
        "the package docstring sends a contributor to file(s) that do not "
        f"exist: {missing}"
    )


@pytest.mark.parametrize("module", ["delfin.chemdarwin", "delfin.agent.chemdarwin"])
def test_a_package_docstring_does_not_name_a_command_that_is_refused(module):
    """No docstring names ``delfin-agent chemdarwin run``, which does not exist.

    This is the narrow guard for the specific wrong string, so a later edit
    cannot reintroduce it in prose without a failure. The general test above
    (running the documented command) is the one that catches a NEW wrong
    command; this one names the one that was measured wrong.
    """
    imported = __import__(module, fromlist=["__name__"])
    docstring = imported.__doc__ or ""
    assert "delfin-agent chemdarwin run" not in docstring, (
        f"{module}'s docstring names `delfin-agent chemdarwin run`, which that "
        "entry point refuses; the working verb is `delfin chemdarwin run`"
    )
