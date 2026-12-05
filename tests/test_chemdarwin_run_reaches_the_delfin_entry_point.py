"""A chemdarwin run is reachable from the `delfin` console script itself.

Package cf1 ships ``delfin/chemdarwin/`` and four lines in ``delfin/cli.py``
that dispatch the ``chemdarwin`` argument there. Its conformance suite covers
the package's internals (operators, budget, cache, determinism) but never
drives the dispatch, so on its own the route would be untested: a change that
registered the package and then forgot the dispatch line would keep every
conformance test green.

This file closes that gap the way the product is actually entered. The
``delfin`` console script is bound to ``delfin.main:main`` (pyproject.toml),
and ``delfin/main.py`` re-exports ``delfin.cli.main``, so importing from
``delfin.main`` is the same function a person's terminal runs -- not a
convenience path around it.

RED ON ORIGIN/main BY CONSTRUCTION: main has no ``delfin/chemdarwin/`` package
and no ``chemdarwin`` dispatch, so ``main([...])`` either raises SystemExit
from a dispatch that never matches (the first positional becomes an input
file) or fails to import the package. The control case passes on both sides
and shows the assertion can fail for the right reason.
"""

from __future__ import annotations

import json

import pytest

from delfin.main import main


def _run(tmp_path, *argv):
    return main(["chemdarwin", "run", *argv, "--out", str(tmp_path)])


def test_the_delfin_entry_point_writes_a_run_record(tmp_path):
    """main(['chemdarwin','run',...]) writes run.json and exits 0.

    Fails if the dispatch line is absent (the base: `chemdarwin` is swallowed
    by the positional input_file argument, exit 2), if run_cli is not reached,
    or if the record is not written to the requested directory.
    """
    rc = _run(tmp_path, "--oracle", "qed", "--budget", "5", "--seed", "11")

    assert rc == 0
    record = json.loads((tmp_path / "run.json").read_text(encoding="utf-8"))
    assert record["budget_used"] <= 5
    assert record["best"]["smiles"], "a run must name its best candidate"
    assert record["best"]["provenance"], "and where that candidate came from"


def test_the_entry_point_honours_the_seed_it_is_given(tmp_path):
    """The same seed through main() twice gives a byte-identical record.

    The input that would make this fail: a route that dropped `--seed` on the
    floor before reaching RunConfig, which would vary the record between two
    runs of the same seed.
    """
    first, second = tmp_path / "a", tmp_path / "b"
    first.mkdir()
    second.mkdir()
    argv = ("--oracle", "qed", "--budget", "4", "--seed", "7")

    assert _run(first, *argv) == 0
    assert _run(second, *argv) == 0

    assert (first / "run.json").read_bytes() == (second / "run.json").read_bytes()


def test_the_dispatch_is_not_swallowed_by_the_positional_input_file(capsys):
    """A bare `chemdarwin` reaches the subcommand's own parser, not cli.py's.

    The base routes an unknown first argument to the positional `input_file`
    (nargs="?"), so an unrecognised `chemdarwin` would be read as a filename.
    Reaching the subcommand's usage line -- which names `chemdarwin run` and
    its own flags -- is the observable difference, and it passes on both
    sides only if the subcommand parser is the one that answered.
    """
    with pytest.raises(SystemExit):
        main(["chemdarwin", "run"])

    err = capsys.readouterr().err
    assert "chemdarwin run" in err, "the subcommand's own parser must answer"
    assert "--out" in err, "and it must be the parser that lists --out"
