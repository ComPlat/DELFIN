"""Bad input on the ChemDarwin command line is a refusal, not a traceback.

Measured on the base (draft #1051), both through the product entry points:

* ``delfin-agent chemdarwin oracle x.xyz --property bogus`` -- the value reached
  :class:`XtbOracle`, whose constructor raised ``ValueError: unknown property
  'bogus'``; a person saw a Python traceback for a mistyped flag.
* ``delfin chemdarwin run --oracle nope ...`` -- ``registry.get_oracle`` raised
  ``KeyError: "no ChemDarwin oracle 'nope'; registered: [...]"``. The message
  was good and unusable: a traceback, not a command line answer.

A third defect of the same surface: ``--archive-bins`` promised a default of
24 in its help while the run used 32 (draft #1051), so --help described a grid
the run never built.

The contract now: the argument surface refuses both, with a non-zero exit and
the reason on stderr, and it names what IS accepted -- argparse's own
``choices=`` does that for ``--property``, and the run route reports the
``KeyError`` through its parser.

Each test names the input that would make it pass hollowly: the property check
asserts the *listed alternatives* appear, so a refusal that just printed
"invalid choice" without naming them would fail; and the oracle check asserts
the registered names are listed, so catching the error and printing nothing
usable would fail.

No binary is needed: both refusals happen before any measurement.
"""

from __future__ import annotations

import io
from contextlib import redirect_stderr, redirect_stdout

import pytest

from delfin.agent import cli as agent_cli
from delfin.main import main as delfin_main


def _agent(argv: list[str]) -> tuple[int, str, str]:
    """Run the agent entry point, returning (exit code, stdout, stderr)."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        try:
            code = agent_cli.main(argv)
        except SystemExit as exc:          # argparse's refusal
            code = int(exc.code or 0)
    return code, out.getvalue(), err.getvalue()


def _delfin(argv: list[str]) -> tuple[int, str, str]:
    """Run the ``delfin`` console script's entry point the same way."""
    out, err = io.StringIO(), io.StringIO()
    with redirect_stdout(out), redirect_stderr(err):
        try:
            code = delfin_main(argv)
        except SystemExit as exc:
            code = int(exc.code or 0)
    return code, out.getvalue(), err.getvalue()


def test_an_unknown_property_is_refused_with_the_accepted_names(tmp_path):
    """``--property bogus`` is a parser refusal that lists the real properties.

    Fails on the base with an uncaught ``ValueError`` traceback (the run raises
    before argparse has an opinion).
    """
    geom = tmp_path / "c.xyz"
    geom.write_text("1\nH\nH 0 0 0\n", encoding="utf-8")

    code, out, err = _agent(
        ["chemdarwin", "oracle", str(geom), "--workspace", str(tmp_path),
         "--property", "bogus"])

    assert code != 0, f"a bogus property exited {code}; out={out!r}"
    assert "homo_lumo_gap_eV" in err, (
        f"the refusal must name the properties that exist; stderr={err!r}")
    assert "Traceback" not in err, f"a person saw a traceback: {err!r}"


def test_a_declared_property_is_still_accepted(tmp_path):
    """The control: the two real property names are not refused.

    Passes on the base and on the branch. It is here so the refusal above
    cannot be satisfied by rejecting every value.
    """
    geom = tmp_path / "c.xyz"
    geom.write_text("1\nH\nH 0 0 0\n", encoding="utf-8")
    parser = agent_cli.build_parser()

    for name in ("homo_lumo_gap_eV", "energy_Eh"):
        parsed = parser.parse_args(
            ["chemdarwin", "oracle", str(geom), "--property", name])
        assert parsed.property == name


def test_an_unknown_oracle_is_refused_with_the_registered_names(tmp_path):
    """``--oracle nope`` exits non-zero with the registry's own message.

    Fails on the base, where ``KeyError`` escaped ``cli.main`` and a person saw
    a traceback instead of a command line answer.
    """
    out_dir = tmp_path / "out"

    code, out, err = _delfin(
        ["chemdarwin", "run", "--oracle", "nope", "--budget", "3",
         "--seed", "1", "--out", str(out_dir)])

    assert code != 0, f"an unknown oracle exited {code}; out={out!r}"
    assert "nope" in err, f"the refusal must name the oracle it refused: {err!r}"
    assert "qed" in err, (
        f"the refusal must name an oracle that exists; stderr={err!r}")
    assert "Traceback" not in err, f"a person saw a traceback: {err!r}"
    assert not (out_dir / "run.json").exists(), (
        "a refused run must not leave a record behind")


def test_a_registered_oracle_still_runs(tmp_path):
    """The control: ``--oracle qed`` is not refused and writes its record.

    Passes on the base and on the branch, so the refusal above is about the
    unknown name and not about the command being refused wholesale.
    """
    out_dir = tmp_path / "out"

    code, out, err = _delfin(
        ["chemdarwin", "run", "--oracle", "qed", "--budget", "3",
         "--seed", "1", "--out", str(out_dir)])

    assert code == 0, f"exit {code}; stderr={err!r}"
    assert (out_dir / "run.json").is_file()


@pytest.mark.parametrize("action", ["oracle", "bench"])
def test_each_verb_names_itself_in_the_usage_line(action):
    """Both agent verbs are reachable (the control for the agent entry point).

    Passes on the base; it is here so ``test_an_unknown_property_...`` is not
    read as "the agent subcommand is broken" when it is only its argument
    surface that was fixed.
    """
    parser = agent_cli.build_parser()
    with pytest.raises(SystemExit) as excinfo:
        parser.parse_args(["chemdarwin", action, "--help"])
    assert excinfo.value.code == 0

def test_the_archive_bin_default_is_one_number_and_the_help_quotes_it():
    """--help promised 24 bins per axis while the run used 32.

    A person who read the help and named no --archive-bins got a grid four
    times finer than the one they were told about, and nothing compared the
    two numbers. The default now has one definition, in the module the run
    reads it from, and the help text interpolates that: the mutant that
    changes either number alone fails here.

    The second assertion is the control: the help really does carry a
    default for this flag, so the first one cannot pass on an empty page.
    """
    from delfin.chemdarwin.run import ARCHIVE_BINS_DEFAULT, RunConfig

    code, out, err = _delfin(["chemdarwin", "run", "--help"])

    assert code == 0, f"exit {code}; stderr={err!r}"
    helptext = " ".join(out.split())          # argparse wraps the line
    assert "bin count per archive axis" in helptext
    assert f"default {ARCHIVE_BINS_DEFAULT})" in helptext, helptext

    config = RunConfig(seed=1, budget=3, oracle="qed", seeds=["CCO"])
    assert config.archive_bins == ARCHIVE_BINS_DEFAULT
    # A named count still wins over the default.
    named = RunConfig(seed=1, budget=3, oracle="qed", seeds=["CCO"],
                      archive_bins=7)
    assert named.archive_bins == 7
