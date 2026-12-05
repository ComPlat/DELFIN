"""The credential-flow review is reachable from the CLI, and it reports.

The deep review of 2026-12-05 found that ``credflow.scan`` existed as a
library with a test around it but that **no entry point reached it**: a
person could not ask the product "where does a credential leave a reader and
reach a child, a file or an argv?" and get an answer. An import is not a
caller, and a test that calls ``credflow.scan`` directly measures that the
function exists -- it says nothing about whether anyone can reach it.

This file therefore drives ``cli.main([...])``, the console entry point
itself (``pyproject.toml``: ``delfin-agent = "delfin.agent.cli:main"``), and
asserts what a person sees. On the base there is no ``credflow`` subparser
and ``cmd_security`` falls through to ``Unknown security action`` with exit
2, so every case here is RED there for the reason it names.

A flow is planted in a throwaway tree rather than read from this repository:
the claim is about the verb, not about DELFIN's own source, and a test that
counted the flows in the checkout would break the day a colleague adds one.
"""

from __future__ import annotations

import io
import contextlib

import pytest

from delfin.agent import cli


def _run(*argv: str) -> tuple[int, str, str]:
    """Run the real entry point; return (exit code, stdout, stderr).

    ``cli.main`` is the console script's own function, not a helper beside
    it: this is the boundary a person's shell reaches.
    """
    out, err = io.StringIO(), io.StringIO()
    with contextlib.redirect_stdout(out), contextlib.redirect_stderr(err):
        try:
            code = cli.main(list(argv))
        except SystemExit as exc:                     # argparse's own exit
            code = exc.code if isinstance(exc.code, int) else 2
    return code, out.getvalue(), err.getvalue()


@pytest.fixture
def flow_tree(tmp_path):
    """A tree holding exactly one credential flow.

    The shape is the one the review is about: a value read out of the
    environment under a computed name and handed to a child process. The
    extra ``__pycache__`` entry is the malformed-input case -- a scan that
    walks every file without skipping binary directories either crashes on
    it or reports a flow inside it, and both would be wrong.
    """
    pkg = tmp_path / "pkg"
    pkg.mkdir()
    (pkg / "__init__.py").write_text("")
    (pkg / "launcher.py").write_text(
        "import subprocess\n"
        "from delfin.agent.credentials import load_credential\n"
        "\n"
        "def launch(argv):\n"
        "    key = load_credential('TOOLBOX_API_KEY')\n"
        "    return subprocess.run(argv, env={'K': key})\n"
    )
    pycache = pkg / "__pycache__"
    pycache.mkdir()
    (pycache / "launcher.pyc").write_bytes(b"\x00\x01\x02not python source")
    return tmp_path


def test_the_review_is_reachable_as_a_cli_verb(flow_tree, capsys):
    """The verb exists, and it reports the flow it found rather than judging it.

    RED on the base: there is no ``credflow`` subparser, so ``cmd_security``
    prints ``Unknown security action: credflow`` and returns 2 -- the exit
    code asserted here is 1, which is what "there are flows to review" means.
    A 0 would mean "clean" and would hide the flow planted in ``flow_tree``.
    """
    code, out, err = _run("security", "credflow", "--path", str(flow_tree))
    assert code == 1, f"exit {code}; stderr={err!r}"
    assert "credential flow(s)" in out, out
    assert "launcher.py" in out, out
    assert "child-env" in out, out


def test_the_verb_reports_a_clean_tree_as_clean(flow_tree):
    """CONTROL: a clean tree exits 0 and says so, so the 1 above is earned.

    Without this case the exit 1 above would also be produced by a scanner
    that reported a flow unconditionally. Here the same verb runs over a
    tree holding no flow and must answer "No credential flow" with exit 0;
    a scanner that always printed a flow would fail this and pass that one,
    which is the pair that makes both meaningful.

    It is NOT green on the base: the base has no such verb either, so it is
    red there for the same reason as its partner. That is stated rather than
    papered over -- the pair's value is that they disagree with each other
    on THIS branch, which a single always-1 scanner could not do.
    """
    clean = flow_tree / "clean"
    clean.mkdir()
    (clean / "module.py").write_text("VALUE = 1\n")
    code, out, err = _run("security", "credflow", "--path", str(clean))
    assert code == 0, f"exit {code}; stdout={out!r} stderr={err!r}"
    assert "No credential flow" in out, out


def test_a_missing_directory_is_refused_not_reported_clean(tmp_path):
    """A path that is not a directory is an error, not an empty report.

    FAIL CLOSED: ``scan`` over a path that does not exist must not answer
    "no flows" -- that is the shape of pass a guard returns when it cannot
    run at all. The verb says so on stderr and exits 2.
    """
    missing = tmp_path / "not-here"
    code, out, err = _run("security", "credflow", "--path", str(missing))
    assert code == 2, f"exit {code}; stdout={out!r}"
    assert "Not a directory" in err, err
