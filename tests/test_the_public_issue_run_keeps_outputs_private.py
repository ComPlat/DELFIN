"""The public-issue run keeps its outputs private and its key off the argv.

Two low-severity findings, each measured through `cli.main` on the plain arm
with a STAND-IN loop (so no model is called) -- the number asserted is what
the product handed the arm, not what a helper returned when asked directly:

1. **A predictable default path.** The prediction file's default was
   `<tmp>/public_issue_predictions_<stamp>.jsonl`. The stamp has one-second
   resolution, so two runs in the same second shared a file, and the shared
   temp root is world-listable, so another local user could plant that name
   as a symlink this run then appended through. Held: the default is a
   `mkdtemp` directory (mode 0o700) with a fixed name inside it, and the run
   announces the path it chose.

2. **The credential on the command line.** `--api-key` put the provider's
   token in argv, where `ps` shows it to every user of the machine for the
   length of the run. Held: the flag is gone, so argparse refuses it, and the
   key arrives through the provider's environment variable or
   `--api-key-file` instead.

An assertion here can fail: on the base branch the credential assertions fail
because `_credential_for` does not exist, and the privacy assertion fails
because the base built the path from the shared temp root. The control that
passes on BOTH sides is the stand-in arm actually running, asserted last: a
refusal before the arm would otherwise read as a pass.

RED on origin/main: `bench public-issue` does not exist there at all.
"""
from __future__ import annotations

import contextlib
import io
import json
import stat
import tempfile
from pathlib import Path

import pytest

#: Not credential-shaped on purpose: the secret guard scans this tree for
#: the provider key pattern, so a literal of that shape -- even a fake
#: one -- fails `test_no_tracked_file_carries_a_generic_secret`. The value
#: only has to be distinguishable, which it is.
_KEY = "credential-under-test-not-a-real-key"


def _run_cli(argv):
    from delfin.agent import cli as agent_cli

    try:
        return agent_cli.main(argv)
    except SystemExit as exc:                       # argparse refusals
        return int(exc.code or 0)


def _tasks_file(path: Path) -> Path:
    """One task the plain arm accepts; the dataset is input, never a fixture."""
    path.write_text(json.dumps({"tasks": [{
        "id": "t-1",
        "prompt": "say hello",
        "checks": [],
    }]}), encoding="utf-8")
    return path


@pytest.fixture()
def stand_in_loop(monkeypatch):
    """Replace the model call, and record what the arm was handed.

    A stand-in, not a skip: the arm itself still runs, so an early refusal
    cannot pass for a working credential path.
    """
    from delfin.agent.bench_public import plain_loop

    seen = {"api_key": None, "calls": 0}

    def _fake(prompt, **kw):
        seen["api_key"] = kw.get("api_key")
        seen["calls"] += 1
        return {"text": "hello", "tool_calls": [], "tool_results": [],
                "arm": "plain", "stop_reason": "complete"}

    monkeypatch.setattr(plain_loop, "run_once", _fake)
    return seen


def test_api_key_on_the_command_line_is_refused(tmp_path, stand_in_loop):
    """argv must not carry the credential.

    The falsifying input is the flag itself. On the base it parsed and the arm
    ran (calls == 1); here argparse must reject it as unknown and the arm must
    never start. The valid task file is what makes the difference visible: a
    missing file would also exit 2 and the test would measure nothing.

    WHICH refusal matters, not only the number. argparse resolves an
    unambiguous prefix, and ``--api-key`` is a prefix of ``--api-key-file``:
    with abbreviation on, the removed flag parsed, its value became
    ``api_key_file`` and the run exited 2 later, on a credential FILE that did
    not exist. The exit code was right and the property was false. So the
    refusal is read from the message: the flag must be unknown to the parser.
    """
    message = io.StringIO()
    with contextlib.redirect_stderr(message):
        rc = _run_cli(["bench", "public-issue", "run", "--arm", "plain",
                       "--tasks-file", str(_tasks_file(tmp_path / "t.json")),
                       "--model", "m", "--provider", "openai",
                       "--workspace", str(tmp_path / "ws"),
                       "--api-key", _KEY])
    assert stand_in_loop["calls"] == 0, (
        "the arm ran with the credential taken from argv; every other user of "
        "the machine can read it from ps for the length of the run")
    assert rc == 2, f"argparse should refuse --api-key; it exited {rc}"
    said = message.getvalue()
    assert "--api-key" in said and "unrecognized" in said, (
        f"the run exited 2 for another reason than the flag being unknown, so "
        f"the credential was still parsed from argv: {said.strip()[:300]!r}")
    assert "credential file" not in said, (
        "the flag resolved to --api-key-file and failed later, when the secret "
        f"was read as a filename: {said.strip()[:300]!r}")


def test_the_key_the_arm_receives_comes_from_the_environment(tmp_path,
                                                             stand_in_loop,
                                                             monkeypatch):
    """The provider's variable is the route, and it reaches the arm."""
    monkeypatch.setenv("OPENAI_API_KEY", _KEY)
    rc = _run_cli(["bench", "public-issue", "run", "--arm", "plain",
                   "--tasks-file", str(_tasks_file(tmp_path / "t.json")),
                   "--model", "m", "--provider", "openai",
                   "--workspace", str(tmp_path / "ws")])
    assert stand_in_loop["calls"] == 1, (
        f"the plain arm never ran (exit {rc}), so the key path was not "
        f"measured")
    assert stand_in_loop["api_key"] == _KEY, stand_in_loop["api_key"]


def test_the_key_the_arm_receives_comes_from_a_file(tmp_path, stand_in_loop,
                                                    monkeypatch):
    """`--api-key-file` works, and its trailing newline does not reach the token."""
    monkeypatch.delenv("OPENAI_API_KEY", raising=False)
    key_file = tmp_path / "key"
    key_file.write_text(_KEY + "\n", encoding="utf-8")
    key_file.chmod(0o600)
    rc = _run_cli(["bench", "public-issue", "run", "--arm", "plain",
                   "--tasks-file", str(_tasks_file(tmp_path / "t.json")),
                   "--model", "m", "--provider", "openai",
                   "--api-key-file", str(key_file),
                   "--workspace", str(tmp_path / "ws")])
    assert stand_in_loop["calls"] == 1, f"the plain arm never ran (exit {rc})"
    assert stand_in_loop["api_key"] == _KEY, stand_in_loop["api_key"]


# ---------------------------------------------------------------------------
# the default predictions path
# ---------------------------------------------------------------------------

def test_the_default_predictions_path_is_a_private_directory(tmp_path):
    """What the product builds for a run that names no `--predictions`.

    Asserted on the helper the run loop calls, and on the filesystem: the
    directory exists, it is not the shared temp root, and it is 0o700.
    """
    from delfin.agent import cli_bench_public as cbp

    default = cbp._default_predictions_path()
    parent = Path(default).parent
    assert parent.is_dir(), f"the default's directory was not created: {parent}"
    # Resolved, so a symlinked temp root does not read as a pass.
    shared = Path(tempfile.gettempdir()).resolve()
    assert parent.resolve() != shared, (
        f"the default predictions file still lands directly in the shared "
        f"temp root ({shared}): {default}")
    # Contained: the hazard was a file placed DIRECTLY in the shared root,
    # whose 0o1777 mode lets another user pre-create that name. A `mkdtemp`
    # directory under it is the fix, not a failure, so the mode below is the
    # assertion that has teeth.
    mode = stat.S_IMODE(parent.stat().st_mode)
    assert mode == 0o700, (
        f"the default predictions directory {parent} has mode {oct(mode)}, so "
        f"another local user can list it and pre-create the file")


def test_two_runs_in_one_second_do_not_share_a_predictions_file():
    """The old default was `<stamp>`-based, so two runs in one second collided.

    Two calls, back to back, must name different files: that is the property
    the one-second stamp could not give.
    """
    from delfin.agent import cli_bench_public as cbp

    first = cbp._default_predictions_path()
    second = cbp._default_predictions_path()
    assert Path(first) != Path(second), (
        f"two runs resolved the same prediction file: {first}")
