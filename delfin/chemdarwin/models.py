"""A model as a space source: the caller's own program proposes molecules.

The fourth way a molecule can be reached, beside the reaction, fragment and
string levels: a MODEL. Scaffold decoration (LibINVENT), linker design
(Link-INVENT), generative flow networks and sequence models all do the same
job -- given a molecule, propose related ones -- and all of them carry
weights, priors and reference data whose licences are decided per file, not
per package.

So DELFIN embeds none of them. It defines a contract and runs the caller's
own program:

    <command> --smiles <SMILES> --count <N> --seed <INT> [--weights <PATH>]

The program writes one SMILES per line to standard output and exits 0.
Nothing else is part of the contract: a program that ignores the flags and
prints molecules still works, and a program that needs a GPU, a conda
environment or a licence server is the caller's to arrange. DELFIN ships no
weights, downloads nothing, and reads no model file itself -- what it
records is the command, its digest, and the weights path the caller named
with its digest, so a space says WHICH model produced it.

Why a program and not an import. A wrapper around a published package is a
guess at an API until it is run against that package; a contract on stdout
is checkable here, and the caller's wrapper is where their environment
already is. The seam is deliberately dumb for the same reason a fragment
library is a text file: the part that varies belongs to the user.

WHAT IS GUARDED, because the program is code DELFIN did not write:

* it must be an existing executable FILE, refused by name otherwise, at
  selection time rather than mid-build;
* it is run with argv, never through a shell, so nothing in a SMILES can
  become a command;
* the environment is scrubbed of anything that looks like a secret
  (:func:``scrubbed_environment``), because a model program is not a place
  for an API key;
* it is bounded in time (:data:``DEFAULT_TIMEOUT_S``) and in output
  (:data:``MAX_OUTPUT_BYTES``), and a program that exceeds either is a named
  refusal, not a hung build;
* every line it prints is canonicalised by the space like any other
  proposal, and the caller's constraints apply to it like any other
  product. A model that proposes a molecule the caller forbade is refused
  by the same gate as a rule that does.
"""
from __future__ import annotations

import os
from pathlib import Path

__all__ = ["DEFAULT_TIMEOUT_S", "MAX_OUTPUT_BYTES", "MODEL_CONTRACT",
           "SECRET_HINTS", "command_error", "run_model",
           "scrubbed_environment"]

#: The call the contract makes, as documentation and as the string the
#: refusals quote. One place, so a message and the code cannot drift.
MODEL_CONTRACT = ("<command> --smiles <SMILES> --count <N> --seed <INT> "
                  "[--weights <PATH>], one SMILES per line on stdout, exit 0")

#: Substrings that mark an environment variable as carrying a credential.
#: Matched case-insensitively on the NAME: a model program has no business
#: with any of them, and a blocked variable is cheaper than a leaked one.
SECRET_HINTS = ("KEY", "TOKEN", "SECRET", "PASSWORD", "PASSWD", "CREDENTIAL",
                "COOKIE", "SESSION", "AUTH")

#: How long one call may take before it is refused by name.
DEFAULT_TIMEOUT_S = 120

#: How much a call may print before it is refused. A model that answers a
#: megabyte of SMILES to one parent is not answering the contract.
MAX_OUTPUT_BYTES = 1_000_000

#: How much of the program's standard error the refusal may quote. The
#: reason names the first line, so a few kilobytes is more than the message
#: can use -- and the stream itself goes to a temporary file rather than
#: into this process, so a program that prints a gigabyte of warnings costs
#: disk under the timeout instead of this run's memory.
MAX_STDERR_BYTES = 4096


def scrubbed_environment(env: dict | None = None) -> dict:
    """The environment a model program is given: no credentials in it.

    Everything else is passed through, because a model needs its PATH, its
    PYTHONPATH and its CUDA variables to run at all. What is removed is
    every variable whose NAME contains one of :data:``SECRET_HINTS``.
    """
    source = dict(os.environ if env is None else env)
    return {name: value for name, value in source.items()
            if not any(hint in name.upper() for hint in SECRET_HINTS)}


def command_error(command: str | None) -> str:
    """Why *command* cannot be run, or the empty string if it can.

    Checked before any build: a path that is not a file, or a file that is
    not executable, is a mistake in the space definition and must be
    answered by the definition, not by a traceback in round one.
    """
    if not command:
        return "no model command was given"
    path = Path(command)
    if not path.is_file():
        return f"the model command {command!r} is not a file"
    if not os.access(path, os.X_OK):
        return (f"the model command {command!r} is not executable; "
                f"chmod +x it or name the interpreter's wrapper")
    return ""


def run_model(command: str, smiles: str, *, count: int, seed: int,
              weights: str | None = None,
              timeout_s: int = DEFAULT_TIMEOUT_S,
              ) -> tuple[list[str], int, str]:
    """Run the model program once: its SMILES, what was dropped, a reason.

    Returns the contract-conforming lines, how many lines were dropped
    because they are not one SMILES, and an empty reason; on every failure
    -- a non-zero exit, a timeout, an over-long output, an empty output --
    no lines and a reason. The reason names the command and quotes the
    first line of its standard error, which is what a caller debugging
    their own wrapper needs.

    WHY A LINE WITH A SPACE IN IT IS DROPPED, measured 2026-12-26: a
    program that printed "I could not sample anything" put IODINE into the
    space, because SMILES allows a title after the molecule and RDKit read
    the first token as the molecule and the rest as its name. The contract
    says one SMILES per line, so a line that is not one token does not
    answer it -- dropping it here is the only place that can tell the
    difference between a molecule and a sentence that starts like one.

    The call is argv-only and the environment is scrubbed; see the module
    docstring for the whole of what is guarded.
    """
    import subprocess
    import tempfile
    import threading

    error = command_error(command)
    if error:
        return [], 0, error
    argv = [str(command), "--smiles", str(smiles), "--count", str(int(count)),
            "--seed", str(int(seed))]
    if weights:
        argv += ["--weights", str(weights)]
    # Read BOUNDED, do not measure afterwards: capture_output buffers
    # everything the program printed before any limit can be applied, so a
    # program that prints a gigabyte exhausts this process's memory and the
    # check below never runs (measured: 1 MB + 1 on standard error passed
    # the contract untouched). One read of MAX_OUTPUT_BYTES + 1 is enough
    # to know the program went over without holding what it printed, and
    # standard error goes to a temporary file, which cannot fill a pipe and
    # deadlock the read.
    killed: list[str] = []
    try:
        with tempfile.TemporaryFile() as errors:
            process = subprocess.Popen(
                argv, stdin=subprocess.DEVNULL, stdout=subprocess.PIPE,
                stderr=errors, env=scrubbed_environment(), shell=False)
            # The timeout is a watchdog, not an argument of the read: a
            # program that prints nothing and never exits would otherwise
            # block this read for ever.
            watchdog = threading.Timer(timeout_s, lambda: (
                killed.append("timeout"), process.kill()))
            watchdog.start()
            try:
                with process:
                    raw = process.stdout.read(MAX_OUTPUT_BYTES + 1)
                    over_limit = len(raw) > MAX_OUTPUT_BYTES
                    if over_limit:
                        # Nothing more is read and nothing more is waited
                        # for: the contract is already broken.
                        killed.append("over_limit")
                        process.kill()
            finally:
                watchdog.cancel()
            returncode = process.returncode
            errors.seek(0)
            stderr_head = errors.read(MAX_STDERR_BYTES).decode(
                "utf-8", "replace")
    except OSError as exc:
        return [], 0, (f"the model command {command!r} could not be run: "
                       f"{exc}")
    if "timeout" in killed:
        return [], 0, (f"the model command {command!r} did not finish "
                       f"within {timeout_s} s")
    if "over_limit" in killed:
        return [], 0, (f"the model command {command!r} printed more than "
                       f"{MAX_OUTPUT_BYTES} bytes; the contract is "
                       f"{MODEL_CONTRACT}")
    if returncode != 0:
        first = stderr_head.strip().splitlines()
        return [], 0, (f"the model command {command!r} exited "
                       f"{returncode}"
                       + (f": {first[0]}" if first else ""))
    out = raw.decode("utf-8", "replace")
    printed = [line.strip() for line in out.splitlines() if line.strip()]
    lines = [line for line in printed if not any(c.isspace() for c in line)]
    dropped = len(printed) - len(lines)
    if not printed:
        return [], 0, (f"the model command {command!r} printed nothing; the "
                       f"contract is {MODEL_CONTRACT}")
    if not lines:
        return [], dropped, (
            f"the model command {command!r} printed {dropped} line(s), none "
            f"of them one SMILES; the contract is {MODEL_CONTRACT}")
    return lines, dropped, ""
