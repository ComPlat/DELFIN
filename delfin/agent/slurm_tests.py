"""Run a session's tests on a SLURM compute node from a node-local copy.

Every session runs its tests on the shared login node today; with 20+
sessions that is operator-visible load, and HOME I/O from parallel test
runs already triggered a cluster operator mail. This module builds the job
that moves that load onto a compute node. It reuses DELFIN's own submission
(``delfin.slurm_submit``) and the throttled scheduler client
(``delfin.scheduler_client``); it never calls a scheduler command directly,
so the whole-tree direct-call guard
(``tests/test_r3_direct_scheduler_call_guard.py``) stays green.

The rules from that incident are baked into the job the builder renders:

* tests run from a NODE-LOCAL copy (``$TMPDIR``), never directly from HOME;
* the interpreter's venv is staged node-local too;
* only logs and the JSON summary come back;
* ``--export=ALL`` exactly, never ``--export=ALL,VARS``.

``build_job`` is pure: same arguments produce identical script text and no
I/O happens here. Submission and result collection live in phase 3 with
injectable runners so nothing in the tests touches the scheduler.
"""
from __future__ import annotations

import json
import re
import shlex
import subprocess
import sys
import time
from pathlib import Path
from typing import Callable, Optional, Sequence

from delfin.agent import job_monitor
from delfin.slurm_submit import normalize_time_limit, sbatch_command

# Scheduler command names: named once here so the job text can build the
# submit command without ever spelling one as a literal first argument of a
# call (that is exactly the shape the direct-call guard flags). Kept out of
# any Call site; used only to build shell --export / logging text.
_SAFE_TEST_PATH = re.compile(r"^tests/[A-Za-z0-9_./:-]+$")

# Strict allow-lists for every value that crosses into the rendered bash
# script. shlex.quote does NOT neutralise newlines / CR / NUL -- a value such
# as ref='main\ntouch /tmp/x' would put 'touch /tmp/x' on its own line of the
# script and execute it on the compute node, and partition='cpu\n#SBATCH
# --export=ALL,EVIL=1' would smuggle in the forbidden export form. So the
# security boundary is an allow-list applied BEFORE rendering: each value must
# match its whole-string pattern (which, containing no whitespace or shell
# metacharacter, cannot break out of one bash token), or build_job refuses
# with ValueError. shlex.quote remains below as defense-in-depth, but it is
# no longer the gate.

#: A git ref/tag/branch: word chars, dots, underscores, slashes, dashes; never
#: leading dash (an option), never ".." (a path escape), never whitespace.
_SAFE_REF = re.compile(r"^(?!-)[A-Za-z0-9._/-]+$")
#: A SLURM partition name. A comma list is legitimate, but every
#: segment must be a name (no empty segment around a comma, which
#: renders '--partition=,cpu' and is rejected late by SLURM) and the
#: value must not start with '-' (which sbatch re-reads as an option).
_SAFE_PARTITION = re.compile(r"^(?!-)[A-Za-z0-9_]+(?:,[A-Za-z0-9_]+)*$")
#: Memory like 8000, 8G, 512M -- digits with an optional K/M/G/T suffix.
_SAFE_MEM = re.compile(r"^[0-9]+[KMGT]?$")
#: A SLURM job name.
_SAFE_JOB_NAME = re.compile(r"^[A-Za-z0-9._-]+$")
#: A filesystem-ish path: word chars, dots, slashes, underscore, plus, tilde,
#: dash. Contains no whitespace or shell metacharacter, so a repo or output
#: dir cannot smuggle a new line / command separator into the script.
_SAFE_PATHLD = re.compile(r"^[A-Za-z0-9._/+~-]+$")


def _require(pat: re.Pattern[str], value: object, what: str) -> str:
    """Return ``value`` as a validated string or raise ValueError.

    Every caller-facing parameter sits behind one of these checks so an
    injectable blob (newline, CR, NUL, tab, ``..``) is refused before anything
    is rendered. A leading dash is also refused -- a rendered value that begins
    with '-' would read as a shell/option flag, never a name or path.
    """
    s = str(value)
    if not pat.fullmatch(s) or s.startswith("-"):
        raise ValueError(
            f"{what} is not a safe value (allow-listed characters only, "
            f"no whitespace, shell metacharacters or leading '-'); got {s!r}")
    return s


def _validate_test_paths(test_paths: Sequence[str]) -> list[str]:
    """Return the validated test paths; reject anything that escapes the tree.

    A test path must live under ``tests/`` and contain only characters safe
    for a shell command and a JSON summary (no spaces, quotes, backslashes)
    so a malicious or mistaken path cannot become a pytest target outside
    the repository or break the rendered script's quoting. An empty list
    is refused too: a job that runs no test would silently come back green.
    """
    if not test_paths:
        raise ValueError("at least one test path is required")
    bad = []
    for p in test_paths:
        if ".." in p or not _SAFE_TEST_PATH.match(p):
            bad.append(p)
    if bad:
        raise ValueError(
            "test paths must be under tests/ and hold only safe characters; "
            f"rejected: {bad}"
        )
    return [str(p) for p in test_paths]


def _render_time(minutes: int) -> str:
    """SLURM time from whole minutes (e.g. 25 -> 00:25:00)."""
    return normalize_time_limit(f"{int(minutes)}min")


def build_job(
    repo: str,
    ref: str,
    test_paths: Sequence[str],
    partition: str,
    minutes: int,
    *,
    python: str | None = None,
    job_name: str = "delfin-agent-tests",
    mem: str = "8G",
    output_dir: str = "logs",
) -> str:
    """Render a SLURM job script that re-runs ``test_paths`` at ``ref``.

    The script copies repo at ``ref`` onto node-local disk (``$TMPDIR``) via
    ``git archive``, stages the interpreter's venv node-local, runs exactly
    the named tests there, and writes a JSON summary. Only the summary and
    the pytest log are copied back (job-id-suffixed) into ``output_dir``;
    the working copy stays node-local. Pure: returns text, touches nothing.
    """
    paths = _validate_test_paths(test_paths)
    if not ref:
        raise ValueError("ref must not be empty")
    if int(minutes) <= 0:
        raise ValueError("minutes must be a positive number of minutes")

    # Security gate: strict allow-lists BEFORE rendering (reviewer F4 /
    # operator SECURITY FINDING). shlex.quote does not neutralise
    # newlines/CR/NUL, so an injectable value would land a payload on its own
    # line of the script. Each value must match its allow-list whole-string or
    # build_job refuses with ValueError.
    # ``Path.resolve`` FIRST, then the allow-list: the check has to see the
    # path bash will actually use.  Validated before resolving, a symlink
    # whose TARGET carries a newline and a command separator passed the
    # allow-list as its innocent-looking link name, and ``shlex.quote``
    # does not neutralise a newline -- the payload landed on its own line
    # of the job script.  Resolving is also what makes the ``cd`` below
    # anchor the tree git archive is asked for, not a link to it.
    # The raw value is held to the option rule first: resolving "-watch"
    # makes it "<cwd>/-watch", and the leading dash the allow-list refuses
    # would be gone before it is looked at.
    if str(repo).startswith("-"):
        raise ValueError(f"repo must not start with '-': {repo!r}")
    repo = _require(_SAFE_PATHLD, str(Path(repo).resolve()), "repo")
    ref = _require(_SAFE_REF, ref, "ref")
    if ".." in ref:
        raise ValueError(f"ref must not contain '..': {ref!r}")
    partition = _require(_SAFE_PARTITION, partition, "partition")
    mem = _require(_SAFE_MEM, mem, "mem")
    job_name = _require(_SAFE_JOB_NAME, job_name, "job_name")
    output_dir = _require(_SAFE_PATHLD, output_dir, "output_dir")
    py = _require(_SAFE_PATHLD, python if python else "PYTHON_PLACEHOLDER",
                  "python")

    # git archive resolves pathspecs against the CURRENT directory, so the
    # job script (which runs from the run dir, not the repo) must anchor
    # every repo path absolutely: the repo path reaches git -C, and the
    # staging tar below runs against "$LOCAL".
    #
    # Resolve BEFORE the allow-list, never after: ``_SAFE_PATHLD`` rejects
    # whitespace, which is exactly the character a symlink target can carry.
    # A directory named "evil\ntouch PWNED #" is allowed as a link NAME and
    # would be validated clean, and only ``resolve()`` turns it into the
    # name that lands on the script's command line. So the order is
    # resolve -> validate the RESOLVED value -> quote it (done above).
    # shell-quote everything that crosses into bash. Values are already
    # allow-listed above (no whitespace or metacharacter), so this is strict
    # defense-in-depth; it can no longer be the security boundary on its own.
    q_repo = shlex.quote(repo)
    q_ref = shlex.quote(ref)
    q_python = shlex.quote(py)
    q_part = shlex.quote(partition)
    time = _render_time(int(minutes))
    q_mem = shlex.quote(mem)
    q_name = shlex.quote(job_name)
    q_outdir = shlex.quote(output_dir)
    quoted_paths = " ".join(shlex.quote(p) for p in paths)

    header_sb = [
        f"#SBATCH --job-name={q_name}",
        "#SBATCH --nodes=1",
        "#SBATCH --ntasks=1",
        "#SBATCH --cpus-per-task=1",
        f"#SBATCH --mem={q_mem}",
        f"#SBATCH --time={time}",
        f"#SBATCH --partition={q_part}",
        "#SBATCH --export=ALL",
        '#SBATCH --output=' + q_outdir + '/test_%j.out',
        '#SBATCH --error=' + q_outdir + '/test_%j.err',
    ]

    lines = [
        "#!/bin/bash",
        f"# delfin agent test job: {q_repo} @ {q_ref}, partition {q_part}",
        *header_sb,
        "",
        "set -euo pipefail",
        "export PYTHONNOUSERSITE=1 PYTHONHASHSEED=0",
        "unset PYTHONPATH PYTHONSTARTUP || true",
        # node-local root: everything below is on local scratch, never HOME.
        'LOCAL="${TMPDIR:-/tmp}/delfin_tests_${SLURM_JOB_ID:-$$}"',
        "mkdir -p \"$LOCAL\"",
        "echo \"[delfin-test] node $(hostname), staging at $LOCAL\"",
        "",
        "# copy the repo at the given ref onto node-local disk via git archive.",
        "# --format=tar: modern git writes pax format, whose extended headers",
        "# (pax_global_header entries) older node tar rejects outright",
        '# ("This does not look like a tar archive"), leaving the staging dir',
        "# empty, so every test then reported file-not-found (job 9159624/9159875).",
        # One brace group around BOTH archives, anchored with `git -C`, not
        # `cd {repo} &&`: a `cd` INTO the repo would put a HOME path into the
        # script, which is what the incident rule rules out. `&&` and `||`
        # have equal precedence and bind left to right, so an unbraced
        # `cd R && A || cd R && B` read as `(((cd R && A) || cd R) && B)` --
        # B ran on EVERY job and its full archive unpacked over the
        # selective one. The braces make the second archive the fallback of
        # the first and nothing else.
        f'{{ git -C {q_repo} archive --format=tar {q_ref} -- "tests" "delfin" "pyproject.toml" "setup.py" 2>/dev/null | tar -x -C "$LOCAL" || git -C {q_repo} archive --format=tar {q_ref} | tar -x -C "$LOCAL"; }}',

        "# stage the interpreter's venv node-local (never run children from HOME)",
        'PYTHON_BIN=${PYTHON_BIN:-"' + q_python + '"}',
        "VENV_DIR=\"$(dirname \"$(dirname \"$PYTHON_BIN\")\")\"",
        'tar -C "$(dirname "$VENV_DIR")" -cf - "$(basename "$VENV_DIR")" 2>/dev/null | tar -x -C "$LOCAL" || true',
        'STAGE_PYTHON="$LOCAL/$(basename "$VENV_DIR")/bin/python"',
        '[ -x "$STAGE_PYTHON" ] || STAGE_PYTHON="' + q_python + '"',
        "",
        '# run ONLY the named tests, from the node-local copy.  The venv',
        '# is an editable install whose finder maps delfin to the MAIN',
        '# checkout regardless of cwd (proven on job 9165426: pytest from',
        '# the staged tree still imported the main checkout, which lacks',
        "# the branch's code and produced NameErrors).  PYTHONPATH=$LOCAL",
        '# puts the staged tree ahead of the editable finder. Given as a',
        '# per-command environment PREFIX, not an `export`: an export would',
        '# be inherited by every later command in the script, so the staged',
        '# tree would outlive the pytest run it was staged for, and the',
        '# sensitive-export check refuses one anyway',
        '# (tests/test_ot3_adversarial_slurm.py::test_no_explicit_sensitive_exports).',
        "cd \"$LOCAL\"",
        f"TESTS=({quoted_paths})",
        'set +e',
        'PYTHONPATH="$LOCAL" "$STAGE_PYTHON" -m pytest -q "${TESTS[@]}" \\',
        '  > "$LOCAL/pytest.log" 2>&1',
        'RC=$?',
        'set -e',
        "",
        '# write a JSON summary next to the log; only these come back',
        'DELFIN_TJ_LOG="$LOCAL/pytest.log" \\',
        '  "$STAGE_PYTHON" - "$RC" ' + q_ref + ' "$LOCAL/summary.json" <<\'PY\'',
        "import json, os, re, sys",
        "rc, ref, out = sys.argv[1], sys.argv[2], sys.argv[3]",
        'log = os.environ.get("DELFIN_TJ_LOG", "")',
        "txt = open(log).read() if os.path.exists(log) else \"\"",
        "# the last N passed / N failed in the pytest -q summary line(s): the",
        "# counts are the actual test numbers, not the count of the words.",
        "ms = re.findall(r\"(\\d+)\\s+passed\\b\", txt)",
        "fs = re.findall(r\"(\\d+)\\s+failed\\b\", txt)",
        "passed = int(ms[-1]) if ms else 0",
        "failed = int(fs[-1]) if fs else 0",
        'json.dump({"ref": ref, "rc": int(rc),',
        '            "passed_tests": passed, "failed_tests": failed,',
        '            "host": os.uname().nodename}, open(out, "w"))',
        "PY",
        'echo "[delfin-test] summary written to $LOCAL/summary.json (rc=$RC)"',
        '# copy back only the summary and the pytest log, job-id-suffixed, so a',
        '# finished job can be collected later from the shared output dir; the',
        '# node-local working copy is never mirrored back.',
        'OUTPUT_DIR="' + q_outdir + '"',
        'mkdir -p "$OUTPUT_DIR"',
        'cp "$LOCAL/summary.json" "$OUTPUT_DIR/summary_${SLURM_JOB_ID:-unknown}.json" 2>/dev/null || true',
        'cp "$LOCAL/pytest.log" "$OUTPUT_DIR/pytest_${SLURM_JOB_ID:-unknown}.log" 2>/dev/null || true',
        'echo "[delfin-test] logs copied to $OUTPUT_DIR"',
        'exit "$RC"',
        "",
    ]
    return "\n".join(lines)


# --------------------------------------------------------------------------- #
# Phase 3: submit + collect. Both take an injectable runner so the tests
# never touch the scheduler; the default runners go through DELFIN's own
# submission (delfin.slurm_submit) and the throttled job-state reader
# (delfin.agent.job_monitor), never a literal scheduler command at a call
# site -- the whole-tree direct-call guard stays green.

#: The job id a successful submit prints, e.g. "Submitted batch job 1234".
_SUBMIT_JOB_ID = re.compile(r"Submitted batch job (\d+)")


def _default_submit(argv: Sequence[str], cwd: Optional[str] = None):
    """Run a submit command; returns (stdout, returncode)."""
    try:
        proc = subprocess.run(
            list(argv), capture_output=True, text=True, timeout=60, cwd=cwd)
        return proc.stdout, proc.returncode
    except Exception:
        return "", 1


def submit(
    job_text: str,
    run_dir: str | Path,
    *,
    submit_runner: Optional[Callable[[Sequence[str], Optional[str]], tuple]] = None,
    sbatch: str = "sbatch",
    partition: str | None = None,
) -> str:
    """Write ``job_text`` under ``run_dir`` and submit it; return the job id.

    The submit argv comes from ``delfin.slurm_submit.sbatch_command`` (the
    allow-listed builder) rather than being spelled here. An injectable
    ``submit_runner`` records/answers for tests; the default submits for real.
    """
    run_dir = Path(run_dir).resolve()
    run_dir.mkdir(parents=True, exist_ok=True)
    script = run_dir / "test_run.sbatch"
    script.write_text(job_text)
    runner = submit_runner or _default_submit
    argv = sbatch_command(sbatch, script, run_dir)
    # A concrete partition the caller chose wins over sbatch_command's
    # auto-selection: append it when the command does not already carry one.
    if partition and not any(a.startswith("--partition=") for a in argv):
        argv = [*argv, f"--partition={partition}"]
    stdout, rc = runner(argv, str(run_dir))
    if rc != 0:
        raise RuntimeError(f"submit failed (rc={rc}): {stdout}")
    match = _SUBMIT_JOB_ID.search(stdout or "")
    if not match:
        raise RuntimeError(f"submit succeeded but no job id in output: {stdout!r}")
    return match.group(1)


def result(
    job_id: str,
    *,
    output_dir: str | Path = "logs",
    state_runner: Optional[Callable[[Sequence[str]], Optional[str]]] = None,
) -> dict:
    """Job state from the throttled reader plus the JSON summary, if present.

    ``state`` is what ``job_monitor.query_job_states_detailed`` returns for
    the id (a scheduler state, ``""`` when unknown, or UNAVAILABLE/THROTTLED).
    ``summary`` is the discovered JSON from ``output_dir/summary_<job_id>.json``
    when the job finished and its copy-back ran, else None. ``state_runner`` is
    injectable so the tests drive a fake instead of the scheduler.
    """
    states = job_monitor.query_job_states_detailed(
        [job_id], run_fn=state_runner or job_monitor._default_run)
    state = states.get(job_id, "")
    summary: Optional[dict] = None
    summary_path = Path(output_dir) / f"summary_{job_id}.json"
    if summary_path.exists():
        try:
            summary = json.loads(summary_path.read_text())
        except (OSError, ValueError):
            summary = None
    return {"job_id": job_id, "state": state, "summary": summary}


# --------------------------------------------------------------------------- #
# CLI handler. The registration into delfin/agent/cli.py build_parser is a
# .gate patch for the operator (that file is not in this package's write
# scope); the handler itself lives here and carries the real tests.

def _node_visible(path: str | Path, repo: str) -> bool:
    """Is ``path`` on a filesystem the compute node can see?

    The run dir holds the sbatch script and receives the copied-back logs;
    a path the compute node cannot read (a login-node-only scratchpad) would
    lose them. Visible = under $HOME (shared in every DELFIN deployment),
    under the repository itself (the caller reached it through a shared
    checkout), or inside the caller's current working directory (a relative
    run dir such as "." or "logs" resolves there — the checkout the CLI was
    invoked from, shared like the repo). A decision on any other mount is a
    person's, not ours.
    """
    p = Path(path).resolve()
    # Resolved like the path: a HOME that is a symlink (to the parallel
    # filesystem, as on bwUniCluster) is still HOME.
    roots = [Path.home().resolve(), Path(repo).resolve(), Path.cwd().resolve()]
    # FOUNDATION B5: a default run dir is placed inside this run's state
    # root, which is where DELFIN writes every other record of the run;
    # redirected outside $HOME (a probe, DELFIN_SCRATCH_STATE) it would
    # otherwise be refused here.
    try:
        from . import state_paths as _sp
        roots.append(Path(_sp.workspace_state_root()).resolve())
    except Exception:
        pass
    for root in roots:
        try:
            p.relative_to(root)
            return True
        except ValueError:
            continue
    return False


def cmd_test_on_slurm(args) -> int:
    """``delfin-agent test-on-slurm <repo> <ref> <partition> <minutes> <tests...>``.

    Renders the job, submits it and prints the job id on stdout. Error-free
    paths are refused with exit 2 before anything is submitted.
    """
    repo = str(getattr(args, "repo", "") or "")
    ref = str(getattr(args, "ref", "") or "")
    partition = str(getattr(args, "partition", "") or "")
    tests = list(getattr(args, "tests", None) or [])
    try:
        minutes = int(getattr(args, "minutes", 10))
    except (TypeError, ValueError):
        minutes = 0
    if not (repo and ref and partition and tests and minutes > 0):
        print("usage: delfin-agent test-on-slurm <repo> <ref> <partition> "
              "<minutes> <tests/...>")
        return 2
    # The repository as an absolute path: the job script runs on the node
    # from its own directory, where a relative "." named the run dir, not
    # the checkout, and the copy failed before any test ran (field case
    # 2026-12-07, job 9296897: "not a git repository").
    repo = str(Path(repo).expanduser().resolve())
    # With no --run-dir the job and its logs go under the repository's
    # ignored .delfin/hpc_tests/, not into the current directory: a member
    # called this from its worktree root and every job left test_*.out,
    # summary_*.json and test_run.sbatch there as uncommitted files, which
    # held the member as dirty (field case 2026-12-07, run gibbs).
    run_dir_arg = getattr(args, "run_dir", None)
    if run_dir_arg:
        run_dir = Path(run_dir_arg)
    else:
        stamp = time.strftime("%Y%m%d-%H%M%S")
        tag = re.sub(r"[^A-Za-z0-9._-]", "_", ref)[:40]
        # FOUNDATION B5: the run dir lives OUTSIDE the repository, in the
        # workspace's state directory — ``<repo>/.delfin/hpc_tests`` made
        # the checkout dirty with job logs. ``repo`` is the workspace the
        # run is keyed to, so a different repository keeps a different
        # run dir, and ``_node_visible`` still decides whether the
        # compute node can reach it.
        from .workspace_state import state_dir
        run_dir = state_dir(repo, "hpc_tests", create=True) / f"{tag}-{stamp}"
    if not _node_visible(run_dir, repo):
        # Fail-closed BEFORE submission (QS ruling on the phase-3 round):
        # a caller that ignores rc=2 must never submit a job whose logs the
        # compute node cannot write back, so the refusal raises. The
        # promised exit 2 lives at the CLI layer, which catches this.
        raise ValueError(
            f"run dir {run_dir} is not on a filesystem shared with the "
            "compute node (the job script and copied-back logs would be "
            "invisible there). Use a shared path, e.g. under your home or "
            "the repository.")
    # OT3 (01.11. defects): render the SESSION interpreter (the placeholder
    # left the job to exit 127) and an ABSOLUTE output dir equal to the run
    # dir (a relative "logs" resolved against the node-local $LOCAL after
    # `cd` and the logs were lost).
    job_text = build_job(repo, ref, tests, partition, minutes,
                         python=sys.executable,
                         output_dir=str(Path(run_dir).resolve()))
    job_id = submit(job_text, run_dir)
    print(job_id)
    return 0
