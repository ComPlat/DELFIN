"""The archive staging line: which fallback runs, and on which path.

Two defects in one rendered line of the SLURM test job.

``&&`` and ``||`` have EQUAL precedence and bind left to right, so the
fallback written as ``cd R && A || cd R && B`` parses as
``(((cd R && A) || cd R) && B)``: B ran on every job, succeeding or not,
and its full ``git archive`` was unpacked over the selective one.  The
job then ran from a tree the selective pathspec was meant to avoid.

The security gate validated ``repo`` as written and resolved it AFTERWARDS.
A symlink with an innocent name pointing at a directory whose name carries
a newline and a command separator therefore passed the allow-list, and the
resolved value -- the one bash uses -- was never checked.  ``shlex.quote``
does not neutralise a newline, so the payload lands on its own line.

Both tests drive the RENDERED SCRIPT, not a helper: the shell text is what
runs, and only running it shows which branch executes.
"""

from __future__ import annotations

import os
import stat
import subprocess

import pytest

from delfin.agent.slurm_tests import build_job

#: The payload a resolves-after-validation escape leaves behind.  Written to
#: a relative file name so the marker lands in the test's cwd, never in a
#: shared directory.
MARKER = "staging_line_escaped"


def _stub_bin(tmp_path, log):
    """A PATH prefix whose ``git`` and ``tar`` record and succeed.

    ``git archive`` appends its argv to *log*; ``tar`` drains stdin so the
    pipeline completes.  Nothing here needs a real repository: the test asks
    WHICH command ran, not what it produced.
    """
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    git = bin_dir / "git"
    git.write_text(
        "#!/bin/sh\n"
        f'printf "%s\\n" "$*" >> {log}\n'
        "exit 0\n",
        encoding="utf-8",
    )
    tar = bin_dir / "tar"
    tar.write_text("#!/bin/sh\ncat > /dev/null\nexit 0\n", encoding="utf-8")
    for stub in (git, tar):
        stub.chmod(stub.stat().st_mode | stat.S_IXUSR)
    return bin_dir


def _staging_line(text: str) -> str:
    """The one line of the script that stages the repo.

    Matched on ``archive``, not on ``git archive``: the defect this file is
    about spans two spellings of the same command, and a matcher tied to one
    of them would skip the other silently.
    """
    for line in text.splitlines():
        if "archive" in line and not line.lstrip().startswith("#"):
            return line
    raise AssertionError("no git archive line in the rendered job")


def test_the_full_archive_runs_only_when_the_selective_one_fails(tmp_path):
    """First archive ok -> the second never runs.

    On the pre-fix line the second ``git archive`` (the full one, with no
    pathspec) ran even though the first succeeded: two entries in the log
    where one command was needed.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    log = tmp_path / "calls.log"
    bin_dir = _stub_bin(tmp_path, log)

    line = _staging_line(build_job(str(repo), "main", ["tests/x.py"], "cpu", 10))
    # The rendered line is exercised as rendered; only the repo path is
    # already the one under tmp_path and $LOCAL is given a real value.
    proc = subprocess.run(
        ["bash", "-c", "set -o pipefail\n" + line],
        cwd=str(tmp_path),
        env={**os.environ, "PATH": f"{bin_dir}:{os.environ['PATH']}",
             "LOCAL": str(tmp_path / "staged")},
        capture_output=True, text=True, timeout=60,
    )
    assert proc.returncode == 0, proc.stderr
    calls = [ln for ln in log.read_text(encoding="utf-8").splitlines() if ln]
    assert len(calls) == 1, (
        "the selective archive succeeded, so the full-archive fallback must "
        f"not run; it ran anyway: {calls}")


def test_the_fallback_still_runs_when_the_selective_one_fails(tmp_path):
    """The control: a failing first archive must still fall back.

    Without this, "only one call" above could be satisfied by never running
    the fallback at all.
    """
    repo = tmp_path / "repo"
    repo.mkdir()
    log = tmp_path / "calls.log"
    bin_dir = _stub_bin(tmp_path, log)
    # Fail only the invocation that carries a pathspec.
    git = bin_dir / "git"
    git.write_text(
        "#!/bin/sh\n"
        f'printf "%s\\n" "$*" >> {log}\n'
        'case "$*" in *pyproject.toml*) exit 1;; esac\n'
        "exit 0\n",
        encoding="utf-8",
    )

    line = _staging_line(build_job(str(repo), "main", ["tests/x.py"], "cpu", 10))
    proc = subprocess.run(
        ["bash", "-c", "set -o pipefail\n" + line],
        cwd=str(tmp_path),
        env={**os.environ, "PATH": f"{bin_dir}:{os.environ['PATH']}",
             "LOCAL": str(tmp_path / "staged")},
        capture_output=True, text=True, timeout=60,
    )
    assert proc.returncode == 0, proc.stderr
    calls = [ln for ln in log.read_text(encoding="utf-8").splitlines() if ln]
    assert len(calls) == 2, f"the fallback must run when the first fails: {calls}"
    assert "pyproject.toml" not in calls[-1], (
        "the last call must be the full archive, not the selective one")


def test_a_symlink_whose_target_is_hostile_is_refused(tmp_path):
    """Resolve first, then validate: the value bash uses is the one checked.

    The link name matches the allow-list; its target does not.  A payload in
    the target therefore reached the script on the pre-fix path.
    """
    hostile = tmp_path / ("evil\n" + MARKER + " #")
    hostile.mkdir()
    link = tmp_path / "looks_safe"
    link.symlink_to(hostile, target_is_directory=True)

    with pytest.raises(ValueError) as excinfo:
        build_job(str(link), "main", ["tests/x.py"], "cpu", 10)
    assert "repo" in str(excinfo.value)

    # And nothing that a resolving caller would have rendered leaked out:
    # the refusal happens before any text exists.
    assert not (tmp_path / MARKER).exists()


def test_a_plain_repo_directory_is_still_accepted(tmp_path):
    """The control: resolving must not refuse an ordinary absolute path."""
    repo = tmp_path / "repo"
    repo.mkdir()
    text = build_job(str(repo), "main", ["tests/x.py"], "cpu", 10)
    assert str(repo.resolve()) in text
    assert "git archive" in text
