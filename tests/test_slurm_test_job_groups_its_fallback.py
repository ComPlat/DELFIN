"""The rendered test job groups its two archives, and validates the
RESOLVED repo path.

Both defects were shell-level and both were invisible to an assertion on the
rendered text looking for a substring: the script looked like a script.

1. Precedence. ``cd R && A | tar || cd R && B | tar`` is two *sequences*
   joined by ``||``: ``((cd R && A) | tar) || ((cd R && B) | tar)``. The
   second sequence therefore runs whenever the first pipeline fails
   anywhere -- and "$ref has no such path" makes the narrow archive fail by
   design -- so the full archive overwrote what the narrow one had staged.
   With the group the second archive is the fallback of the first and of
   nothing else.

   Measured by running the rendered line under bash with ``git`` and
   ``tar`` replaced by probes that record their own invocation, so the
   test observes what the shell DOES, not what the line reads like.

2. Validation order. ``_SAFE_PATHLD`` allows ``[A-Za-z0-9._/+~-]`` and no
   whitespace. Resolving a path AFTER that check means the check saw the
   link's own name while the script received the target's: a symlink to a
   directory named ``evil<newline>touch PWNED #`` passes the allow-list
   under its clean link name and lands a second command on the script.
   Resolve first, validate the resolved value.

Input: the rendered job script (pure text), plus on-disk symlinks for the
second defect. Output: the shell's observed behaviour, and ``ValueError``
for the hostile link.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import textwrap

import pytest

from delfin.agent.slurm_tests import build_job

# The rendered script is bash, so measuring it needs bash. This is the
# repository's default CI shell (unlike pytest, which never needs bash --
# that executable is not assumed anywhere in its own test files, and a test
# that reaches for it proves nothing about this machine).
BASH = shutil.which("bash") or "/bin/bash"


def _archive_line(script: str) -> str:
    """The one rendered line that stages the tree.

    Matched on the command, not on the phrase ``git archive``: the comment
    above it says the same words, and a matcher that takes the comment
    measures the prose. The line is anchored with ``git -C <repo>`` (no
    ``cd`` into the repo, so no HOME path in the script).
    """
    for line in script.splitlines():
        if line.startswith("#"):
            continue
        if "git -C" in line and "archive --format=tar" in line:
            return line
    raise AssertionError("no archive line in the rendered script")


def _group_of(script: str) -> str:
    """The brace-group body, ready to run.

    ``git -C`` takes the repository as an argument, so nothing here changes
    directory into a repository that happens to exist on this host.
    """
    line = _archive_line(script)
    assert line.lstrip().startswith("{"), f"no brace group in {line!r}"
    assert line.rstrip().endswith("}"), f"brace group not closed: {line!r}"
    return line.strip()


def _run_probes(tmp_path, body: str) -> tuple[subprocess.CompletedProcess, str]:
    """Run ``body`` with ``git`` and ``tar`` replaced by recording probes.

    ``git archive --format=tar <ref> -- <pathspec>...``: the probe fails
    when a pathspec is present (that is what "this ref has no such path"
    looks like to the pipeline) and succeeds otherwise. A success writes
    one line to the trace through ``tar``. Both probes append to ``$TRACE``,
    so "which archive ran, how often" is read off the trace.
    """
    bin_dir = tmp_path / "bin"
    bin_dir.mkdir()
    git = bin_dir / "git"
    git.write_text(textwrap.dedent("""\
        #!/bin/bash
        case "$*" in *" -- "*) echo "git-fail $*" >> "$TRACE"; exit 128 ;; esac
        echo "git-ok $*" >> "$TRACE"
        echo "archive-body" | tar -x -C "$LOCAL"
        """))
    git.chmod(0o755)
    tar = bin_dir / "tar"
    tar.write_text(textwrap.dedent("""\
        #!/bin/bash
        echo "tar $*" >> "$TRACE"
        cat > /dev/null
        """))
    tar.chmod(0o755)
    trace = tmp_path / "trace.txt"
    trace.write_text("")
    local = tmp_path / "local"
    local.mkdir()
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join([str(bin_dir), env.get("PATH", "")])
    env["TRACE"] = str(trace)
    env["LOCAL"] = str(local)
    proc = subprocess.run([BASH, "-c", f"set -o pipefail; {body}"],
                          capture_output=True, text=True, env=env, timeout=60)
    return proc, trace.read_text()


def test_the_first_archive_staging_the_tree_skips_the_fallback(tmp_path):
    """The narrow archive succeeding means the full archive never runs.

    Red on the base: both sequences execute, so the trace holds a
    ``git-fail`` AND a ``git-ok``, and the staged tree is the full archive
    instead of the narrow one the first command produced.
    """
    script = build_job("delfin", "main", ["tests/x.py"], "cpu", 10)
    body = _group_of(script)
    # The narrow archive must succeed for this case, which the probe does
    # by dropping the pathspecs it is handed.
    body = body.replace(' -- "tests" "delfin" "pyproject.toml" "setup.py"', "")
    proc, trace = _run_probes(tmp_path, body)
    assert proc.returncode == 0, proc.stderr
    assert trace.count("git-ok") == 1, (
        f"expected the narrow archive to run exactly once, trace:\n{trace}")
    assert "git-fail" not in trace, (
        "the fallback archive ran although the first one succeeded:\n"
        f"{trace}")


def test_the_fallback_runs_when_the_first_archive_fails(tmp_path):
    """The control for the test above: the fallback still works.

    Without this, "the fallback never runs" would also pass a script that
    had lost its fallback entirely.
    """
    script = build_job("delfin", "main", ["tests/x.py"], "cpu", 10)
    proc, trace = _run_probes(tmp_path, _group_of(script))
    assert proc.returncode == 0, proc.stderr
    assert "git-fail" in trace, f"the narrow archive did not fail:\n{trace}"
    assert trace.count("git-ok") == 1, (
        f"the fallback ran zero or several times:\n{trace}")


def test_the_fallback_is_inside_the_group_not_beside_it():
    """The construction the shell-level tests depend on, named directly."""
    line = _archive_line(build_job("delfin", "main", ["tests/x.py"], "cpu", 10))
    assert line.lstrip().startswith("{"), f"no brace group: {line!r}"
    assert line.rstrip().endswith("}"), f"group not closed: {line!r}"
    # One brace group around BOTH archives, anchored with `git -C`: a bare
    # `A || B` (the sibling-sequence shape) or a `cd <repo> &&` into the
    # repo each fail this -- the first loses the group, the second puts a
    # HOME path into the script.
    assert len(re.findall(r"\bgit\s+-C\s+\S+\s+archive", line)) == 2, (
        f"expected exactly the two git -C archives of one group: {line!r}")
    assert "cd " not in line, (
        f"the archive line cd's into the repo -- a HOME path in the script: "
        f"{line!r}")


def test_a_symlink_to_a_hostile_directory_name_is_refused(tmp_path):
    """Resolve first, then allow-list: the resolved value is what ships.

    Red on the base: the render accepted the link's clean name and emitted
    the target's name, newline included, so the script carried a second
    command. It must raise instead.
    """
    hostile = tmp_path / "evil\ntouch PWNED #"
    hostile.mkdir()
    link = tmp_path / "repo"
    link.symlink_to(hostile, target_is_directory=True)

    with pytest.raises(ValueError) as excinfo:
        build_job(str(link), "main", ["tests/x.py"], "cpu", 10)
    assert "repo" in str(excinfo.value)
    assert "safe value" in str(excinfo.value), str(excinfo.value)


def test_a_clean_symlink_still_renders_its_resolved_target(tmp_path):
    """The control: resolving is not a refusal of symlinks as such."""
    real = tmp_path / "checkout"
    real.mkdir()
    link = tmp_path / "repo"
    link.symlink_to(real, target_is_directory=True)
    script = build_job(str(link), "main", ["tests/x.py"], "cpu", 10)
    assert str(real) in script
    assert str(link) not in script


def test_the_staged_tree_is_an_env_prefix_and_never_an_export():
    """``export PYTHONPATH`` lets the staged tree outlive the run.

    Red on the base, which exports it. The prefix form scopes it to the
    one command that needs it, and a bare ``export NAME=`` line is the
    shape a credential leak takes.
    """
    script = build_job("delfin", "main", ["tests/x.py"], "cpu", 10)
    assert not re.search(r"^\s*export\s+PYTHONPATH", script, re.MULTILINE), \
        "the script exports PYTHONPATH"
    assert 'PYTHONPATH="$LOCAL" "$STAGE_PYTHON" -m pytest' in script, (
        "the staged tree is not given to pytest as an env prefix")


def test_pytest_still_runs_from_the_staged_copy():
    """The control for the assertion above: the run is still staged."""
    script = build_job("delfin", "main", ["tests/x.py"], "cpu", 10)
    assert re.search(r'^cd "\$LOCAL"$', script, re.MULTILINE)
    assert "-m pytest" in script
    assert '> "$LOCAL/pytest.log"' in script
