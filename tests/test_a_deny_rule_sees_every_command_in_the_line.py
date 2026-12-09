"""A deny rule refuses the command wherever it stands in the line.

Three of the deny patterns -- the stash, shutdown/reboot, and reading the
desktop keyring -- are anchored on the start of a command so that a word
in a message is not refused: the start of the string, or one of
``; | & ` (``. A newline was not in that set, and neither were the
words a shell puts in front of a command (``then``, ``do``, ``{``,
``!``) or the wrappers that run the command after them (``env``,
``nohup``, ``time``). ``git --git-dir=X stash`` passed the option list.

Measured on main (6cd617cc7) through ``_run_permission_gate`` in
``bypassPermissions``: every command below ran unattended, the keyring
read among them. In the field, a swarm member (w174, 2026-12-05) ran

    set -o pipefail
    git stash -q --include-untracked -- delfin/agent/swarm/landcheck.py ...

and the push went through, while its ``git stash pop`` -- after a ``;`` --
was refused: 112 lines of its work went onto the stack every worktree
of the repository shares, and stayed there.

The deny tier is the one that holds in every mode, so it is asked about
each command in the line, from its first real word.
"""
from __future__ import annotations

import pytest

from delfin.agent.api_client import KitToolPermissions, _doc_executor


@pytest.fixture
def perms(tmp_path):
    ws = tmp_path / "ws"
    ws.mkdir()
    return KitToolPermissions(workspace=ws, mode="bypassPermissions",
                              confirm_callback=None)


def _gate(cmd: str, perms) -> str | None:
    return _doc_executor._run_permission_gate("bash", {"command": cmd}, perms)


@pytest.mark.parametrize("cmd", [
    # the field case: a command on the line after another
    "set -o pipefail\ngit stash -q --include-untracked -- delfin/agent/swarm/land.py",
    "echo start\ngit stash pop",
    "true\r\ngit stash pop",
    # the shell's own words in front of a command
    "if true; then git stash pop; fi",
    "for i in 1; do git stash pop; done",
    "{ git stash pop; }",
    "! git stash pop",
    # a shell reading its commands from a here-document or a string
    "bash <<'EOF'\necho a\ngit stash pop\nEOF",
    "sh -c \"echo\ngit stash pop\"",
    # wrappers that run the command after them
    "env git stash pop",
    "command git stash pop",
    "time git stash pop",
    "GIT_TRACE=0 git stash pop",
    # git's own options in front of the subcommand
    "git --git-dir=.git stash pop",
    "git --work-tree . stash push",
    # the other two anchored rules
    "echo hi\nshutdown now",
    "nohup reboot",
    "if x; then poweroff; fi",
    "echo\nsecret-tool lookup service x",
    "env secret-tool search service x",
    # second review of this change: spellings the first version left open
    "exec git stash pop",
    "exec reboot",
    "exec secret-tool lookup a b",
    "coproc git stash pop",
    "eval git stash pop",
    "case x in x) git stash pop;; esac",
    "f() { git stash pop; }; f",
    "function f { git stash pop; }; f",
    "timeout -s KILL 10 git stash pop",
    "env -u FOO git stash pop",
    "2>/dev/null git stash pop",
    "echo pop | xargs git stash",
    "cat <<EOF | bash\ngit stash pop\nEOF",
    "/bin/bash <<EOF\ngit stash pop\nEOF",
    "git \\\nstash pop",
    "/usr/bin/git stash pop",
    '"git" stash pop',
    "\\git stash pop",
    "systemctl reboot",
    "telinit 0",
    # second review: a comment's apostrophe hid the lines after it
    "# Save the work first, don't lose it\ngit stash push -m wip\ngit checkout main",
    "cd repo  # it's the main checkout\ngit stash pop",
    # a body line ending in a backslash does not swallow its terminator
    "git commit -F - <<'EOF'\nUse C:\\\nEOF\ngit stash pop",
    "&>/dev/null git stash pop",
    "case \"$x\" in \"a b\") git stash pop;; esac",
    "coproc NAME { git stash pop; }",
    "git -C \"my dir\" stash pop",
    "git -c \"user.name=A B\" stash pop",
    "find . -name x -exec sh -c 'git stash pop' \\;",
    "sh <<A\nsh <<B\nsh <<C\nsh <<D\nsh <<E\ngit stash pop\nE\nD\nC\nB\nA",
    "cat <<'A' > a.md; cat <<'B' | bash\nnotes\nA\ngit stash pop\nB",
    # a `<<` in quotes or arithmetic is not a here-document
    "echo \"x <<EOF\"\ngit stash pop",
    "x=$((1<<3))\ngit stash pop",
    "echo 'a<<b'\nreboot",
    # third check of this change: what the second round missed or lost
    "eval 'env git stash pop'",
    "eval \"cd x\ngit stash pop\"",
    "flock /tmp/l sh -c 'env git stash pop'",
    "chroot / sh -c 'env git stash pop'",
    "bash --norc -o pipefail -c 'env git stash pop'",
    "cat <<'EOF' | tee /dev/null | sh\nenv git stash pop\nEOF",
    "cat <<'EOF' |& sh\nenv git stash pop\nEOF",
    "{ cat <<'EOF'; } | sh\nenv git stash pop\nEOF",
    "ssh host bash <<EOF\ngit stash pop\nEOF",
    "git -C \"$HOME\"/repo stash pop",
    "git --git-dir \"$PWD\"/.git stash pop",
    "echo $((1<<3)) && env git stash pop",
    "echo $[1<<3]\nenv git stash pop",
    "(( y = 1<<3 ))\nenv git stash pop",
    "echo $(true)#; env git stash pop",
    "echo \\ #; env git stash pop",
    "echo `echo # x`; env git stash pop",
    "echo \"$(echo \"x # y\")\"; env git stash pop",
    "\"/opt/a(1)/reboot\"",
    "'/tmp/a&b/git' stash pop",
    "# don't forget\ncat <<'EOF' > x\nnotes\nEOF\ngit stash pop",
])
def test_the_command_is_refused_wherever_it_stands(perms, cmd):
    """Fails while a deny-listed command runs because of what stands in
    front of it."""
    verdict = _gate(cmd, perms)
    assert verdict and "deny-pattern" in verdict, f"{cmd!r} -> {verdict!r}"


@pytest.mark.parametrize("cmd", [
    "git stash list",
    "echo x\ngit stash list",
    "if true; then git stash show; fi",
    'git commit -m "drop the git stash usage"',
    "grep -rn 'git stash pop' delfin/",
    "echo 'then git stash pop' > notes.txt",
    "printf 'shutdown\\n'",
    # a here-document is data unless a shell reads it
    "git commit -F - <<'EOF'\nKeep the stash out\n\nshutdown no longer matches\nEOF",
    "cat > notes.md <<'EOF'\ngit stash pop\nEOF",
    "for f in a b; do\n  echo $f\ndone",
    "if [ -f x ]; then\n  git status\nfi",
    # a here-document's body is data even when its quotes are uneven
    "git commit -m \"$(cat <<'EOF'\nThe 3\" figure\nsecret-tool lookup is refused\nEOF\n)\"",
    "gh pr create --title t --body \"$(cat <<'EOF'\nA 12\" panel\ngit stash pop was refused\nEOF\n)\"",
    "cat > notes.md <<'EOF'\nRun bash -c \"git stash pop\" only by hand\nEOF",
    "cat > notes.md <<'EOF'\nUse eval \"reboot\" never\nEOF",
    "x=1\nhalt=0\necho $halt",
    # second review: a quoted mention of `sh -c` is an argument, not a command
    "grep -rn \"eval 'reboot'\" .",
    "rg -n \"sh -c 'reboot'\" delfin/",
    "grep -rn \"bash -c 'git stash pop'\" tests/",
    "echo \"use bash -c 'reboot' carefully\" >> notes.txt",
    "gh pr comment 1 --body \"Refused: bash -c 'git stash pop'\"",
    # a shell named elsewhere on the line does not read the body
    "cat > scripts/sh <<'EOF'\ngit stash pop\nEOF",
    "# it's data\ncat > notes.md <<'EOF'\nreboot the box after\nEOF",
    "git commit -m \"$(echo \"$(cat <<'EOF'\nreboot later\nEOF\n)\")\"",
    "echo ${#arr[@]}; git commit -F - <<'EOF'\nreboot the box\nEOF",
    "cat <<'A' <<'B'\nreboot\nA\ngit stash pop\nB",
    "sh -c 'grep -rn \"git stash pop\" .'",
    "bash -c 'echo reboot later'",
    "docker ps",
    "ifconfig -a",
])
def test_reading_the_stack_and_naming_the_words_still_run(perms, cmd):
    """The anchor exists so that a message or a search for the words is
    not refused; peeling the head of each command must not undo that."""
    verdict = _gate(cmd, perms)
    assert not (verdict and "deny-pattern" in verdict), f"{cmd!r} -> {verdict!r}"


def test_a_script_file_is_read_the_same_way(tmp_path):
    """The payload check reads a script's text through the same matcher:
    a stash on the script's second line was invisible to it."""
    perms = KitToolPermissions(workspace=tmp_path, mode="bypassPermissions",
                               confirm_callback=None)
    assert perms.matches_bash_deny("#!/bin/sh\ngit stash pop\n")
    assert perms.matches_bash_deny("#!/bin/sh\nset -e\nsecret-tool lookup a b\n")


@pytest.mark.parametrize("name, source", [
    ("pool.py", 'class Pool:\n    def close(self):\n        """Shutdown the pool gracefully."""\n'),
    ("srv.py", "running = True\nshutdown = True\n"),
    ("tst.py", 'CASES = [\n    "git --git-dir=.git stash pop",\n]\n'),
])
def test_a_python_script_is_not_read_as_shell(perms, name, source):
    """The payload check reads the scripts a command runs. Cut at its line
    starts, Python read as commands: a docstring opening with "Shutdown"
    refused ``python3 pool.py`` (second review of this change)."""
    (perms.workspace / name).write_text(source, encoding="utf-8")
    verdict = _gate(f"python3 {name}", perms)
    assert not (verdict and "deny-pattern" in verdict), verdict


def test_a_comment_in_a_script_hides_nothing(perms):
    (perms.workspace / "a.sh").write_text(
        "#!/bin/sh\n# don't run this twice\nset -e\ngit stash pop\n", encoding="utf-8")
    verdict = _gate("sh a.sh", perms)
    assert verdict and "deny-pattern" in verdict, verdict


def test_a_shell_script_is_read_line_by_line(perms):
    (perms.workspace / "go.sh").write_text("#!/bin/sh\nset -e\ngit stash pop\n",
                                           encoding="utf-8")
    verdict = _gate("sh go.sh", perms)
    assert verdict and "deny-pattern" in verdict, verdict


#: Each shape as a function of its REPETITION COUNT, so the two scales
#: compared below are the same pattern of characters -- not a string and its
#: first half. A prefix of `cat <<a;...<<a;\nx\na\n` is not a smaller copy of
#: it: the terminators it keeps close a body that the full line leaves open,
#: so a prefix measures a DIFFERENT shape and can be cheaper than its parent
#: (measured: 0.007 s for the half, 0.29 s for the whole). Only a shape's own
#: count may vary between the two measurements.
_BOUNDED_TIME_SHAPES = (
    ("git options", lambda n: "git " + "--a " * n + "x"),
    ("git -C", lambda n: "git " + "-C " * n + "x"),
    ("git -c", lambda n: "git " + "-c x " * n + "y"),
    ("xargs", lambda n: "xargs " + "-n1 " * n + "x"),
    ("env -u", lambda n: "env " + "-u " * n + "x"),
    ("separators", lambda n: ";/" * n + "x"),
    ("braces", lambda n: "{ " * n + "x"),
    ("nohup gap", lambda n: "nohup" + " " * n + "x"),
    ("heredoc chain", lambda n: "cat " + "<<a;" * n + "\nx\na\n"),
    ("bare heredocs", lambda n: "<<a " * n),
)


@pytest.mark.parametrize("label, make", _BOUNDED_TIME_SHAPES,
                         ids=[s[0] for s in _BOUNDED_TIME_SHAPES])
def test_the_rule_answers_in_bounded_time(perms, label, make):
    """A CONTROL, green on main as well: the git-option group it measures
    was repaired before this change; what changed here is the instrument
    (a growth ratio instead of a flaky wall-clock bound).

    The widened git-option group first read ``--a`` two ways and took
    seconds per added token; one such line hung the gate.

    A wall-clock bound of ``1.0 s`` used to stand here, and it flaked in CI
    at ``1.8 s`` on a line that costs a millisecond -- the bound was
    measuring the runner, not the pattern. This is a STEP measure instead:
    the same shape at twice the repetition count is timed on the same
    machine, and what is asserted is how the cost GREW. Linear cost follows
    the length (twice in, twice out); a pattern that backtracks on the
    line's length grows far faster, and it does so on a busy host exactly as
    on an idle one, because both measurements carry the load.

    ``tests/_deny_cost.py`` holds the measure, its fault and its constants,
    one place for every test that asks this question.
    """
    import _deny_cost as C
    small, large = make(2000), make(4000)
    try:
        ratio, t_small, t_large = C.growth_ratio(
            perms.matches_bash_deny, "echo\n" + small, "echo\n" + large)
    except C.PatternHangs as exc:
        pytest.fail(f"{label}: {exc}")
    assert ratio < C.LINEAR_RATIO_MAX, (
        f"{label}: cost grew x{ratio:.1f} when the line doubled "
        f"({t_small:.6f}s -> {t_large:.6f}s)")


def test_the_bounded_time_measure_convicts_a_quadratic_pattern():
    """A CONTROL, green on main as well, by construction: the same measure,
    on a pattern that really does backtrack.

    Without this, those cases would pass just as well if the measure
    returned zero for everything. ``C.CATASTROPHIC_REFERENCE`` is the
    fetch-and-run pattern as it shipped, and the measure has to convict it.
    The sizes are chosen so both runs finish: it doubles in cost with every
    added token, so six more tokens is a factor of 64 -- eight times the
    bound, and inside the fault.
    """
    import _deny_cost as C
    make = lambda n: "curl u " + "|a " * n + "sh"
    ratio, t_small, t_large = C.growth_ratio(
        C.CATASTROPHIC_REFERENCE.search, make(16), make(22))
    assert ratio >= C.LINEAR_RATIO_MAX, (
        f"the measure did not convict a known backtracking pattern: "
        f"n=16 {t_small:.6f}s -> n=22 {t_large:.6f}s (x{ratio:.1f})")
