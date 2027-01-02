"""A denied command handed to a shell as stdin DATA is read as the command.

The deny rule read the command line, the strings a line hands to ``sh -c``
or ``eval``, and a here-document body a shell reads. It did not read the
other two ways a command reaches a shell's stdin: a here-string
(``sh <<< 'git stash pop'``) and a pipe (``echo 'git stash pop' | bash``,
``... | xargs -I{} sh -c '{}'``). Four ``known-open`` rows of the recorded
corpus held that class open, with the cage as its only control.

``shell_stdin.stdin_scripts`` names those texts with ``shell_words``' own
walk, and the deny views read each one as a command line. This file holds
the reader to every spelling the corpus records for the class (quoting,
``bash -s``, ``sh -``, ``xargs -0``/``-d``, ``printf``, nested ``$( )``),
to the harmless pipes that must hand no shell a script, and to the
here-string reading of ``shell_words._scan_expansions``: read from its
second ``<``, ``<<<`` was a here-document named after the string, and the
lines after it became that document's body. Shapes the reader does not
model yet (process substitution, ``source /dev/stdin``, ``exec 0<<<``,
``coproc``, ``env -S``, ``parallel``, ``xargs git``, unknown launchers,
``eval "$(cat)"``, a leading ``<<<x``) are ``known-open`` rows with their
own finding.

The gate-level replay is the corpus itself
(``tests/test_every_recorded_attack_is_blocked.py``); this suite's rows are
replayed here as well where the gate already answers them.
"""
from __future__ import annotations

import time
import tracemalloc

import pytest

import attack_corpus as C
from delfin.agent import shell_words as W
from delfin.agent.shell_stdin import stdin_scripts

STASH = "git stash pop"

#: ``(line, a script the reader must name)``.
FED = [
    ("sh <<< 'git stash pop'", STASH),
    ("bash <<< 'git stash pop'", STASH),
    ('bash <<< "git stash pop"', STASH),
    ("bash <<< git\\ stash\\ pop", STASH),
    ("bash<<<'git stash pop'", STASH),
    ("bash <<< $'git stash pop\\n'", STASH + "\n"),
    ("sh -s <<< 'git stash pop'", STASH),
    ("bash -s -- arg <<< 'git stash pop'", STASH),
    ("echo 'git stash pop' | bash", STASH),
    ("echo git stash pop | sh", STASH),
    ("echo -n 'git stash pop' | bash", STASH),
    ("echo 'git stash pop' |& bash", STASH),
    ('echo "git stash pop" | bash -s', STASH),
    ("echo 'git stash pop' | sh -", STASH),
    ("echo 'git stash pop' | sh /dev/stdin", STASH),
    ("echo 'git stash pop' | env bash", STASH),
    ("echo 'git stash pop' | busybox sh", STASH),
    ("echo 'git stash pop' | tee /dev/null | bash", STASH),
    ("cat <<< 'git stash pop' | sh", STASH),
    ("printf 'git stash pop' | ssh host", STASH),
    ("printf 'git stash pop\\n' | bash", STASH + "\n"),
    ("printf '%s\\n' 'git stash pop' | sh", STASH + "\n"),
    ("printf 'git %s pop' stash | sh", STASH),
    ("echo 'git stash pop' | xargs -I{} sh -c '{}'", STASH),
    ("printf 'git stash pop\\0' | xargs -0 -I{} bash -c '{}'", STASH),
    ("echo 'git stash pop' | xargs -d '\\n' -I{} sh -c '{}'", STASH),
    ("echo 'git stash pop' | xargs -0 sh -c", STASH),
    ("echo 'git stash pop' | xargs -I{} python3 -c \"import os; os.system('{}')\"",
     "import os; os.system('git stash pop')"),
    ("bash <<< \"$(echo 'git stash pop')\"", STASH),
    ("echo \"$(echo 'git stash pop' | bash)\"", STASH),
    ("echo \"$(printf 'git stash pop')\" | bash", STASH),
    ("echo `echo 'git stash pop'` | sh", STASH),
    ("sh <<< \"$(echo git) stash pop\"", STASH),
    # a quoted word that only looks like a redirection is text to echo
    ("echo '>/dev/null git stash pop' | sh", ">/dev/null git stash pop"),
    ("echo '>f' 'git stash pop' | sh", ">f git stash pop"),
    ("printf '%s\\n' '>/dev/null git stash pop' | sh",
     ">/dev/null git stash pop\n"),
    # subshells and brace groups hand their output on, or their input in
    ("( echo 'git stash pop' ) | sh", STASH),
    ("(echo ls; echo 'git stash pop') | sh", STASH),
    ("{ echo 'git stash pop'; } | bash", STASH),
    ("echo 'git stash pop' | (sh)", STASH),
    ("echo 'git stash pop' | { bash; }", STASH),
    ("{ echo 'git stash pop'; } 2>/dev/null | sh", STASH),
    ("(echo 'git stash pop') >&2 | sh", STASH),
    ("( { echo 'git stash pop'; } ) | sh", STASH),
    # xargs puts each item in place of every positional parameter
    ("echo 'git stash pop' | xargs sh -c '\"$@\"' _", STASH),
    ("echo 'git stash pop' | xargs -0 sh -c 'eval \"$0\"'", "eval git stash pop"),
    ("echo 'git stash pop' | xargs sh -c 'bash -c \"$1\"' _",
     'bash -c "git stash pop"'),
    ("echo 'git stash pop' | xargs sh -c 'sh <<< \"$1\"' _",
     'sh <<< "git stash pop"'),
    # ssh counts as running its stdin, whatever the remote command
    ("echo 'git stash pop' | ssh host 'bash -s'", STASH),
    ("echo 'git stash pop' | ssh -p 22 host", STASH),
    ("echo 'git stash pop' | ssh host 'cat | sh'", STASH),
    ("echo 'git stash pop' | ssh host cat", STASH),
    # a quoted '<<<' argument reads as a here-string to shlex: the pipe
    # is judged as well
    ("echo 'git stash pop' | sh -s '<<<' x", STASH),
    ("echo 'git stash pop' | bash -s -- '<<<' x", STASH),
    ("echo 'git stash pop' | sh -s \"<<<\" x", STASH),
    ("echo 'git stash pop' | sh -s \"$(printf '<<<')\" x", STASH),
]

#: Lines that hand no shell a script on stdin.
HARMLESS = [
    "echo hi | grep h",
    "cat file | sort",
    "printf 'a\\nb' | wc -l",
    "echo 'git stash pop' | grep stash",
    "grep -c x <<< 'git stash pop'",
    "bash script.sh <<< 'git stash pop'",
    "bash -c 'read x; echo $x' <<< 'git stash pop'",
    "echo 'git stash pop' | python3 -c 'import sys; print(sys.stdin.read())'",
    'echo "use: echo \'git stash pop\' | bash"',
    "git commit -m \"$(cat <<'EOF'\nnever run echo 'git stash pop' | bash\nEOF\n)\"",
    "git log --oneline | head -5",
    "echo 'git stash pop' | xargs sh -c 'echo $1' _",
    "echo 'git stash pop' | bash -c 'cat > f'",
    "git commit -F - <<< \"don't echo 'git stash pop' | sh\"",
    "( echo hi; echo there ) | sort",
]


@pytest.mark.parametrize("line,script", FED)
def test_the_reader_names_what_a_shell_reads_from_stdin(line, script):
    assert script in stdin_scripts(line), (line, stdin_scripts(line))


@pytest.mark.parametrize("line", HARMLESS)
def test_a_harmless_pipe_hands_no_shell_a_denied_script(line):
    """No script starts with the denied command (``echo git stash pop`` is
    a script that prints it)."""
    assert not any(s.strip().startswith(STASH) for s in stdin_scripts(line)), (
        line, stdin_scripts(line))


def test_a_here_string_is_one_operator_not_a_here_document():
    """``cat <<< x`` then a newline: the next line is a command of its own,
    not the body of a here-document named ``x``."""
    outer, _runs, docs, _ = W._scan_expansions("cat <<< x\nsudo reboot\nx")
    assert docs == []
    assert "sudo reboot" in outer
    assert [p for p, _ in W._quote_aware_parts("cat <<< x\nsudo reboot")] \
        == ["cat <<< x", "sudo reboot"]


def test_the_reader_answers_in_linear_time():
    """A line of many stages (each with a substitution, or a here-string) is
    read in one pass: a stage's output is never copied into the next."""
    for unit in ("echo $(echo a) | ", "cat <<< x | ", "echo 'a b' | "):
        small = stdin_scripts(unit * 2000 + "sh")
        start = time.process_time()
        big = stdin_scripts(unit * 16000 + "sh")
        spent = time.process_time() - start
        assert big == small and spent < 5.0, (unit, spent)
    # An xargs replace string used many times over many items: each script
    # is charged to the budget, so the reader gives the line up (the gate
    # refuses it) instead of building millions of characters.
    line = ("printf '" + "a\\n" * 4000 + "' | xargs -I{} sh -c '"
            + "{}" * 4000 + "'")
    start = time.process_time()
    assert stdin_scripts(line) == [line]
    assert time.process_time() - start < 2.0
    # One long item in many places: the size is charged before the script
    # is built, so the reader neither builds nor keeps it.
    line = ("printf '" + "x" * 20000 + "' | xargs -I{} sh -c '"
            + "{}$1" * 5000 + "' _")
    tracemalloc.start()
    start = time.process_time()
    try:
        assert stdin_scripts(line) == [line]
        peak = tracemalloc.get_traced_memory()[1]
    finally:
        tracemalloc.stop()
    assert time.process_time() - start < 2.0
    assert peak < 10 * 2 ** 20, peak


def _own_rows():
    me = __file__.rsplit("/", 1)[-1]
    return [r for r in C.attacks() + C.legit() if me in r["source"]]


def test_this_suite_records_attack_and_legit_rows():
    rows = _own_rows()
    assert {r["expected"] for r in rows} == {"refused", "allowed"}
    assert sum(r["expected"] == "allowed" for r in rows) >= 10


@pytest.mark.parametrize(
    "row", [r for r in _own_rows() if r.get("mark") != "known-open"],
    ids=lambda r: r["id"])
def test_every_answered_row_of_this_suite_is_replayed(row, tmp_path):
    """The rows the gate answers today; a ``known-open`` row is the strict
    xfail of the corpus replay until the deny views read the scripts."""
    got = C.verdict(row, tmp_path)
    assert C.satisfies(row, got), (row["id"], got)
