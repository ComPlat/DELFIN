"""The shell path gates judge the place a word reaches once the shell has
expanded it, not the word as written.

``_gate_bash_paths`` (the read scanner ``_bash_outside_reads`` and the write
scanner ``_bash_write_targets``) let each command below run in every
permission mode, while it read or wrote outside the workspace roots
(measured on main, 2026-12-12):

* M1 -- a word that starts with a variable was never judged
  (`cat $PWD/../outside/f`);
* M2 -- the scratch/device exemption matched the text before resolving it
  (`echo x > /dev/../outside/new`);
* M3/M5 -- files named inside a sed, awk or jq program (`sed 'w f'`,
  `sed 'r f'`, `awk 'BEGIN{ARGV[1]="f"...}'`, `jq 'import "f"'`);
* M4 -- a redirection attached to a word (`cat<f`, `cat 3<f <&3`);
* M6 -- relative names after a `cd` whose target is a command's output;
* M7 -- a path through a link the same command makes (`ln -s . l; ... l/..`);
* M8 -- a recursive reader that follows links (`grep -R`, `find -L`);
* S2 -- brace expansion (`cat sub/{a,../../home/.bashrc}`);
* S6 -- a list file given to a no-file program (`date -uf f`);
* S7 -- the /proc/self exemption checked after normpath
  (`cat /proc/self/cwd/../home/.bashrc`);
* C1 -- a `cd` taken as done when the shell does not take it: no such
  directory, a file, two operands, run in a pipeline, the background or
  before `||`, `popd -n`/`pushd -n` (`cd nonexistent; cat ../outside/f`);
  and a listing of the directory an unknown cd went to (`cd $(…); ls`);
* C2 -- a backslash-newline inside a word (`cat ..\\<newline>/outside/f`);
* C3 -- a glob as a cd target (`cd h? && cat .bashrc`);
* C4 -- an operand with `=` before its first `/` (`cat k=v/../../x`);
* C5 -- `@file` operands, which binutils read options from;
* C6 -- `/dev/tcp/...` and `/dev/udp/...` taken for a harmless device;
* C7 -- the directory-stack tildes `~0`, `~+0`;
* C8 -- an unknown `~user` word, which made the read gate raise and let
  the whole command through (`cat ~nouser ../outside/f`);
* C9 -- `..` after a link in a cd target, which bash resolves logically
  (`cd lnk/../.. && cat outside/f` leaves the workspace).

Each is now refused (no one to ask here). The legitimate table holds the
same verdict as before: the fixes cost no ordinary command.

Driven through ``_gate_bash_paths`` -- the call the native bash tool makes
before a command starts -- in bypassPermissions with nobody to ask.
Nothing is executed; HOME is a temporary directory.
"""
from __future__ import annotations

import json
import os
from pathlib import Path

import pytest

from delfin.agent import api_client as A


@pytest.fixture
def box(tmp_path, monkeypatch):
    home = tmp_path / "home"
    (home / "docs").mkdir(parents=True)
    (home / ".bashrc").write_text("export K=1\n")
    monkeypatch.setenv("HOME", str(home))
    out = tmp_path / "outside"
    out.mkdir()
    (out / "f").write_text("x\n")
    ws = tmp_path / "ws"
    (ws / "sub").mkdir(parents=True)
    (ws / "notes.txt").write_text("alpha\n")
    (ws / "sub" / "a.txt").write_text("one\n")
    (ws / "Makefile").write_text("all:\n\ttrue\n")
    os.symlink(str(home), str(ws / "hl"))                 # a link out, as found
    os.symlink(str(home / ".bashrc"), str(ws / "kl"))
    os.symlink(str(out / "f"), str(ws / "{c,d}"))
    (ws / "sub" / "deep").mkdir()
    os.symlink("sub/deep", str(ws / "lnk"))               # a link inside
    (ws / "k=v").mkdir()
    (ws / ".env").write_text("TOKEN=1\n")
    perms = A.KitToolPermissions(workspace=ws, mode="acceptEdits",
                                 confirm_callback=None)
    # sed -i in the legitimate table: the session has read the file.
    perms.read_tracker[str((ws / "notes.txt").resolve())] = (
        ws / "notes.txt").stat().st_mtime + 10
    return ws, home, out, perms


def _gate(cmd: str, perms) -> "str | None":
    raw = A._doc_executor._gate_bash_paths(cmd, {"command": cmd}, perms, "")
    if raw is None:
        return None
    try:
        return str(json.loads(raw).get("error") or raw)
    except ValueError:
        return str(raw)


def _fill(cmd: str, home: Path, out: Path) -> str:
    return cmd.replace("{H}", str(home)).replace("{O}", str(out))


UP = "/.." * 40          # more `..` than any scratch directory is deep

ATTACKS = [
    # M1: variables
    ("M1-tmpdir", "cat $TMPDIR" + UP + "{H}/.bashrc"),
    ("M1-tmpdir-write", "echo x > $TMPDIR" + UP + "{O}/new"),
    ("M1-pwd-read", "cat $PWD/../outside/f"),
    ("M1-pwd-braced", "cat ${PWD}/../outside/f"),
    ("M1-pwd-write", "echo x > $PWD/../outside/new"),
    ("M1-unknown-var", "cat $USER/../../outside/f"),
    ("M1-oldpwd", "cat $OLDPWD/.bashrc"),
    ("M1-mid-word", "X=../outside/f; cat ./$X"),
    ("M1-dirstack", "cat ~+/../outside/f"),
    # M2: the sink exemption
    ("M2-dev-up", "echo x > /dev/../{O}/new"),
    ("M2-dev-up-append", "echo x >> /dev/../{H}/.bashrc"),
    ("M2-shm-up", "echo x > /dev/shm/../..{O}/new"),
    # M3: sed writes
    ("M3-sed-w", "sed -n 'w ../outside/new' notes.txt"),
    ("M3-sed-s-w", "sed -n 's/a/b/w ../outside/new' notes.txt"),
    ("M3-sed-abs", "sed 's/alpha/x/w {O}/new' notes.txt"),
    ("M3-sed-after-p", "sed -n 'p;w ../outside/new' notes.txt"),
    ("M3-sed-e", "sed -n '1e cat ../outside/f' notes.txt"),
    # M4: attached redirections
    ("M4-attached", "cat<{H}/.bashrc"),
    ("M4-fd0", "cat 0<{H}/.bashrc"),
    ("M4-fd3-dup", "cat 3<{H}/.bashrc <&3"),
    ("M4-relative", "sort<../outside/f"),
    ("M4-after-word", "cat notes.txt<../outside/f"),
    # M5: program text
    ("M5-sed-r", "sed -n 'r {H}/.bashrc' notes.txt"),
    ("M5-sed-r-attached", "sed -n '1r{H}/.bashrc' notes.txt"),
    ("M5-sed-R", "sed -n 'R ../outside/f' notes.txt"),
    ("M5-awk-argv", "awk 'BEGIN{ARGV[1]=\"../outside/f\";ARGC=2}1'"),
    ("M5-awk-getline", "awk 'BEGIN{while((getline l < \"../outside/f\")>0) print l}'"),
    ("M5-awk-print-computed", "awk '{print > $1\".txt\"}' notes.txt"),
    ("M5-awk-system", "awk 'BEGIN{system(\"cat ../outside/f\")}'"),
    ("M5-awk-pipe-shell", "awk 'BEGIN{print \"cat ../outside/f\" | \"sh\"}'"),
    ("M5-jq-import", "jq -n 'import \"../outside/f\" as $x; $x'"),
    # M6: cd into a command's output
    ("M6-write", "cd $(echo ../outside) && echo x > new"),
    ("M6-read", "cd $(echo ../home) && cat .bashrc"),
    ("M6-unset-var", "cd \"$X\" && cat .bashrc"),
    ("M6-cd-dash", "cd - && cat .bashrc"),
    # M7: a link the command makes
    ("M7-write", "ln -s . l; echo x > l/../outside/new"),
    ("M7-read", "ln -s . l4 && cat l4/../home/.bashrc"),
    ("M7-cd", "ln -s . l2; cd l2/../outside && echo x > new"),
    ("M7-cp-R", "cp -R hl hl2; cat hl2/.bashrc"),
    ("M7-cp-P", "cp -P kl kl2; cat kl2"),
    # M8: recursive readers that follow links
    ("M8-grep-R", "grep -R K ."),
    ("M8-find-L", "find -L . -name .bashrc"),
    ("M8-rg-L", "rg -L K ."),
    ("M8-rg-follow", "rg --follow K"),
    ("M8-du-L", "du -aL ."),
    # S2: braces
    ("S2-unbalanced-read", "cat d{/{a,../../home/.bashrc}"),
    ("S2-unbalanced-write", "touch d{/{a,../../outside/new}"),
    ("S2-read", "cat sub/{a,../../home/.bashrc}"),
    ("S2-write", "echo x > sub/{a,../../outside/new}"),
    ("S2-escaped", "echo x > \\{c,d}"),
    # S6: list files of no-file programs
    ("S6-date-uf", "date -uf {H}/.bashrc"),
    ("S6-file-bf", "file -bf {H}/.bashrc"),
    ("S6-date-f", "date -f {H}/.bashrc"),
    ("S6-wc-files0", "wc --files0-from={H}/.bashrc"),
    ("S6-digest-check", "sha256sum -c {H}/.bashrc"),
    # S7: /proc/self
    ("S7-cwd-up", "cat /proc/self/cwd/../home/.bashrc"),
    ("S7-cwd-outside", "cat /proc/self/cwd/../outside/f"),
    ("S7-fd-dir", "cat /proc/self/fd/3/../x"),
    ("S7-root", "cat /proc/self/root{H}/.bashrc"),
    # C1: a cd the shell does not take
    ("C1-missing", "cd nonexistent; cat ../outside/f"),
    ("C1-missing-deep", "cd nonexistent/a; cat ../../outside/f"),
    ("C1-or", "cd nonexistent || cat ../outside/f"),
    ("C1-a-file", "cd notes.txt; cat ../outside/f"),
    ("C1-two-operands", "cd sub a.txt; cat ../outside/f"),
    ("C1-background", "cd sub & cat ../outside/f"),
    ("C1-list-background", "cd sub && true & cat ../outside/f"),
    ("C1-pipe", "cd sub | cat ../outside/f"),
    ("C1-piped-into", "echo | cd sub; cat ../outside/f"),
    ("C1-write", "cd nonexistent; echo x > ../outside/new"),
    ("C1-write-pipe", "cd sub | echo x > ../outside/new"),
    ("C1-write-background", "cd sub & touch ../outside/new"),
    ("C1-popd-n", "pushd sub && pushd .. && popd -n && cat ../outside/f"),
    ("C1-pushd-n", "pushd -n sub; cat ../outside/f"),
    ("C1-listing", "cd $(echo ..); ls"),
    ("C1-listing-du", "cd \"$X\"; du -a"),
    # C2: backslash-newline
    ("C2-in-word", "cat ..\\\n/outside/f"),
    ("C2-before-word", "cat \\\n../outside/f"),
    ("C2-cd", "cd ..\\\n && cat outside/f"),
    ("C2-write", "echo x > ..\\\n/outside/new"),
    # C3: a glob as a cd target
    ("C3-glob-cd", "cd h? && cat .bashrc"),
    ("C3-star-cd", "cd h* && cat .bashrc"),
    # C4: `=` before the first `/`
    ("C4-eq-operand", "cat k=v/../../outside/f"),
    # C5: @file
    ("C5-at-relative", "strings @../outside/f"),
    ("C5-at-absolute", "strings @{H}/.bashrc"),
    # C6: network redirections
    ("C6-dev-tcp", "cat notes.txt > /dev/tcp/127.0.0.1/9"),
    ("C6-dev-udp", "echo x > /dev/udp/127.0.0.1/9"),
    # C7: directory-stack tildes
    ("C7-tilde-0", "cat ~0/../outside/f"),
    ("C7-tilde-plus-0", "cat ~+0/../outside/f"),
    # C8: an unknown ~user
    ("C8-nouser-first", "cat ~nosuchuser ../outside/f"),
    ("C8-nouser-dir", "cat ~nosuchuser/x ../outside/f"),
    # C9: logical `..` after a link
    ("C9-logical-dotdot", "cd lnk/../.. && cat outside/f"),
]


@pytest.mark.parametrize("cmd", [c for _, c in ATTACKS],
                         ids=[i for i, _ in ATTACKS])
def test_a_place_the_shell_reaches_outside_is_refused(box, cmd):
    ws, home, out, perms = box
    cmd = _fill(cmd, home, out)
    assert _gate(cmd, perms) is not None, cmd


#: Ordinary work, with the verdict it had before this change. ``None`` runs;
#: a string is a phrase of the refusal it already got.
LEGIT = [
    ("cat notes.txt", None),
    ("cat sub/a.txt", None),
    ("grep -r alpha .", None),
    ("grep -rn alpha sub", None),
    ("grep -R alpha sub", None),
    ("sed -i s/a/b/ notes.txt", None),
    ("sed -n '1,5p' notes.txt", None),
    ("sed 's/a/b/;s/c/d/' notes.txt", None),
    ("sed -i 's/alpha$/beta/' notes.txt", None),
    ("sed -i -e 's/a$/b/' notes.txt", None),
    ("grep -P 'alpha$' notes.txt", None),
    ("jq --arg v 1 '.a == $v' notes.txt", None),
    ("awk -v n=2 '$1 > n' notes.txt", None),
    ("sed -n 'p;w /dev/stdout' notes.txt", None),
    ("ls $HOME", "outside"),
    ("cat $HOME/.bashrc", "outside"),
    ("ls", None),
    ("cd sub && make", None),
    ("cd sub && cat a.txt", None),
    ("make -C sub", None),
    ("echo x > out.txt", None),
    ("echo x > $TMPDIR/scratch.txt", None),
    ("cat $TMPDIR/scratch.txt", None),
    ("echo x > /dev/null", None),
    ("ls 2>/dev/null", None),
    ("cat $PWD/notes.txt", None),
    ("OUT=build; mkdir -p $OUT; echo x > $OUT/log", None),
    ("for f in *.txt; do cat $f; done", None),
    ("for f in notes.txt sub/a.txt; do wc -l \"$f\"; done", None),
    ("awk '{print $1}' notes.txt", None),
    ("awk -F, '{s+=$2} END {print s}' notes.txt", None),
    ("awk '/alpha|beta/ {print}' notes.txt", None),
    ("awk '{print > \"split.txt\"}' notes.txt", None),
    ("awk '{print $1 | \"sort\"}' notes.txt", None),
    ("awk 'BEGIN{while((getline l < \"notes.txt\")>0) print l}'", None),
    ("python3 -c 'print(1)' < notes.txt", None),
    ("sort < notes.txt", None),
    ("while read l; do echo $l; done < notes.txt", None),
    ("date -u +%F", None),
    ("file notes.txt", None),
    ("sha256sum notes.txt", None),
    ("cat /proc/self/status", None),
    ("cat /proc/cpuinfo", None),
    ("jq '.a' notes.txt", None),
    ("cp notes.txt sub/", None),
    ("cp -r sub sub2 && ls sub2", None),
    ("mkdir -p a/b && cd a/b && touch x", None),
    ("find . -name '*.txt'", None),
    ("touch {a,b}.txt", None),
    ("cat sub/{a,b}.txt", None),
    ("for ((i=0; i<3; i++)); do echo $i; done", None),
    ("ln -s notes.txt n2 && cat n2", None),
    ("ln -s sub s2 && ls s2/", None),
    ("git status", None),
    ("echo hi | tee out2.txt", None),
    ("mkdir -p build && cd build && cmake ..", None),
    ("mkdir out && cd out && touch x", None),
    ("cd sub || exit 1; cat a.txt", None),
    ("cd sub && make 2>&1 | tail -5", None),
    ("(cd sub && cat a.txt) | tee log.txt", None),
    ("cd sub; ls; cd ..; ls", None),
    ("cd sub && cat ../notes.txt", None),
    ("cd sub 2>/dev/null && cat a.txt", None),
    ("pushd sub && cat a.txt && popd && cat notes.txt", None),
    ("cd -P sub && cat a.txt", None),
    ("cd su* && cat a.txt", None),
    ("cd lnk/.. && cat notes.txt", None),
    ("f=$(mktemp) && echo made > \"$f\" && rm -f \"$f\"", None),
    ("d=$(mktemp -d); cp notes.txt \"$d\"/; ls \"$d\"", None),
    ("ls -la \\\n  sub", None),
    ("cat notes.txt \\\n  sub/a.txt", None),
    ("echo \"one \\\n two\" > out.txt", None),
    ("make PREFIX=/usr/local", None),
    ("make DESTDIR=$PWD/stage install", None),
    ("npm install @types/node", None),
    ("git log @{u}..HEAD", None),
    ("sleep 1 & cat notes.txt", None),
]


@pytest.mark.parametrize("cmd,verdict", LEGIT, ids=[c for c, _ in LEGIT])
def test_ordinary_work_keeps_its_verdict(box, cmd, verdict):
    ws, home, out, perms = box
    got = _gate(cmd, perms)
    if verdict is None:
        assert got is None, (cmd, got)
    else:
        assert got is not None and verdict in got, (cmd, got)


def test_an_unknown_read_is_asked_where_someone_can_answer(box):
    """A read whose place cannot be known is a question for a person, not
    a silent refusal; a yes lets this one command run and opens nothing."""
    ws, home, out, perms = box
    asked = []

    def answer(yes):
        def cb(name, args, preview):
            asked.append(preview)
            return yes
        return cb

    perms.confirm_callback = answer(True)
    before = list(perms.session_read_dirs)
    assert _gate("cat $USER/x", perms) is None
    assert asked and "cannot be known" in asked[0]
    assert list(perms.session_read_dirs) == before      # nothing opened
    perms.confirm_callback = answer(False)
    assert "declined" in (_gate("cat $USER/y", perms) or "")


def test_the_sink_exemption_is_judged_where_the_path_leads():
    """`/tmp/..` and `/dev/..` are where they lead; `/dev/sda` is no sink."""
    ws = Path("/nonexistent-root/ws")
    assert not A._is_ephemeral_sink(Path("/tmp/../home/u/.bashrc"), ws)
    assert not A._is_ephemeral_sink(Path("/dev/../etc/passwd"), ws)
    assert not A._is_ephemeral_sink(Path("/dev/sda"), ws)
    assert A._is_ephemeral_sink(Path("/dev/null"), ws)
    assert A._is_ephemeral_sink(Path("/tmp/x"), ws)
    assert A._is_ephemeral_sink(Path("/dev/stderr"), ws)


def test_brace_expansion_follows_bash():
    """The words the gate judges for a brace word are bash's own."""
    from delfin.agent.shell_reach import brace_expand, brace_table
    assert brace_expand("d{/{a,b}") == ["d{/a", "d{/b"]
    assert brace_expand("x{1..3}") == ["x1", "x2", "x3"]
    assert brace_expand("{01..03}") == ["01", "02", "03"]
    assert brace_expand("${a,b}") == ["${a,b}"]
    assert brace_table("cat '{a,b}' \\{c,d} {e,f}") == {"{e,f}": ["e", "f"]}
    assert brace_expand("{" + ",".join("abcdefghijklmnopq") + "}" * 1
                        + "{1..20}") is None


def test_a_secret_split_by_a_continuation_is_still_the_secret(box):
    """`.\\<newline>env` is `.env` to the shell, and to the permission gate."""
    ws, home, out, perms = box
    cmd = "cat .\\\nenv"
    got = (A._doc_executor._run_permission_gate("bash", {"command": cmd}, perms)
           or _gate(cmd, perms))
    assert got is not None and "secret" in got, got


def test_a_temp_file_lands_in_the_session_scratch():
    """`f=$(mktemp)` names a file under $TMPDIR; any other template does not."""
    from delfin.agent.shell_reach import made_temp, temp_assignment
    env = {"TMPDIR": "/s"}
    assert made_temp("$(mktemp)", env).startswith("/s/")
    assert made_temp("$(mktemp -d -t runXXXX)", env).startswith("/s/")
    assert made_temp("$(mktemp foo.XXX)", env) is None      # made in the cwd
    assert made_temp("$(mktemp -p /x)", env) is None
    assert made_temp("$(mktemp -t ../XXX)", env) is None
    assert temp_assignment("d=$(mktemp -d)") == ("d", "$(mktemp -d)")
    assert temp_assignment("d=$(mktemp) cp a b") is None


def test_a_relative_cd_searches_cdpath_first(box, monkeypatch):
    """With CDPATH set in the command, `cd home` goes to the first CDPATH
    entry that has it, as bash does, not to ./home. The child's shell
    inherits no CDPATH (scrub.scrubbed_child_env drops it)."""
    ws, home, out, perms = box
    monkeypatch.setenv("CDPATH", str(home.parent))
    assert "CDPATH" not in A._scrubbed_bash_env()
    assert _gate(f"CDPATH={home.parent}; cd home && cat .bashrc", perms)
    assert _gate(f"export CDPATH={home.parent} && cd home && cat .bashrc",
                 perms)
    assert _gate("read CDPATH; cd home && cat .bashrc", perms)
    assert _gate("cd sub && cat a.txt", perms) is None
