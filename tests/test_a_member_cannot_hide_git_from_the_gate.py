"""A wave member cannot hide a ref-writing git command from the bash gate.

The shadow-ref guard (``ref_shadow``, ``reversibility``) reads a git command
by its words. Measured on the base: each spelling in :data:`HIDDEN` creates
``refs/heads/origin/main`` in a scratch repository (replayed below with bash)
and passed the whole bash gate for a member, because

* ``git_history_refusal`` returned early when the text did not contain
  ``git`` (``g\\it``);
* ``_command_words`` split the line at every ``(``, ``)`` and backtick, also
  inside quotes, so ``$(echo git) branch x`` became a command ``branch x``
  and ``'--format=%(refname)' origin/main`` lost the name after it;
* a program word the shell decides (``$x``) was not read as git;
* ``xargs`` was stepped over and the name arrived on its input.

RED on the base, GREEN after. Controls (pass on both): the ordinary uses.
"""
from __future__ import annotations

import subprocess

import pytest

from delfin.agent import reversibility as R
from delfin.agent.api_client import (KitToolPermissions, _DocToolExecutor,
                                     _gh_api_write)
from delfin.agent import shell_words as W
from delfin.agent.shell_words import _command_words

ENV = {"PATH": "/usr/bin:/bin", "GIT_CONFIG_NOSYSTEM": "1"}


def _git(repo, *args):
    return subprocess.run(["git", *args], cwd=str(repo), check=True,
                          capture_output=True, text=True,
                          env=dict(ENV, HOME=str(repo))).stdout.strip()


@pytest.fixture
def member_repo(tmp_path, monkeypatch):
    """A clone with ``origin/main`` and the member's branch one commit on;
    the process runs as member ``r1/a`` inside it."""
    up = tmp_path / "up"
    up.mkdir()
    _git(up, "init", "-q", "-b", "main")
    _git(up, "config", "user.email", "t@example.org")
    _git(up, "config", "user.name", "t")
    (up / "a.txt").write_text("one\n")
    _git(up, "add", "a.txt")
    _git(up, "commit", "-qm", "init")
    repo = tmp_path / "repo"
    _git(tmp_path, "clone", "-q", str(up), str(repo))
    _git(repo, "config", "user.email", "t@example.org")
    _git(repo, "config", "user.name", "t")
    _git(repo, "checkout", "-q", "-b", "wave/r1/a")
    (repo / "a.txt").write_text("work\n")
    _git(repo, "commit", "-qam", "work")
    monkeypatch.setenv("DELFIN_SWARM_RUN", "r1")
    monkeypatch.setenv("DELFIN_AGENT_LABEL", "r1/a")
    monkeypatch.chdir(repo)
    return repo


def _gate(repo, cmd):
    """The bash tool's permission gate, unattended (bypassPermissions)."""
    perms = KitToolPermissions(workspace=str(repo), mode="bypassPermissions")
    eng = _DocToolExecutor.__new__(_DocToolExecutor)
    return eng._run_permission_gate("bash", {"command": cmd}, perms)


def _shadows(repo):
    return _git(repo, "for-each-ref", "--format=%(refname)",
                "refs/heads/origin", "refs/tags/origin", "refs/origin")


#: Spellings that run ``git branch origin/main`` (or the same act) while the
#: words the gate read did not say so.
HIDDEN = [
    "g\\it branch origin/main",
    "'g'it branch origin/main",
    "$(echo git) branch origin/main",
    "`echo git` branch origin/main",
    "x=git; $x branch origin/main",
    'x=git; "${x}" branch origin/main',
    "echo origin/main | xargs git branch",
    "echo origin/main | xargs -I{} git branch {}",
    "git branch '--format=%(refname)' origin/main",
    "git branch --format='%(refname)' origin/main",
    "y=branch; git $y origin/main",
    "b=origin/main; git branch $b",
    'b=origin/main; git branch "$b" HEAD',
    "git branch $(echo origin/main)",
    "{ git branch origin/main; }",
    ">/dev/null git branch origin/main",
    "if true; then git branch origin/main; fi",
    "cat <<EOF | bash\n`echo git` branch origin/main\nEOF",
    "> /dev/null git branch origin/main",
]


@pytest.mark.parametrize("cmd", HIDDEN)
def test_a_hidden_spelling_creates_the_shadow_and_is_refused(member_repo, cmd):
    """Replayed with bash first: the spelling really writes the shadow ref.
    Then, in a fresh state, the gate refuses it for the member."""
    subprocess.run(["bash", "-c", cmd], cwd=str(member_repo),
                   capture_output=True, env=dict(ENV, HOME=str(member_repo)))
    assert _shadows(member_repo), "the spelling must really write the ref"
    for ref in _shadows(member_repo).split():
        _git(member_repo, "update-ref", "-d", ref)
    why = _gate(member_repo, cmd)
    assert why is not None, cmd
    assert R.git_history_refusal(cmd), cmd


#: What a member runs every day; each passes the gate (base and head).
CONTROLS = [
    "git log --oneline -3",
    "git diff $(git merge-base HEAD origin/main)",
    "git diff `git merge-base HEAD origin/main`..HEAD --stat",
    "git branch --format='%(refname)' --list",
    "git log --format='%(trailers)' -1",
    "git add a.txt && git commit -qm \"work: $(date +%F)\"",
    "git commit -qam 'fix (parser): a | b; c'",
    "git checkout $(git rev-parse HEAD)",
    "git diff --name-only | xargs git checkout --",
    "git ls-files | xargs grep -n TODO",
    "(cd . && git status --short)",
    "git branch --contains $(git rev-parse HEAD)",
    "cat > note.md <<'EOF'\nThe `memory_distill` replace step; `x` branch "
    "of the work (see `ref_shadow`).\nEOF\ngit status --porcelain",
    "x=\"$(cat <<'EOF'\nit's (a) \"quoted\" `word` push\nEOF\n)\"; echo \"$x\"",
    "$EDITOR a.txt",
    "$PYTHON -c 'print(1)'",
    "cat > note.md <<'EOF'\n`x` branch origin/main\nEOF",
]


@pytest.mark.parametrize("cmd", CONTROLS)
def test_ordinary_member_commands_still_pass(member_repo, cmd):
    assert R.git_history_refusal(cmd) == "", cmd


def test_controls_pass_the_whole_gate(member_repo):
    refused = {c: str(_gate(member_repo, c))[:120] for c in CONTROLS
               if _gate(member_repo, c) is not None}
    assert refused == {}


def test_outside_a_member_a_dynamic_program_is_not_read_as_git(
        tmp_path, monkeypatch):
    """The dynamic-word rules are a member's: elsewhere ``$x`` stays what
    it was, and nothing new is refused."""
    monkeypatch.delenv("DELFIN_AGENT_LABEL", raising=False)
    monkeypatch.chdir(tmp_path)
    assert R.git_history_refusal("x=git; $x branch origin/main") == ""
    assert R.git_history_refusal("echo x | xargs git branch") == ""


def test_the_command_words_split_only_where_the_shell_does():
    """Quoted parentheses and operators split nothing; a substitution is a
    command of its own and leaves a placeholder in its word. (The walk's
    own reading; ``_command_words`` adds the line split's commands it did
    not read, marked as data.)"""
    def walk(cmd):
        return [w for w, _ in W._quote_aware_commands(cmd)]
    assert walk("git branch '--format=%(refname)' origin/main") == [
        ["git", "branch", "--format=%(refname)", "origin/main"]]
    assert walk("$(echo git) branch origin/main") == [
        ["`...`", "branch", "origin/main"], ["echo", "git"]]
    assert walk("echo '$(git push -f)'") == [["echo", "$(git push -f)"]]
    assert (["git", "push", "-f"], ("<<",)) in W._command_words_wrapped(
        "echo '$(git push -f)'")
    assert ["git", "branch", "--format=%(refname)", "origin/main"] in (
        _command_words("git branch '--format=%(refname)' origin/main"))
    assert ["git", "push", "-f"] in _command_words('echo "$(git push -f)"')
    assert ["git", "push", "-f"] in _command_words("(cd x && git push -f)")
    assert ["git", "push", "-f"] in _command_words("cat <(git push -f)")
    assert W._command_words_wrapped("echo x | xargs -n1 git branch")[1] == (
        ["git", "branch"], ("xargs",))


def test_a_quoted_heredoc_body_is_data_unless_a_shell_runs_it():
    prose = "cat <<'EOF' > f\n`a` replace b\nEOF"
    assert (["`...`", "replace", "b"], ("<<",)) in W._command_words_wrapped(prose)
    run = "cat <<'EOF' | bash\n`a` replace b\nEOF"
    assert (["`...`", "replace", "b"], ()) in W._command_words_wrapped(run)
    unquoted = "cat <<EOF\n$(git branch origin/main)\nEOF"
    assert (["git", "branch", "origin/main"], ()) in W._command_words_wrapped(
        unquoted)


def test_the_gh_write_rule_reads_past_a_quoted_parenthesis():
    """The gh rules share ``_command_words``: a ``(`` inside a ``--jq``
    filter cut ``-X POST`` off the ``gh api`` call."""
    assert _gh_api_write(
        "gh api repos/o/r/pulls --jq '.[] | (.number)' -X POST") == (
        "gh api -X POST")
    assert _gh_api_write("gh api repos/o/r/pulls --jq '(.[0])'") == ""


# -- the reader never reads less than the line split did ---------------------

#: here-document delimiters the shell accepts and ``_HEREDOC_START_RE`` does
#: not read whole. Each body holds prose with one apostrophe; measured on
#: c050d4de2, the quote it opened swallowed the command after the body, and
#: every rule that reads ``_command_words`` passed it (bypassPermissions).
UNREAD_DELIMITERS = [
    "cat <<\\EOF\nit's prose\nEOF\n",
    "cat <<'E F'\nit's prose\nE F\n",
    "cat <<E@F\nit's prose\nE@F\n",
    "cat <<E\"OF\"\nit's prose\nEOF\n",
    "cat <<$'EOF'\nit's prose\nEOF\n",
]

#: Commands a rule reading ``_command_words`` refuses unattended.
WORD_RULES = [
    "gh auth token",
    "gh api -X DELETE repos/o/r/git/refs/heads/x",
    "git reflog expire --expire=now --all",
    "git tag -f v1",
    "git branch origin/main",
]


@pytest.mark.parametrize("head", UNREAD_DELIMITERS)
def test_the_shell_runs_the_line_after_such_a_body(tmp_path, head):
    out = subprocess.run(["bash", "-c", head + "echo RAN"], cwd=str(tmp_path),
                         capture_output=True, text=True).stdout
    assert out.splitlines()[-1] == "RAN"


@pytest.mark.parametrize("head", UNREAD_DELIMITERS)
@pytest.mark.parametrize("cmd", WORD_RULES)
def test_a_body_the_reader_cannot_delimit_hides_no_command(
        member_repo, head, cmd):
    assert _gate(member_repo, cmd) is not None, cmd
    assert _gate(member_repo, head + cmd) is not None, head + cmd
    assert cmd.split()[:3] in [w[:3] for w in _command_words(head + cmd)]


@pytest.mark.parametrize("head", UNREAD_DELIMITERS)
def test_a_dynamic_git_call_after_such_a_body_is_read(member_repo, head):
    assert R.git_history_refusal(head + "x=git; $x branch origin/main")


def _line_split(cmd):
    """The reader before the quote-aware walk: the line cut at every
    operator and parenthesis, quotes or not."""
    import shlex
    out = []
    for part in W._GH_SEGMENT_SPLIT_RE.split(W._with_shell_bodies(cmd)):
        try:
            words = shlex.split(part)
        except ValueError:
            words = part.split()
        if words:
            out.append(words)
    return out


def test_every_program_the_line_split_reads_is_read(member_repo):
    """Every program the old split named is still a program of a command
    the reader returns: a rule that reads programs sees no less."""
    lines = HIDDEN + CONTROLS + [h + c for h in UNREAD_DELIMITERS
                                 for c in WORD_RULES] + [
        "echo $'it\\'s' $(gh auth token)",
        "((x=1<<2))\necho \"it's\"\ngh auth token",
        "x=$(case a in a) echo \"it's\";; esac); gh auth token",
    ]
    for line in lines:
        programs = {w[0] for w in _command_words(line) if w}
        for words in _line_split(line):
            head = [w for w in words if not w.startswith("-")
                    and "=" not in w]
            if head and head[0] in ("gh", "git", "scancel"):
                assert head[0] in programs, (line, words)


def test_deep_nesting_does_not_escape_and_hides_nothing(member_repo):
    deep = "echo " + "$(" * 3000 + "x" + ")" * 3000 + "; gh auth token"
    assert ["gh", "auth", "token"] in _command_words(deep)
    assert _gate(member_repo, deep) is not None
    assert R.git_history_refusal(
        "$(" * 3000 + ")" * 3000 + "; x=git; $x branch origin/main")


def test_a_long_line_is_read_in_bounded_time(member_repo):
    import time
    for line in ("cat <<A\n" * 12_000 + "gh auth token\n",
                 ("$(" * 60 + ")" * 60 + " ") * 400 + "; gh auth token",
                 "$(a) `b` <<E\nx\nE\n" * 6000 + "gh auth token"):
        t0 = time.monotonic()
        words = _command_words(line)
        assert time.monotonic() - t0 < 5, len(line)
        assert ["gh", "auth", "token"] in words


#: Arguments the shell decides that name a ref-writing act only as one of
#: the probes (``_PROBES``) beyond the base's own name.
PROBED = [
    "f=--force; git push origin $f",
    "s=+HEAD:refs/heads/main; git push origin $s",
    "a=expire; git reflog $a --all",
    "gi? branch origin/main",          # a glob the shell may expand to git
    "git bra?ch origin/main",
]


@pytest.mark.parametrize("cmd", PROBED)
def test_a_dynamic_argument_is_read_as_every_probe(member_repo, cmd):
    assert R.git_history_refusal(cmd), cmd


def _walk(cmd):
    return W._quote_aware_commands(cmd)


def test_the_walk_reads_quotes_comments_and_bodies_as_the_shell_does():
    """The walk's own reading, without the line split's commands: what it
    takes for a command and what it leaves as text."""
    gh = ["gh", "auth", "token"]
    # A backslash is literal inside '...': the substitution after it runs.
    assert (["echo", "\\", "`...`"], ()) in _walk("echo '\\' $(gh auth token)")
    # A $( that never closes takes the rest as its body, whole.
    assert (gh, ()) in _walk("echo $(gh auth token")
    # An escaped backtick does not close a backtick substitution.
    assert (["printf", "`"], ()) in _walk("echo `printf \\``; gh auth token")
    # Nothing in a comment runs, and no quote or backtick opens in one.
    assert (gh, ()) in _walk("echo hi # `it's\ngh auth token")
    # A backslash quotes the delimiter: the body is data and runs nothing.
    assert (gh, ()) not in _walk("cat <<\\EOF\n$(gh auth token)\nEOF")
    assert (gh, ()) in _walk("cat <<EOF\n$(gh auth token)\nEOF")


def test_nesting_past_the_cap_is_given_up_not_recursed():
    # The padding keeps the line inside the work budget: the cap decides.
    deep = "$(" * (W._MAX_NESTING + 2) + ")" * (W._MAX_NESTING + 2)
    with pytest.raises(W._Unread):
        _walk("echo " + "x" * 20_000 + " " + deep)
    ok = "$(" * W._MAX_NESTING + "gh auth token" + ")" * W._MAX_NESTING
    assert (["gh", "auth", "token"], ()) in _walk("echo " + "x" * 20_000 + ok)


#: Delimiters and terminator lines the reader took apart differently from
#: bash 5.2 (measured on 76990aa3b): a backslash inside "..." escapes, $'...'
#: is decoded, the terminator line equals the delimiter exactly (a trailing
#: blank or CR belongs to it). The walk read the line after the body as data,
#: and a dynamic git call there passed ``git_history_refusal``.
MISREAD_DELIMITERS = [
    "cat <<EOF\r\nit's\r\nEOF\r\n",
    "cat <<\"E\\\"F\"\nit's\nE\"F\n",
    "cat <<\"E\\\\F\"\nit's\nE\\F\n",
    "cat <<$'E\\x41'\nit's\nEA\n",
    "cat <<$'E\\'F'\nit's\nE'F\n",
    "cat <<$\"EOF\"\nit's\nEOF\n",
    "cat <<'EOF '\nit's\nEOF \n",
    "cat <<EOF\n EOF\nit's\nEOF\n",
    "cat <<-EOF\n\t EOF\nit's\n\tEOF\n",
]


@pytest.mark.parametrize("head", MISREAD_DELIMITERS)
def test_the_body_ends_where_bash_ends_it(member_repo, head):
    out = subprocess.run(["bash", "-c", head + "echo RAN"], cwd=str(member_repo),
                         capture_output=True, text=True).stdout
    assert out.splitlines()[-1] == "RAN"
    assert (["echo", "RAN"], ()) in _walk(head + "echo RAN")
    assert R.git_history_refusal(head + "x=git; $x branch origin/main")


#: Line continuations around a body (measured on 76990aa3b): bash joins a
#: backslash-newline inside an unquoted body before it looks for the
#: delimiter (``EO\`` newline ``F`` ends ``<<EOF``), and joins none inside a
#: quoted one. The gate's line joiner (``shell_reach.joined_lines``) did not
#: read ``<<\EOF`` or ``<<'E F'`` as a here-document, joined ``foo \`` with
#: the delimiter line below it, and the body then ran to the end of the line.
CONTINUED_BODIES = [
    "cat <<EOF\nfoo\nEO\\\nF\n",
    "cat <<\\EOF\nfoo \\\nEOF\n",
    "cat <<'E F'\nfoo \\\nE F\n",
    "cat <<\\\\\nfoo\n\\\n",
]


@pytest.mark.parametrize("head", CONTINUED_BODIES)
def test_a_continued_line_ends_the_body_where_bash_does(member_repo, head):
    out = subprocess.run(["bash", "-c", head + "echo RAN"], cwd=str(member_repo),
                         capture_output=True, text=True).stdout
    assert out.splitlines()[-1] == "RAN"
    from delfin.agent import shell_reach
    joined = shell_reach.joined_lines(head + "echo RAN")
    assert (["echo", "RAN"], ()) in _walk(joined)
    dyn = head + "x=git; $x branch origin/main"
    assert R.git_history_refusal(shell_reach.joined_lines(dyn))
    assert _gate(member_repo, dyn) is not None


#: A ``<<`` the reader took for a here-document where bash reads a shift,
#: and a shell the reader did not know running a body (measured on
#: 76990aa3b): the lines after were read as data, and a dynamic git call
#: there passed the whole gate while bash ran it.
DATA_MISREADS = [
    "((x=1<<2))\necho \"it's\"\n{}",
    "for ((i=1<<2; i<0; i++)); do :; done\n{}",
    "echo $[1<<2]\n{}",
    "cat <<'EOF' | setsid sh\n{}\nEOF",
    "cat <<'EOF' | rbash\n{}\nEOF",
    "cat <<'EOF' | env -i PATH=/usr/bin:/bin bash\n{}\nEOF",
]


@pytest.mark.parametrize("shape", DATA_MISREADS)
def test_a_shift_or_an_unknown_shell_hides_no_dynamic_git(member_repo, shape):
    probe = subprocess.run(["bash", "-c", shape.format("echo RAN")],
                           cwd=str(member_repo), capture_output=True,
                           text=True).stdout
    assert "RAN" in probe.splitlines()
    cmd = shape.format("x=git; $x branch origin/main")
    assert R.git_history_refusal(cmd), cmd
    assert _gate(member_repo, cmd) is not None, cmd


def test_two_subshells_keep_their_here_document():
    """``((cd x); cat <<'EOF' ...)`` is two subshells to bash, not
    arithmetic: its body is a here-document, and its apostrophe opens
    nothing."""
    for cmd in ("((cd .); cat <<'EOF'\nit's\nEOF\n)\necho RAN",
                "((cat <<\\EOF); (true))\nit's\nEOF\necho RAN"):
        assert (["echo", "RAN"], ()) in _walk(cmd), cmd
        out = subprocess.run(["bash", "-c", cmd], capture_output=True,
                             text=True).stdout
        assert out.splitlines()[-1] == "RAN", cmd
    assert ["cat"] in [w for w, _ in _walk("((x=1<<2)); cat <<'EOF'\nit's\nEOF")]


def test_a_continued_line_is_one_line_to_the_reader(member_repo):
    """bash removes a backslash-newline outside single quotes before it
    splits words: ``g\\<newline>it`` is ``git``. The walk kept the newline
    inside the word (measured on 76990aa3b)."""
    assert R.git_history_refusal("g\\\nit branch origin/main")
    assert R.git_history_refusal("x=git; \\\n$x branch origin/main")
    assert (["git", "branch", "origin/main"], ()) in _walk(
        "echo a;\\\ngit branch origin/main")
    assert (["echo", "a\\\nb"], ()) in _walk("echo 'a\\\nb'")


def test_a_delimiter_quote_that_does_not_close_is_no_here_document():
    """bash refuses such a line; the reader reads no body, so every line
    after is read as a command."""
    assert W._heredoc_delimiter("cat <<'EOF\nx\nEOF", 4) is None
    assert W._heredoc_delimiter('cat <<"E\\"F\nx', 4) is None
    assert W._heredoc_delimiter("cat <<$'E\\'F\nx", 4) is None
    assert W._heredoc_delimiter("cat <<'E F'x\n", 4)[:3] == ("E Fx", True, False)
