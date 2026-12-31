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
    command of its own and leaves a placeholder in its word."""
    assert _command_words("git branch '--format=%(refname)' origin/main") == [
        ["git", "branch", "--format=%(refname)", "origin/main"]]
    assert _command_words("$(echo git) branch origin/main") == [
        ["`...`", "branch", "origin/main"], ["echo", "git"]]
    assert _command_words("echo '$(git push -f)'") == [
        ["echo", "$(git push -f)"]]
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
