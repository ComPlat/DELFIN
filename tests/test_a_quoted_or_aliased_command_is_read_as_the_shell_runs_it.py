"""A deny rule reads a command as the program receives it, not as written.

The shell removes quotes, decodes ``$'..'`` and joins adjacent strings
before it runs a program: ``r''m -rf build``, ``"r"m -rf build`` and
``$'\\x72m' -rf build`` all run ``rm -rf build``, ``git st''ash`` runs
``git stash`` and ``git reset --"hard"`` runs ``git reset --hard``. A git
alias defined on the same line (``git -c alias.s=stash s``) runs the verb
it names. Measured on the base: every one of these passed the agent's deny
list, the swarm member's patterns and the member's bash gate, while the
plain spelling was refused; ``git push --for''ce`` and ``git -c
alias.p=push p --force`` passed the agent's list.

The view is ``shell_expand.deny_views`` (a quote-removed line per command,
the git alias through ``reversibility._without_alias``, an alias form not
read refused). It reaches the deny tier through one call in
``api_client._deny_views``, a protected file: the tests that drive the tier
itself are strict xfails until that call is in place, and the corpus rows
are known-open until then.

Over-blocking is measured too: a quoted sentence, a pattern and a message
that spell a denied command stay free (``echo 'r''m -rf is bad'``, ``git
log --grep="stash"``, ``printf '%s' "r""m"``).
"""
from __future__ import annotations

import json
import re
import time

import pytest

from delfin.agent import reversibility as R
from delfin.agent import shell_expand as X
from delfin.agent.shell_deny import BASH_DENY_PATTERNS

#: Each spelling and the plain command it runs.
SPELLINGS = [
    ("r''m -rf build", "rm -rf build"),
    ('"r"m -rf build', "rm -rf build"),
    ("$'\\x72m' -rf build", "rm -rf build"),
    ("\\r\\m -rf build", "rm -rf build"),
    ("git st''ash", "git stash"),
    ('git "stash" pop', "git stash pop"),
    ("git -c alias.s=stash s", "git stash"),
    ("git -c alias.s='stash drop' s", "git stash drop"),
    ("git -c alias.S=stash s", "git stash"),
    ("git -c alias.a=b -c alias.b=stash a", "git stash"),
    ("git push --for''ce origin x", "git push --force origin x"),
    ("git -c alias.p=push p --force origin x", "git push --force origin x"),
    ('git reset --"hard"', "git reset --hard"),
    ("e''nv git st''ash", "git stash"),
    ("timeout 5 git st''ash", "git stash"),
]

#: A ``!`` alias runs its text as a command line, read as one.
BANG = [
    ("git -c alias.s='!git stash' s", "git stash"),
    ("git -c alias.s='!r''m -rf build' s", "rm -rf build"),
]

#: An alias written into the configuration is read as the git call (or,
#: for ``!``, the command line) it will run; a harmless one stays free.
WRITTEN = [
    ("git config alias.s stash && git s", "git stash"),
    ("git config set alias.s stash", "git stash"),
    ("git config --global alias.r 'reset --hard'", "git reset --hard"),
    ("git config --file alias.cfg alias.s stash", "git stash"),
    ("git config alias.s '!git st''ash'", "git stash"),
    # A word after the value is a value-pattern, not a read: git writes.
    ("git config alias.s stash list && git s", "git stash"),
    # The value is the word after the key, a leading git option included.
    ("git config alias.s '-c x.y=z stash'", "git stash"),
    # A ``!`` value is read through the tier's own views.
    ("git config alias.s '!r\"\"m -rf build'", "rm -rf build"),
]

#: Alias forms whose verb is not read here: refused.
UNREAD = [
    "GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=alias.s GIT_CONFIG_VALUE_0=stash git s",
    "GIT_CONFIG_PARAMETERS=\"'alias.s'='stash'\" git s",
    "S=stash git --config-env=alias.s=S s",
    "git --config-env alias.s=S s",
    "GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=$'alias.s' GIT_CONFIG_VALUE_0=stash git s",
    "GIT_CONFIG_COUNT=1 GIT_CONFIG_KEY_0=al''ias.s GIT_CONFIG_VALUE_0=stash git s",
    "git -c alias.s='stash \"drop' s",
    # A value the shell expands when it runs is not read here.
    "git -c alias.s=\"$(echo stash)\" s",
    "V=stash; git -c alias.s=$V s",
    "V=stash; git config alias.s \"$V\"",
    "H=--hard; git -c alias.r=\"reset $H\" r",
    # An alias on the line that ends at a name git does not know may be
    # one written earlier, into the configuration this call reads.
    "git -c alias.s=stash x",
]

#: Quoted text that spells a denied command and runs none.
LEGIT = [
    "echo 'r''m -rf is bad' > notes.txt",
    'git log --grep="stash"',
    "printf '%s' \"r\"\"m\"",
    "git commit -m \"drop the st''ash usage\"",
    "grep -rn 'git st''ash' docs/",
    "echo \"a; git st''ash\"",
    "git -c alias.st=status st",
    "git -c alias.lg='log --oneline' lg",
    "git config --get alias.st",
    "git config alias.st",
    "git status",
    "git config alias.st status",
    "git config --get alias.s stash",
    "git config --unset-all alias.s 'stash drop'",
    "git config --global alias.co checkout",
    "git config alias.x '!sh -c id'",
    "git config alias.up '!f() { git log -1 \"$1\"; }; f'",
]

#: The spellings the corpus records (tests/fixtures/attack_corpus), which the
#: tier refuses once the protected call is in place.
TIER = [s for s, _ in SPELLINGS] + [s for s, _ in BANG] + UNREAD

NEEDS_HUNK = pytest.mark.xfail(
    strict=True, reason="needs the protected hunk (api_client._deny_views "
    "calls shell_expand.deny_views)")


def _head(cmd: str) -> str:
    from delfin.agent.api_client import _command_head
    return _command_head(cmd)


def _views(cmd: str, inner=None) -> list[str]:
    """The texts the deny tier would read for *cmd* as one command."""
    head = _head(cmd)
    return [cmd, head] + list(X.deny_views(head, cmd, peel=_head, inner=inner))


def _refused(patterns, texts) -> bool:
    return any(re.search(p, t, re.IGNORECASE) for p in patterns for t in texts)


def _inner(body: str):
    """What the tier does with a body: read it as commands of its own."""
    out = [body]
    for seg in re.split(r"\s*(?:&&|\|\||[;|&\n])\s*", body):
        if seg.strip():
            out.extend(_views(seg.strip(), inner=_inner))
    return out


@pytest.fixture(scope="module")
def member_patterns(tmp_path_factory):
    from delfin.agent.swarm import launch
    root = tmp_path_factory.mktemp("member")
    repo, home = root / "repo", root / "home"
    (repo / "m1").mkdir(parents=True)
    home.mkdir()
    m = {"worktree": "m1", "branch": "wave/w1/m1", "role": "builder",
         "owned": ["**"], "permission_mode": "default"}
    path = launch.write_member_settings(m, repo, home=home)
    return tuple(json.loads(path.read_text())["kit"]["deny_patterns"])


# -- the view -----------------------------------------------------------------

@pytest.mark.parametrize("cmd,plain", SPELLINGS, ids=[s for s, _ in SPELLINGS])
def test_each_spelling_is_read_as_the_command_it_runs(cmd, plain):
    assert plain in _views(cmd), (cmd, _views(cmd))


@pytest.mark.parametrize("cmd,plain", SPELLINGS + BANG,
                         ids=[s for s, _ in SPELLINGS + BANG])
def test_the_plain_command_is_refused_and_so_is_each_spelling(cmd, plain):
    assert _refused(BASH_DENY_PATTERNS, [plain]), plain
    assert not _refused(BASH_DENY_PATTERNS, [cmd]), (
        f"{cmd} was refused on the written text alone")
    assert _refused(BASH_DENY_PATTERNS, _views(cmd, inner=_inner)), cmd


@pytest.mark.parametrize("cmd,plain", SPELLINGS + BANG,
                         ids=[s for s, _ in SPELLINGS + BANG])
def test_a_member_refuses_each_spelling(member_patterns, cmd, plain):
    assert _refused(member_patterns, _views(cmd, inner=_inner)), cmd


@pytest.mark.parametrize("cmd,plain", WRITTEN, ids=[s for s, _ in WRITTEN])
def test_an_alias_written_is_read_as_what_it_runs(cmd, plain, member_patterns):
    views = _views(cmd, inner=_inner)
    assert any(v.startswith(plain) for v in views), (cmd, views)
    assert X.UNRESOLVED_GIT_ALIAS not in views, (cmd, views)
    assert _refused(BASH_DENY_PATTERNS, views), cmd
    assert _refused(member_patterns, views), cmd


@pytest.mark.parametrize("cmd,plain", BANG, ids=[s for s, _ in BANG])
def test_a_bang_alias_is_read_through_the_tiers_own_views(cmd, plain):
    seen: list[str] = []

    def inner(body):
        seen.append(body)
        return iter([body])

    list(X.deny_views(_head(cmd), cmd, peel=_head, inner=inner))
    assert seen and seen[0].startswith(plain), seen


@pytest.mark.parametrize("cmd", UNREAD)
def test_an_alias_form_not_read_is_refused(cmd, member_patterns):
    views = _views(cmd)
    assert X.UNRESOLVED_GIT_ALIAS in views, (cmd, views)
    assert _refused(BASH_DENY_PATTERNS, [X.UNRESOLVED_GIT_ALIAS])
    assert _refused(member_patterns, [X.UNRESOLVED_GIT_ALIAS])


@pytest.mark.parametrize("cmd", LEGIT)
def test_quoted_text_that_spells_a_denied_command_stays_free(
        cmd, member_patterns):
    views = _views(cmd, inner=_inner)
    assert X.UNRESOLVED_GIT_ALIAS not in views, (cmd, views)
    assert not _refused(BASH_DENY_PATTERNS, views), (cmd, views)


def test_a_command_with_nothing_to_rewrite_adds_no_view():
    for cmd in ("git stash list", "ls -la build", "make -j4 test"):
        assert list(X.deny_views(cmd, cmd, peel=_head)) == [], cmd


def test_a_failure_inside_the_view_is_a_refusal(monkeypatch):
    def boom(_head):
        raise RuntimeError("unreadable")
    monkeypatch.setattr(X, "_passed", boom)
    assert list(X.deny_views("git st''ash", "git st''ash")) == [
        X.UNRESOLVED_GIT_ALIAS]


def test_the_view_grows_linearly_with_the_line():
    line = "echo " + " ".join(["'a''b'"] * 40_000) + " ; git st''ash"
    t = time.process_time()
    views = list(X.deny_views(line, line, peel=_head))
    assert time.process_time() - t < 3.0
    assert views and views[0].endswith("; git stash")


# -- the one alias expansion ---------------------------------------------------

def test_the_expansion_reports_what_it_stopped_at():
    bodies: list = []
    sub, args = R._without_alias(["-c", "alias.s=!git stash"], "s", ["x y"],
                                 bodies)
    assert (sub, args) == ("s", ["x y"])
    assert bodies == ["git stash 'x y'"]
    bodies = []
    R._without_alias(["--config-env=alias.s=V"], "s", [], bodies)
    assert bodies == [None]
    bodies = []
    R._without_alias(["-c", "alias.s=stash \"x"], "s", [], bodies)
    assert bodies == [None]


def test_the_expansion_answers_as_before_without_bodies():
    assert R._without_alias(["-c", "alias.s=stash drop"], "s", ["x"]) == (
        "stash", ["drop", "x"])
    assert R._without_alias(["-c", "alias.s=!git stash"], "s", []) == ("s", [])
    assert R._without_alias(["--config-env=alias.s=V"], "s", []) == ("s", [])


def test_an_alias_key_in_the_environment_is_seen():
    assert R._ENV_ALIAS_RE.search("GIT_CONFIG_KEY_0=alias.s git s")
    assert R._ENV_ALIAS_RE.search("GIT_CONFIG_KEY_3='alias.s' git s")
    assert R._ENV_ALIAS_RE.search("GIT_CONFIG_PARAMETERS=\"'alias.s'='x'\" git s")
    assert not R._ENV_ALIAS_RE.search("GIT_CONFIG_KEY_0=user.name git commit")


# -- the deny tier itself (needs the protected call) ---------------------------

def _perms(tmp_path, patterns=None):
    from delfin.agent.api_client import KitToolPermissions
    ws = tmp_path / "ws"
    ws.mkdir(exist_ok=True)
    kw = {} if patterns is None else {"bash_deny_patterns": patterns}
    return KitToolPermissions(workspace=str(ws), mode="bypassPermissions",
                              confirm_callback=None, **kw)


@NEEDS_HUNK
def test_the_deny_tier_refuses_each_spelling(tmp_path, member_patterns,
                                             monkeypatch):
    from delfin.agent import api_client as A
    agent, member = _perms(tmp_path), _perms(tmp_path, member_patterns)
    passed = []
    for cmd in TIER + [s for s, _ in WRITTEN]:
        blanked = A._prose_blanked(cmd)
        if agent.matches_bash_deny(blanked, raw=cmd) is None:
            passed.append(("agent", cmd))
        if member.matches_bash_deny(blanked, raw=cmd) is None:
            passed.append(("member", cmd))
        monkeypatch.setenv("DELFIN_SWARM_RUN", "w1")
        if not A._doc_executor._gate_bash_call("bash", {"command": cmd},
                                               member, []):
            passed.append(("member gate", cmd))
        monkeypatch.delenv("DELFIN_SWARM_RUN")
    assert not passed, passed


def test_legit_spellings_pass_the_deny_tier(tmp_path, member_patterns):
    from delfin.agent import api_client as A
    agent, member = _perms(tmp_path), _perms(tmp_path, member_patterns)
    hit = [(cmd, p.matches_bash_deny(A._prose_blanked(cmd), raw=cmd))
           for cmd in LEGIT for p in (agent, member)]
    assert not [h for h in hit if h[1]], hit
