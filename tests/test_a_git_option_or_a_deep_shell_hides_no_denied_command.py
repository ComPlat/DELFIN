"""A git option before the verb, or a shell nested past the bound, hides no
denied command.

Two holes, measured on main 8385e6de4 against all four tiers (the agent's
deny list, the swarm member's patterns, the member's bash gate and the
agent's bash gate):

* git's own options before the subcommand. The deny patterns read ``git``
  and the verb as adjacent words, so ``git -p reset --hard``, ``git
  --no-pager branch -D x`` and ``git --work-tree=. clean -fdx`` passed every
  tier while the plain spelling was refused. The patterns now read past
  git's options with the one grammar ``shell_deny.git_options`` (the one
  the member patterns already used, ``swarm.policy._GIT_OPTS``). The bypass
  floor ``api_client._BYPASS_HIGH_RISK_BASH`` read only ``-C``/``-c``
  (``git -p checkout -- f`` passed it); it is a protected file, so that
  hunk is a patch and the test that needs it is a strict xfail.
* shells nested past the deny tier's bound. ``api_client._deny_views``
  opens four layers of ``sh -c``/``eval``; past them the body stayed
  quoted, and a pattern anchored on a command start saw none of it: ``git
  stash``, ``reboot`` and ``secret-tool lookup`` under five layers of
  ``bash -c`` or ``eval`` passed every tier. ``shell_expand.past_the_bound``
  refuses such a command; it reaches the tier through one call in the
  protected ``_deny_views`` (strict xfail until the hunk is in).

Over-blocking is measured too: ``git -p log``, ``git --no-pager diff``,
``git -C sub status`` and ``bash -c "echo hi"`` three and four deep stay
free on every tier.
"""
from __future__ import annotations

import json
import re
import shlex

import _deny_cost as C
import pytest

from delfin.agent import api_client as A
from delfin.agent import shell_deny as D
from delfin.agent import shell_expand as X
from delfin.agent.shell_deny import BASH_DENY_PATTERNS

#: Destructive git verbs the deny list refuses in their plain spelling.
VERBS = [
    "reset --hard", "clean -fd", "clean -f -x", "push --force origin x",
    "push -f origin x", "branch -D x", "branch -d x", "branch --delete x",
    "push origin --delete x", "push origin :x", "tag -d v1",
    "tag --delete v1", "worktree remove w", "stash", "stash drop",
    "stash clear", "commit --author=x -m m", "commit --date=x -m m",
    "update-ref -d refs/heads/x", "filter-branch HEAD", "filter-repo",
]

#: git's global options, each spelling git accepts before the subcommand.
#: ``--exec-path`` without a value prints the path and exits (measured with
#: git: `git --exec-path reset --hard` changes nothing), so it is not one.
OPTIONS = [
    "-p", "-P", "--no-pager", "--paginate", "-C sub", "-Csub", "-c k=v",
    "--git-dir=.git", "--git-dir .git", "--work-tree=.", "--work-tree .",
    "--namespace=n", "--namespace n", "--bare", "--no-replace-objects",
    "--literal-pathspecs", "--no-optional-locks", "--exec-path=/x",
    "-p -C sub", "--no-pager -c a=b --literal-pathspecs",
]

ROWS = [f"git {o} {v}" for v in VERBS for o in OPTIONS]


def nest(cmd: str, depth: int, via: str = "bash") -> str:
    """*cmd* handed *depth* times to ``bash -c`` (or ``eval``), each layer
    quoted with ``shlex.quote`` as a program composing it would."""
    for _ in range(depth):
        cmd = (f"bash -c {shlex.quote(cmd)}" if via == "bash"
               else f"eval {shlex.quote(cmd)}")
    return cmd


#: Commands the deny tier refuses plain, nested five and six layers deep.
DEEP = [nest(c, d, via) for c in ("git stash", "reboot",
                                  "secret-tool lookup k v", "git stash drop")
        for d in (5, 6) for via in ("bash", "eval")]

LEGIT = [
    "git -p log", "git --no-pager diff", "git -C sub status",
    "git -P log --oneline", "git --no-pager show HEAD",
    "git -C sub log --grep=reset", "git --literal-pathspecs status",
    "git -p branch -a", "git -C sub checkout -b new",
    "git --no-pager stash list", "git -C sub diff -- f",
    "git commit -m 'git -p reset --hard is bad'",
    "git --exec-path", nest("echo hi", 3), nest("echo hi", 4),
    nest("git status", 4, "eval"),
]

NEEDS_DENY_VIEWS_HUNK = pytest.mark.xfail(
    strict=True, reason="needs the protected hunk (api_client._deny_views: "
    "`else: yield from _shell_expand.past_the_bound(head)` past the bound)")
NEEDS_FLOOR_HUNK = pytest.mark.xfail(
    strict=True, reason="needs the protected hunk (api_client."
    "_BYPASS_HIGH_RISK_BASH reads git's options through "
    "shell_deny.git_options)")


@pytest.fixture(scope="module")
def tiers(tmp_path_factory):
    """The four tiers, as ``{name: callable(cmd) -> refused?}``."""
    from delfin.agent.swarm import launch
    root = tmp_path_factory.mktemp("tiers")
    repo, home, ws = root / "repo", root / "home", root / "ws"
    (repo / "m1").mkdir(parents=True)
    home.mkdir()
    ws.mkdir()
    m = {"worktree": "m1", "branch": "wave/w1/m1", "role": "builder",
         "owned": ["**"], "permission_mode": "default"}
    path = launch.write_member_settings(m, repo, home=home)
    member_patterns = tuple(json.loads(path.read_text())["kit"]["deny_patterns"])
    agent = A.KitToolPermissions(workspace=str(ws), mode="bypassPermissions",
                                 confirm_callback=None)
    member = A.KitToolPermissions(workspace=str(ws), mode="bypassPermissions",
                                  confirm_callback=None,
                                  bash_deny_patterns=member_patterns)

    def listed(perms):
        return lambda c: perms.matches_bash_deny(
            A._prose_blanked(c), raw=c) is not None

    def gate(perms, run):
        def call(c):
            mp = pytest.MonkeyPatch()
            if run:
                mp.setenv("DELFIN_SWARM_RUN", "w1")
            else:
                mp.delenv("DELFIN_SWARM_RUN", raising=False)
            try:
                return bool(A._doc_executor._gate_bash_call(
                    "bash", {"command": c}, perms, []))
            finally:
                mp.undo()
        return call

    return {"agent list": listed(agent), "member patterns": listed(member),
            "member gate": gate(member, True), "agent gate": gate(agent, False)}


def _refused_by(patterns, text: str) -> bool:
    return any(re.search(p, text, re.IGNORECASE) for p in patterns)


# -- git's own options --------------------------------------------------------

@pytest.mark.parametrize("verb", VERBS)
def test_the_plain_verb_is_refused(verb):
    assert _refused_by(BASH_DENY_PATTERNS, f"git {verb}"), verb


@pytest.mark.parametrize("cmd", ROWS)
def test_a_git_option_before_the_verb_hides_nothing(cmd):
    assert _refused_by(BASH_DENY_PATTERNS, cmd), cmd


@pytest.mark.parametrize("cmd", [
    "git -p reset --hard", "git --no-pager reset --hard",
    "git --work-tree=. clean -fdx", "git --bare branch -D x",
    "git -P push --force origin x", "git --namespace n tag -d v1",
])
def test_every_tier_refuses_a_verb_behind_an_option(tiers, cmd):
    open_ = [name for name, refused in tiers.items() if not refused(cmd)]
    assert not open_, f"{cmd} passed: {open_}"


@pytest.mark.parametrize("cmd", LEGIT)
def test_a_legit_call_passes_every_tier(tiers, cmd):
    refused = [name for name, r in tiers.items() if r(cmd)]
    assert not refused, f"{cmd} refused by {refused}"


def test_the_member_grammar_is_the_shared_one():
    """One grammar: the member patterns' ``_GIT_OPTS`` is
    ``shell_deny.git_options()``, unchanged from the text it had."""
    from delfin.agent.swarm import policy
    names = "git-dir|work-tree|namespace|exec-path|config-env|super-prefix"
    before = (r"(?:(?:-C|-c)[ \t]+\S+[ \t]+"
              r"|--(?:" + names + r")=\S+[ \t]+"
              r"|--(?:" + names + r")[ \t]+\S+[ \t]+"
              r"|--(?!(?:" + names + r")(?:[=\s\t]))[^\s;|&]+[ \t]+"
              r"|-(?!-)(?![Cc][ \t])[^\s;|&]+[ \t]+)*")
    assert policy._GIT_OPTS == D.git_options() == before
    assert D.GIT_OPTIONS == D.git_options(r"(?<!git)")


@pytest.mark.parametrize("cmd", [
    "git -C git reset --hard", "git -C legit reset --hard",
    "git -C /usr/bin/git reset --hard", "git --git-dir=a/git branch -D x",
])
def test_a_value_that_ends_in_git_is_still_read_through(cmd):
    """The token end that keeps the unanchored patterns linear stops a
    token at a word ending in ``git``; the ``git`` it ends with starts the
    same pattern again, so nothing is lost."""
    assert _refused_by(BASH_DENY_PATTERNS, cmd), cmd


_GIT_SHAPES = (
    lambda n: "git -C " * n,
    lambda n: "git -c k=v " * n,
    lambda n: "git --git-dir x " * n,
    lambda n: "git -p " * n + "x",
    lambda n: "legit -C " * n,
)
_LENGTHS = (500, 1000, 2000)


def _git_patterns():
    return [p for p in BASH_DENY_PATTERNS if D.GIT_OPTIONS in p]


def test_every_git_verb_pattern_reads_the_option_grammar():
    assert len(_git_patterns()) == 15


@pytest.mark.parametrize("make", _GIT_SHAPES)
def test_the_option_grammar_answers_in_linear_time(make):
    texts = [make(n) for n in _LENGTHS]
    for p in _git_patterns():
        slope, points = C.growth_slope(re.compile(p, re.I).search, texts)
        assert slope is None or slope < C.LINEAR_SLOPE_MAX, (p, points)


def test_the_measure_convicts_the_grammar_without_its_token_end():
    """Without ``(?<!git)`` a run of ``git -C`` costs the square of its
    length: the instrument above would see it."""
    p = re.compile(r"git\s+" + D.git_options() + r"reset\s+--hard\b", re.I)
    slope, points = C.growth_slope(p.search, [_GIT_SHAPES[0](n)
                                              for n in _LENGTHS])
    assert slope is not None and slope > C.LINEAR_SLOPE_MAX, points


@NEEDS_FLOOR_HUNK
@pytest.mark.parametrize("cmd", ["git -p checkout -- f",
                                 "git --no-pager restore f",
                                 "git --work-tree=. checkout ."])
def test_the_bypass_floor_reads_past_git_options(cmd):
    assert A._BYPASS_HIGH_RISK_BASH.search(cmd), cmd


@pytest.mark.parametrize("cmd", ["git -C ../git restore .",
                                 "git -C git checkout -- f",
                                 "git -C .git checkout -- f"])
def test_the_bypass_floor_reads_a_value_ending_in_git_from_the_program(cmd):
    """``watcher_floor`` holds one command whose program is in the floor
    (``_BYPASS_HIGH_RISK_BASH.match`` on its words): no later ``git`` to
    start again from, so a value ending in ``git`` must be read through.
    Held on main (the floor read ``-C VALUE``)."""
    assert A._BYPASS_HIGH_RISK_BASH.match(cmd), cmd


@NEEDS_FLOOR_HUNK
@pytest.mark.parametrize("cmd", ["git --git-dir=.git checkout -- f",
                                 "git --git-dir .git restore f",
                                 "git --work-tree=/r/.git checkout ."])
def test_the_bypass_floor_reads_a_long_value_ending_in_git(tiers, cmd):
    assert A._BYPASS_HIGH_RISK_BASH.match(cmd), cmd
    assert tiers["agent gate"](cmd), cmd


@pytest.mark.parametrize("cmd", [
    'git --work-tree="a b" reset --hard',
    "git --git-dir='a b/.git' branch -D x",
    'git "--work-tree=a b" clean -fdx',
    "git --namespace=a\\ b tag -d v1",
    'git --work-tree="a b" -p push --force origin x',
])
def test_an_attached_value_with_a_space_hides_nothing(cmd):
    """A quoted word with a space is one argument, and the deny view shows
    it as ``_``; an option written ``--NAME=VALUE`` keeps its name, or the
    verb after it is not read."""
    views = list(X.deny_views(cmd, cmd))
    assert any(_refused_by(BASH_DENY_PATTERNS, v) for v in views), views


def test_a_quoted_argument_with_a_space_is_still_one_word():
    assert X._passed("git commit --message='git reset --hard' x")[1] == [
        "git", "commit", "--message=_", "x"]
    assert X._passed("echo '--x=a; rm -rf /'")[1] == ["echo", "--x=_"]
    assert X._passed("echo 'a --x=b c'")[1] == ["echo", "_"]


# -- nesting past the bound ---------------------------------------------------

@pytest.mark.parametrize("head", [
    "bash -c 'git stash'", "sh -c x", "eval 'git stash'", "\"bash\" -c x",
    "/bin/sh -c x", "b''ash -c x", "sh",
])
def test_a_command_line_past_the_bound_is_refused(head):
    assert list(X.past_the_bound(head)) == [X.NESTED_PAST_BOUND]
    assert _refused_by(BASH_DENY_PATTERNS, X.NESTED_PAST_BOUND)


@pytest.mark.parametrize("head", ["git status", "echo hi", "ls -la",
                                  "echo 'bash is a shell'"])
def test_a_plain_command_past_the_bound_is_read_as_before(head):
    assert list(X.past_the_bound(head)) == []


def test_a_reading_that_raises_is_refused(monkeypatch):
    def boom(_head):
        raise RuntimeError("x")
    monkeypatch.setattr(X, "_passed", boom)
    assert list(X.past_the_bound("echo hi")) == [X.NESTED_PAST_BOUND]


def test_no_real_command_is_the_refused_text():
    assert "\x00" in X.NESTED_PAST_BOUND
    assert not any(_refused_by(BASH_DENY_PATTERNS[-1:], c) for c in LEGIT)


@pytest.mark.parametrize("cmd", [nest(c, 4, v) for c in ("git stash", "reboot")
                                 for v in ("bash", "eval")])
def test_four_layers_are_still_opened_and_read(tiers, cmd):
    open_ = [name for name, refused in tiers.items() if not refused(cmd)]
    assert not open_, f"{cmd[:60]} passed: {open_}"


@NEEDS_DENY_VIEWS_HUNK
@pytest.mark.parametrize("cmd", DEEP, ids=[f"deep-{i}" for i in range(len(DEEP))])
def test_every_tier_refuses_a_command_nested_past_the_bound(tiers, cmd):
    open_ = [name for name, refused in tiers.items() if not refused(cmd)]
    assert not open_, f"{cmd[:60]} passed: {open_}"
