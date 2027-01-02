"""Every check reads the same git subcommand past git's global options.

Before one reader, eight checks each walked the words between ``git`` and
its subcommand with their own option list (measured 2027-01-02 on main
93d247963): ``git --config-env core.pager=X switch main`` read as the
subcommand ``core.pager=X`` in the shell-word parser, and ``git
--attr-source HEAD switch main`` as ``HEAD`` in every reader, so the
shared-checkout guard and the held-path guard did not see the branch
switch at all. The table below is what git 2.43 itself runs for each line
(``git help git``; spellings in ``delfin/agent/git_global_options.py``), and
every reader must give that answer.

The protected client's own copy (``api_client._git_subcommand``) waits for a
patch that needs the owner's approval; its row is a strict xfail, so the
patch landing turns it into a failure that says "drop the mark".
"""
from __future__ import annotations

import re
from pathlib import Path

import pytest

from delfin.agent import git_global_options as G

ROOT = Path(__file__).resolve().parents[1]

#: (words after ``git``, the subcommand git runs, "" for none).
LINES = [
    ("--config-env core.pager=X switch main", "switch"),
    ("--config-env=core.pager=X switch main", "switch"),
    ("--attr-source HEAD switch main", "switch"),
    ("--attr-source=HEAD switch main", "switch"),
    ("--shallow-file x switch main", "switch"),
    ("--super-prefix sub/ switch main", "switch"),
    ("-C d --no-pager switch main", "switch"),
    ("-P --literal-pathspecs -c a=b --git-dir=.git --work-tree=. switch main",
     "switch"),
    ("--namespace ns --git-dir .git --work-tree . switch main", "switch"),
    ("--exec-path=/x switch main", "switch"),
    ("-C -x switch main", "switch"),
    # git prints its program directory and exits: nothing runs.
    ("--exec-path x switch main", ""),
    ("--list-cmds=main switch main", ""),
    # `git --help switch` is `git help switch`.
    ("--help switch main", "help"),
    ("-v switch main", "version"),
]

_IDS = [line for line, _ in LINES]


def _shell_words(rest):
    from delfin.agent.shell_words import _git_subcommand
    return _git_subcommand(rest)


def _patch_targets(rest):
    from delfin.agent.patch_targets import _git_subcommand
    return _git_subcommand(rest)


def _reversibility(rest):
    from delfin.agent.reversibility import _global_config
    at = _global_config(rest)[1]
    return G.COMMAND_OPTIONS.get(rest[at], rest[at]) if at < len(rest) else ""


def _held_git(rest):
    from delfin.agent.held_git import _git_call
    call = _git_call(["git"] + rest, "/w")
    return call[1] if call else "(not a verb it reads)"


def _shared_checkout(rest):
    from delfin.agent.shared_checkout import _moves
    moved = _moves(["git"] + rest, Path("/w"))
    return moved[1].split()[0] if moved else "(no move)"


def _api_client(rest):
    from delfin.agent.api_client import _git_subcommand
    return _git_subcommand(rest)


def _expected_for(site, sub):
    """What *site* answers when git runs *sub*: the two guards answer only
    for the verbs they read."""
    if site is _held_git:
        from delfin.agent.held_git import _VERBS
        return sub if sub in _VERBS else "(not a verb it reads)"
    if site is _shared_checkout:
        return sub if sub in ("switch", "checkout") else "(no move)"
    return sub


SITES = [_shell_words, _patch_targets, _reversibility, _held_git,
         _shared_checkout]


@pytest.mark.parametrize("site", SITES, ids=lambda f: f.__name__.lstrip("_"))
@pytest.mark.parametrize("line,sub", LINES, ids=_IDS)
def test_every_reader_names_the_subcommand_git_runs(site, line, sub):
    rest = line.split()
    assert site(rest) == _expected_for(site, sub), line


@pytest.mark.parametrize("line,sub", LINES, ids=_IDS)
def test_the_one_reader_names_the_subcommand_git_runs(line, sub):
    assert G.git_subcommand_at(line.split())[0] == sub


@pytest.mark.xfail(strict=True, reason="api_client is protected: the patch "
                   "night-sec/gitopts-one-reader-api_client.patch moves "
                   "_git_subcommand onto the one reader; drop this mark "
                   "when it lands")
def test_the_protected_client_reads_the_same_subcommand():
    wrong = [line for line, sub in LINES
             if _api_client(line.split()) != sub]
    assert not wrong, wrong


def test_a_moved_work_tree_is_seen_past_every_option():
    """``patch_targets._git_tree`` reads ``-C`` and ``--work-tree`` among
    the same options: an option it did not know ended its walk early and
    hid the tree the write goes to."""
    from delfin.agent.patch_targets import _git_tree
    base = Path("/w")
    for line in ("--attr-source HEAD --work-tree /t switch main",
                 "--config-env core.pager=X --work-tree /t switch main",
                 "--shallow-file x -C /t switch main"):
        tree, _moved = _git_tree(line.split(), base, None)
        assert tree == Path("/t"), line


#: Modules that still spell the option list themselves: the regular
#: expression grammar of the deny list (to read LONG_VALUE_NAMES once the
#: open grammar change lands) and the protected client (patch pending).
_NOT_YET = {"delfin/agent/shell_deny.py", "delfin/agent/swarm/policy.py",
            "delfin/agent/api_client.py",
            "delfin/agent/git_global_options.py"}


def test_no_other_module_keeps_its_own_list_of_git_options():
    """A second list is how the readers came to differ. Three or more of the
    value options spelled as string literals in one module is a list."""
    spelled = [re.escape(f'"{o}"') for o in sorted(G.VALUE_OPTIONS)
               if o.startswith("--")]
    pattern = re.compile("|".join(spelled))
    found = []
    for path in sorted((ROOT / "delfin" / "agent").rglob("*.py")):
        rel = path.relative_to(ROOT).as_posix()
        if rel in _NOT_YET:
            continue
        hits = set(pattern.findall(path.read_text(encoding="utf-8")))
        if len(hits) >= 3:
            found.append((rel, sorted(hits)))
    assert not found, found
