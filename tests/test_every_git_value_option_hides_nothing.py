"""Every git option that takes a value is refused when it hides a clone.

`_GIT_VALUE_OPTS` exists because an option between `git` and the subcommand
makes the two words the deny patterns look for non-adjacent. Drop one entry and
that spelling clones a repository while the deny layer sees only an option.
Each case below is the same command with a different option in front of it, so
a missing entry fails the case that names it and no other.
"""

from __future__ import annotations

import re

import pytest

from delfin.agent.swarm.policy import deny_patterns_for


#: The role that owns the member-wide deny list. `deny_patterns_for` refuses an
#: unknown role, so this is not free text.
ROLE = "builder"

#: git's global options that take a value. Written out HERE, not imported from
#: the module under test: a case parametrized over the product's own tuple loses
#: the case for exactly the entry a mutation drops, and the mutation survives a
#: passing suite. Measured -- this file passed with `super-prefix` dropped until
#: the list stopped coming from the product.
VALUE_OPTIONS = ("git-dir", "work-tree", "namespace", "exec-path",
                 "config-env", "super-prefix")

#: The command a member would type after the option: the same words the deny
#: list refuses on their own, so a failing case points at the option alone.
SUBCOMMAND = "clone u d"


def _refused(command: str) -> bool:
    """Whether a member would be refused this command, using the product's list."""
    return any(re.search(pattern, command) for pattern in deny_patterns_for(ROLE))


@pytest.mark.parametrize("option", VALUE_OPTIONS)
def test_a_value_option_does_not_hide_a_clone(option):
    joined = f"git --{option}=value {SUBCOMMAND}"
    assert _refused(joined), (
        f"`--{option}=value` before a clone was allowed; if this option was "
        f"removed from the product's value-option tuple, it now hides the subcommand")


@pytest.mark.parametrize("option", VALUE_OPTIONS)
def test_a_value_option_separated_by_a_space_does_not_hide_a_clone(option):
    separated = f"git --{option} value {SUBCOMMAND}"
    assert _refused(separated), (
        f"`--{option} value` before a clone was allowed: the value stands "
        f"where the subcommand would be")


def test_the_control_a_plain_clone_is_refused():
    """The premise: without an option in front, the clone is refused anyway."""
    assert _refused(f"git {SUBCOMMAND}")


def test_the_control_a_mention_is_still_allowed():
    """The other direction: a command that only MENTIONS a git verb is not one."""
    assert not _refused('grep -rn "git clone" docs/')
