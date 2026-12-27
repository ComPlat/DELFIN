"""A wrapper option with a separate value does not hide the program it runs.

``_command_words`` dropped a wrapper's options one word at a time, so the
value of ``env -u FOO``, ``timeout -s KILL`` or ``xargs -I {}`` became the
program name. Every rule reading the program then missed it: the plain
``scancel 4712`` and ``git reflog expire --all`` were refused, the same
commands behind such a wrapper ran without a word.
"""

from __future__ import annotations

import pytest

from delfin.agent import reversibility as R
from delfin.agent.shell_words import _command_words

WRAPPED = [
    "env -u FOO {}",
    "timeout -s KILL 10 {}",
    "timeout --kill-after 5 10 {}",
    "xargs -I {{}} {}",
    "sudo -u bob {}",
    "nice -n 5 {}",
    "/usr/bin/env -u FOO {}",
]


@pytest.mark.parametrize("shape", WRAPPED)
def test_the_program_is_the_real_one(shape):
    assert _command_words(shape.format("ls x")) == [["ls", "x"]]


@pytest.mark.parametrize("shape", WRAPPED)
def test_a_foreign_job_cancel_behind_a_wrapper_is_still_seen(shape):
    assert R.foreign_job_cancels("scancel 4712", []) == ["scancel 4712"]
    assert R.foreign_job_cancels(shape.format("scancel 4712"), []) != []


@pytest.mark.parametrize("shape", WRAPPED)
def test_a_reflog_expire_behind_a_wrapper_is_still_refused(shape):
    assert R.git_history_refusal("git reflog expire --all")
    assert R.git_history_refusal(shape.format("git reflog expire --all"))


def test_an_attached_only_xargs_option_leaves_the_command():
    # GNU xargs -i takes its value attached (-i{}) or not at all.
    assert _command_words("xargs -i scancel {}") == [["scancel", "{}"]]
