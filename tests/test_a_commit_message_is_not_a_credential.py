"""A commit message is shown, not withheld as a credential.

Measured on the terminal agent: every ``git commit`` whose message carried
a ``Co-Authored-By:`` trailer was drawn as "<redacted: looks like a
credential>" in the tool line and in the approval dialog. The credential
pattern (``cli_approve._CRED_KEY``) held ``auth`` as a bare substring, so
``Co-Authored-By`` and ``--author`` matched it, and the person was asked
to approve a command they could not read.

``auth`` is now a word of its own. Every surface draws commands through
``cli_approve.redact`` (the tool line, the dialog body, its one-row
subtitle, the argument line), so each is checked here; the neighbours
that carry a real secret stay withheld.
"""
from __future__ import annotations

import pytest

from delfin.agent import cli_approve as ca
from delfin.agent import repl_render as rr

WITHHELD = "<redacted"

COMMITS = [
    'git commit -m "Fix add\n\nCo-Authored-By: Ada Lovelace <ada@example.org>"',
    "git commit -m 'Fix add' -m 'Co-authored-by: Ada <ada@example.org>'",
    'git commit --author="Ada <ada@example.org>" -m "Fix add"',
    "git log --author=ada --oneline",
    "git shortlog -sn --no-merges  # authors",
]

#: A real secret in each: the value or the whole line must not be shown.
SECRETS = [
    ('curl -H "Authorization: Bearer sk-live-1234" https://x', "sk-live-1234"),
    ('curl -H "authorization: token sk-live-1234" https://x', "sk-live-1234"),
    ("curl --token sk-live-1234 https://x", "sk-live-1234"),
    ("export BASIC_AUTH=sk-live-1234", "sk-live-1234"),
    ("GITHUB_AUTH=sk-live-1234 gh api user", "sk-live-1234"),
    ("export AUTH_TOKEN=sk-live-1234", "sk-live-1234"),
    ('curl -H "X-Auth-Token: sk-live-1234" https://x', "sk-live-1234"),
    ("export authKey=sk-live-1234", "sk-live-1234"),
    ("tool --auth sk-live-1234", "sk-live-1234"),
    ("export KIT_TOOLBOX_API_KEY=sk-live-1234", "sk-live-1234"),
]


@pytest.mark.parametrize("command", COMMITS)
def test_a_commit_command_is_drawn_whole_on_every_surface(command):
    assert ca.redact(command) == command
    assert WITHHELD not in ca.redact_preview(command)
    assert WITHHELD not in "\n".join(ca.command_lines(command))
    assert WITHHELD not in ca.command_row(command)
    assert WITHHELD not in ca._inline_args({"command": command})
    assert WITHHELD not in ca.redact_args({"command": command})
    line = rr.tool_headline("bash", {"command": command}, width=400)
    assert WITHHELD not in line and "git" in line


@pytest.mark.parametrize("command, secret", SECRETS)
def test_the_neighbours_that_carry_a_secret_are_still_withheld(command,
                                                               secret):
    for shown in (ca.redact(command), ca.redact_preview(command),
                  ca.command_row(command), ca._inline_args({"c": command}),
                  ca.redact_args({"c": command}),
                  rr.tool_headline("bash", {"command": command}, width=400)):
        assert secret not in shown, shown


@pytest.mark.parametrize("key", ["auth", "basic_auth", "Authorization",
                                 "x-auth-token", "AUTH_KEY", "api_key"])
def test_an_argument_named_as_a_credential_is_withheld(key):
    assert ca.redact_args({key: "sk-live-1234"}).count("sk-live-1234") == 0
    assert "sk-live-1234" not in ca._inline_args({key: "sk-live-1234"})


@pytest.mark.parametrize("key", ["author", "authors", "co_authored_by",
                                 "authenticated"])
def test_an_argument_about_authorship_is_shown(key):
    assert "Ada" in ca.redact_args({key: "Ada"})
    assert "Ada" in ca._inline_args({key: "Ada"})
