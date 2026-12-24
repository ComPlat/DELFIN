"""One trailer policy for the commits the swarm publishes (package cpl).

The rule, in one sentence: a published commit message carries exactly one
``Co-Authored-By: DELFIN-Agent (<models>) <address>`` line -- the models in
its parentheses are how the writing model stays in the record -- and no
``Agent:`` line.

A member's own commits are not published as they are: the bash commit path
(``api_client._commit_trailer_value``) appends the co-author line and an
``Agent: <run>/<member>`` label, and the land stage squashes the branch into
one message it composes here (:func:`publish_message`). So the land stage
asks two different questions, and this module answers both:

* of the member's commits, only WHO they credit (:func:`coauthor_refusal`):
  a co-author line naming any account but the agent's is refused, while the
  label and a doubled agent line are dropped by the squash, not refused;
* of the message it publishes, the whole rule (:func:`message_refusal`),
  which the composed message must pass before it is pushed.

What lives here:

* :func:`coauthor_line` -- the one line, formatted;
* :func:`line_refusal` / :func:`coauthor_refusal` -- why a co-author line is
  not the agent account's; the NUMBER in the address decides the forge
  credit, not the spelling;
* :func:`message_refusal` -- the whole published-message rule;
* :func:`model_names` -- the models the branch's commits name, so the land
  line can name them all;
* :data:`AGENT_TRAILER_RE` / :func:`has_agent_trailer` -- no ``Agent:``
  trailer is part of the same rule;
* :func:`strip_coauthor` / :func:`publish_message` -- the message a squash
  merge publishes: the text with every co-author and ``Agent:`` line
  dropped, and exactly one co-author line appended.

``.github/ci/pr_hygiene.py`` keeps its own copy of the ``Agent:`` expression
because CI's job checks out ``.github/ci`` alone (ci.yml sparse-checkout) and
cannot import this module; ``tests/test_one_trailer_policy.py`` pins that copy
against :data:`AGENT_TRAILER_RE`, so a drift fails the suite rather than the
PR step.
"""
from __future__ import annotations

import re

#: The agent's name, in the one form the trailer carries it. The model id --
#: or the comma-joined set, the land step's line -- stands in the parentheses.
AGENT_NAME = "DELFIN-Agent"

#: ``Co-Authored-By: Name <addr>`` in a commit message.
COAUTHOR_RE = re.compile(
    r"^\s*Co-Authored-By:\s*(?P<name>[^<]*?)\s*<(?P<addr>[^>]+)>\s*$",
    re.M | re.I)
#: The number a GitHub noreply address carries: ``<id>+<login>@users.noreply``.
ACCOUNT_NUMBER_RE = re.compile(r"^\s*(\d+)\+")
#: An ``Agent: <label>`` trailer -- the second line the commit path once
#: appended. The pattern is the expression CI's ``pr_hygiene.py`` uses
#: verbatim (head-anchored, trailer-block position, a space or tab after the
#: colon); the parity test fails if the two ever disagree.
AGENT_TRAILER_RE = re.compile(r"^Agent:[ \t]", re.M)
#: ``Co-Authored-By: DELFIN-Agent (<model>) <addr>``, the shape that names a
#: model: what the bash executor writes and what the land line must re-take.
MODEL_TRAILER_RE = re.compile(
    r"^\s*Co-Authored-By:\s*DELFIN-Agent\s*\(([^)\n]{1,80})\)\s*<", re.M | re.I)
#: The characters a model name may carry into the published line.
_MODEL_CHARS = re.compile(r"[^A-Za-z0-9._/:+-]")


def coauthor_line(models: "tuple[str, ...] | list[str]", email: str) -> str:
    """The one co-author line: ``Co-Authored-By: DELFIN-Agent (<models>) <addr>``.

    ``models`` empty leaves the parentheses off (a commit whose writer named
    no model). ``email`` is the account the caller already checked
    (``land.coauthor_email``, which answers ``""`` and refuses when none is
    configured); this module reads no settings of its own.
    """
    who = AGENT_NAME + (f" ({', '.join(models)})" if models else "")
    return f"Co-Authored-By: {who} <{email.strip()}>"


def line_refusal(line: str, account: str) -> str:
    """Why one message line is a co-author of someone other than ``account``.

    ``""`` for any line that is not a co-author line, and for one naming the
    agent account. The account number decides: a line spelled for the agent
    with another account's number renders in the forge's history as that
    other account's contribution, so it is refused as such, named by its
    number.
    """
    m = COAUTHOR_RE.match(line)
    if not m:
        return ""
    got = m.group("addr").strip()
    if got.lower() == str(account).strip().lower():
        return ""
    want = ACCOUNT_NUMBER_RE.match(str(account).strip())
    had = ACCOUNT_NUMBER_RE.match(got)
    if want and had and had.group(1) != want.group(1):
        return (f"a Co-Authored-By line carries account number {had.group(1)}, "
                f"not the agent account's {want.group(1)}: {line.strip()[:120]}")
    return ("a Co-Authored-By line is not the DELFIN agent account: "
            f"{line.strip()[:120]}")


def has_agent_trailer(message: str) -> bool:
    """True when ``message`` carries an ``Agent:`` trailer in its trailer block."""
    return bool(AGENT_TRAILER_RE.search(message or ""))


def message_refusal(message: str, account: str) -> str:
    """Why a message to be PUBLISHED breaks the one-attribution rule, or ``""``.

    The rule is about the whole message, which a per-line check cannot see:
    an ``Agent:`` line is not a co-author line at all, and two lines that
    both name the agent account pass line by line although they credit one
    commit twice. CI's ``pr_hygiene.py`` refuses the first on a pull request;
    the land stage asks this of the message it composed before it pushes.

    Absence of a co-author line is NOT refused here: a commit the person wrote
    alone credits nobody else.
    """
    text = message or ""
    trailer = AGENT_TRAILER_RE.search(text)
    if trailer:
        line = text[trailer.start():].splitlines()[0].strip()
        return (f"carries an Agent: trailer ({line[:80]}); it is not part of "
                "a public commit")
    found = len(COAUTHOR_RE.findall(text))
    if found > 1:
        return (f"carries {found} Co-Authored-By lines; exactly one names "
                "the agent")
    return coauthor_refusal(text, account)


def coauthor_refusal(body: str, account: str) -> str:
    """The first co-author line in ``body`` that credits another account, or ``""``.

    What the land stage asks of a member's commits before it squashes them:
    who they credit, line by line. An ``Agent:`` label and a second line
    naming the agent account are not refused here -- the squash drops both
    and :func:`publish_message` appends the one line -- because every member
    commit made through the bash commit path carries the label.
    """
    for match in COAUTHOR_RE.finditer(body or ""):
        why = line_refusal(match.group(0), account)
        if why:
            return why
    return ""


def model_names(body: str) -> list[str]:
    """The models the commits in ``body`` name in their agent trailer, in order.

    Each name is cut to the characters a model id uses, so a commit message
    cannot write a second trailer, a newline or an address through it.
    """
    out: list[str] = []
    for m in MODEL_TRAILER_RE.finditer(body or ""):
        for name in m.group(1).split(","):
            name = _MODEL_CHARS.sub("", name.strip())[:60]
            if name and name not in out:
                out.append(name)
    return out[:6]


def strip_coauthor(text: str) -> str:
    """``text`` with every co-author line dropped, trimmed.

    Every trailer of the kind is DROPPED, not carried: one line is the whole
    of the attribution, and it is the one :func:`publish_message` appends.
    """
    return re.sub(r"^\s*Co-Authored-By:.*$\n?", "", text or "",
                  flags=re.M | re.I).strip()


def strip_agent_trailer(text: str) -> str:
    """``text`` with every ``Agent:`` line dropped.

    The line is not a co-author line, so :func:`strip_coauthor` does not touch
    it, and a composer that stripped only the co-author lines would publish a
    message its OWN :func:`message_refusal` refuses. Any text the caller did
    not write itself -- a body, a subject list, a branch's commit messages --
    can carry one, so the composer drops it rather than trusting its input.
    """
    return re.sub(r"^[ \t]*Agent:.*$\n?", "", text or "", flags=re.M)


def publish_message(text: str, models: "tuple[str, ...] | list[str]",
                    email: str) -> str:
    """The message a squash merge publishes: ``text`` without its co-author
    lines or any ``Agent:`` line, and exactly one co-author line appended --
    the definition the land stage calls.

    The result is a message :func:`message_refusal` accepts: composing the
    published message and checking it are the same rule, so a composer that
    emitted something the checker refuses would put every land through a
    publish-then-refuse cycle.
    """
    body = strip_agent_trailer(strip_coauthor(text))
    return f"{body}\n\n{coauthor_line(models, email)}"
