"""Two content gates decide on what the text SHOWS, whatever the spelling.

``scan_for_unverified_keywords`` fires the unknown-keyword pass only when the
answer contains ORCA block syntax (``%scf``, ``%casscf``, ...), and
``scan_for_unsourced_quantities`` blanks fenced blocks, backtick spans and
blockquotes before it looks for a claim. Both are content gates: they ask what
the text contains, not what a shell would execute.

The land duty flags such a line as "deciding by text alone", because a rule
matched on one spelling is passed by another. For a command gate that is the
alias / ``bash -c`` / path-prefix / env-wrapper problem. For these two the
equivalent question is narrower and it is what these tests ask: does the SAME
ORCA block, written inside every one of those shell spellings, still reach the
gate -- and does prose that merely mentions a keyword stay silent?

Why the split modules are imported inside each test and never at module level:
on the base those modules do not exist. A module-level import turns the whole
file into a COLLECTION error, pytest exits 4, and "it could not run there" is
not a verdict -- the duty says so in as many words. Imported at call time the
base runs a failing TEST on each id instead, which is what "red on the base
for the reason it states" is supposed to mean.
"""

import importlib

import pytest


def _gate(module: str):
    """The split module, or a failure that names what is missing and why."""
    try:
        return importlib.import_module(f"delfin.agent.{module}")
    except ImportError as exc:              # the base state, named not swallowed
        raise AssertionError(
            f"delfin.agent.{module} does not exist on this tree: the guard "
            f"split these tests pin has not happened here ({exc})"
        ) from exc


def _unknown_keyword(kw) -> str:
    """A token absent from the committed ORCA namespace, checked, not assumed.

    Without the premise the detector would be silent for the wrong reason (an
    empty namespace makes it stand down), and the tests below would pass while
    measuring nothing.
    """
    namespace = kw.load_orca_namespace()
    assert namespace, "the committed keyword groundtruth did not load"
    # 3-24 characters, letter-initial: shorter or longer and the detector's
    # own shape filter drops the token before the namespace is consulted, and
    # the test would then pass without measuring the gate.
    token = "ZzNotaKw"
    assert 3 <= len(token) <= 24, "the detector's shape filter would drop this"
    assert token.lower() not in namespace, (
        f"{token} is now a real keyword; this test needs a token that is not")
    return token


#: The same ORCA block, wrapped in each spelling of the same act. The block
#: itself is what the gate reads; the wrapper must not change its verdict.
_ORCA_BLOCK = "%scf\n  {kw} = 5\n"

_SPELLINGS = {
    "plain": "{block}",
    "alias": "alias orca6='orca {block}'",
    "bash -c": "bash -c 'orca {block}'",
    "path prefix": "/usr/bin/orca {block}",
    "env/exec": "env OMP_NUM_THREADS=4 exec orca {block}",
}


@pytest.mark.parametrize("spelling", sorted(_SPELLINGS))
def test_the_orca_block_gate_sees_the_block_inside_every_shell_spelling(spelling):
    """The wrapped block still reaches the gate; other tokens are its business.

    Membership, not equality: a wrapper may legitimately contribute its own
    ``name =`` token (``alias orca6=``, ``env OMP_NUM_THREADS=4``) and the
    detector flags those for the same reason it flags the token under test.
    What matters is that the block inside the spelling is still read.
    """
    kw = _gate("verify_guard_keywords")
    token = _unknown_keyword(kw)
    text = _SPELLINGS[spelling].format(block=_ORCA_BLOCK.format(kw=token))
    fired = [f.keyword for f in kw.scan_for_unverified_keywords(text)]
    assert token in fired, (
        f"the {spelling} spelling of an ORCA block did not reach the "
        f"unknown-keyword pass: {fired!r}")


@pytest.mark.parametrize("spelling", sorted(_SPELLINGS))
def test_prose_without_a_percent_block_is_not_read_as_orca_input(spelling):
    """The control: the same keyword, no ``%block``, so no verdict either way.

    A bare ``%`` (``50 %``) must not count as block syntax either, which is
    the reason the gate matches ``%[A-Za-z]`` and not ``%``.
    """
    kw = _gate("verify_guard_keywords")
    token = _unknown_keyword(kw)
    del spelling                      # the wrapper is the same; the block is gone
    text = ("bash -c 'echo 50 % done'; /usr/bin/orca ran; "
            f"env OMP_NUM_THREADS=4 exec {token} = 5")
    fired = [f.keyword for f in kw.scan_for_unverified_keywords(text)]
    assert fired == [], f"prose without a %block produced {fired!r}"


def test_a_quantity_in_a_fenced_block_is_not_a_claim():
    """Code the answer quoted is not a number the answer asserted."""
    qty = _gate("verify_guard_quantities")
    fenced = "```\nE = -76.42 au\n```\n"
    assert qty.scan_for_unsourced_quantities(fenced) == []
    prose = "The energy is -76.42 au.\n"
    assert [f.quantity for f in qty.scan_for_unsourced_quantities(prose)] == \
        ["-76.42 au"]


@pytest.mark.parametrize("spelling", ["plain", "alias", "bash -c",
                                      "path prefix", "env/exec"])
def test_the_fence_gate_is_not_escaped_by_a_shell_spelling(spelling):
    """A fenced block stays fenced however the surrounding shell is written.

    The fence is what says "this is quoted output"; a wrapper around it must
    not turn quoted output into an asserted number.
    """
    qty = _gate("verify_guard_quantities")
    body = "E = -76.42 au"
    wrapped = {
        "plain": f"```\n{body}\n```\n",
        "alias": f"alias orca6='orca'\n```\n{body}\n```\n",
        "bash -c": f"bash -c 'orca'\n```\n{body}\n```\n",
        "path prefix": f"/usr/bin/orca\n```\n{body}\n```\n",
        "env/exec": f"env OMP_NUM_THREADS=4 exec orca\n```\n{body}\n```\n",
    }[spelling]
    assert qty.scan_for_unsourced_quantities(wrapped) == [], (
        f"the {spelling} wrapper turned a fenced quantity into a claim")
