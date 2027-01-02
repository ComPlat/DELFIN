"""A python snippet must not be read as ORCA-keyword claims.

Red on origin/main for the reason named in each assertion. The field
replay (x-explore-4, re-checked 2026-12-26): an answer showing a real
ORCA ``%scf`` block AND a fenced ```` ```python ```` snippet
(``n_samples = 800`` / ``n_steps = 500``) had BOTH python names flagged
"unknown keyword" — the block put the answer into the ORCA context the
docstring demands, and the assignment scan read through the fence.
Every sibling scanner treats fenced code as presented, not claimed
(verify_guard_quantities._strip_non_claim_regions, verify_guard_claims'
citation scrub); the keyword scan was the one that did not.

The controls pass on main and on the branch: the fake-keyword blocklist
must still fire inside a fence (a hallucinated ORCA keyword is a fake
wherever it appears), a ``key = value`` in prose or backticks next to a
%block must still fire (the content-gate pin), and an unfenced
assignment next to a block is still judged.
"""

import delfin.agent.verify_guard as vg

_FENCED = (
    "Ich habe das Input angepasst:\n"
    "%scf\n  MaxIter 200\nend\n\n"
    "Der Optimizer laeuft mit\n"
    "```python\nn_samples = 800\nn_steps = 500\n```\n"
)


def _fired(text):
    return [(f.keyword, f.reason) for f in vg.scan_for_unverified_keywords(text)]


def test_python_assignments_inside_a_fence_are_not_keyword_claims():
    # Red on main: both names come back as ('unknown').
    assert _fired(_FENCED) == [], (
        "fenced python variables are not ORCA-keyword claims, even in an "
        "answer that also shows a %block")


def test_tilde_fence_is_scrubbed_too():
    text = _FENCED.replace("```python", "~~~python").replace("```", "~~~")
    assert _fired(text) == []


# ---- controls: green on main and on the branch ----

def test_unfenced_assignment_next_to_a_block_is_still_judged():
    # Without the fence the same names ARE presented as keyword=value
    # claims — the unknown pass keeps its existing reach.
    text = _FENCED.replace("```python\n", "").replace("```\n", "")
    fired = [k for k, r in _fired(text) if r == "unknown"]
    assert "n_samples" in fired and "n_steps" in fired


def test_a_fake_keyword_inside_a_fence_still_fires():
    # The blocklist gate is whole-text on purpose (the docstring's high-
    # precision pass): fences hide nothing from it.
    fired = _fired("```\n%casscf\n  nactel 6\nend\n```")
    assert ("nactel", "fake") in fired


def test_backticked_assignment_in_orca_context_still_fires():
    # The content-gate pin: inline code is a claim, fences are not.
    fired = [k for k, _ in _fired("In ORCA gilt `foobarbaz = 5` im %scf-Block.")]
    assert "foobarbaz" in fired


def test_fenced_orca_input_is_still_judged():
    # ORCA input is usually shown fenced: an invented keyword assigned
    # inside a fenced %block is still a claim and must still fire.
    namespace = vg.load_orca_namespace()
    if not namespace or "foobarbaz" in namespace:
        import pytest
        pytest.skip("no ORCA namespace loaded here")
    text = "Das Input:\n```\n%scf\n  foobarbaz = 5\nend\n```\n"
    fired = [k for k, r in _fired(text) if r == "unknown"]
    assert "foobarbaz" in fired
    text = "Das Input:\n```orca\n! B3LYP def2-SVP\n%geom\n  foobarbaz = 5\nend\n```\n"
    assert "foobarbaz" in [k for k, r in _fired(text) if r == "unknown"]


def test_the_fence_scrub_keeps_orca_input_and_blanks_the_rest():
    # Namespace-free control of the boundary the test above needs a
    # loaded ORCA namespace for: a fence holding ORCA input is kept whole,
    # one holding only code is blanked.
    from delfin.agent import verify_guard_keywords as kw
    orca = "```\n%scf\n  foobarbaz = 5\nend\n```"
    code = "```python\nn_samples = 800\nprint(n_samples)\n```"
    scrubbed = kw._scrub_non_orca_fences("A:\n" + orca + "\nB:\n" + code)
    assert orca in scrubbed
    assert "n_samples" not in scrubbed
    assert scrubbed.startswith("A:\n") and "\nB:\n" in scrubbed
