"""A near pair that shares no identical top-level statement is still found.

The census's documented near-duplicate test is the multiset share over the
union AND the symmetric sequence ratio. The prefilter this replaces anchored a
near pair on a top-level statement whose document frequency stayed under
``RARE_BLOCK_DF``, so a function whose body is ONE top-level statement could
never be paired with a near-identical copy of itself: the single block differs
between the copies, so neither one anchors the pair and the two are never
compared.

Measured on the two bodies below: 80 vs 83 normalised tokens, share 0.9639,
symmetric ratio 0.9816 -- both clear the documented thresholds -- and
zero shared top-level blocks, which is exactly why the old anchor dropped them.
"""
from __future__ import annotations

import textwrap
from pathlib import Path

from delfin.agent.dup_census import census

_BODY = '''
def {name}(items, limit):
    for item in items:
        if item is None:
            continue
        size = len(item)
        if size > limit:
            continue
        width = size * 2
        height = width + 1
        if height > limit:
            width = height
        labels = [str(entry) for entry in item]
        joined = ",".join(labels)
        total = size + width + height
        keep = joined + str(total)
        yield keep, width, height, total
'''

#: One extra statement inside the single top-level loop. The pair stays
#: near-identical, but no top-level statement is shared, so a statement
#: frequency anchor has nothing to hold on to.
_BODY_COPY = _BODY.replace(
    "        yield keep, width, height, total",
    "        yield keep, width, height, total\n        yield size")


def _tree(tmp_path: Path, files: dict[str, str]) -> Path:
    """Write *files* (relative path -> source text) under a fresh package."""
    root = tmp_path / "seeded"
    for rel, text in files.items():
        target = root / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text(textwrap.dedent(text), encoding="utf-8")
    return root


def test_a_near_pair_without_a_shared_statement_is_still_found(tmp_path):
    files = {
        "delfin/alpha.py": _BODY.format(name="walk_a"),
        "delfin/beta.py": _BODY_COPY.format(name="walk_b"),
    }
    found = census(_tree(tmp_path, files))
    members = [member for cluster in found.clusters.values()
               for member in cluster.members]
    assert any("walk_a" in member for member in members), (
        "the pair is missing: the two bodies are near-identical (share 0.96, "
        "ratio 0.98) but share no identical top-level statement, so a "
        "statement-frequency anchor never reaches them")
    assert any("walk_b" in member for member in members), (
        "the second member of the near pair was not compared")


def test_a_near_pair_is_found_and_unrelated_code_is_not(tmp_path):
    """Both directions in one run: the near pair in, unrelated code out.

    The second half is the control, and it is kept in the same test on purpose:
    measured on its own it passes on any tree, so as a test id of its own it
    would report green on the base and measure nothing. Its assertion only has
    meaning beside the positive one, on the same census result.
    """
    files = {
        "delfin/alpha.py": _BODY.format(name="walk_a"),
        "delfin/beta.py": _BODY_COPY.format(name="walk_b"),
        "delfin/gamma.py": '''
def tally(records):
    """Sum the weights of the records that are still open."""
    total = 0
    for record in records:
        if record.get("state") != "open":
            continue
        total += record.get("weight", 0)
    return total
''',
    }
    found = census(_tree(tmp_path, files))
    members = [member for cluster in found.clusters.values()
               for member in cluster.members]
    assert any("walk_a" in member for member in members), (
        "the near pair is missing, so the control below proves nothing")
    assert any("walk_b" in member for member in members), (
        "the second member of the near pair was not compared")
    assert not any("tally" in member for member in members), (
        "unrelated code was reported as a clone")
