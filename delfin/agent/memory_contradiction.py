"""When two memories contradict each other: the narrow test, and the scan.

``memory_store`` keeps ONE flat polarity tuple and compares it as a set,
which is the right test for "may I overwrite this?" — any difference in
polarity words is grounds to refuse. It is the WRONG test for "do these two
rules oppose each other?": measured on 5ee7e3011, guarding the tidy fold
with it blocked a legitimate near-duplicate merge ("Run the full gate with
TMPDIR set before pushing a branch." vs "Before pushing a branch run the
full gate, TMPDIR must be set.") because one wording happened to contain
"must" and the other contained no polarity word at all. Opposing needs a
negation on one side and an affirmation on the other; a stray "must" is a
rewording, not a reversal.

So ``opposes`` lives here, next to the markers it reads, and the polarity
helpers the store already owned moved here with it (the store re-exports
them, so every existing importer keeps its name): the store is at its size
ceiling, and these belong to the same question.
"""

from __future__ import annotations

import re

# Words that carry the polarity of a rule. Token SETS cannot encode negation:
# swapping "never" for "always" in a twenty-token sentence leaves ~0.9 of the
# tokens in place, which is far above the merge bar — so the store would file
# the inverse of a rule as the same rule and overwrite the original with it.
# The markers are compared as SETS, not as a single boolean, because a
# sentence can carry several ("never … without …") and losing one of them is
# already a different instruction.
#
# German stays German here on purpose: these match what the USER writes.
_POLARITY_MARKERS: tuple[str, ...] = (
    # negation — English
    "never", "not", "no", "don't", "dont", "cannot", "without",
    # negation — German
    "nie", "niemals", "nicht", "kein", "keine", "keinen", "keiner", "ohne",
    # obligation / affirmation — English
    "always", "must", "only", "every",
    # obligation / affirmation — German
    "immer", "stets", "muss", "nur", "jede", "jeden", "jedes",
)

#: ``_POLARITY_MARKERS`` split by which side of the rule they carry, taken
#: from the comments written above that tuple. A marker added to the flat
#: tuple without being split into one of these two sets is silently never
#: detected; tests/test_a_contradiction_is_flagged_never_fused.py says so.
_NEGATION_MARKERS: frozenset[str] = frozenset({
    "never", "not", "no", "don't", "dont", "cannot", "without",
    "nie", "niemals", "nicht", "kein", "keine", "keinen", "keiner", "ohne",
})
_AFFIRMATION_MARKERS: frozenset[str] = frozenset({
    "always", "must", "only", "every", "immer", "stets", "muss", "nur",
    "jede", "jeden", "jedes",
})


def _polarity_signature(text: str) -> frozenset[str]:
    """The polarity-bearing words in ``text``, as a set.

    Word-boundary matched on the normalised text so ``nicht`` does not fire
    inside ``Nichtmetall`` and ``no`` does not fire inside ``node``.
    """
    from .memory_store import _normalise_text

    normalised = _normalise_text(text)
    found = set()
    for marker in _POLARITY_MARKERS:
        if re.search(rf"(?<!\w){re.escape(marker)}(?!\w)", normalised):
            found.add(marker)
    return frozenset(found)


def _inverts_polarity(a: str, b: str) -> bool:
    """True when two texts do not carry the same polarity words.

    A merge REPLACES the stored body, so two rules that differ only in their
    polarity words are the two rules the store must never collapse into one.
    """
    return _polarity_signature(a) != _polarity_signature(b)


def _polarity_sides(text: str) -> tuple[frozenset[str], frozenset[str]]:
    """The negation words and the affirmation words in ``text``."""
    sig = _polarity_signature(text)
    return (sig & _NEGATION_MARKERS, sig & _AFFIRMATION_MARKERS)


def opposes(a: str, b: str) -> bool:
    """True when two texts give OPPOSITE directions, not merely different words.

    One side must carry a negation and the other an affirmation: "always run
    the gate" against "never run the gate". Two rewordings of one rule, or a
    rule with no polarity word at all, do not oppose — which is what keeps this
    usable as a merge guard, where a false positive silently costs the user a
    dedup they were relying on.
    """
    neg_a, aff_a = _polarity_sides(a)
    neg_b, aff_b = _polarity_sides(b)
    return bool((neg_a and aff_b) or (neg_b and aff_a))


#: The line ``memory_tidy.apply`` writes between two folded bodies. It is the
#: only mark a fused entry carries, so it is what the fused scan splits on.
_SEAM_LINE = "---"


def _seam_halves(body: str) -> list[str]:
    """One memory body, split at the seam ``memory_tidy.apply`` writes.

    Returns one part per section; more than one means the file was folded from
    two notes. Splitting on a line that is exactly ``---`` rather than on the
    literal seam string also survives a fold written by an older build or by
    hand. A body that genuinely carries a markdown rule splits too — which
    costs nothing here, because a split only matters when the two halves then
    prove to be near-identical AND polarity-inverted, which is the fused
    contradiction and nothing else.
    """
    parts: list[str] = []
    current: list[str] = []
    for line in body.splitlines():
        if line.strip() == _SEAM_LINE:
            parts.append("\n".join(current).strip())
            current = []
        else:
            current.append(line)
    parts.append("\n".join(current).strip())
    return [p for p in parts if p]


def contradiction_pairs(items, *, threshold: float | None = None) -> list[dict]:
    """Which of these memories contradict each other, and which fused itself.

    Input: ``[{"id", "type", "body", "age"}, ...]`` — deliberately a plain
    record, not a repo root, because the same scan has to answer about the
    project store, the user store, and an arbitrary directory ``memory_tidy``
    was pointed at. ``age`` is whatever the caller can vouch for as "when this
    was written" and decides only which note is named the newer one.

    Output, one dict per finding:

    ``kind="pair"``   two live entries, same type, body-Jaccard at or above the
                      merge bar, and polarity-opposed;
    ``kind="fused"``  one entry that already carries two opposing rules, built
                      by the old ``memory tidy --apply`` that had no guard.

    Measured on ``5ee7e3011``: a store written through ``save_typed_memory``
    held one contradiction pair at similarity 0.80, none flagged. Then
    ``memory tidy --apply`` folded that very pair, because its own pairing had
    no polarity guard, leaving one file stating "Always run the full gate before
    pushing…" and "Never run the full gate before pushing…" in one body, and the
    number of VISIBLE contradictions went from 1 to 0.

    Entries of different types are never paired: the store does not merge across
    a type either, and the type is a classification, not noise.
    """
    from .memory_store import _jaccard, _merge_similarity_threshold

    threshold = (_merge_similarity_threshold()
                 if threshold is None else threshold)
    live = [i for i in (items or []) if i.get("id") and i.get("body")]

    def fused(entry) -> dict | None:
        """This entry's seam halves, if they are one contradicted rule."""
        halves = _seam_halves(entry["body"])
        for x in range(len(halves)):
            for y in range(x + 1, len(halves)):
                sim = _jaccard(halves[x], halves[y])
                if sim >= threshold and opposes(halves[x], halves[y]):
                    return {"kind": "fused", "ids": [entry["id"]],
                            "similarity": sim, "halves": len(halves)}
        return None

    out: list[dict] = []
    for i, a in enumerate(live):
        hit = fused(a)
        if hit is not None:
            out.append(hit)
        for b in live[i + 1:]:
            if a.get("type") != b.get("type"):
                continue
            sim = _jaccard(a["body"], b["body"])
            if sim < threshold or not opposes(a["body"], b["body"]):
                continue
            # Equal stamps mean the store cannot order the two at all, and
            # naming one the newer of a CONTRADICTION is the strongest possible
            # reading of that name — it says which rule the person means now.
            # prompt_loader takes the same position at recall (it shows both
            # notes and says they share a timestamp) rather than let file order
            # decide, so the audit declines to decide too.
            can_order = a.get("age", 0) != b.get("age", 0)
            winner, loser = ((a, b) if a.get("age", 0) > b.get("age", 0)
                             else (b, a))
            out.append({"kind": "pair", "ids": [a["id"], b["id"]],
                        "similarity": sim,
                        "newer": winner["id"] if can_order else "",
                        "older": loser["id"] if can_order else ""})
    return out


def opposed_field(opposed: list[dict]) -> str:
    """The ``contradicts:`` frontmatter value naming the opposed notes.

    File names, comma-separated, each run through the same one-line sanitizer
    as the other provenance fields — a file name is store-generated, but the
    value ends up in frontmatter that every later reader parses, so it gets the
    same treatment as everything else that lands there.
    """
    from .memory_store import _one_line_value

    names = [_one_line_value(r.get("file", "")) for r in opposed]
    return ", ".join(n for n in names if n)[:400]


__all__ = [
    "_AFFIRMATION_MARKERS", "_NEGATION_MARKERS", "_POLARITY_MARKERS",
    "_SEAM_LINE", "_inverts_polarity", "_polarity_sides",
    "_polarity_signature", "_seam_halves", "contradiction_pairs", "opposes",
    "opposed_field",
]
