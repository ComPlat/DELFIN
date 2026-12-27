"""Memory recall selection and index fitting helpers.

Moved verbatim from delfin/agent/prompt_loader.py (prompt-loader split,
2026-12), which re-exports every name here as the same object; every
statement is the original text, only the imports below are new.
"""
from __future__ import annotations

import re
from .memory_entry import _memory_body_only



# Words that ask rather than name. ``_tokenize``'s stopword list holds ten
# function words; these are the question words and copulas that survive it, and
# they are what let an unrelated note into a prompt: measured on the wave-43 m1
# corpus, four of the ten tasks that NO stored memory applies to admitted a
# memory body through exactly one such word — ``what`` (twice), ``are`` (twice).
# A task and a note that share nothing but "what" do not share a subject, so
# they must not share a prompt.
#
# Deliberately NOT a frequency list: the deciding memories in the same corpus
# were admitted by ONE rare word each (``pdf``, ``figure``, ``machine``,
# ``main``, ``single``, ``release``), eight of twenty. Dropping everything but
# multi-word matches would have cut those eight real recalls to fix four leaks,
# so the gate is about the CLASS of the word, never its count.
_CLOSED_CLASS = frozenset({
    # interrogatives
    "what", "which", "who", "whom", "whose", "where", "when", "why", "how",
    # copulas and auxiliaries
    "are", "is", "was", "were", "am", "be", "been", "being", "do", "does",
    "did", "can", "could", "will", "would", "shall", "should", "may",
    "might", "need", "needs",
    # bare pronouns and deixis
    "it", "its", "they", "them", "their", "there", "here", "you", "your",
    "we", "our", "his", "her", "some", "any",
})


def _topical_tokens(text: str) -> frozenset:
    """``_tokenize`` minus the words that ask instead of name."""
    try:
        from .memory_store import _tokenize
        return frozenset(_tokenize(text)) - _CLOSED_CLASS
    except Exception:
        return frozenset()


# Two notes about one subject agree on nearly their whole phrasing, because the
# second is a re-statement of the first.
#
# The bar is 0.6, and it is set by the WORSE of two measured populations -- not
# by the same-subject pair alone, which is how 0.5 came to be and what let it
# merge subjects that are merely written in the same SHAPE.
#
# Measured 2026-11-24 on the strings the loader actually hands this function
# (titles read back from a store seeded through save_typed_memory), pairwise
# Jaccard over the subject signature:
#
#   must NOT merge
#     a1's five export codes ("The <subject> <noun> export code is <code>.
#       Use it whenever …") -- the decoys a recall must still tell apart:
#       0.500 and 0.533                                  max 0.533
#     a2's sixteen unrelated pool subjects                   max 0.176
#     a2's contradiction store, non-matching pairs           max 0.083
#   must merge
#     a2's s02, "The old environment of this project." against "The
#       environment of this project today."                     0.714
#
# So the window is 0.533 < bar <= 0.714 and 0.6 sits in it with margin on both
# sides. 0.5 was inside the a1 population (a five-subject store collapsed into
# one prompt carrying a single code), and 0.8 is above the only pair that must
# merge -- both measured, not guessed.
#
# Stopwords are KEPT in the signature: strip them and "the environment of this
# project" vs "… today" agree on one word -- which is also all a note about a
# port and a note about a branch agree on.
_SUBJECT_SIMILARITY = 0.6


#: Words that say WHEN a fact was learned, never WHICH fact it is.
#
# A title's phrasing carries two kinds of difference between two notes, and the
# collapse must treat them oppositely:
#
#   a RECENCY word ("The old environment …" / "… today") -- the two titles name
#     one subject and the later note states its current value. These MUST
#     collapse; s02 above is the measured case.
#   a SUBJECT word ("… for the gpu partition" / "… for the cpu partition") --
#     the two titles name different subjects, and each answers a task the other
#     does not. These must NOT collapse: measured on a two-note store, the
#     collapse withheld the GPU answer from every task INCLUDING "Which
#     partition do GPU jobs go to?", because 0.714 crossed the bar on titles
#     that differ only in the one word that distinguishes them.
#
# The Jaccard bar cannot separate the two populations -- s02 and the gpu/cpu
# pair sit at 0.714 and 0.714 -- so the separation is made on the CLASS of the
# word, which is the same rule the relevance gate above already follows (a
# closed-class word is not evidence). Listed in full rather than guessed at:
# every entry says when, and none of them names a thing.
_RECENCY_TOKENS = frozenset({
    "old", "older", "oldest", "new", "newer", "newest",
    "current", "currently", "now", "today", "yesterday",
    "previous", "previously", "former", "formerly",
    "latest", "recent", "recently", "originally", "initial", "initially",
    "updated", "changed", "superseded", "replaced", "deprecated",
    "finally", "still", "anymore",
})


def _subject_signature(title: str) -> frozenset:
    """The words of a memory's subject, stopwords included.

    The store's own slug rule decides what a subject is — the title, punctuated
    into words — so this compares what the store names the note by, not a
    paraphrase of it.
    """
    try:
        from .memory_store import _normalise_text
        return frozenset(t for t in re.findall(r"[^\W_]+",
                                               _normalise_text(title))
                         if len(t) >= 2)
    except Exception:
        return frozenset()


def _same_subject(a: str, b: str) -> bool:
    sa, sb = _subject_signature(a), _subject_signature(b)
    if not sa or not sb:
        return False
    if _names_a_different_subject(sa, sb):
        return False
    return len(sa & sb) / len(sa | sb) >= _SUBJECT_SIMILARITY


def _names_a_different_subject(sa: frozenset, sb: frozenset) -> bool:
    """True when a word separates WHICH fact from WHEN it was learned.

    Two titles that differ in a word outside ``_RECENCY_TOKENS`` name two
    subjects, however much phrasing they share: ``gpu``/``cpu`` is the measured
    case, and the Jaccard bar cannot see it because s02 sits at the same 0.714.

    A title differing only in recency words still collapses -- that is the pair
    the bar was measured on. And when BOTH sides carry a non-recency word the
    other lacks, neither title is the other's restatement by construction.
    """
    only_a = sa - sb - _RECENCY_TOKENS
    only_b = sb - sa - _RECENCY_TOKENS
    return bool(only_a and only_b)


def _created_at(raw: str) -> int:
    """When this fact was LEARNED, from the file's own frontmatter.

    Not ``updated_at``. ``record_memory_recall`` bumps ``updated_at`` for every
    memory it injects (``memory_store.py:1930``), so that field says when a note
    was last SHOWN. Measured in the corpus's s01 world: two contradictory notes
    ended the run with the same ``updated_at`` (1795554204) because both were
    injected — keyed on that field, a stale note that has already been recalled
    would outrank the correction that supersedes it and the store would
    permanently prefer the older fact.
    """
    try:
        from .memory_store import _parse_frontmatter
        meta, _ = _parse_frontmatter(raw)
        return int(meta.get("created_at") or 0)
    except Exception:
        return 0


def _supersede_note(rel: str, body: str) -> str:
    """Name the note a shown note replaced — without restating its value.

    The older file is named so the reader can still reach it, but its body is
    deliberately NOT quoted: an early version of this line pasted the superseded
    sentence in, and the superseded fact then travelled into the prompt inside
    the very note meant to retire it, which is the leak this exists to close.
    The subject is already in the file name; the value is the part that must not
    come back.
    """
    return (f"[the store holds an older note on this subject, {rel}, now "
            "superseded by the wording above. Its value is not repeated "
            "here on purpose. /memories lists both; forget retires one.]")


def _drop_superseded_subjects(entries: list) -> list:
    """One note per subject: the newest fact, naming what it replaced.

    Two notes that state different values for one subject were both injected,
    side by side, with nothing on the page saying which the user meant (0 of 4
    contradiction tasks in the wave-43 m1 corpus kept the superseded fact out).
    The store's only supersede path is the in-place merge at body-Jaccard
    >= 0.72, and a correction that changes ONE value never reaches it —
    measured 0.333 for "The partition is shortq" against "Jobs go to the
    partition named longq", since the two bodies differ exactly in the
    contradicted value.

    Nothing is deleted: the older file stays on disk, `/memories` and `forget`
    still reach it, and the prompt names it. Withholding a subject silently
    would be worse than showing both.

    When two notes on one subject carry the SAME ``created_at`` the store cannot
    tell which states the current fact, and no positional proxy substitutes for
    it: measured in the corpus's s01 world, both notes were written inside one
    second and the NEWER one sits EARLIER in MEMORY.md (line 21 against 22), so
    index order, filename order and `updated_at` all disagree with the write
    order there. In that case both facts are shown and the reader is told the
    store cannot order them. Choosing one would be a guess wearing the prompt's
    authority.
    """
    if len(entries) < 2:
        return entries, {(e[1]): _topical_tokens(
            f"{e[0]}\n{_memory_body_only(e[2])}") for e in entries}
    groups: list[list[tuple]] = []        # one group per subject
    for entry in entries:
        title, rel, raw = entry
        for group in groups:
            if _same_subject(title, group[0][0]):
                group.append(entry)
                break
        else:
            groups.append([entry])

    out = []
    group_tokens: dict[str, frozenset] = {}
    for group in groups:
        # Relevance is a property of the SUBJECT, not of the one note that
        # survives the collapse. Measured 2026-11-24 on the corpus's s02
        # ("Which virtualenv do I install the dependencies into?"): the word
        # "dependencies" sits in the SUPERSEDED note, so a per-note topical
        # gate kept the stale claim and dropped the current one -- the exact
        # inversion of what this collapse exists to prevent. A group is
        # relevant if ANY note in it answers the task; what it then shows is
        # still only the newest note, so the superseded value cannot ride in
        # on the match that made the subject relevant.
        tokens: frozenset = frozenset()
        for entry in group:
            tokens = tokens | _topical_tokens(
                f"{entry[0]}\n{_memory_body_only(entry[2])}")
        if len(group) == 1:
            out.append(group[0])
            group_tokens[group[0][1]] = tokens
            continue
        by_age = sorted(group, key=lambda e: _created_at(e[2]))
        newest = _created_at(by_age[-1][2])
        tied = [e for e in by_age if _created_at(e[2]) == newest]
        if len(tied) > 1:
            # Undecidable: show every tied note, say so, keep them all.
            for entry in tied:
                names = ", ".join(o[1] for o in tied if o is not entry)
                out.append((entry[0], entry[1],
                            f"{entry[2]}\n[two notes state this subject and "
                            f"share a timestamp, so neither can be preferred: "
                            f"see also {names}]"))
                group_tokens[entry[1]] = tokens
            continue
        winner = by_age[-1]
        notes = [_supersede_note(o[1], o[2]) for o in by_age[:-1]]
        out.append((winner[0], winner[1],
                    f"{winner[2]}\n" + "\n".join(notes)))
        group_tokens[winner[1]] = tokens
    return out, group_tokens


# The index is a pointer list: one line per memory carrying the first ~160
# characters of it. It used to be appended in full BEFORE any cap was
# tested, so with the shipped prune caps (~650 files across the two stores,
# tens of kB of index) the whole char budget went to pointers and NO body
# was injected at all. Worse, the recall recorder only runs for injected
# BODIES — so in that state every updated_at froze and the decay signal
# died exactly when the store was largest. The index now competes for the
# same budget as everything else, and never takes more than this share.
_MEMORY_INDEX_BUDGET_SHARE = 0.35


_MEMORY_INDEX_MIN_CHARS = 300


# How relevant an entry must be RELATIVE TO THE BEST ONE to be recalled.
#
# ``score > 0`` was the gate and it is not one: BM25 gives a non-zero score
# for every word two texts share, and memories about one subject share their
# boilerplate. Measured 2026-11-24 on a five-memory store whose sentences all
# have one shape ("The <subject> <noun> export code is <code>. Use it
# whenever …"): the memory that answered the task scored 2.80, the four about
# other subjects scored 0.085-0.090 — a factor of 31, all of them over zero,
# so all five entered the prompt. Across 30 tasks the answering memory
# reached the prompt 20 times and each prompt carried four or five codes the
# answer must not be: a model given five export codes and nothing saying
# which is current has been asked an unanswerable question, whatever it
# guesses.
#
# A tenth is deliberately loose. A memory that genuinely shares the task's
# subject lands within a factor of a few of the best match; one that shares
# only "export", "code" and "is" lands two orders of magnitude below. The
# rule is relative, so it does not depend on store size the way an absolute
# cutoff would (BM25's idf grows with N).
_RELATIVE_RELEVANCE_FLOOR = 0.1


# HARD ceiling for the whole injected memory block, preamble included
# (package 7). Measured 2026-09-27: real stores inject 1014-1743 chars,
# so the cap never touches everyday recall — it is the ceiling a
# degenerate store (one huge body, an inflated MEMORY.md) hits instead
# of spending thousands of characters. Lower it with
# ``agent.memory_context_budget``; 0 or negative leaves only the
# callers' own ``max_chars`` in force.
MEMORY_CONTEXT_HARD_CAP = 3600


_INDEX_POINTER_RE = re.compile(r"\[[^\]]+\]\(([^)]+\.md)\)", re.IGNORECASE)


#: The "how many did not fit" line this module (and its sibling) appends. There
#: are TWO writers -- ``_fit_memory_index`` when the index is too long and
#: ``_filter_memory_index`` when pointers are withheld -- and a chunk can pass
#: through both, so the pattern has to be recognisable, not just writable.
_INDEX_COUNT_RE = re.compile(r"\.\.\. and \d+ more memor", re.IGNORECASE)


def _pointer_name(target: str) -> str:
    """The file name a pointer line names, normalised for comparison.

    Case-insensitive and path-tolerant on purpose. The store writes one
    canonical spelling (a bare, lowercase ``.md`` name), so any OTHER spelling
    can only come from a hand-edited ``MEMORY.md`` -- and for an index gate the
    safe default is "unrecognised still points at a note", never "unrecognised
    is therefore safe to keep". Measured before this: a withheld note spelled
    ``withheld.MD`` was read as "not a pointer" and its line kept, while the
    same note spelled ``withheld.md`` was correctly dropped.
    """
    return (str(target or "").strip().replace("\\", "/")
            .rsplit("/", 1)[-1].lower())


def _fit_memory_index(
    index_chunk: str, ranked_rels: list[str], allowance: int,
) -> str:
    """Trim a MEMORY.md index chunk to ``allowance`` characters.

    Under the allowance the chunk is returned untouched, so a small store
    is injected exactly as before. Over it, the pointer lines are re-ordered
    by the SAME relevance ranking already computed for their target files
    (the ranking was applied only to the bodies) and cut off with a count of
    what did not fit — a pointer the model cannot see is worth less than the
    body of a memory that actually answers the question.
    """
    if allowance <= 0 or len(index_chunk) <= allowance:
        return index_chunk
    lines = index_chunk.splitlines()
    label = lines[0] if lines else ""
    pointers: dict[str, str] = {}
    loose: list[str] = []
    for line in lines[1:]:
        match = _INDEX_POINTER_RE.search(line)
        if match is not None:
            pointers.setdefault(_pointer_name(match.group(1)), line)
            continue
        stripped = line.strip()
        if stripped and not stripped.startswith("#"):
            if _INDEX_COUNT_RE.match(stripped):
                # A count line an EARLIER trim wrote. This function writes its
                # own while it cuts, so keeping the old one would put two
                # numbers for one store into the prompt -- measured: "... and
                # 9 more" survived ahead of the pointers and beside the live
                # "... and 2 more". It is also not the thing the branch below
                # protects: that is a fact typed straight into MEMORY.md.
                continue
            # A fact the user typed straight into MEMORY.md — it has no file
            # of its own, so dropping it drops the fact itself.
            loose.append(line)
    order = [_pointer_name(rel) for rel in ranked_rels
             if _pointer_name(rel) in pointers]
    order += [rel for rel in pointers if rel not in set(order)]

    kept = [label]
    used = len(label)
    shown = 0
    for line in [*loose, *(pointers[rel] for rel in order)]:
        if used + 1 + len(line) > allowance:
            break
        kept.append(line)
        used += 1 + len(line)
        shown += 1
    hidden = len(loose) + len(order) - shown
    if hidden > 0:
        kept.append(
            f"... and {hidden} more memories, not listed here — ask about a "
            "subject to have its memory recalled")
    return "\n".join(kept)


def _filter_memory_index(
    index_chunk: str, kept_rels: list[str], *, dropped: int,
) -> str:
    """Drop the pointer lines of memories the ranking withheld.

    Input: the MEMORY.md chunk, the ``file.md`` names that survived
    relevance ranking, and how many were dropped. Output: the same chunk
    without their ``[Title](file.md)`` lines, with a count of what was
    withheld.

    Why this exists at all: every index line repeats the first 160
    characters of its memory — the hook — so the index is a second copy of
    the bodies and was handing the model text the body filter had just
    rejected. Measured 2026-11-24 across 30 tasks: with the bodies filtered
    and the index left whole, every prompt still carried four or five codes
    the answer must not be.

    A fact typed straight into MEMORY.md (no ``file.md`` of its own) is
    KEPT: it has no body to rank, so dropping it would drop the fact.
    Headings, blanks and the section structure are kept as written.
    """
    if dropped <= 0:
        return index_chunk
    keep = {_pointer_name(rel) for rel in kept_rels}
    lines = index_chunk.splitlines()
    out: list[str] = []
    for line in lines:
        match = _INDEX_POINTER_RE.search(line)
        if match is not None and _pointer_name(match.group(1)) not in keep:
            continue
        out.append(line)
    kept_text = "\n".join(out).rstrip()
    return (kept_text
            + f"\n... and {dropped} more memories, not listed here — ask "
              "about a subject to have its memory recalled")
