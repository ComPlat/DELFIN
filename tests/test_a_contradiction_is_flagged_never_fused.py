"""A contradiction is flagged and never fused into one entry.

Measured on ``5ee7e3011`` with ``scratch/measure_memory.py`` (13 write events
over 7 subjects; a directed set built from defects this repository already
records, not a sample of real stores):

    before tidy : 11 entries, 0 duplicate pairs, 1 CONTRADICTION PAIR at
                  similarity 0.80, 0 flagged
    after tidy  :  7 entries, 0 contradiction pairs, 1 FUSED FILE carrying
                  both "always" and "never"

The write path is the first half. ``_save_typed_memory_unlocked`` finds a
candidate above the merge bar, sees the polarity differ, and ``continue``-s
(memory_store.py:1549). Falling through to the new-memory branch is deliberate —
an agent must not overwrite the user's wording, and two rules that differ only
in their polarity words are the two rules the store must never collapse into
one. But nothing then records that the two files disagree, so the store holds
both rules and no listing shows why.

``memory tidy`` is the second half and the worse one. ``propose`` pairs notes on
the same 0.72 body-Jaccard bar with NO polarity guard (memory_tidy.py:354), so
the pair the write path was careful not to merge is exactly the pair tidy
folds: ``apply`` seam-joins both bodies into the kept file. One entry then
states "Always run the full gate before pushing a branch to the remote" and
"Never run the full gate before pushing a branch to the remote" in one body. As
a single entry it is invisible to every pairwise contradiction scan — the write
path's and this package's own scorer alike.

The polarity test is the store's own ``_inverts_polarity``, the primitive
``knowledge.contradicts`` already uses: set-equality over the polarity words,
not a boolean, so "never … without …" keeps both.

Two choices in how these tests are written, because both are easy to get wrong:

* The tidy cases place their notes directly in the store directory. Writing an
  Always/Never pair through ``save_typed_memory`` leaves two files, and writing
  a same-polarity pair leaves ONE — the write path has already merged it, so
  tidy sees a single note and proposes nothing. That made the first draft of the
  near-duplicate control red on the baseline for a reason it does not name.
* The fused-entry detector reads the seam ``apply`` writes, rather than
  scanning a body for both a negation and an affirmation. "Only run the fast
  suite, not the slow one" is one coherent rule carrying both kinds of word;
  a lexical both-sides test flags it. Comparing the two halves of the seam
  compares exactly the pair that was joined.
"""

from __future__ import annotations

import time
from pathlib import Path

import pytest

ALWAYS = ("Whether to run the full gate before pushing.",
          "Always run the full gate before pushing a branch to the remote.")
NEVER = ("Whether to run the full gate before pushing.",
         "Never run the full gate before pushing a branch to the remote.")
RESTATED = ("Whether to run the full gate before pushing.",
            "Always run the full gate before pushing a branch out to the "
            "remote.")
# One coherent rule that carries an affirmation ("only") AND a negation
# ("not"). The control that keeps the fused-entry detector from being a lexical
# both-sides test: flagging this would make the report noise.
COHERENT = ("Whether to run the slow suite.",
            "Only run the fast suite, not the slow one.")
# The keep-older near-duplicate pair memory_tidy's own test uses.
GATE_A = "Run the gate before pushing."
GATE_B = "Before pushing, run the gate."

NOW = int(time.time())
DAY = 86400


@pytest.fixture
def root(tmp_path, monkeypatch):
    """A project with its store under a temp DELFIN_STATE.

    The state root is redirected before anything touches the store, so no test
    here can read or write the real ``~/.delfin``.
    """
    monkeypatch.setenv("DELFIN_STATE", str(tmp_path / "state"))
    project = tmp_path / "project"
    (project / "pack" / "shared").mkdir(parents=True)
    (project / "pack" / "agents").mkdir()
    return project


def _store(root):
    from delfin.agent import memory_store as ms
    base = ms._delfin_memory_dir(root)
    base.mkdir(parents=True, exist_ok=True)
    return base


def _write_through_store(root, *pairs):
    """Write memories the way the product does (``save_typed_memory``)."""
    from delfin.agent import memory_store as ms
    for title, body in pairs:
        ms.save_typed_memory(f"{title}\n{body}", repo_root=root, title=title,
                             memory_type="feedback", source="user")
    return root


def _place(store_dir, name, body, *, age_days=0, slug=None):
    """Put one note in the store directly, bypassing write-path dedup.

    ``updated_at`` is spaced so "which of two notes is older" has one answer:
    two writes in the same second carry the same stamp. ``slug`` overrides the
    frontmatter ``name:`` separately from the file stem, because the product
    writes pairs that share a name and differ only in their file name.
    """
    stamp = NOW - age_days * DAY
    path = store_dir / f"feedback_{name}.md"
    path.write_text(
        "---\n"
        f"name: {slug or name}\n"
        "description: the gate rule\n"
        f"created_at: {stamp}\n"
        f"updated_at: {stamp}\n"
        "use_count: 3\n"
        "source: user\n"
        "metadata:\n"
        "  type: feedback\n"
        "---\n\n"
        f"{body}\n", encoding="utf-8")
    return path


def _notes(root):
    from delfin.agent import memory_store as ms
    base = ms._delfin_memory_dir(root)
    out = {}
    if not base.is_dir():
        return out
    for f in sorted(base.glob("*.md")):
        if f.name == "MEMORY.md":
            continue
        _meta, body = ms._parse_frontmatter(f.read_text(encoding="utf-8"))
        out[f.name] = body
    return out


def _proposal(store_dir, root):
    from delfin.agent import memory_tidy as tidy
    return tidy.propose(store_dir, repo_root=root)


# ------------------------------------------------------------- primitive ----
def test_opposing_needs_a_negation_on_one_side_and_an_affirmation_on_other():
    """The guard's own boundary, because a merge guard's false positive is silent.

    RED for the first draft of the guard, which reused ``_inverts_polarity``:
    that test is set-equality on the polarity words — right for "may I
    overwrite this?" and wrong for "do these oppose?" — and it blocked the
    near-duplicate merge
    ``test_two_near_duplicates_are_proposed_for_merging`` pins, because one
    wording there says "must" and the other says no polarity word at all.

    The last case is the one that makes this fail-able rather than decorative:
    a marker added to ``_POLARITY_MARKERS`` without being split into one of the
    two side-sets is silently never detected, and this says so.
    """
    from delfin.agent.memory_store import (
        _AFFIRMATION_MARKERS, _NEGATION_MARKERS, _POLARITY_MARKERS, opposes)

    assert opposes("Always run the full gate before pushing.",
                   "Never run the full gate before pushing.")
    assert opposes("Niemals das volle Gate laufen lassen.",
                   "Immer das volle Gate laufen lassen."), "German stays German"
    # Controls: rewordings, not reversals. A guard that flags these costs the
    # user a dedup, and nothing would ever say so.
    assert not opposes("Run the full gate with TMPDIR set before pushing.",
                       "Before pushing run the full gate, TMPDIR must be set.")
    assert not opposes("Run the gate before pushing.",
                       "Before pushing, run the gate.")
    assert not opposes("Only run the fast suite, not the slow one.",
                       "Run the fast suite and skip the slow one."), (
        "one rule carrying both kinds of word against a rewording of it")
    assert (_NEGATION_MARKERS | _AFFIRMATION_MARKERS) == frozenset(
        _POLARITY_MARKERS), (
        "a polarity marker that belongs to neither side-set can never be "
        "matched by opposes() — split it when you add one")


# ---------------------------------------------------------------- write ----
def test_a_corrected_rule_is_flagged_as_a_contradiction(root):
    """The newer note names the older one it contradicts.

    RED on the baseline: the write refuses to merge and files a second note
    with no record that the two disagree, so no listing or audit can tell a
    deliberate correction from an accident. GREEN after: the newer file carries
    ``contradicts: <older file>``.

    The assertion that decides is the FIELD, not the file count — the count is
    already 2 on the baseline, so asserting only that would prove nothing.
    """
    from delfin.agent import memory_store as ms
    _write_through_store(root, ALWAYS, NEVER)
    notes = _notes(root)
    assert len(notes) == 2, "two rules that disagree must not overwrite"

    newer = [n for n, b in notes.items() if "Never" in b]
    older = [n for n, b in notes.items() if "Always" in b]
    meta, _ = ms._parse_frontmatter(
        (ms._delfin_memory_dir(root) / newer[0]).read_text(encoding="utf-8"))
    assert meta.get("contradicts") == older[0], (
        "the store must record which note this one corrects, not merely hold "
        "both: " + repr(meta))


def test_a_restated_rule_still_merges_and_stays_unflagged(root):
    """Control, green before AND after: a restatement is not a contradiction.

    Without this, the test above could be passed by flagging every second write.
    Same subject, same polarity, similarity above the merge bar: still ONE file,
    and no contradiction field on it.
    """
    from delfin.agent import memory_store as ms
    _write_through_store(root, ALWAYS, RESTATED)
    notes = _notes(root)
    assert len(notes) == 1, f"a restatement must merge, got {list(notes)}"

    name, = notes
    meta, _ = ms._parse_frontmatter(
        (ms._delfin_memory_dir(root) / name).read_text(encoding="utf-8"))
    assert not meta.get("contradicts"), (
        "folding two wordings of one rule is not a contradiction")


# ---------------------------------------------------------------- tidy -----
def test_tidy_never_merges_two_rules_that_disagree(root):
    """The measured defect: tidy folded the pair the write path refused.

    RED on the baseline: ``propose`` returns one merge for the Always/Never
    pair (similarity 0.8 >= 0.72) and no contradiction is reported anywhere.
    GREEN after: no merge, one reported contradiction.
    """
    base = _store(root)
    _place(base, "gate-always", ALWAYS[1], age_days=4)
    _place(base, "gate-never", NEVER[1], age_days=1)

    proposal = _proposal(base, root)
    assert not proposal.merges, (
        "a polarity-inverted pair must never be folded — the result states "
        "both rules in one body: " + proposal.render())
    assert len(proposal.contradictions) == 1, (
        "skipping the merge silently would only move the blindness: the "
        "disagreement has to reach the reader")


def test_applying_tidy_leaves_the_two_rules_in_separate_files(root):
    """Through ``apply``: nothing fuses, both rules stay readable.

    "Nothing was deleted" is the assertion that cannot fail here — tidy never
    deletes. The one that can fail is the SHAPE of the kept file: it must not
    carry both rules, which is exactly what the baseline produced.
    """
    from delfin.agent import memory_tidy as tidy
    base = _store(root)
    _place(base, "gate-always", ALWAYS[1], age_days=4)
    _place(base, "gate-never", NEVER[1], age_days=1)
    tidy.apply(_proposal(base, root))

    notes = _notes(root)
    assert len(notes) == 2, f"both notes must survive: {list(notes)}"
    for name, body in notes.items():
        assert not ("Always" in body and "Never" in body), (
            f"{name} states both rules — the fused form every pairwise "
            "detector is blind to")


def test_a_fused_entry_left_by_an_older_tidy_is_reported(root):
    """Recovery: a store already damaged by the old behaviour is surfaced.

    On the fixed tree no NEW fused file can arise, so the only way to exercise
    the detector is to put one there — built with the exact seam ``apply``
    writes, which is also what makes this read like real damage rather than a
    hypothetical.

    The control is inside the same assertion: COHERENT carries "only" and
    "not" and must not be flagged.
    """
    from delfin.agent import memory_tidy as tidy
    base = _store(root)
    victim = _place(base, "gate-always", ALWAYS[1], age_days=4)
    _place(base, "gate-never", NEVER[1], age_days=1)
    _place(base, "slow-suite", COHERENT[1], age_days=2)
    victim.write_text(
        victim.read_text(encoding="utf-8").rstrip("\n")
        + "\n\n---\n\n" + NEVER[1] + "\n", encoding="utf-8")

    proposal = tidy.propose(base, repo_root=root)
    fused = [c for c in proposal.contradictions if c.kind == "fused"]
    assert [c.notes[0].name for c in fused] == ["gate-always"], (
        "the already-fused file must be reported as one file holding two "
        "opposing rules, got: " + repr([(c.kind, [n.name for n in c.notes])
                                        for c in proposal.contradictions]))
    named = " ".join(n.name for c in proposal.contradictions for n in c.notes)
    assert "slow-suite" not in named, (
        '"Only run the fast suite, not the slow one" is one coherent rule; '
        "flagging it would make the report noise")
    # The fold must not be proposed on top of the report: reporting a pair and
    # then merging it is the failure this guard exists to stop.
    assert not [m for m in proposal.merges
                if {m.keep.name, m.drop.name} == {"gate-always", "gate-never"}]


def test_the_report_shows_the_contradiction_to_the_reader(root):
    """A proposal is read by a person before anything is applied.

    The second assertion is the legibility defect found in the first after-fix
    report: two notes written under one title share a slug, so the pair printed
    as "X vs X" with "newer: X" — technically true and useless, because the
    reader cannot tell which file to open. The report must separate them.
    """
    base = _store(root)
    # Both files carry the SAME frontmatter name: that is what the product
    # writes when a second note lands under an existing title — it keeps the
    # slug and disambiguates the file. Labelling by name alone is therefore the
    # real case, not a contrived one.
    _place(base, "gate-always", ALWAYS[1], age_days=4, slug="gate-rule")
    _place(base, "gate-never", NEVER[1], age_days=1, slug="gate-rule")
    text = _proposal(base, root).render()
    assert "contradic" in text.lower(), text
    line = next(l for l in text.splitlines() if "  vs  " in l)
    assert "gate-rule  vs  gate-rule" not in line, (
        f"the two notes must be told apart, got: {line!r}")
    left, right = (p.strip() for p in line.split("  vs  ", 1))
    assert left and right and left != right, (
        f"the two notes must be told apart, got: {line!r}")
    assert "gate-never.md" in line, (
        f"naming the file is what makes it openable, got: {line!r}")
    assert "nothing to apply" in text.lower(), (
        "a reader must not think --apply settles a disagreement")


def test_two_notes_written_in_one_second_are_not_ordered(root):
    """No "newer" when the store cannot tell — saying so beats guessing.

    Two writes in the same second carry the same ``created_at``, which is the
    normal case for a session that corrects itself. ``prompt_loader`` already
    refuses to prefer one note at recall in that case; the audit has to hold the
    same line, because "newer: X" beside a contradiction reads as "X is what the
    person means now" — the strongest claim the field can carry. The old
    ``>=`` comparison made whichever note was scanned first the winner, and that
    is file order wearing the authority of a verdict.
    """
    base = _store(root)
    _place(base, "gate-always", ALWAYS[1])
    _place(base, "gate-never", NEVER[1])
    proposal = _proposal(base, root)
    assert len(proposal.contradictions) == 1
    assert proposal.contradictions[0].newer == "", (
        "equal timestamps must not produce a winner")
    assert "neither can be preferred" in proposal.render()


def test_a_true_near_duplicate_is_still_offered_for_merging(root):
    """Control, green before AND after: the guard narrows nothing else.

    The keep-older merge this module exists for (its own
    ``test_the_older_note_is_kept_and_the_newer_folded_into_it``) must still be
    proposed. A "fix" that simply stopped merging would pass every test above.
    """
    base = _store(root)
    _place(base, "gate-a", GATE_A, age_days=4)
    _place(base, "gate-b", GATE_B, age_days=1)

    proposal = _proposal(base, root)
    assert len(proposal.merges) == 1, (
        "a true near-duplicate must still be offered: " + proposal.render())
    assert proposal.merges[0].keep.name == "gate-a", (
        "keep-older is this module's own recorded decision")
    assert not getattr(proposal, "contradictions", [])


# ------------------------------------------------------- product routes ----
def test_cli_memory_tidy_reports_the_contradiction(root, capsys):
    """The report reaches the person through the command they type.

    ``delfin-agent memory tidy --workspace <ws>`` is the documented route to
    the proposal (cli.cmd_memory). RED on the baseline: the command prints a
    merge for the Always/Never pair and never mentions a contradiction.
    """
    from delfin.agent import cli as agent_cli
    base = _store(root)
    _place(base, "gate-always", ALWAYS[1], age_days=4)
    _place(base, "gate-never", NEVER[1], age_days=1)

    rc = agent_cli.main(["memory", "tidy", "--workspace", str(root)])
    out = capsys.readouterr().out
    assert rc == 0, out
    assert "contradict" in out.lower(), out
    assert "1 to merge" not in out, (
        "the CLI proposed folding the contradictory pair: " + out)


def test_the_recall_block_tells_the_model_the_two_rules_disagree(
        root, tmp_path, monkeypatch):
    """A reader of the recalled memories sees WHY two rules stand apart.

    The write path stamped ``contradicts:`` into frontmatter; without a
    reader it is a value nothing reads. The recall block that the model
    actually receives must carry the note, or the two opposing rules arrive
    as two unrelated facts (the measured defect: a store holding both
    looked exactly like a store holding two facts).
    """
    from delfin.agent import memory_store as ms
    from delfin.agent.prompt_loader import PromptLoader
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    _write_through_store(root, ALWAYS, NEVER)

    out = PromptLoader(root)._load_external_memory_context()
    assert "contradict" in out.lower(), (
        "the recall block never says the two rules disagree: " + out[:600])
    assert "which one still holds" in out.lower() or "ask the person" in out.lower()


# ------------------------------------------------------------- boundaries ----

def test_a_seam_halves_at_the_threshold_is_flagged_as_fused():
    """The fused-entry detector includes the merge bar itself.

    ``memory_tidy.propose`` pairs at ``sim >= threshold``; the seam scan that
    reports an already-fused entry uses the same bar.  A body whose two halves
    sit exactly ON the bar (all words shared but one polarity word, which is
    the shape ``apply`` writes) is the hardest case to notice, so it is pinned
    at the boundary rather than above it.
    """
    from delfin.agent.memory_contradiction import contradiction_pairs
    from delfin.agent.memory_store import _jaccard

    body = "Never alpha beta\n---\nalways alpha beta"
    halves = body.split("\n---\n")
    sim = _jaccard(halves[0], halves[1])
    got = contradiction_pairs(
        [{"id": "x", "type": "feedback", "body": body, "age": 0}],
        threshold=sim)
    assert [c["kind"] for c in got] == ["fused"], got
    assert got[0]["ids"] == ["x"]


def test_a_pair_at_the_threshold_is_flagged():
    """Two notes whose similarity is exactly the bar are a contradiction pair."""
    from delfin.agent.memory_contradiction import contradiction_pairs
    from delfin.agent.memory_store import _jaccard

    a = "never alpha beta"
    b = "always alpha beta"
    sim = _jaccard(a, b)
    got = contradiction_pairs(
        [{"id": "a", "type": "feedback", "body": a, "age": 2},
         {"id": "b", "type": "feedback", "body": b, "age": 1}],
        threshold=sim)
    assert [c["kind"] for c in got] == ["pair"], got
    assert set(got[0]["ids"]) == {"a", "b"}
