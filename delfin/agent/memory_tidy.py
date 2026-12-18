"""Tidy a typed-memory store by proposing, not by sweeping.

Input: a store directory. Output: a proposal — near-duplicate pairs to
fold together, model-written entries nobody has recalled to retire, and
the counts before and after. ``propose`` writes nothing. ``apply``
performs the proposal and never deletes: a retired file is moved to
``<store>/retired/``.

Why a proposal. A store is what the agent learned, and an unsupervised
pass over it can drop a fact without anyone noticing for weeks. The
opposite failure was measured on 2026-09-24: 358 of 371 notes had been
unreachable for months, because their store was keyed to paths that no
longer existed, and that went unnoticed as well. Both directions are
silent, so this one is made visible instead of automatic.

Reused rather than reimplemented: ``_jaccard`` and
``_merge_similarity_threshold`` decide what counts as a near-duplicate,
``list_typed_memories`` supplies the records with their usage and decay
metadata, and ``_AGENT_MEMORY_MAX_AGE_DAYS`` defines disuse. What is new
is when they are applied: merging happens today only as a memory is
WRITTEN, so look-alikes already in a store stay there, and
``prune_memories`` deletes on its own schedule without showing anyone
what it took.

Two rules the proposal never breaks. Memories of different types are not
merged -- the type is a classification, and folding across it loses that.
Memories the USER wrote are never retired: disuse is not a reason to drop
what somebody put there deliberately.
"""

from __future__ import annotations

import time
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Optional

from delfin.agent.memory_store import (
    _AGENT_MEMORY_MAX_AGE_DAYS,
    _jaccard,
    _merge_similarity_threshold,
)
from delfin.agent.memory_contradiction import (
    contradiction_pairs,
    opposes,
)
from delfin.agent import safe_git

#: safe_git codes for "git did not answer" (as opposed to git's own 1/128).
_NO_ANSWER = (safe_git.TIMED_OUT, safe_git.NOT_STARTED, safe_git.MISSING)

#: Written into a folded file between the two bodies, so a later reader
#: can see that two notes became one and where the seam is.
_SEAM = "\n\n---\n\n"

_DAY = 86400


@dataclass
class Note:
    """One memory file, as the proposal sees it."""
    path: Path
    name: str
    type: str
    source: str
    updated_at: int
    body: str
    #: ``<branch>@<commit12>`` where this body was written, or "" for a
    #: file written before the field existed. An empty stamp reads as
    #: landed work: a note whose provenance is unknown is never retired
    #: for it.
    learned_at: str = ""
    #: When the FACT was written. ``updated_at`` above is bumped every time the
    #: note is recalled, so it says when a note was last shown, not when it was
    #: learned — which is why naming the newer half of a contradiction reads
    #: this field instead (see prompt_loader._created_at).
    created_at: int = 0


@dataclass
class Merge:
    keep: Note
    drop: Note
    similarity: float


@dataclass
class Contradiction:
    """Two notes that disagree, or one note that was fused from two.

    Reported and NEVER acted on. Deciding which of "always X" and "never X" the
    person still means needs the person: the store can tell you they conflict
    and which was written later, not which is true. Retiring the older one on
    its own would be an unreviewed edit to what somebody learned — the exact
    failure this module was built to make visible instead of automatic.
    """
    #: ``"pair"`` (two live files) or ``"fused"`` (one file, two rules).
    kind: str
    notes: List[Note]
    similarity: float
    #: For a pair, the FILE of the note written later; "" when the stamps
    #: cannot separate them or a single file carries both rules. The file name
    #: rather than the note name, because two notes filed under one title share
    #: a name and only their files differ — identifying by name would then
    #: point at whichever note happened to be listed first.
    newer: str = ""


@dataclass
class Proposal:
    store: Path
    merges: List[Merge] = field(default_factory=list)
    retire: List[Note] = field(default_factory=list)
    #: Notes that contradict each other, or one note holding two contradicting
    #: rules from an earlier fold. Reported only: ``apply`` changes nothing here.
    contradictions: List[Contradiction] = field(default_factory=list)
    #: Reported, never applied: notes measured on work that is not in the
    #: default branch and whose branch is gone. A squash-merged branch
    #: lands its work under a new commit and reads the same way, so this
    #: is a question for a reader, not an action. See _unlanded.
    unlanded: List[Note] = field(default_factory=list)
    before: int = 0

    @property
    def after(self) -> int:
        return max(0, self.before - len(self.merges) - len(self.retire))

    def select(self, names) -> "Proposal":
        """A copy holding only the items the caller named.

        All-or-nothing takes every decision away at once, and a tidy pass
        is a list of separate judgements. A merge is named by EITHER of
        its two notes, because that is how a reader refers to it. A name
        that matches nothing selects nothing rather than everything: the
        failure of a typo has to be doing less, never more.
        """
        wanted = {str(n).strip() for n in (names or ()) if str(n).strip()}
        picked = Proposal(store=self.store, before=self.before)
        picked.merges = [m for m in self.merges
                         if m.keep.name in wanted or m.drop.name in wanted]
        picked.retire = [r for r in self.retire if r.name in wanted]
        return picked

    def render(self) -> str:
        """The report a person reads before deciding."""
        lines: List[str] = []
        if self.merges:
            lines.append(f"{len(self.merges)} to merge")
            for m in self.merges:
                lines.append(f"    {m.keep.name}  +  {m.drop.name}"
                             f"   (similarity {m.similarity:.2f})")
                lines.append(f"      keep: {_one_line(m.keep.body)}")
                lines.append(f"      fold: {_one_line(m.drop.body)}")
        if self.contradictions:
            # Its own heading, with "nothing to apply" in it, because the lists
            # above are actions and this one is a question. Under "to merge" a
            # reader would assume --apply settles it.
            lines.append(f"{len(self.contradictions)} that contradict each "
                         f"other (reported only — nothing to apply)")
            for c in self.contradictions:
                if c.kind == "fused":
                    lines.append(f"    {c.notes[0].name}  holds "
                                 f"{c.similarity:.2f}-similar rules that "
                                 f"oppose each other  (one file from an "
                                 f"earlier fold — split it by hand)")
                    for n in c.notes:
                        lines.append(f"      {_one_line(n.body)}")
                    continue
                # Two notes written under one title share a slug, and the
                # second file is disambiguated only in its FILE name. Labelled
                # by name they print identically — measured on the after-fix
                # report, "X vs X" with "newer: X" — which tells the reader
                # nothing about which file to open. Fall back to the file name
                # when the names do not separate the notes.
                labels = [n.name for n in c.notes]
                if len(set(labels)) < len(labels):
                    labels = [n.path.name for n in c.notes]
                newer_idx = next(
                    (i for i, n in enumerate(c.notes)
                     if n.path.name == c.newer), None)
                tail = (f"   newer: {labels[newer_idx]}"
                        if newer_idx is not None else
                        "   (same timestamp — neither can be preferred)")
                lines.append("    " + "  vs  ".join(labels)
                             + f"   (similarity {c.similarity:.2f})" + tail)
                for label, n in zip(labels, c.notes):
                    lines.append(f"      {label}: {_one_line(n.body)}")
        if self.retire:
            lines.append(f"{len(self.retire)} to retire "
                         f"(model-written, not recalled in "
                         f"{_AGENT_MEMORY_MAX_AGE_DAYS} days)")
            for n in self.retire:
                lines.append(f"    {n.name}   {_one_line(n.body)}")
        if self.unlanded:
            # Separated from the two lists above on purpose: those are
            # actions, this is a question. A squash-merged branch reads
            # the same way as an abandoned one, so a reader decides.
            lines.append(f"{len(self.unlanded)} learned on work that is not "
                         f"in the default branch, on a branch since deleted")
            for n in self.unlanded:
                lines.append(f"    {n.name}   [{n.learned_at}]")
                lines.append(f"      {_one_line(n.body)}")
            lines.append("      not proposed for anything: a squash-merged "
                         "branch looks identical here")
        if not lines:
            lines.append("nothing to tidy")
        lines.append("")
        lines.append(f"{self.before} notes before · {self.after} after")
        if self.merges or self.retire:
            lines.append("nothing changed — run again with --apply")
        return "\n".join(lines)


def _one_line(text: str, width: int = 68) -> str:
    flat = " ".join(str(text or "").split())
    return flat if len(flat) <= width else flat[:width - 1] + "…"


def _read(path: Path) -> Optional[Note]:
    """One note, or None when the file cannot be read as one.

    A damaged file is skipped rather than guessed at: a tidy pass that
    rewrites something it did not understand is the failure this whole
    module is shaped to avoid.
    """
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        return None
    if not text.startswith("---"):
        return None
    try:
        head, body = text.split("---", 2)[1], text.split("---", 2)[2]
    except IndexError:
        return None
    meta = {}
    for line in head.splitlines():
        if ":" in line:
            key, _, value = line.partition(":")
            meta[key.strip()] = value.strip()
    try:
        updated = int(meta.get("updated_at") or 0)
    except ValueError:
        updated = 0
    try:
        created = int(meta.get("created_at") or 0)
    except ValueError:
        # A file with no created_at falls back to updated_at. It is then no
        # better than the field the recall path distrusts, but "unknown" and
        # "equal" have to resolve the same way, and the one place that decides
        # between two notes refuses to choose at all when it cannot order them.
        created = updated
    name = meta.get("name") or path.stem
    mtype = meta.get("type") or _type_from_name(path.stem)
    if not mtype:
        return None
    return Note(path=path, name=name, type=mtype,
                source=(meta.get("source") or "user").strip().lower(),
                updated_at=updated, body=body.strip(),
                learned_at=(meta.get("learned_at") or "").strip(),
                created_at=created)


def _type_from_name(stem: str) -> str:
    for t in ("feedback", "project", "reference", "user"):
        if stem.startswith(t + "_"):
            return t
    return ""


def hint(store: Path, *, now: Optional[int] = None,
         repo_root: Optional[Path] = None) -> str:
    """One line for the session start, or "" when there is nothing to say.

    Measured 2026-09-24: proposing over 1000 notes costs 43 ms, and over
    the real stores (189 notes) it found one merge and no retirements. So
    it is cheap enough to ask on every start and quiet enough not to nag
    — which is the point, because a command nobody is told about is a
    command nobody runs.

    Never raises: a hint that can take the session start with it is not a
    hint.
    """
    try:
        p = propose(store, now=now, repo_root=repo_root)
        n = len(p.merges) + len(p.retire)
        if not n:
            return ""
        what = "note" if n == 1 else "notes"
        return (f"memory     {n} {what} could be tidied "
                f"(/tidy shows what, and changes nothing)")
    except Exception:
        return ""


def _default_branch(root: Path) -> str:
    """The ref abandoned work is measured against, or "".

    ``origin/HEAD`` when the remote published one, else a local ``main``
    or ``master``. "" when none of the three resolve, and the caller then
    makes no judgement at all -- a wrong default branch would rule every
    note abandoned at once.
    """
    try:
        out = safe_git.run(["symbolic-ref", "--quiet",
                            "refs/remotes/origin/HEAD"], root, timeout=5)
        ref = (out.stdout or "").strip()
        if out.returncode == 0 and ref:
            return ref
        for name in ("main", "master"):
            probe = safe_git.run(["rev-parse", "--verify", "--quiet",
                                  f"refs/heads/{name}"], root, timeout=5)
            if probe.returncode == 0 and (probe.stdout or "").strip():
                return f"refs/heads/{name}"
    except Exception:
        return ""
    return ""


def _unlanded(root: Path, notes: List[Note]) -> set:
    """The notes measured on work not in the default branch, branch gone.

    Input: a repository and the notes of one store. Output: the paths of
    the notes measured on a commit that is not an ancestor of the default
    branch AND on a branch that no longer exists.

    Semantics: both halves are required. A commit that is not an ancestor
    may simply be work still in progress, which is why the branch still
    existing protects it; a deleted branch may have been deleted after
    merging, which is why the ancestry check protects that.

    This is REPORTED and never applied, because it has a false positive in
    the costly direction. Measured: a branch merged with ``--squash`` and
    then deleted leaves its original commit unreachable, so work that DID
    land reads here as work that did not. A fast-forward land does not
    (control run: ancestor, correctly). Which of the two a project uses is
    not knowable from the repository, so the finding is shown with its
    reason and left to a reader, and ``apply`` does not touch it.

    Everything unknown is kept: no stamp, an unparsable stamp, no default
    branch, a git failure.

    Cost: one git call per distinct commit and per distinct branch, each
    answered once. Over a store of 189 notes written across a handful of
    branches that is a handful of calls.
    """
    default = _default_branch(root)
    if not default:
        return set()
    landed: dict = {}
    alive: dict = {}
    out = set()
    for note in notes:
        if note.source != "agent" or "@" not in note.learned_at:
            continue
        branch, _, commit = note.learned_at.rpartition("@")
        if not branch or not commit or branch == "detached":
            continue
        if commit not in landed:
            try:
                r = safe_git.run(["merge-base", "--is-ancestor", commit,
                                  default], root, timeout=5)
                # Return code 1 is "not an ancestor"; anything else (128 for
                # an unknown commit, safe_git's 124 for a timeout) is a
                # question git could not answer, and an unanswered question
                # keeps the note.
                landed[commit] = r.returncode != 1
            except Exception:
                landed[commit] = True
        if landed[commit]:
            continue
        if branch not in alive:
            try:
                r = safe_git.run(["rev-parse", "--verify", "--quiet",
                                  f"refs/heads/{branch}"], root, timeout=5)
                # A git that did not answer keeps the note, as before.
                alive[branch] = bool((r.stdout or "").strip()) or (
                    r.returncode in _NO_ANSWER)
            except Exception:
                alive[branch] = True
        if not alive[branch]:
            out.add(note.path)
    return out


def propose(store: Path, *, now: Optional[int] = None,
            repo_root: Optional[Path] = None) -> Proposal:
    """What tidying this store would do. Writes nothing.

    *repo_root* enables the abandoned-work check. Without it the proposal
    is exactly what it was before this argument existed.
    """
    store = Path(store)
    moment = int(now if now is not None else time.time())
    notes: List[Note] = []
    try:
        files = sorted(store.glob("*.md"))
    except OSError:
        files = []
    for path in files:
        note = _read(path)
        if note is not None:
            notes.append(note)

    proposal = Proposal(store=store, before=len(notes))
    try:
        flagged = _unlanded(Path(repo_root), notes) if repo_root else set()
    except Exception:
        flagged = set()
    proposal.unlanded = [n for n in notes if n.path in flagged]
    threshold = _merge_similarity_threshold()

    # Retire first, so a note on its way out is not also proposed for a
    # merge -- two actions on one file is how an apply loses a body.
    retiring = set()
    horizon = moment - _AGENT_MEMORY_MAX_AGE_DAYS * _DAY
    for note in notes:
        if note.source == "agent" and note.updated_at and (
                note.updated_at < horizon):
            proposal.retire.append(note)
            retiring.add(note.path)

    # Contradictions first, and from ALL notes rather than the non-retiring
    # remainder: a file that already carries two opposing rules is worth naming
    # whether or not it is also due to be retired, and reporting costs nothing.
    # One scan, reused from the store's own module, so the write path and this
    # one cannot drift apart on what "contradicts" means.
    by_name = {n.path: n for n in notes}
    for found in contradiction_pairs(
            [{"id": n.path, "type": n.type, "body": n.body,
              "age": n.created_at} for n in notes],
            threshold=threshold):
        involved = [by_name[p] for p in found["ids"] if p in by_name]
        if not involved:
            continue
        proposal.contradictions.append(Contradiction(
            kind=found["kind"], notes=involved,
            similarity=found["similarity"],
            newer=(by_name[found["newer"]].path.name
                   if found.get("newer") in by_name else "")))
    # Paths that oppose something, so the merge loop below cannot fold them.
    opposing = {p for c in proposal.contradictions for n in c.notes
                for p in [n.path]}

    remaining = [n for n in notes if n.path not in retiring]
    paired = set()
    for i, first in enumerate(remaining):
        if first.path in paired:
            continue
        for second in remaining[i + 1:]:
            if second.path in paired or second.type != first.type:
                continue
            score = _jaccard(first.body, second.body)
            if score < threshold:
                continue
            # The guard the write path already has and this one did not. The
            # store refuses to overwrite "always X" with "never X", then tidy
            # folded exactly that pair into one file: measured on 5ee7e3011,
            # similarity 0.80, one entry left holding both rules — a shape no
            # pairwise scan can see any more. A fold is a rewrite, so it needs
            # a test before it. `opposes` and not `_inverts_polarity`: the wide
            # test is right for "may I overwrite?" and wrong here, where a false
            # positive silently withholds a dedup the user relies on (it cost
            # test_two_near_duplicates_are_proposed_for_merging on the first
            # draft of this guard).
            if opposes(first.body, second.body):
                continue
            if first.path in opposing or second.path in opposing:
                continue
            older, newer = ((first, second)
                            if first.updated_at <= second.updated_at
                            else (second, first))
            proposal.merges.append(
                Merge(keep=older, drop=newer, similarity=score))
            paired.add(first.path)
            paired.add(second.path)
            break
    return proposal


def apply(proposal: Proposal) -> dict:
    """Carry out *proposal*. Returns what was done. Deletes nothing."""
    done = {"merged": 0, "retired": 0, "failed": 0}
    for merge in proposal.merges:
        try:
            keep_text = merge.keep.path.read_text(encoding="utf-8")
            if merge.drop.body and merge.drop.body not in keep_text:
                merge.keep.path.write_text(
                    keep_text.rstrip("\n") + _SEAM + merge.drop.body + "\n",
                    encoding="utf-8")
            _retire_file(proposal.store, merge.drop.path)
            done["merged"] += 1
        except OSError:
            done["failed"] += 1
    for note in proposal.retire:
        try:
            _retire_file(proposal.store, note.path)
            done["retired"] += 1
        except OSError:
            done["failed"] += 1
    return done


def _retire_file(store: Path, path: Path) -> None:
    """Move a file out of the store, dated. Never unlink.

    The store shrinks, the text stays readable, and a wrong call costs a
    move rather than a fact.
    """
    room = Path(store) / "retired"
    room.mkdir(parents=True, exist_ok=True)
    stamp = time.strftime("%Y-%m-%d", time.localtime())
    target = room / f"{stamp}_{path.name}"
    n = 2
    while target.exists():
        target = room / f"{stamp}_{path.stem}-{n}{path.suffix}"
        n += 1
    path.replace(target)


__all__ = ["Merge", "Note", "Proposal", "apply", "hint", "propose"]
