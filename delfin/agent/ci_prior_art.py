"""The prior-art and environment-flag check every pull request runs.

The swarm land stage already asks, of a bundle: "does main already have what
this builds?" (``delfin.agent.swarm.prior_art``) and the duplication census
counts the credential reads (``delfin.agent.dup_census``). This module asks
the same two questions of EVERY pull request, against ``main``, in CI:

1. a PUBLIC function/class the range adds that resembles one main already has
   (``prior_art.candidates``, the same inverted-index search the land gate
   runs) FAILS unless the pull request body names the existing definition
   under a ``## Prior art`` heading -- the same rule
   ``prior_art.unexplained`` applies to a bundle;
2. a new read of a ``DELFIN_*``/``WEDDELL_*``/``LOOP_*`` flag that no file
   read before, whose name shares >= 2 rare parts with an existing flag, is a
   twin and FAILS (``delfin.agent.env_flags.twin_of``); a new read of an
   existing flag is a second reader and is INFO.

Underscore helpers with a same-named helper elsewhere are INFO, never a
failure: measured 2026-12-27/28, 4 of 4 such blocks in a local edit hook were
false alarms (``_change``, ``_norm``, ``_step``, ``_method_of``).

Why a module and not only the CI script: the logic is testable here against
fixture repositories with real git revisions, and the thin CLI
(``.github/ci/prior_art_check.py``) is a parser over this answer. The two ends
of a revision are read with ``landcheck._sources_at`` (the land gate's own
reader) and the range's changed files with the same filter
``landcheck.product_files`` applies, so the check cannot disagree with the
land gate about which files a change touches.

A file is parsed ONCE and asked for both its definitions and its flag reads
(``prior_art.definitions_tree`` / ``env_flags.flag_reads_tree``); the pair set
is filtered through the index inside ``prior_art.candidates`` (measured
identical to the full scan on origin/main~20..origin/main: 259 pairs both
ways, 0.4 s against 190 s).
"""
from __future__ import annotations

import ast
import os
import re
from pathlib import Path
from typing import Callable

from . import dup_census, env_flags, safe_git
from .swarm import landcheck, prior_art as pa

#: The reviewed allowlist, next to the CI script that runs this check.
ALLOWLIST_RELPATH = ".github/ci/prior-art-allow.txt"

#: Wall-clock bound on one git read of the checked repository. A repository
#: that makes git hang must not hold a pull request; the land duty's reads
#: carry the same bound in their own modules.
GIT_TIMEOUT_S = 120


class CheckError(RuntimeError):
    """The check could not run: the run must say so, never report clean."""


# ---------------------------------------------------------------------------
# The range's change, read as the land gate reads a bundle's
# ---------------------------------------------------------------------------

def changed_product_files(root: Path, base: str, head: str) -> list[str]:
    """The non-test ``delfin/`` ``.py`` files the range changes.

    The same selection ``landcheck.product_files`` makes for a worktree at
    HEAD -- ``-z`` split (a path with a space or a tab is still one path), the
    ``is_config_path`` filter, the test-directory exclusion -- applied to the
    revision diff, because the head here is a revision (the CI merge ref, or a
    replay of a landed branch). ``--no-renames``: a renamed file is listed
    under its new path only, so the old side of a move would be missing and
    the moved definitions would read as new copies of themselves. A diff git refused raises instead of reading
    as "the range changes nothing": every selection built on it would be empty.
    """
    # Through safe_git, like every other git read in delfin/: the repository
    # this scans is one DELFIN does not control, and a plain subprocess would
    # run whatever its configuration and attributes name. safe_git carries
    # --no-optional-locks itself; text=False keeps the -z split on bytes.
    r = safe_git.run(
        ["diff", "--name-only", "--no-renames", "-z", f"{base}...{head}"], root,
        text=False, timeout=GIT_TIMEOUT_S)
    if r.returncode != 0:
        raise CheckError(f"git diff {base}...{head} failed: "
                         f"{r.stderr.decode(errors='replace')[-200:]!r}")
    out = []
    for path in filter(None, r.stdout.decode(errors="replace").split("\0")):
        if (path.startswith("delfin/") and path.endswith(".py")
                and not landcheck.is_config_path(path)
                and not {"tests", "test"} & set(path.split("/")[:-1])):
            out.append(path)
    return sorted(out)


def _sources_at(root: Path, rev: str,
                paths: list[str] | None = None) -> dict[str, str]:
    """``{path: source}`` of the product ``.py`` files under ``delfin/`` at
    *rev* -- ``landcheck._sources_at`` pointed at *root*, not a second copy.

    ``paths`` narrows the read: ``rev_blobs`` lists the tree first and reads
    only what *keep* admits, so a narrowed read costs a fraction of a full
    one (measured 0.6 s against 20 s at this repository's size).
    """
    return landcheck._sources_at(root, rev, paths)


# ---------------------------------------------------------------------------
# One parse per file: definitions AND flag reads
# ---------------------------------------------------------------------------

def _extract(path: str, source: str) -> tuple[dict[str, dict], list[tuple[str, int]]]:
    """``(definitions, flag reads)`` of one file, parsed once.

    A file that does not parse raises: a file whose flag reads the census
    cannot see would report each of them as new, and its definitions as
    absent -- the check must say it could not run instead
    (``env_flags.census`` follows the same rule).
    """
    try:
        tree = ast.parse(source, filename=path)
    except (SyntaxError, ValueError) as exc:
        raise CheckError(f"{path} does not parse, so the check cannot run: {exc}") from exc
    return pa.definitions_tree(path, tree), env_flags.flag_reads_tree(path, tree)


#: Workers for parsing a whole tree, and the tree size from which they are
#: used. Parsing the ~1900 product files of ``delfin/`` is the check's whole
#: cost (measured 21 s of CPU on one core of a loaded host; the CI runner has
#: four cores). Bounded at four: on a shared host the check must not take
#: every core it can see. A small tree (a test fixture, a changed-files read)
#: is parsed in-process, where a pool would cost more than it saves.
PARSE_WORKERS = 4
PARALLEL_FROM = 200


def _extract_many(items: list[tuple[str, str]]
                  ) -> list[tuple[str, dict[str, dict], list[tuple[str, int]]]]:
    """:func:`_extract` over a chunk of ``(path, source)``, for a worker."""
    return [(path, *_extract(path, src)) for path, src in items]


def _extracted(sources: dict[str, str]):
    """``(path, definitions, reads)`` of every source, in path order."""
    items = sorted(sources.items())
    workers = min(PARSE_WORKERS, os.cpu_count() or 1)
    if len(items) < PARALLEL_FROM or workers < 2:
        return _extract_many(items)
    from concurrent.futures import ProcessPoolExecutor
    chunks = [items[i::workers * 4] for i in range(workers * 4)]
    out = []
    with ProcessPoolExecutor(max_workers=workers) as pool:
        for part in pool.map(_extract_many, chunks):
            out.extend(part)
    return sorted(out, key=lambda row: row[0])


def _parse_tree(sources: dict[str, str]
                ) -> tuple[dict[str, dict], dict[str, list[tuple[str, int]]]]:
    """``(definitions-by-qualified-key, flags-by-name)`` of parsed sources.

    A parse error in a worker is re-raised here as the same ``CheckError``.
    """
    defs: dict[str, dict] = {}
    flags: dict[str, list[tuple[str, int]]] = {}
    for path, d, reads in _extracted(sources):
        for q, rec in d.items():
            defs[f"{path}::{q}"] = rec
        for flag, line in reads:
            flags.setdefault(flag, []).append((path, line))
    return defs, flags


class _Read:
    """Both revisions of one range, each blob read and parsed ONCE.

    ``base_defs``/``base_flags`` cover the whole base tree; ``head_defs``/
    ``head_flags`` only the changed files at head (the rest of the head tree
    is the base's, unchanged). The review measured a small PR's check at
    36-40 s while the base tree was read and parsed once per question; one
    read serves both questions and the stale-row report.
    """

    def __init__(self, root: Path, base: str, head: str) -> None:
        self.changed = changed_product_files(root, base, head)
        self.base_defs, self.base_flags = _parse_tree(_sources_at(root, base))
        self.head_defs, self.head_flags = (
            _parse_tree(_sources_at(root, head, self.changed))
            if self.changed else ({}, {}))

    def head_names(self) -> set[str]:
        """Every definition leaf name and flag the HEAD tree holds: the
        changed files at head, plus every unchanged file's base content."""
        changed = set(self.changed)
        keys = list(self.head_defs) + [k for k in self.base_defs
                                       if k.split("::", 1)[0] not in changed]
        names = {k.rsplit("::", 1)[-1].rsplit(".", 1)[-1] for k in keys}
        names |= set(self.head_flags)
        names |= {f for f, reads in self.base_flags.items()
                  if any(p not in changed for p, _ in reads)}
        return names


# ---------------------------------------------------------------------------
# The description: every '## Prior art' section, and a batch's members
# ---------------------------------------------------------------------------

#: The title ``merge_train_batch.sh`` gives a batch pull request.
_BATCH_TITLE = re.compile(r"^\s*Batch:((?:\s*#\d+)+)\s*$")
#: A member line of a batch description: ``- #1234 <title>``.
_BATCH_LINE = re.compile(r"^- #(\d+)(?:\s|$)")


def batch_members(title: str, body: str) -> list[int]:
    """The pull requests a merge-train batch lands, in title order; ``[]``
    for an ordinary pull request.

    Read from the ``Batch: #a #b ...`` title; a batch whose title was edited
    is still read from its description's ``- #n <title>`` list, the shape
    ``merge_train_batch.sh`` writes under its fixed first sentence.
    """
    m = _BATCH_TITLE.match(title or "")
    if m:
        return [int(n) for n in re.findall(r"\d+", m.group(1))]
    text = body or ""
    if not text.startswith("Lands these pull requests together."):
        return []
    return [int(m.group(1)) for line in text.splitlines()
            if (m := _BATCH_LINE.match(line))]


def prior_art_text(body: str) -> str:
    """EVERY ``Prior art`` section of *body*, as one level-1 section.

    ``prior_art.prior_art_section`` returns the first section only; a batch
    description carries one section per member pull request (each member's
    own, copied by the merge train), and a member's explanation must count
    wherever in the description it stands. The heading and fence rules are
    the same (``prior_art._HEADING``/``_FENCE``). The result is headed
    ``# Prior art`` so ``prior_art_section`` reads it back whole: no
    level-1 heading can stand inside a section outside a fence.
    """
    parts: list[list[str]] = []
    level, fenced = 0, False
    for line in (body or "").splitlines():
        if pa._FENCE.match(line):
            fenced = not fenced
        head = None if fenced else pa._HEADING.match(line)
        if level:
            if head and len(head.group(1)) <= level:
                level = 0
            else:
                parts[-1].append(line)
                continue
        if head and head.group(2).lower().startswith("prior art"):
            level = len(head.group(1))
            parts.append([])
    if not parts:
        return ""
    return "# Prior art\n" + "\n".join("\n".join(p) for p in parts)


# ---------------------------------------------------------------------------
# 1. Prior art of the definitions the range adds
# ---------------------------------------------------------------------------

def _by_path(defs: dict[str, dict], path: str) -> dict[str, dict]:
    """The definitions of one file, keyed by bare qualname (``path::q`` ->
    ``q``): the two sides are compared by LIKE keys, or every head
    definition of a changed file reads as added and every base one as gone."""
    return {key.split("::", 1)[1]: rec for key, rec in defs.items()
            if rec["path"] == path}


def _definition_findings(read: _Read, pr_body: str, allowed: dict[str, str]
                         ) -> tuple[list[str], list[str]]:
    """``(failures, info)`` for the definitions the range adds.

    A PUBLIC match FAILS unless the body names the existing definition under
    ``## Prior art`` (``prior_art.unexplained``'s rule) or the allowlist
    accepts it; an underscore match is INFO. A definition the range removes
    from a changed file (a file it deletes included) is ``gone``: a move is
    not prior art.
    """
    added: dict[str, dict] = {}
    gone: set[str] = set()
    for path in read.changed:
        now = _by_path(read.head_defs, path)
        was = _by_path(read.base_defs, path)
        added.update({f"{path}::{q}": rec for q, rec in now.items() if q not in was})
        gone.update(f"{path}::{q}" for q in was if q not in now)
    if not added:
        return [], []
    # What main has AFTER the change, apart from what the change adds: an
    # existing definition of a changed file is compared as it stands at head.
    # A split moves a body's options out of ``build_parser`` into a new
    # ``configure_parser``; the base ``build_parser`` still held them, so the
    # new one "resembled" the very code it was cut from (#1651, measured
    # 2026-12-31). One the change deletes keeps its base record: it still
    # counts in the rarity of every name part and literal (the same counts
    # as before the change), and ``gone`` keeps it from being compared.
    existing = {k: v for k, v in read.base_defs.items() if k.startswith("delfin/")}
    for path in read.changed:
        if not path.startswith("delfin/"):
            continue
        was = _by_path(read.base_defs, path)
        existing.update({f"{path}::{q}": rec
                         for q, rec in _by_path(read.head_defs, path).items()
                         if q in was})
    found = pa.candidates(added, existing, frozenset(gone), per_def=99)
    unexplained = {id(c) for c in pa.unexplained(found, pr_body)}
    failures: list[str] = []
    info: list[str] = []
    for c in found:
        new_name = c["new"].split("::")[-1].split(".")[-1]
        same_module = c["new"].split("::", 1)[0] == c["existing"].split(":", 1)[0]
        if same_module:
            # The question is "does ANOTHER module already have it" (the
            # spec's words): a sibling in the same file is the file's own
            # structure, which its reviewer reads anyway. Printed, not failed.
            info.append(f"note: {c['new']} resembles {c['existing']} in the "
                        f"same module ({c['why']})")
        elif c["existing_name"] in allowed:
            info.append(f"ALLOWED {c['new']} resembles {c['existing']} "
                        f"({c['why']}): {allowed[c['existing_name']]}")
        elif new_name.startswith("_"):
            # An underscore helper with a same-named helper elsewhere is a
            # homonym as often as a duplicate; printed, never failed.
            info.append(f"note: `{new_name}` ({c['new']}) has a same-named "
                        f"helper at {c['existing']}; a private homonym is not "
                        "a finding")
        elif id(c) not in unexplained:
            info.append(f"explained {c['new']} resembles {c['existing']} "
                        f"({c['why']}); named under '## Prior art'")
        else:
            failures.append(
                f"{c['new']} resembles {c['existing']} ({c['why']}); reuse it "
                "or name it under '## Prior art' in the pull request "
                "description")
    return failures, info


def prior_art_findings(root: Path, base: str, head: str, pr_body: str,
                       allowed: dict[str, str]) -> tuple[list[str], list[str]]:
    """``(failures, info)`` of the definition question alone, for one range."""
    return _definition_findings(_Read(root, base, head),
                                prior_art_text(pr_body), allowed)


# ---------------------------------------------------------------------------
# 2. Environment flags
# ---------------------------------------------------------------------------

def _flag_findings(read: _Read, pr_body: str, allowed: dict[str, str]
                   ) -> tuple[list[str], list[str]]:
    """``(failures, info)`` for the environment flags the range reads.

    A flag read at head but nowhere at base is new: a twin of an existing
    flag FAILS unless explained or allowed, a brand-new name is silent. A new
    read of an existing flag in a module that did not read it is a second
    reader: INFO. ``explained`` matches the NEW flag's name as a whole word
    under ``## Prior art`` (the word rule ``prior_art.unexplained`` applies to
    definitions): a substring test let a mention of ``DELFIN_X_Y`` "explain"
    the unrelated ``DELFIN_X``.
    """
    section = pa.prior_art_section(pr_body)
    failures: list[str] = []
    info: list[str] = []
    for flag, reads in sorted(read.head_flags.items()):
        where = ", ".join(f"{p}:{n}" for p, n in reads)
        if flag in read.base_flags:
            new_paths = ({p for p, _ in reads}
                         - {p for p, _ in read.base_flags[flag]})
            if new_paths:
                info.append(f"note: second reader of {flag} in "
                            f"{', '.join(sorted(new_paths))}")
            continue
        if flag in allowed:
            info.append(f"ALLOWED new flag {flag} at {where}: {allowed[flag]}")
            continue
        twin = env_flags.twin_of(flag, read.base_flags)
        if not twin:
            continue
        if re.search(rf"(?<!\w){re.escape(flag)}(?!\w)", section):
            info.append(f"explained new flag {flag} ({twin}); named under "
                        "'## Prior art'")
        else:
            failures.append(
                f"new environment flag {flag} (read at {where}) is a twin of "
                f"an existing flag: {twin}; reuse the existing flag or name "
                f"{flag} under '## Prior art' in the pull request description")
    return failures, info


def env_flag_findings(root: Path, base: str, head: str, pr_body: str,
                      allowed: dict[str, str]) -> tuple[list[str], list[str]]:
    """``(failures, info)`` of the flag question alone, for one range."""
    return _flag_findings(_Read(root, base, head), prior_art_text(pr_body),
                          allowed)


# ---------------------------------------------------------------------------
# The allowlist
# ---------------------------------------------------------------------------

def load_allowlist(root: Path) -> dict[str, str]:
    """``{name-or-flag: reason}`` from the reviewed list.

    The reader is ``dup_census.load_accepted_clusters``, not a second copy: it
    reads exactly this TAB-separated ``key<TAB>reason`` shape (its docstring
    documents why it is not the licences loader), refuses a row without a
    reason and a duplicated key, and treats an absent file as an empty
    allowlist. Only the error type is translated: an unreadable or malformed
    list is a failure of THIS check, because the exemption it would carry is
    unreviewed.
    """
    try:
        return dup_census.load_accepted_clusters(root / ALLOWLIST_RELPATH)
    except dup_census.CensusError as exc:
        raise CheckError(str(exc)) from exc


# ---------------------------------------------------------------------------
# The run
# ---------------------------------------------------------------------------

def check(root: Path, rev_range: str, pr_body: str,
          pr_title: str = "") -> tuple[int, list[str]]:
    """One check of *rev_range* over the repository at *root*.

    Returns ``(exit_code, lines)``: 0 clean, 1 a finding, 2 could not run.
    The lines are the report -- INFO first, then the failures. A malformed
    allowlist is exit 1, a finding: the PR fails until the row carries its
    reason. A parse error or a git refusal is exit 2 with the reason: the
    check never reports clean when it could not run.

    An allowlist row is STALE when its name is no longer in the head tree
    (spec E), not when this range happens not to touch it: a row whose
    definition the range deleted is reported, an untouched one is not.
    """
    base, sep, head = rev_range.partition("..")
    if not base or not sep or not head or head.startswith("."):
        raise CheckError(f"--range must be A..B, got {rev_range!r}")
    members = batch_members(pr_title, pr_body)
    explained_by = prior_art_text(pr_body)
    try:
        allowed = load_allowlist(root)
    except CheckError as exc:
        return 1, [f"prior-art check: {exc}"]
    try:
        read = _Read(root, base, head)
        def_failures, def_info = _definition_findings(read, explained_by, allowed)
        flag_failures, flag_info = _flag_findings(read, explained_by, allowed)
        present = read.head_names() if allowed else set()
    except CheckError as exc:
        return 2, [f"prior-art check: {exc}"]
    except (OSError, ValueError) as exc:
        # A revision git refuses, a file that will not read: the check could
        # not run. Fail closed -- say why, never report clean.
        return 2, [f"prior-art check: could not run: {type(exc).__name__}: {exc}"]

    lines = flag_info + def_info
    for key in sorted(k for k in allowed if k.rsplit(".", 1)[-1] not in present):
        lines.append(f"note: allowlist row is stale ({key} is no longer in "
                     "the head tree); delete it or it would cover a future "
                     "finding")
    failures = def_failures + flag_failures
    if members:
        lines.append("batch of " + " ".join(f"#{n}" for n in members)
                     + ": each member's '## Prior art' section in this "
                     "description counts")
    lines += [f"FAIL: {line}" for line in failures]
    if failures:
        if members:
            lines.append(
                "prior-art check: a batch description carries its members' "
                "'## Prior art' sections (merge_train_batch.sh copies them); "
                "a finding here was answered by no member")
        lines.append(f"prior-art check: {len(failures)} finding(s)")
        return 1, lines
    lines.append("prior-art check: no unexplained public twin, no twin flag")
    return 0, lines


def run(root: Path, rev_range: str, pr_body: str,
        emit: Callable[[str], None] = print, pr_title: str = "") -> int:
    """``check`` plus printing: the CLI's whole body."""
    code, lines = check(root, rev_range, pr_body, pr_title)
    for line in lines:
        emit(line)
    return code


__all__ = ["ALLOWLIST_RELPATH", "CheckError", "batch_members", "check",
           "changed_product_files", "env_flag_findings", "load_allowlist",
           "prior_art_findings", "prior_art_text", "run"]