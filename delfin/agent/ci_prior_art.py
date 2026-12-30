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
    replay of a landed branch). A diff git refused raises instead of reading
    as "the range changes nothing": every selection built on it would be empty.
    """
    # Through safe_git, like every other git read in delfin/: the repository
    # this scans is one DELFIN does not control, and a plain subprocess would
    # run whatever its configuration and attributes name. safe_git carries
    # --no-optional-locks itself; text=False keeps the -z split on bytes.
    r = safe_git.run(
        ["diff", "--name-only", "-z", f"{base}...{head}"], root,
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

    A file that does not parse yields no definitions (its own suites report
    it, as ``prior_art.definitions`` does) and NO flag reads either -- a file
    with a read the census cannot see would report that read as new, so the
    fail-closed rule is to raise instead, the same rule ``env_flags.census``
    follows.
    """
    try:
        tree = ast.parse(source, filename=path)
    except SyntaxError as exc:
        raise CheckError(f"{path} does not parse, so the check cannot run: {exc}") from exc
    return pa.definitions_tree(path, tree), env_flags.flag_reads_tree(path, tree)


def _reads_map(root: Path, rev: str,
               paths: list[str] | None = None) -> tuple[dict[str, dict],
                                                        dict[str, list[tuple[str, int]]]]:
    """``(definitions-by-key, flags-by-name)`` of a revision's product files.

    ``paths`` narrows the set (the head side only needs the changed files).
    A file that does not parse raises through :func:`_extract`: fail closed.
    """
    sources = _sources_at(root, rev, paths)
    defs: dict[str, dict] = {}
    flags: dict[str, list[tuple[str, int]]] = {}
    for path, src in sources.items():
        d, reads = _extract(path, src)
        for q, rec in d.items():
            defs[f"{path}::{q}"] = rec
        for flag, line in reads:
            flags.setdefault(flag, []).append((path, line))
    return defs, flags


def _tree_at(root: Path, rev: str,
             paths: list[str] | None = None) -> dict[str, str]:
    """``{path: source}`` of *rev*'s product files, read and returned once.

    The one blob read a ``check()`` run makes of a revision: the definition
    side, the flag side and the base-at-changed reads all parse from this
    dict instead of re-reading the same blobs (measured: the base tree was
    read three times per run before, which is what put a small PR's check at
    36-40 s against the 20 s the spec allows).
    """
    return _sources_at(root, rev, paths)


def _parse_tree(sources: dict[str, str]
                ) -> tuple[dict[str, dict], dict[str, list[tuple[str, int]]]]:
    """``(definitions-by-qualified-key, flags-by-name)`` of parsed sources."""
    defs: dict[str, dict] = {}
    flags: dict[str, list[tuple[str, int]]] = {}
    for path, src in sources.items():
        d, reads = _extract(path, src)
        for q, rec in d.items():
            defs[f"{path}::{q}"] = rec
        for flag, line in reads:
            flags.setdefault(flag, []).append((path, line))
    return defs, flags


def _reads_map(root: Path, rev: str,
               paths: list[str] | None = None) -> tuple[dict[str, dict],
                                                        dict[str, list[tuple[str, int]]]]:
    """``_tree_at`` + ``_parse_tree``: kept for callers that want one rev."""
    return _parse_tree(_tree_at(root, rev, paths))


# ---------------------------------------------------------------------------
# 1. Prior art of the definitions the range adds
# ---------------------------------------------------------------------------

def _definition_findings(changed: list[str],
                         base_defs: dict[str, dict],
                         head_defs: dict[str, dict],
                         base_at_changed: dict[str, str],
                         pr_body: str,
                         allowed: dict[str, str],
                         ) -> tuple[list[str], list[str], set[str]]:
    """The definition half of a ``check()`` run over ONE parsed read.

    ``base_defs``/``head_defs`` are the qualified-key maps ``_parse_tree``
    returns; ``base_at_changed`` the base source of the changed files (the
    per-file ``was`` side, because ``pa.definitions`` reads one file's text).
    """
    if not changed:
        return [], [], set()
    # A file the head DELETES is absent from the head side and its qualnames
    # fall into ``gone`` on their own -- a move is not prior art.
    existing = {k: v for k, v in base_defs.items() if k.startswith("delfin/")}
    added: dict[str, dict] = {}
    gone: set[str] = set()
    produced: set[str] = set()
    for path in changed:
        # ``head_defs``' keys are qualified (``path::qualname``) while
        # ``pa.definitions`` returns bare qualnames; compare LIKE keys, or
        # ``q not in was`` is always true and every head definition of a
        # changed file is counted as added (and every base one as gone).
        now = {key.rsplit("::", 1)[-1]: rec
               for key, rec in head_defs.items() if rec["path"] == path}
        was = pa.definitions(path, base_at_changed.get(path, ""))
        added.update({f"{path}::{name}": rec
                      for name, rec in now.items() if name not in was})
        gone.update(f"{path}::{name}" for name in was if name not in now)
        for name, rec in now.items():
            if name not in was:
                produced.add(name.split(".")[-1])

    found = pa.candidates(added, existing, frozenset(gone), per_def=99)
    # ``pa.unexplained`` returns the candidates the body does NOT name -- the
    # inverse of "explained". A public candidate in that list is a failure;
    # one NOT in it is explained under '## Prior art' and only informs.
    unexplained = pa.unexplained(found, pr_body)
    unexplained_ids = {id(c) for c in unexplained}
    failures: list[str] = []
    info: list[str] = []
    for c in found:
        new_name = c["new"].split("::")[-1].split(".")[-1]
        public = not new_name.startswith("_")
        if c["existing_name"] in allowed:
            info.append(f"ALLOWED {c['new']} resembles {c['existing']} "
                        f"({c['why']}): {allowed[c['existing_name']]}")
        elif not public:
            # An underscore helper with a same-named helper elsewhere is a
            # homonym as often as a duplicate; printed, never failed.
            info.append(f"note: `{new_name}` ({c['new']}) has a same-named "
                      f"helper at {c['existing']}; a private homonym is not "
                      "a finding")
        elif id(c) not in unexplained_ids:
            info.append(f"explained {c['new']} resembles {c['existing']} "
                      f"({c['why']}); named under '## Prior art'")
        else:
            failures.append(
                f"{c['new']} resembles {c['existing']} ({c['why']}); reuse it "
                "or name it under '## Prior art' in the pull request "
                "description")
    return failures, info, produced


def prior_art_findings(root: Path, base: str, head: str, pr_body: str,
                       allowed: dict[str, str]) -> tuple[list[str], list[str], set[str]]:
    """``(failures, info, produced)`` for the definitions the range adds.

    A PUBLIC match FAILS unless the body names the existing definition under
    ``## Prior art`` (``prior_art.unexplained``'s rule, applied here to the
    whole candidate list) or the allowlist accepts it. An underscore match is
    INFO. ``produced`` is every definition name the range adds, for the
    stale-allowlist report.
    """
    changed = changed_product_files(root, base, head)
    if not changed:
        return [], [], set()
    # The base tree once; the changed files at head; the base source of the
    # changed files (a second narrowed read, because rev_blobs reads the whole
    # tree otherwise -- measured: 0.6 s narrowed against 20 s full at this
    # size). A file the head DELETES is absent from the head side and its
    # qualnames fall into ``gone`` on their own -- a move is not prior art.
    existing, _ = _reads_map(root, base)
    head_defs, _ = _reads_map(root, head, changed)
    base_at_changed = _sources_at(root, base, changed)
    return _definition_findings(changed, existing, head_defs,
                                base_at_changed, pr_body, allowed)


# ---------------------------------------------------------------------------
# 2. Environment flags
# ---------------------------------------------------------------------------

def _flag_findings(base_flags: dict[str, list[tuple[str, int]]],
                   head_flags: dict[str, list[tuple[str, int]]],
                   pr_body: str,
                   allowed: dict[str, str],
                   ) -> tuple[list[str], list[str], set[str]]:
    """The flag half of a ``check()`` run over ONE parsed read.

    ``explained`` matches the NEW flag's name as a whole word under
    ``## Prior art`` (the same word rule ``prior_art.unexplained`` applies to
    definitions): a substring test would let a mention of ``DELFIN_X_Y``
    "explain" the unrelated ``DELFIN_X``.
    """
    if not head_flags:
        return [], [], set()
    section = pa.prior_art_section(pr_body)
    failures: list[str] = []
    info: list[str] = []
    produced: set[str] = set()
    for flag, reads in sorted(head_flags.items()):
        where = ", ".join(f"{p}:{n}" for p, n in reads)
        if flag in base_flags:
            base_paths = {p for p, _ in base_flags[flag]}
            new_paths = {p for p, _ in reads} - base_paths
            if new_paths:
                info.append(f"note: second reader of {flag} in "
                            f"{', '.join(sorted(new_paths))}")
            continue
        produced.add(flag)
        if flag in allowed:
            info.append(f"ALLOWED new flag {flag} at {where}: {allowed[flag]}")
            continue
        twin = env_flags.twin_of(flag, base_flags)
        explained = re.search(rf"(?<!\w){re.escape(flag)}(?!\w)", section)
        if twin and not explained:
            failures.append(
                f"new environment flag {flag} (read at {where}) is a twin of "
                f"an existing flag: {twin}; reuse the existing flag or name "
                f"{flag} under '## Prior art' in the pull request description")
        elif twin:
            info.append(f"explained new flag {flag} ({twin}); named under "
                        "'## Prior art'")
    return failures, info, produced


def env_flag_findings(root: Path, base: str, head: str, pr_body: str,
                      allowed: dict[str, str]) -> tuple[list[str], list[str], set[str]]:
    """``(failures, info, produced)`` for the environment flags the range
    adds reads of.

    A flag read at *head* but nowhere at *base* is new: a twin of an existing
    flag FAILS (unless explained or allowed), a brand-new name is silent, and
    a new read of an existing flag is a second reader (INFO). ``produced``
    feeds the stale-allowlist report.
    """
    changed = changed_product_files(root, base, head)
    if not changed:
        return [], [], set()
    _, base_flags = _reads_map(root, base)
    _, head_flags = _reads_map(root, head, changed)
    return _flag_findings(base_flags, head_flags, pr_body, allowed)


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

def _head_names(names) -> set[str]:
    """The names the head tree still holds: a key is STALE when its leaf is
    absent from this set (spec E: stale means "name no longer present", not
    "nothing in this range matches it")."""
    return {n.rsplit("::", 1)[-1].rsplit(".", 1)[-1] for n in names}


def check(root: Path, rev_range: str, pr_body: str) -> tuple[int, list[str]]:
    """One check of *rev_range* over the repository at *root*.

    Returns ``(exit_code, lines)``: 0 clean, 1 a finding, 2 could not run.
    The lines are the report -- INFO first, then the failures -- ready for the
    CLI to print or a test to assert on. A malformed allowlist is exit 1, a
    finding: the PR fails until the row carries its reason. A parse error or
    a git refusal is exit 2 with the reason: the check never reports clean
    when it could not run.

    The two findings functions share ONE read of each revision: the base tree,
    the changed files at head and the base source of the changed files are
    read once and both parse from those dicts (before, every run re-read the
    base tree three times, which is what put a small PR's check at 36-40 s
    against the 20 s the spec allows).
    """
    base, _, head = rev_range.partition("..")
    if not base or not head:
        raise CheckError(f"--range must be A..B, got {rev_range!r}")
    try:
        allowed = load_allowlist(root)
    except CheckError as exc:
        return 1, [f"prior-art check: {exc}"]
    try:
        changed = changed_product_files(root, base, head)
        base_sources = _tree_at(root, base)
        head_sources = _tree_at(root, head, changed)
        base_at_changed = _sources_at(root, base, changed)
        base_defs, base_flags = _parse_tree(base_sources)
        head_defs, head_flags = _parse_tree(head_sources)
        def_failures, def_info, produced = _definition_findings(
            changed, base_defs, head_defs, base_at_changed, pr_body, allowed)
        flag_failures, flag_info, flag_produced = _flag_findings(
            base_flags, head_flags, pr_body, allowed)
    except CheckError as exc:
        return 2, [f"prior-art check: {exc}"]
    except (OSError, ValueError) as exc:
        # A revision git refuses, a file that will not read: the check could
        # not run. Fail closed -- say why, never report clean.
        return 2, [f"prior-art check: could not run: {type(exc).__name__}: {exc}"]

    produced |= flag_produced
    lines = list(flag_info) + list(def_info)
    # Stale means "the name is no longer in the HEAD tree" (spec E), not
    # "nothing in this range matches it": a PR that does not touch an
    # accepted row must not report that row as stale, but a row whose
    # definition the range DELETED is stale -- the head tree is the truth.
    # The head side is narrowed to the changed files, so a name survives if
    # it is in the head's changed files OR in no changed file at all (its
    # base copy is untouched and still in the tree); only a deleted or
    # renamed-away definition disappears from both.
    changed_set = set(changed)
    head_names = _head_names(
        [k for k in head_defs if k.startswith("delfin/")]
        + [f for f in head_flags if f.startswith(("DELFIN_", "WEDDELL_", "LOOP_"))]
        + [k for k in base_defs
           if k.startswith("delfin/") and k.split("::", 1)[0] not in changed_set]
        + [f for f in base_flags
           if f.startswith(("DELFIN_", "WEDDELL_", "LOOP_"))
           and all(p not in changed_set for p, _ in f)])
    for key in sorted(k for k in allowed
                      if k.rsplit(".", 1)[-1] not in head_names):
        lines.append(f"note: allowlist row is stale ({key} is no longer in "
                       f"the head tree); delete it or it would cover a future "
                       "finding")
    failures = def_failures + flag_failures
    lines += [f"FAIL: {line}" for line in failures]
    if failures:
        lines.append(f"prior-art check: {len(failures)} finding(s)")
        return 1, lines
    lines.append("prior-art check: no unexplained public twin, no twin flag")
    return 0, lines


def run(root: Path, rev_range: str, pr_body: str,
        emit: Callable[[str], None] = print) -> int:
    """``check`` plus printing: the CLI's whole body."""
    code, lines = check(root, rev_range, pr_body)
    for line in lines:
        emit(line)
    return code


__all__ = ["ALLOWLIST_RELPATH", "CheckError", "check", "changed_product_files",
           "env_flag_findings", "load_allowlist", "prior_art_findings", "run"]