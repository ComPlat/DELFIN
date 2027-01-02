"""quality -- one report: what is reachable, what is dead, what got better.

The pieces this joins already existed and each answered its own question
alone: the caller ratchet (``tests/test_every_capability_has_a_caller.py``
with ``tests/fixtures/unmounted_capabilities.txt``) said which module-level
callables nothing in ``delfin/`` names; :mod:`commit_metrics` measured that
same reachability into a stored row but never a per-name listing; the
benchmark history (:mod:`bench_history`) kept per-round results nobody read
side by side per model; CI coverage runs only on the nightly schedule. A
reviewer landing a branch had to run three things and remember all three
numbers. This is one read-only scan of all of them, plus the same scan at
two git revisions with what got better and what got worse named.

This module is a CONSUMER of the existing instrument, never a second copy.
The scan itself -- definitions, mention counting (ledger-excluded,
tokenised, dotted dispatch), the baseline, the ``_MIN_DEFINITIONS`` floor,
``newly_unreachable`` and ``stale_in_baseline`` -- is
``commit_metrics.reachability``, called with ``detail=`` so the rows this
report NAMES are the rows that scan counted. There is one instrument, so
the report and the ratchet cannot drift on what "reachable" means, and a
root too small to be that population is refused by the same floor instead
of being reported as a clean bill of health.

What a line of the report means:

* ``reached``  -- a product file other than the ``def`` line itself names
  the callable. That entry is a reference, not a proof of a call path:
  proving the call is the gate's real-run probe's job, not this report's.
* ``test-only`` -- the suite names it, the product does not.
* ``dead (nowhere)`` -- nothing anywhere names it: dead-code candidate.

Names the ledger has accepted are separated from NEW unreached names: a
seen-and-accepted name and a fresh orphan are different findings.

Coverage and benchmark are printed from measured artifacts or the report
says "not measured: <why>" -- it never prints a number it did not read.
``--coverage`` takes the nightly CI's ``coverage.xml`` (Cobertura) as well
as coverage.py's ``coverage.json``; a file that was named but cannot be
read is "not measured" AND a non-zero exit, because a flag the operator
passed and silence about it is the trap this report exists to avoid.

Revisions are RESOLVED before they are compared. ``commit_metrics``
matches a kept benchmark round by commit prefix, so passing it a symbolic
revision (``origin/main``, ``HEAD``, a branch called ``dead``) matched
nothing -- or, worse, a round whose commit merely starts with the same
hex letters. Every revision this module compares is first turned into the
full commit SHA by ``git rev-parse --verify rev^{commit}``.

The scan is root-parameterized on purpose: the same product code answers
the question for a fixture repository in a test and for this checkout, so
the instrument is validated on inputs whose true answer is known. The
fixture mirrors the product layout (``delfin/agent/...``, ``tests/``,
``tests/fixtures/unmounted_capabilities.txt``) AND its size, because the
``_MIN_DEFINITIONS`` floor is part of the instrument: a tree that is not
the population is refused, not measured.
"""

from __future__ import annotations

import json
import tempfile
import xml.etree.ElementTree as ET
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

from . import safe_git

#: How many names of one section the text puts on screen. The FULL count is
#: always in the section header and the overflow is said as "(+N more)", so
#: the cap can never hide a number; a test builds more rows than the cap to
#: prove the line still reports the true total.
DISPLAY_CAP = 40

_LEDGER = "tests/fixtures/unmounted_capabilities.txt"

#: Wall-clock bound on one git read of the scanned repository. The lander
#: runs this after every push, so a repository that makes git hang must not
#: hold a landing: ``git archive`` of this tree measured ~1 s, and 120 s is
#: two orders of magnitude above that.
GIT_TIMEOUT_S = 120


@dataclass
class Snapshot:
    """One scan of one tree: definitions, who names them, what was read."""

    root: str = ""
    #: The ``commit_metrics.reachability`` row -- the counts AND the ceiling
    #: rule, so the report cannot disagree with the ratchet.
    reach: dict[str, Any] = field(default_factory=dict)
    defs: dict[str, tuple[str, int]] = field(default_factory=dict)
    #: name -> mention count in the product trees (own def line excluded)
    product_hits: dict[str, int] = field(default_factory=dict)
    #: name -> mention count under tests/ (own def line NOT excluded, the
    #: ratchet's rule)
    test_hits: dict[str, int] = field(default_factory=dict)
    #: ledger names -> tier recorded there
    ledger: dict[str, str] = field(default_factory=dict)
    coverage: "dict[str, float] | None" = None
    coverage_note: str = ""
    #: True when ``--coverage`` was given: an unreadable one is then an
    #: error to exit non-zero on, not the same as passing no flag.
    coverage_given: bool = False
    #: model -> {"round_id", "pass_rate", "passed", "n", "commit"}
    bench: dict[str, dict] = field(default_factory=dict)
    bench_note: str = ""
    #: The store the bench numbers were read from (or asked for), so the
    #: report says which history its numbers are about.
    history_root: str = ""
    #: False when the root was refused by the instrument's own floor.
    measured: bool = False
    error: str = ""

    # -- classification (read off the one instrument's row) -----------------
    def unreached(self) -> list[str]:
        return list(self.reach.get("unmounted_names") or [])

    def unreached_new(self) -> list[str]:
        """Unreached AND not in the ledger: fresh orphans, the ratchet's
        catch. Names the ledger accepted are NOT called new here."""
        return list(self.reach.get("newly_unreachable") or [])

    def unreached_ledger(self) -> list[str]:
        new = set(self.unreached_new())
        return [n for n in self.unreached() if n not in new]

    def dead_nowhere(self) -> list[str]:
        """Nothing anywhere names them (product, suite, dotted spellings)."""
        return sorted(n for n in self.unreached()
                      if self.test_hits.get(n, 0) == 0)

    def reached(self) -> list[str]:
        unreached = set(self.unreached())
        return sorted(n for n in self.defs if n not in unreached)


def _coverage_from_xml(text: str) -> "tuple[dict[str, float] | None, str]":
    """``{file: percent}`` from the nightly CI's Cobertura ``coverage.xml``.

    ``.github/workflows/ci.yml`` writes ``coverage.xml`` (``coverage xml``)
    and keeps it as the ``coverage`` artifact; that artifact is the real
    measured number this half is supposed to be fed by, so the reader takes
    it as well as coverage.py's own JSON.
    """
    try:
        root = ET.fromstring(text)
    except ET.ParseError as exc:
        return None, f"not measured: coverage XML unreadable ({exc})"
    out: dict[str, float] = {}
    for cls in root.iter("class"):
        name = cls.get("filename") or ""
        rate = cls.get("line-rate")
        if not name or rate is None:
            continue
        try:
            out[name] = float(rate) * 100.0
        except ValueError:
            continue
    if not out:
        return None, "not measured: coverage XML lists no files"
    return out, ""


def _coverage_from_json(path: Path) -> "tuple[dict[str, float] | None, str]":
    """``{file: percent_covered}`` from coverage.py's JSON report.

    ``None`` plus the reason when the file was named but cannot be read: a
    caller must be able to tell "measured zero" from "not measured", and
    the difference decides the exit code.
    """
    try:
        text = path.read_text(errors="replace")
    except OSError as exc:
        return None, (f"not measured: coverage file unreadable "
                      f"({exc.__class__.__name__}: {exc})")
    stripped = text.lstrip()
    if stripped.startswith("<"):
        return _coverage_from_xml(text)
    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        return None, f"not measured: coverage file is neither JSON nor XML ({exc})"
    files = data.get("files")
    if not isinstance(files, dict):
        return None, "not measured: coverage JSON has no 'files' block"
    out: dict[str, float] = {}
    for name, info in files.items():
        try:
            out[str(name)] = float(info["summary"]["percent_covered"])
        except (KeyError, TypeError, ValueError):
            continue
    if not out:
        return None, "not measured: coverage JSON lists no files"
    return out, ""


def _bench_last_per_model(history_root: "Path | str | None",
                          store: "str | None" = None
                          ) -> "tuple[dict[str, dict], str]":
    """Latest graded round per model, from the kept benchmark history.

    *store* receives the resolved root, so the report can say which history
    its numbers came from. A root that does not exist is "not measured: no
    history at <path>" -- an empty reading, not a 0 % rate.
    """
    try:
        from . import bench_history
        base = Path(history_root).expanduser() if history_root else Path(
            bench_history.root())
    except Exception as exc:                    # root refused / store broken
        return {}, f"benchmark history unreadable ({exc.__class__.__name__})"
    if store is not None:
        store.append(str(base))
    if not base.is_dir():
        return {}, f"not measured: no history at {base}"
    try:
        rounds = bench_history.load(base)
    except Exception as exc:                    # store broken mid-read
        return {}, f"benchmark history unreadable ({exc.__class__.__name__})"
    out: dict[str, dict] = {}
    for rnd in rounds:                          # load() is oldest-first
        graded = rnd.graded()
        if not graded:
            continue
        passed = sum(1 for i in graded if i.get("success"))
        out[rnd.model or "(no model)"] = {
            "round_id": rnd.round_id,
            "pass_rate": passed / len(graded),
            "passed": passed, "n": len(graded), "commit": rnd.commit}
    return out, ("" if out else "no graded rounds kept")


def snapshot(root: "Path | str", *,
             coverage_json: "Path | str | None" = None,
             bench_history_root: "Path | str | None" = None,
             read_bench: bool = True) -> Snapshot:
    """Full quality snapshot of the tree at *root* (read-only).

    Every number comes from ``commit_metrics.reachability`` -- the same
    instrument the ratchet measures with, called with ``detail=`` so the
    names listed are the names counted -- so a report line and a ratchet
    failure about the same tree cannot disagree.
    """
    from . import commit_metrics

    root = Path(root)
    snap = Snapshot(root=str(root), coverage_given=coverage_json is not None)
    detail: dict[str, Any] = {}
    snap.reach = commit_metrics.reachability(root, detail=detail)
    snap.measured = snap.reach.get("unmounted") is not None
    snap.error = str(snap.reach.get("error") or "")
    snap.defs = detail.get("defs", {})
    snap.product_hits = detail.get("in_product", {})
    snap.test_hits = detail.get("in_suite", {})
    snap.ledger = detail.get("baseline", {})
    if coverage_json is not None:
        snap.coverage, snap.coverage_note = _coverage_from_json(
            Path(coverage_json))
    else:
        snap.coverage_note = (
            "not measured: no --coverage file was given (the fast CI suite "
            "runs none; coverage is nightly). Pass --coverage coverage.xml "
            "from the nightly artifact, or a coverage.py JSON report")
    if read_bench:
        store: list[str] = []
        snap.bench, snap.bench_note = _bench_last_per_model(
            bench_history_root, store)
        snap.history_root = store[0] if store else ""
    return snap


def resolve_commit(repo: "Path | str", rev: str) -> str:
    """The full commit SHA *rev* names, or ``ValueError``.

    Every comparison below needs it: ``commit_metrics`` matches a kept
    benchmark round by commit PREFIX, so a symbolic revision matched no
    round ("kept rounds: 0") and a branch whose name looks like hex matched
    an unrelated one. Resolving first makes both questions ask about the
    commit a person meant.
    """
    proc = safe_git.run(["rev-parse", "--verify", "--quiet",
                         f"{rev}^{{commit}}"], str(repo), timeout=60)
    sha = (proc.stdout or "").strip()
    if proc.returncode != 0 or not sha:
        detail = (proc.stderr or "").strip()[:200]
        raise ValueError(f"cannot resolve {rev!r} to a commit in {repo}"
                         + (f": {detail}" if detail else ""))
    return sha


def merge_base(repo: "Path | str", base_rev: str, head_rev: str) -> str:
    """The commit both revisions diverged from, or ``ValueError``.

    The diff's BASE side must be the merge base, not the base branch's tip:
    measured against current main, a branch showed "callables removed: 136"
    -- every callable main gained since the fork, reported as this branch's
    removal -- and 0 against the commit it actually forked from.
    """
    proc = safe_git.run(["merge-base", base_rev, head_rev], str(repo),
                        timeout=60)
    sha = (proc.stdout or "").strip()
    if proc.returncode != 0 or not sha:
        detail = (proc.stderr or "").strip()[:200]
        raise ValueError(f"no merge base between {base_rev!r} and "
                         f"{head_rev!r}" + (f": {detail}" if detail else ""))
    return sha


def export_rev(repo: "Path | str", rev: str, dest: "Path | str") -> Path:
    """Extract revision *rev* of *repo* into *dest* (read-only).

    The blobs of the commit's tree, written one by one: exactly what the
    commit holds, so the working tree's uncommitted files never leak into
    a BASE side. Not ``git archive``: it honours the tree's own
    ``.gitattributes``, and one committed ``export-ignore`` line let a
    branch drop its own new dead names and callables from the diff its PR
    carries (measured in the review of #1006). Regular files only -- no
    symlink, no submodule, no path that leaves *dest*.

    *dest* is the caller's: the extraction is a whole checkout (118 MB for
    this tree), so whoever asked for it decides when it goes. The only
    product caller is :func:`diff_revs_text`, which owns both sides in one
    ``TemporaryDirectory`` -- a bare ``mkdtemp`` here left two such trees
    behind on every landing.
    """
    dest = Path(dest)
    dest.mkdir(parents=True, exist_ok=True)
    # Imported here: the prior-art step reads rev_blobs with ``delfin`` as a
    # bare namespace package, where delfin.common's __init__ cannot import.
    from delfin.common.paths import resolved_within
    root = dest.resolve()
    targets: list[tuple[Path, bytes]] = []
    for rel, data in rev_blobs(repo, rev):
        target = resolved_within(dest / rel, root, include_root=False)
        if target is None:
            raise ValueError(f"git ls-tree {rev}: a path leaves the export: {rel!r}")
        targets.append((target, data))
    for target, data in targets:
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(data)
    return dest


def rev_blobs(repo: "Path | str", rev: str, keep=None) -> list[tuple[str, bytes]]:
    """``(path, content)`` of every regular file of *rev*, read-only.

    One ``ls-tree -z`` and one ``cat-file --batch`` for the whole tree -- a
    ``git show`` per file cost a subprocess each. Symlinks and submodules
    stay out. *keep* (a predicate on the path) narrows the set before
    anything is read. The one reader of a revision's files for
    :func:`export_rev` and the land duty's prior-art search. Raises
    ``ValueError`` when git refuses or its output is not what it asked for.
    """
    # Through safe_git, like every other git read in delfin/: the repository
    # this scans is one DELFIN does not control, and a plain subprocess would
    # run whatever its configuration and attributes name.
    proc = safe_git.run(["ls-tree", "-r", "-z", "--full-tree", rev], str(repo),
                        text=False, timeout=GIT_TIMEOUT_S)
    if proc.returncode != 0:
        raise ValueError(
            "git ls-tree " + rev + " failed: "
            + proc.stderr.decode(errors="replace")[:300])
    wanted: list[tuple[str, str]] = []
    for entry in proc.stdout.split(b"\0"):
        if not entry:
            continue
        meta, _, name = entry.partition(b"\t")
        mode, kind, sha = meta.decode().split()
        if kind != "blob" or mode not in ("100644", "100755"):
            continue                    # symlinks and submodules stay out
        rel = name.decode("utf-8", errors="surrogateescape")
        if keep is None or keep(rel):
            wanted.append((sha, rel))
    if not wanted:
        return []
    batch = safe_git.run(["cat-file", "--batch"], str(repo), text=False,
                         input="".join(f"{sha}\n" for sha, _ in wanted).encode(),
                         timeout=GIT_TIMEOUT_S)
    if batch.returncode != 0:
        raise ValueError(
            "git cat-file " + rev + " failed: "
            + batch.stderr.decode(errors="replace")[:300])
    out, at, got = batch.stdout, 0, []
    for sha, rel in wanted:
        nl = out.index(b"\n", at)
        size = int(out[at:nl].split()[2])
        start = nl + 1
        got.append((rel, out[start:start + size]))
        at = start + size + 1
    return got


@dataclass
class DiffResult:
    base: str = ""
    head: str = ""
    improved: list[str] = field(default_factory=list)    # unreached -> reached
    regressed: list[str] = field(default_factory=list)   # reached -> unreached
    #: dead at BASE and not dead at HEAD -- the name was deleted, or it
    #: gained the reference that made it live. Both are the same finding to
    #: a reader: this branch left one fewer dead name behind.
    dead_removed: list[str] = field(default_factory=list)
    dead_added: list[str] = field(default_factory=list)
    defined_added: list[str] = field(default_factory=list)
    defined_removed: list[str] = field(default_factory=list)
    bench: list[dict[str, Any]] = field(default_factory=list)
    #: Per side: did the scan read a population at all? A side whose tree
    #: has no ``delfin/agent`` is NOT a clean diff, it is unmeasured.
    base_measured: bool = True
    head_measured: bool = True
    base_found: int = 0
    head_found: int = 0
    base_error: str = ""
    head_error: str = ""

    @property
    def measured(self) -> bool:
        return self.base_measured and self.head_measured


def diff_snapshots(a: Snapshot, b: Snapshot,
                   a_label: str = "BASE", b_label: str = "HEAD") -> DiffResult:
    """Name-level better/worse between two snapshots (pure, no re-scan)."""
    d = DiffResult(base=a_label, head=b_label,
                   base_measured=a.measured, head_measured=b.measured,
                   base_found=len(a.defs), head_found=len(b.defs),
                   base_error=a.error, head_error=b.error)
    if not d.measured:
        return d
    a_dead = set(a.dead_nowhere())
    b_dead = set(b.dead_nowhere())
    for name in sorted(set(a.defs) | set(b.defs)):
        was, now = name in a.defs, name in b.defs
        if was and not now:
            d.defined_removed.append(name)
            if name in a_dead:
                d.dead_removed.append(name)
            continue
        if now and not was:
            d.defined_added.append(name)
            if name in b_dead:
                d.dead_added.append(name)
            continue
        a_re = a.product_hits.get(name, 0) > 0
        b_re = b.product_hits.get(name, 0) > 0
        if not a_re and b_re:
            d.improved.append(name)
        elif a_re and not b_re:
            d.regressed.append(name)
        # A dead name that gained SOME reference (the suite, a string, a
        # dotted dispatch) is no longer a dead candidate even while the
        # product still does not reach it. Counting only deletions left
        # exactly that improvement unreported.
        if name in a_dead and name not in b_dead:
            d.dead_removed.append(name)
        elif name in b_dead and name not in a_dead:
            d.dead_added.append(name)
    return d


def bench_verdict(base_rev: str, head_rev: str, repo: "Path | str",
                  history_root: "Path | str | None" = None
                  ) -> "tuple[list[dict], str]":
    """The benchmark's own better/worse verdict between two commits.

    Both revisions are resolved to commits first (see :func:`resolve_commit`):
    ``commit_metrics.compare_quality`` matches kept rounds by commit prefix,
    so a symbolic revision silently found none. It otherwise delegates:
    rounds must be comparable on seed mode / task-set / model, and only a
    Newcombe interval excluding zero is called better or worse. Empty list
    plus a reason when no rounds exist for either side -- never a 0 % claim.
    """
    from . import commit_metrics
    try:
        base_sha = resolve_commit(repo, base_rev)
        head_sha = resolve_commit(repo, head_rev)
    except ValueError as exc:
        return [], f"not measured: {exc}"
    try:
        rows = commit_metrics.compare_quality(
            base_sha, head_sha,
            Path(history_root) if history_root else None)
    except Exception as exc:
        return [], f"benchmark comparison unreadable ({exc.__class__.__name__})"
    not_measured = [r for r in rows if r.get("verdict") in
                    ("not measured", "not comparable")]
    if len(not_measured) == len(rows):
        return [], "; ".join(str(r.get("reason", "")) for r in not_measured)
    return rows, ""


def touched_coverage_lines(repo: "Path | str", base_rev: str, head_rev: str,
                           snap_head: Snapshot) -> list[str]:
    """Per-file coverage of the files BASE...HEAD touched (HEAD-side scan).

    Three-dot, so the list is what THIS branch changed relative to where it
    forked -- with the merge base as *base_rev* the two spellings agree, and
    the three-dot form keeps it right if a caller passes a branch tip.

    The diff's coverage question is "did the touched files run in the fast
    suite"; only a measured coverage artifact can answer it, so without one
    the honest line is the note, not a number.
    """
    # safe_git.run is text by default, so stdout/stderr are str here.
    proc = safe_git.run(["diff", "--name-only", f"{base_rev}...{head_rev}"],
                        str(repo), timeout=GIT_TIMEOUT_S)
    if proc.returncode != 0:
        return ["  coverage of touched files: git diff failed ("
                + (proc.stderr or "")[:120] + ")"]
    touched = [f for f in proc.stdout.splitlines()
               if f.endswith(".py")]
    if snap_head.coverage is None:
        # Before the "nothing changed" answer: an unreadable coverage file
        # is what makes the diff exit "not measured", and the line has to
        # say so (review of #1006).
        return ["  coverage of touched files: " + snap_head.coverage_note]
    if not touched:
        return ["  coverage of touched files: no Python file changed"]
    out = []
    for f in touched[:DISPLAY_CAP]:
        pct = next((p for k, p in snap_head.coverage.items()
                    if k == f or k.endswith("/" + f)), None)
        out.append(f"  {f}: " + ("not in coverage data" if pct is None
                                 else f"{pct:.1f}%"))
    if len(touched) > DISPLAY_CAP:
        out.append(f"  (+{len(touched) - DISPLAY_CAP} more)")
    return out


def _unmeasured_side(rev: str, found: int, error: str) -> str:
    """The one honest sentence for a side the scan refused."""
    hint = f"found {found}" if found else "found none"
    return (f"  not measured: no module-level callables under delfin/agent "
            f"at {rev} ({hint}; the scan is defined on that population)")


def diff_revs_text(repo: "Path | str", base_rev: str, head_rev: str, *,
                   coverage_json: "Path | str | None" = None,
                   bench_history_root: "Path | str | None" = None
                   ) -> "tuple[str, bool]":
    """The rendered BASE->HEAD quality diff of one repository.

    Both sides come from ``git archive`` of the named revisions, never the
    working tree: uncommitted files must not read as either side. Used by
    ``delfin-agent metrics diff`` AND by the lander when it opens a PR --
    one mechanism, one text.

    The BASE side is the MERGE BASE of the two revisions, and both sides are
    resolved to commits first (see :func:`merge_base` and
    :func:`resolve_commit`).

    Both extractions live in ONE ``TemporaryDirectory`` this function owns
    and removes on every path, including the raising ones: each is a full
    tree (118 MB here), the lander runs this after every push, and a
    ``mkdtemp`` that nobody removed filled the shared ``/tmp`` two trees at
    a time.

    Returns ``(text, measured)``. ``measured`` is False when either side was
    not a population the scan could read, or when a ``--coverage`` file was
    given and could not be read: the text then says what was not measured
    and the command must not exit 0.
    """
    base_sha = resolve_commit(repo, base_rev)
    head_sha = resolve_commit(repo, head_rev)
    base_side = merge_base(repo, base_sha, head_sha)
    with tempfile.TemporaryDirectory(prefix="delfin-quality-") as tmp:
        tmp_path = Path(tmp)
        base_tree = export_rev(repo, base_side, tmp_path / "base")
        head_tree = export_rev(repo, head_sha, tmp_path / "head")
        b = snapshot(base_tree, coverage_json=coverage_json,
                     bench_history_root=bench_history_root, read_bench=False)
        h = snapshot(head_tree, coverage_json=coverage_json,
                     bench_history_root=bench_history_root, read_bench=False)
        d = diff_snapshots(b, h, f"{base_rev} (merge base {base_side[:9]})",
                           head_rev)
        rows, note = bench_verdict(base_sha, head_sha, repo,
                                   bench_history_root)
        text = render_diff(d, bench_rows=rows, bench_note=note)
        extra = touched_coverage_lines(repo, base_side, head_sha, h)
    measured = d.measured and not (h.coverage_given and h.coverage is None)
    return (text + "\n\n## coverage of touched files\n" + "\n".join(extra),
            measured)


def uncalled_report(root: "Path | str") -> "tuple[int, list[str]]":
    """The uncalled tier of the tree at *root*, as the check prints it.

    ``commit_metrics.uncalled`` is the scan (what something names and
    nothing calls: functions, classes, methods, modules, exports of the
    terminal client); this is its one text, read by ``delfin-agent metrics
    report`` and by the pull-request check ``.github/ci/effect_check.py``.
    Returns ``(code, lines)``: 0 clean, 1 a symbol its ledger does not hold,
    a stale ledger row (the count must equal the ledger's rows) or a
    ledger with more rows than ``ci_proof_of_effect._UNCALLED_MAX_ROWS``, 2 a root
    that was not measured or a ledger row without its reason.
    """
    from . import commit_metrics

    row = commit_metrics.uncalled(Path(root))
    if row.get("error"):
        return 2, [f"dead-code check: {row['error']}"]
    ledger = commit_metrics._UNCALLED_LEDGER
    names = row["uncalled_names"]
    lines = []
    for key in row["newly_uncalled"]:
        path, name = key.split("::", 1)
        what = ("a module nothing imports or names" if name == "<module>"
                else f"the {names[key]} {name} is named, and nothing calls it")
        lines.append(
            f"FAIL: {path}: {what}. Wire it into the entry path that is to "
            "use it and show the run, or delete it; if it is reached in a "
            f"way the scan cannot read, add '{names[key]}<TAB>{key}' with "
            f"the reason to {ledger}")
    for key in row["stale_in_ledger"]:
        lines.append(f"FAIL: {ledger} still lists {key}, which is called "
                     "again or gone: remove the row")
    lines.append(f"dead-code backlog (named, never called): {row['uncalled']} "
                 f"of {row['symbols_defined']} symbols, {row['ceiling']} ledger rows")
    from .ci_proof_of_effect import _UNCALLED_MAX_ROWS
    if row["ceiling"] > _UNCALLED_MAX_ROWS:
        lines.append(
            f"FAIL: {ledger} holds {row['ceiling']} rows and may hold "
            f"{_UNCALLED_MAX_ROWS}: a row was added. Wire or delete the "
            "symbol instead; a row that must stay needs _UNCALLED_MAX_ROWS in "
            "delfin/agent/ci_proof_of_effect.py raised, with the reason")
    failed = len(lines) > 1
    lines.append("dead-code check: " + (
        "findings" if failed else "no new symbol without a caller"))
    return (1 if failed else 0), lines


def _clip(names: list[str], cap: int = DISPLAY_CAP) -> str:
    if not names:
        return "(none)"
    shown = names[:cap]
    out = ", ".join(shown)
    if len(names) > len(shown):
        out += f" (+{len(names) - len(shown)} more)"
    return out


def render_report(snap: Snapshot, *, label: str = "",
                  cap: int = DISPLAY_CAP) -> str:
    t = snap.test_hits
    lines = [f"# quality report{' ' + label if label else ''} "
             f"(root: {snap.root})"]
    if not snap.measured:
        # The ratchet's own lesson, now the instrument's own floor: a root
        # that does not hold the population was NOT measured, and printing
        # zeros for it would read as a clean bill of health.
        lines.append("not measured: " + (snap.error or "the scan was refused"))
        lines.append(f"module-level callables found: {len(snap.defs)}")
        return "\n".join(lines)
    ur_new = snap.unreached_new()
    ur_led = snap.unreached_ledger()
    lines.append(f"module-level callables defined: {len(snap.defs)}")
    lines.append(f"unreached by product code: {len(snap.unreached())} "
                 f"(new/orphan {len(ur_new)}, accepted in ledger "
                 f"{len(ur_led)}; ceiling {snap.reach.get('ceiling')}, "
                 f"within ceiling "
                 f"{'yes' if snap.reach.get('within_ceiling') else 'no'})")
    lines.append(f"reached from product code: {len(snap.reached())}")
    lines.append(f"dead-code candidates (nothing anywhere names them): "
                 f"{len(snap.dead_nowhere())}")
    stale = snap.reach.get("stale_in_baseline") or []
    if stale:
        lines.append(f"ledger names that are now reached ({len(stale)}): "
                     + _clip(list(stale), cap))
    lines.append("")
    lines.append(f"## unreached, NOT in the ledger ({len(ur_new)})")
    for n in ur_new[:cap]:
        f, ln = snap.defs.get(n, ("?", 0))
        tier = "dead (nothing names it)" if t.get(n, 0) == 0 else "test-only"
        lines.append(f"  {n}  {f}:{ln}  [{tier}]")
    if len(ur_new) > cap:
        lines.append(f"  (+{len(ur_new) - cap} more)")
    if not ur_new:
        lines.append("  (none)")
    lines.append("")
    lines.append("## coverage (fast suite)")
    if snap.coverage is None:
        lines.append(f"  {snap.coverage_note}")
    else:
        zero = sorted(m for m, p in snap.coverage.items() if p == 0.0)
        tot = (sum(snap.coverage.values()) / len(snap.coverage)
               if snap.coverage else 0.0)
        lines.append(f"  mean per-file: {tot:.1f}% over "
                     f"{len(snap.coverage)} files (measured)")
        lines.append(f"  files at 0% ({len(zero)}): " + _clip(zero, cap))
        if snap.coverage_note:
            lines.append(f"  note: {snap.coverage_note}")
    lines.append("")
    lines.append("## benchmark, last graded round per model "
                 "(global history: every kept round of this store, whatever "
                 "workspace ran it)")
    if snap.history_root:
        lines.append(f"  history: {snap.history_root}")
    if not snap.bench:
        lines.append(f"  {snap.bench_note or 'no graded rounds kept'}")
    for model, r in sorted(snap.bench.items()):
        lines.append(f"  {model}: {r['pass_rate']:.2%} "
                     f"({r['passed']}/{r['n']}, round {r['round_id']}, "
                     f"commit {str(r['commit'])[:9]})")
    return "\n".join(lines)


def render_diff(diff: DiffResult, *, cap: int = DISPLAY_CAP,
                bench_rows: "Optional[list[dict]]" = None,
                bench_note: str = "") -> str:
    lines = [f"# quality diff {diff.base} -> {diff.head}"]
    if not diff.measured:
        # An unmeasured side is not a clean diff. Printing "callables
        # removed: 0 | added: 0" for a tree the scan never read is the
        # same trap as "0 unreachable" for an empty root.
        if not diff.base_measured:
            lines.append(_unmeasured_side(diff.base, diff.base_found,
                                          diff.base_error))
        if not diff.head_measured:
            lines.append(_unmeasured_side(diff.head, diff.head_found,
                                          diff.head_error))
    else:
        lines.append(f"improved (unreached -> reached): {len(diff.improved)}")
        lines.append("  " + _clip(diff.improved, cap))
        lines.append(f"regressed (reached -> unreached): {len(diff.regressed)}")
        lines.append("  " + _clip(diff.regressed, cap))
        lines.append(f"dead names removed: {len(diff.dead_removed)}  |  "
                     f"new dead names: {len(diff.dead_added)}")
        if diff.dead_added:
            lines.append("  new dead: " + _clip(diff.dead_added, cap))
        lines.append(f"callables removed: {len(diff.defined_removed)}  |  "
                     f"added: {len(diff.defined_added)}")
    lines.append("")
    lines.append("## benchmark delta (global history: rounds kept for these "
                 "commits, whatever workspace ran them)")
    if bench_rows:
        for r in bench_rows:
            lines.append(
                f"  {r.get('number')}: {r.get('verdict')}"
                + (f" ({r.get('reason')})" if r.get("reason") else ""))
    else:
        lines.append("  not measured: "
                     + (bench_note or "no rounds kept for either commit"))
    return "\n".join(lines)
