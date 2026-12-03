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

This module is a CONSUMER of the existing instrument, never a second copy:
the definitions, mention counting (ledger-excluded, tokenised, dotted
dispatch) and baseline reading all come from :mod:`commit_metrics`, so the
report and the ratchet cannot drift on what "reachable" means.

What a line of the report means:

* ``reached``  -- a product file other than the ``def`` line itself names
  the callable. The entry shown is the FIRST MENTION (file:line), which is
  a reference, not a proof of a call path: proving the call is the gate's
  real-run probe's job, not this report's.
* ``test-only`` -- the suite names it, the product does not.
* ``dead (nowhere)`` -- nothing anywhere names it: dead-code candidate.

Names the ledger has accepted are separated from NEW unreached names: a
seen-and-accepted name and a fresh orphan are different findings.

Coverage and benchmark are printed from measured artifacts or the report
says "not measured" -- it never prints a number it did not read. The fast
CI suite runs no coverage (``.github/workflows/ci.yml`` puts coverage on
the nightly schedule), so the default coverage line is exactly that
sentence; ``--coverage coverage.json`` (coverage.py's JSON report) turns it
into per-file percentages and names the files at 0 %.

The scan is root-parameterized on purpose: the same product code answers
the question for a fixture repository in a test and for this checkout, so
the instrument is validated on inputs whose true answer is known (the
fixture plants one unreached function and one dead helper and the report
must name both) instead of only on the one tree whose truth nobody wrote
down. The fixture mirrors the product layout (``delfin/agent/...``,
``tests/``, ``tests/fixtures/unmounted_capabilities.txt``) because that is
the population the instrument is defined on.
"""

from __future__ import annotations

import json
import tarfile
import tempfile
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


@dataclass
class Snapshot:
    """One scan of one tree: definitions, who names them, what was read."""

    root: str = ""
    defs: dict[str, tuple[str, int]] = field(default_factory=dict)
    #: name -> mention count in the product trees (own def line excluded)
    product_hits: dict[str, int] = field(default_factory=dict)
    #: name -> first "file:line" mentioning it in the product trees
    first_entry: dict[str, str] = field(default_factory=dict)
    #: name -> mention count under tests/ (own def line NOT excluded, the
    #: ratchet's rule)
    test_hits: dict[str, int] = field(default_factory=dict)
    #: ledger names -> tier recorded there
    ledger: dict[str, str] = field(default_factory=dict)
    coverage: "dict[str, float] | None" = None
    coverage_note: str = ""
    #: model -> {"round_id", "pass_rate", "passed", "n", "commit"}
    bench: dict[str, dict] = field(default_factory=dict)
    bench_note: str = ""

    # -- classification ----------------------------------------------------
    def unreached(self) -> list[str]:
        return sorted(n for n in self.defs if self.product_hits.get(n, 0) == 0)

    def unreached_new(self) -> list[str]:
        """Unreached AND not in the ledger: fresh orphans, the ratchet's
        catch. Names the ledger accepted are NOT called new here."""
        return sorted(n for n in self.unreached() if n not in self.ledger)

    def unreached_ledger(self) -> list[str]:
        return sorted(n for n in self.unreached() if n in self.ledger)

    def dead_nowhere(self) -> list[str]:
        """Nothing anywhere names them (product, suite, dotted spellings)."""
        return sorted(n for n in self.unreached()
                      if self.test_hits.get(n, 0) == 0)

    def reached(self) -> list[str]:
        return sorted(n for n in self.defs if self.product_hits.get(n, 0))


def _coverage_from_json(path: Path) -> "tuple[dict[str, float], str]":
    """``{file: percent_covered}`` from a coverage.py JSON report."""
    try:
        data = json.loads(path.read_text(errors="replace"))
    except (OSError, json.JSONDecodeError) as exc:
        return {}, f"coverage file unreadable ({exc.__class__.__name__})"
    files = data.get("files")
    if not isinstance(files, dict):
        return {}, "coverage JSON has no 'files' block"
    out: dict[str, float] = {}
    for name, info in files.items():
        try:
            out[str(name)] = float(info["summary"]["percent_covered"])
        except (KeyError, TypeError, ValueError):
            continue
    return out, ("" if out else "coverage JSON lists no files")


def _bench_last_per_model(history_root: "Path | str | None"
                          ) -> "tuple[dict[str, dict], str]":
    """Latest graded round per model, from the kept benchmark history."""
    try:
        from . import bench_history
        rounds = bench_history.load(history_root)
    except Exception as exc:                    # root refused / store broken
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

    Every number comes from ``commit_metrics`` -- the same instrument the
    ratchet test uses -- so a report line and a ratchet failure about the
    same tree cannot disagree.
    """
    from . import commit_metrics

    root = Path(root)
    snap = Snapshot(root=str(root))
    snap.defs = commit_metrics.definitions(root)
    ledger_path = root / _LEDGER
    snap.ledger = (commit_metrics.read_baseline(ledger_path)
                   if ledger_path.is_file() else {})
    snap.product_hits = commit_metrics.mentions(
        root / "delfin", snap.defs, skip_own_definition=True,
        skip_paths=[ledger_path], repo_root=root,
        first_hits=snap.first_entry)
    suite = root / "tests"
    snap.test_hits = (commit_metrics.mentions(
        suite, snap.defs, skip_own_definition=False,
        skip_paths=[ledger_path], repo_root=root)
        if suite.is_dir() else {n: 0 for n in snap.defs})
    if coverage_json is not None:
        snap.coverage, snap.coverage_note = _coverage_from_json(
            Path(coverage_json))
    else:
        snap.coverage_note = (
            "coverage not measured: the fast CI suite runs none (coverage "
            "is nightly); pass --coverage <coverage.py json> to measure it")
    if read_bench:
        snap.bench, snap.bench_note = _bench_last_per_model(bench_history_root)
    return snap


def export_rev(repo: "Path | str", rev: str) -> Path:
    """Extract revision *rev* of *repo* into a fresh temp tree (read-only).

    ``git archive`` so the tree holds exactly what the commit holds: the
    working tree's uncommitted files must not leak into a BASE side.
    """
    repo = Path(repo)
    tmp = Path(tempfile.mkdtemp(prefix="delfin-quality-"))
    # Through safe_git, like every other git read in delfin/: the repository
    # this scans is one DELFIN does not control, and a plain subprocess would
    # run whatever its configuration and attributes name.
    proc = safe_git.run(["archive", "--format=tar", rev], str(repo),
                        text=False, timeout=300)
    if proc.returncode != 0:
        raise ValueError(
            "git archive " + rev + " failed: "
            + proc.stderr.decode(errors="replace")[:300])
    import io
    with tarfile.open(fileobj=io.BytesIO(proc.stdout)) as tar:
        try:
            tar.extractall(tmp, filter="data")
        except TypeError:                       # older tarfile: no filter kw
            tar.extractall(tmp)
    return tmp


@dataclass
class DiffResult:
    base: str = ""
    head: str = ""
    improved: list[str] = field(default_factory=list)    # unreached -> reached
    regressed: list[str] = field(default_factory=list)   # reached -> unreached
    dead_removed: list[str] = field(default_factory=list)
    dead_added: list[str] = field(default_factory=list)
    defined_added: list[str] = field(default_factory=list)
    defined_removed: list[str] = field(default_factory=list)
    bench: list[dict[str, Any]] = field(default_factory=list)


def diff_snapshots(a: Snapshot, b: Snapshot,
                   a_label: str = "BASE", b_label: str = "HEAD") -> DiffResult:
    """Name-level better/worse between two snapshots (pure, no re-scan)."""
    d = DiffResult(base=a_label, head=b_label)
    for name in sorted(set(a.defs) | set(b.defs)):
        was, now = name in a.defs, name in b.defs
        if was and not now:
            d.defined_removed.append(name)
            if name in a.dead_nowhere():
                d.dead_removed.append(name)
            continue
        if now and not was:
            d.defined_added.append(name)
            if name in b.dead_nowhere():
                d.dead_added.append(name)
            continue
        a_re = a.product_hits.get(name, 0) > 0
        b_re = b.product_hits.get(name, 0) > 0
        if not a_re and b_re:
            d.improved.append(name)
        elif a_re and not b_re:
            d.regressed.append(name)
    return d


def bench_verdict(base_rev: str, head_rev: str, repo: "Path | str",
                  history_root: "Path | str | None" = None
                  ) -> "tuple[list[dict], str]":
    """The benchmark's own better/worse verdict between two commits.

    Delegates to ``commit_metrics.compare_quality``: rounds must be
    comparable on seed mode / task-set / model, and only a Newcombe
    interval excluding zero is called better or worse. Empty list plus a
    reason when no rounds exist for either side -- never a 0% claim.
    """
    from . import commit_metrics
    try:
        rows = commit_metrics.compare_quality(
            base_rev, head_rev,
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
    """Per-file coverage of the files BASE..HEAD touched (HEAD-side scan).

    The diff's coverage question is "did the touched files run in the fast
    suite"; only a measured coverage JSON can answer it, so without one the
    honest line is the note, not a number.
    """
    # safe_git.run is text by default, so stdout/stderr are str here.
    proc = safe_git.run(["diff", "--name-only", base_rev, head_rev], str(repo),
                        timeout=300)
    if proc.returncode != 0:
        return ["  coverage of touched files: git diff failed ("
                + proc.stderr[:120] + ")"]
    touched = [f for f in proc.stdout.splitlines()
               if f.endswith(".py")]
    if not touched:
        return ["  coverage of touched files: no Python file changed"]
    if snap_head.coverage is None:
        return ["  coverage of touched files: " + snap_head.coverage_note]
    out = []
    for f in touched[:DISPLAY_CAP]:
        pct = next((p for k, p in snap_head.coverage.items()
                    if k == f or k.endswith("/" + f)), None)
        out.append(f"  {f}: " + ("not in coverage data" if pct is None
                                 else f"{pct:.1f}%"))
    if len(touched) > DISPLAY_CAP:
        out.append(f"  (+{len(touched) - DISPLAY_CAP} more)")
    return out


def diff_revs_text(repo: "Path | str", base_rev: str, head_rev: str, *,
                   coverage_json: "Path | str | None" = None,
                   bench_history_root: "Path | str | None" = None) -> str:
    """The rendered BASE->HEAD quality diff of one repository.

    Both sides come from ``git archive`` of the named revisions, never the
    working tree: uncommitted files must not read as either side. Used by
    the ``quality diff`` command AND by the lander when it opens a PR --
    one mechanism, one text.
    """
    base_tree = export_rev(repo, base_rev)
    head_tree = export_rev(repo, head_rev)
    b = snapshot(base_tree, coverage_json=coverage_json,
                 bench_history_root=bench_history_root, read_bench=False)
    h = snapshot(head_tree, coverage_json=coverage_json,
                 bench_history_root=bench_history_root, read_bench=False)
    d = diff_snapshots(b, h, base_rev, head_rev)
    rows, note = bench_verdict(base_rev, head_rev, repo, bench_history_root)
    text = render_diff(d, bench_rows=rows, bench_note=note)
    extra = touched_coverage_lines(repo, base_rev, head_rev, h)
    return text + "\n\n## coverage of touched files\n" + "\n".join(extra)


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
    ur_new = snap.unreached_new()
    ur_led = snap.unreached_ledger()
    lines = [f"# quality report{' ' + label if label else ''} "
             f"(root: {snap.root})"]
    if not snap.defs:
        # The ratchet's own lesson: a scan that read nothing must not
        # report "nothing unreachable" -- an empty root is not measured,
        # it is a broken root.
        lines.append("ERROR: the scan found NO module-level callables under "
                     f"{snap.root} -- this root was not measured, and the "
                     "counts below are not counts of zero")
    lines.append(f"module-level callables defined: {len(snap.defs)}")
    lines.append(f"reached from product code: {len(snap.reached())}")
    lines.append(f"unreached by product code: {len(ur_new) + len(ur_led)} "
                 f"(new/orphan {len(ur_new)}, accepted in ledger "
                 f"{len(ur_led)})")
    lines.append(f"dead-code candidates (nothing anywhere names them): "
                 f"{len(snap.dead_nowhere())}")
    lines.append("")
    lines.append(f"## unreached, NOT in the ledger ({len(ur_new)})")
    for n in ur_new[:cap]:
        f, ln = snap.defs[n]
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
    lines.append("## benchmark, last graded round per model")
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
    lines.append("## benchmark delta")
    if bench_rows:
        for r in bench_rows:
            lines.append(
                f"  {r.get('number')}: {r.get('verdict')}"
                + (f" ({r.get('reason')})" if r.get("reason") else ""))
    else:
        lines.append(f"  not measured: {bench_note or 'no rounds kept for either commit'}")
    return "\n".join(lines)
