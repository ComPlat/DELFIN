#!/usr/bin/env python3
"""Split of the fast suite across CI runners, and the check that nothing fell out.

Input
    The node ids pytest collects for ``-m "not slow"`` (the universe), and
    ``test-durations.json`` next to this file: seconds per test file on a
    GitHub-hosted ubuntu-latest runner.

Output
    ``plan()``: test file -> shard index 1..N.
    ``verify()``: the problems found in N shard reports, empty when the
    shards together ran the universe exactly once.

Semantics
    The unit is the test FILE, so module-scoped fixtures and module state
    stay inside one process, as they do in an unsharded run. Files are
    assigned longest first to the shard with the least load so far (ties:
    path, then lowest shard index), which is deterministic for a given
    universe and durations file. A file the durations file does not know is
    weighted with the p95 (nearest rank) of the known durations -- see
    UNMEASURED_QUANTILE -- and assigned the same way: a new file is always
    placed, and only moves the plan, which every shard recomputes identically
    from the same commit.

    Each shard collects the whole suite (shard_plugin.py), runs its own
    files and writes a report directory: meta.json, universe.txt,
    selected.txt, ran.txt, durations.json. ``verify`` passes only if there
    are exactly N reports for shards 1..N, all for the expected commit, all
    with the same universe and the same plan, the selected sets are
    disjoint by node id and by file and their union is the universe, every
    selected test finished and nothing else did, and pytest exited 0 in
    every shard. A missing report, file or field is a failure.

    A pull request may run a SELECTION instead (select_tests.py): the test
    files its change can reach. Every shard reads the same selection.json,
    keeps the collected tests of the selected files, plans them over the
    first ``active`` shards and copies the document into its report with
    its digest in meta.json; a shard past ``active`` runs nothing and
    writes an idle report (``idle``) without installing or collecting. Then
    ``verify`` also requires one selection digest across all reports, a
    union equal to the collected tests of the selected files (not the whole
    universe), and nothing selected past ``active``. A selection is refused
    unless the caller allows it (``--event pull_request``): on main, in the
    merge queue and on the nightly the full suite is the only valid result.

    ``durations`` (the command that regenerates the weights) fails closed:
    the reports go through the same ``verify`` the CI job runs, so a missing
    report, a shard whose pytest exited non-zero, or a test that did not
    finish refuses the write (exit 1, no JSON on stdout). A partial file
    would silently book the shards it missed at the unmeasured weight.

Rejected alternatives
    A planning job that collects once and hands file lists to the shards:
    one more serial job (install + collection, about two minutes on the
    runner) in front of every shard. ``--collect-only`` per shard followed
    by a run over a file list: two collections per shard, and the universe
    and the run would come from different processes. pytest-split and
    pytest-xdist: third-party plugins outside the dependency set, and xdist
    in one process tree reports shared-state failures a serial run does
    not. Splitting by node id: a module fixture would run in several
    shards and a file would be split across processes. Hash-only
    assignment: no balancing; over the measured durations with 4 shards
    its slowest shard is 767 s against 702 s here (+9 %).

Commands
    plan --collected FILE [--shards N] [--overhead S] [--list K]
        expected seconds per shard for a ``pytest --collect-only -q``
        listing: tests, and wall time with S seconds of per-runner setup
        (default 130: checkout 8 s, install 65 s, collection 52 s and the
        upload, from job 116555067461); --list prints the files of
        shard K.
    verify ROOT --shards N [--sha SHA] [--event NAME]
        the aggregator check over downloaded shard reports; exit 1 on any
        problem, and a summary appended to $GITHUB_STEP_SUMMARY when set.
        A selected run passes only with --event pull_request.
    idle --shard K --shards N --selection FILE --out DIR [--sha SHA]
        the report of shard K when the selection leaves it nothing to run
        (K > active); refuses (exit 1) when the selection gives K work.
    durations ROOT
        a new test-durations.json from the reports of green runs, one
        ROOT per run (several allowed): each file is booked at the MEDIAN
        of its seconds over the runs that measured it:
            gh run download <run-id> -p 'tests-shard-*' -D /tmp/shards/<run-id>
            python3 .github/ci/ci_shards.py durations /tmp/shards/* \\
                > .github/ci/test-durations.json
        Why several: one run's seconds per file carry that run's noise, and
        the greedy fill packs files to the second. Measured over six green
        runs on main (2026-12-21..23), single files moved 2-3.5x between
        runs (the slowest 166-578 s), and a plan from one run put its worst
        shard at 1.06-1.50x the mean on the others; the median of five put
        it at 1.03-1.27x on the run left out, 1.11x on the newest.

Standard library only: the aggregator runs it on the runner's python3
without installing anything.
"""

from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import sys
from collections import Counter
from pathlib import Path

HERE = Path(__file__).resolve().parent
DURATIONS = HERE / "test-durations.json"

REPORT_FILES = ("meta.json", "universe.txt", "selected.txt", "ran.txt")
SELECTION_FILE = "selection.json"

#: The rule a file with no measured duration is booked by: the nearest-rank
#: quantile of the durations of the files being planned (see
#: ``unmeasured_weight``). The median this replaced was measured against the
#: corpus: hiding the K heaviest files (K=1..30,50) and scoring against the
#: true durations, the median booked the worst shard at 1.33x its mean share,
#: the p95 at 1.18x. It is not higher than the p95 because the fill is charged
#: to every unmeasured file and to no shard alone: on this tree's 128
#: unmeasured files a p95 fill overbooks the fast suite's estimated wall time
#: by 11 %, the file maximum by 315 %, and the per-test-count alternative
#: measured worse (1.31x spread, 18 % overbooking).
UNMEASURED_QUANTILE = 0.95


def file_of(nodeid: str) -> str:
    return nodeid.split("::", 1)[0]


def load_durations(path: Path | str = DURATIONS) -> dict[str, float]:
    data = json.loads(Path(path).read_text(encoding="utf-8"))
    files = data["files"]
    return {str(k): float(v) for k, v in files.items()}


def unmeasured_weight(files, durations: dict[str, float]) -> float:
    """The seconds a file with no measured duration is booked at.

    The nearest-rank ``UNMEASURED_QUANTILE`` of the durations known for the
    files being planned, so the rule is stated in one place and both the
    planner and its human-readable report use it. 1.0 s when nothing is known
    at all. The median this replaced booked a new file at 0.07 s while the
    heaviest unmeasured file in this repository takes 228 s.
    """
    known = sorted(durations[f] for f in files if f in durations)
    if not known:
        return 1.0
    return known[math.ceil(UNMEASURED_QUANTILE * len(known)) - 1]


def plan(files, durations: dict[str, float], shards: int) -> dict[str, int]:
    """Assign every file to one shard in 1..shards (longest first)."""
    if shards < 1:
        raise ValueError(f"shards must be >= 1, got {shards}")
    files = sorted(set(files))
    default = unmeasured_weight(files, durations)
    weight = {f: durations.get(f, default) for f in files}
    load = [0.0] * shards
    out: dict[str, int] = {}
    for f in sorted(files, key=lambda f: (-weight[f], f)):
        k = min(range(shards), key=lambda i: (load[i], i))
        out[f] = k + 1
        load[k] += weight[f]
    return out


def plan_digest(assignment: dict[str, int]) -> str:
    text = "\n".join(f"{f}\t{k}" for f, k in sorted(assignment.items()))
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def load_selection(path: Path | str | None) -> tuple[dict | None, str]:
    """(selection, digest) from a selection.json; (None, "") for none.

    No file, or a document in full mode, is the full suite. A document
    that is present but unreadable or malformed raises: a shard must not
    guess what it was asked to run.
    """
    if path is None or not Path(path).is_file():
        return None, ""
    raw = Path(path).read_bytes()
    doc = json.loads(raw.decode("utf-8"))
    if doc.get("mode") == "full":
        return None, ""
    if doc.get("mode") != "selected":
        raise ValueError(f"{path}: unknown selection mode {doc.get('mode')!r}")
    files, active = doc["files"], int(doc["active"])
    if not isinstance(files, list) or not all(isinstance(f, str) for f in files):
        raise ValueError(f"{path}: files is not a list of paths")
    if active < 1:
        raise ValueError(f"{path}: active must be >= 1, got {active}")
    return doc, hashlib.sha256(raw).hexdigest()


def plan_selection(universe, durations: dict[str, float], shards: int,
                   selection: dict | None) -> dict[str, int]:
    """file -> shard for a run: the whole universe, or the selected files
    over the selection's first ``active`` shards (never more than
    ``shards``)."""
    files = {file_of(n) for n in universe}
    if selection is None:
        return plan(files, durations, shards)
    chosen = files & set(selection["files"])
    if not chosen:
        return {}
    return plan(chosen, durations, min(int(selection["active"]), shards))


def _lines(path: Path) -> list[str]:
    return [l for l in path.read_text(encoding="utf-8").splitlines() if l]


def _read_report(d: Path, problems: list[str]) -> dict | None:
    missing = [n for n in REPORT_FILES if not (d / n).is_file()]
    if missing:
        problems.append(f"{d.name}: missing {', '.join(missing)}")
        return None
    try:
        meta = json.loads((d / "meta.json").read_text(encoding="utf-8"))
        rep = {
            "dir": d.name,
            "shard": int(meta["shard"]),
            "shards": int(meta["shards"]),
            "sha": str(meta["sha"]),
            "exitstatus": int(meta["exitstatus"]),
            "plan": str(meta["plan_digest"]),
            "idle": bool(meta.get("idle", False)),
            "selection": str(meta.get("selection", "")),
            "universe": _lines(d / "universe.txt"),
            "selected": _lines(d / "selected.txt"),
            "ran": _lines(d / "ran.txt"),
        }
    except (KeyError, TypeError, ValueError) as exc:
        problems.append(f"{d.name}: unreadable report ({exc!r})")
        return None
    seconds = 0.0
    if (d / "durations.json").is_file():
        try:
            seconds = sum(json.loads(
                (d / "durations.json").read_text(encoding="utf-8")).values())
        except (ValueError, AttributeError, TypeError):
            pass
    rep["seconds"] = seconds
    rep["doc"] = None
    if rep["selection"]:
        try:
            rep["doc"], digest = load_selection(d / SELECTION_FILE)
        except (KeyError, TypeError, ValueError) as exc:
            problems.append(f"{d.name}: unreadable selection ({exc!r})")
            return None
        if digest != rep["selection"]:
            problems.append(f"{d.name}: selection.json does not match the "
                            "digest its meta.json names")
            return None
    return rep


def verify(root: Path | str, shards: int, sha: str | None = None,
           allow_selection: bool = False):
    """Return (problems, summary lines) for the reports under root.

    ``allow_selection``: a selected run (a pull request's) may pass;
    without it every report must have run the full suite.
    """
    root = Path(root)
    problems: list[str] = []
    if not root.is_dir():
        return [f"{root}: no reports were downloaded"], []
    dirs = sorted(p for p in root.iterdir() if p.is_dir())
    reports = [r for r in (_read_report(d, problems) for d in dirs) if r]
    if len(dirs) != shards:
        problems.append(f"expected {shards} shard reports, found {len(dirs)}")

    seen = Counter(r["shard"] for r in reports)
    for k, n in sorted(seen.items()):
        if n > 1:
            problems.append(f"shard {k} reported {n} times")
        if not 1 <= k <= shards:
            problems.append(f"shard {k} is outside 1..{shards}")
    for k in range(1, shards + 1):
        if k not in seen:
            problems.append(f"shard {k} has no report")

    for r in reports:
        if r["shards"] != shards:
            problems.append(f"{r['dir']}: split {r['shards']} ways, "
                            f"expected {shards}")
        if sha is not None and r["sha"] != sha:
            problems.append(f"{r['dir']}: commit {r['sha']}, expected {sha}")
        if r["exitstatus"] != 0:
            problems.append(f"{r['dir']}: pytest exit status {r['exitstatus']}")
        dup = [n for n, c in Counter(r["ran"]).items() if c > 1]
        if dup:
            problems.append(f"{r['dir']}: {len(dup)} test(s) ran twice, "
                            f"e.g. {dup[0]}")
        sel, ran = set(r["selected"]), set(r["ran"])
        if sel - ran:
            problems.append(f"{r['dir']}: {len(sel - ran)} selected test(s) "
                            f"did not finish, e.g. {sorted(sel - ran)[0]}")
        if ran - sel:
            problems.append(f"{r['dir']}: {len(ran - sel)} test(s) ran that "
                            f"were not selected, e.g. {sorted(ran - sel)[0]}")

    if not reports:
        return problems or ["no readable shard report"], []

    digests = {r["selection"] for r in reports}
    if len(digests) != 1:
        problems.append("the shards ran different selections "
                        f"({len(digests)} distinct)")
    doc = next((r["doc"] for r in reports if r["doc"] is not None), None)
    if doc is not None and not allow_selection:
        problems.append("a selection ran where the full suite is required "
                        "(only a pull request may run a selection)")
    active = min(int(doc["active"]), shards) if doc is not None else shards
    for r in reports:
        if r["idle"] and doc is None:
            problems.append(f"{r['dir']}: idle in a full run")
        if r["idle"] and r["shard"] <= active:
            problems.append(f"{r['dir']}: idle although the selection gives "
                            f"shards 1..{active} work")
        if r["idle"] and (r["selected"] or r["ran"] or r["universe"]):
            problems.append(f"{r['dir']}: an idle report that lists tests")
        if r["shard"] > active and r["selected"]:
            problems.append(f"{r['dir']}: selected tests past the "
                            f"{active} active shard(s)")

    collecting = [r for r in reports if not r["idle"]]
    if not collecting:
        problems.append("no shard collected the suite")
        return problems, []
    first = collecting[0]
    universe = set(first["universe"])
    if not universe:
        problems.append(f"{first['dir']}: empty universe")
    for r in collecting[1:]:
        if set(r["universe"]) != universe:
            diff = set(r["universe"]) ^ universe
            problems.append(f"{r['dir']}: collected a different suite than "
                            f"{first['dir']} ({len(diff)} node ids "
                            f"differ, e.g. {sorted(diff)[0]})")
    if len({r["plan"] for r in collecting}) != 1:
        problems.append("the shards computed different plans")
    expected = universe if doc is None else {
        n for n in universe if file_of(n) in set(doc["files"])}

    owner: dict[str, str] = {}
    file_owner: dict[str, str] = {}
    for r in reports:
        for nodeid in r["selected"]:
            if nodeid in owner and owner[nodeid] != r["dir"]:
                problems.append(f"{nodeid} selected by {owner[nodeid]} "
                                f"and {r['dir']}")
            owner.setdefault(nodeid, r["dir"])
        for f in {file_of(n) for n in r["selected"]}:
            if f in file_owner and file_owner[f] != r["dir"]:
                problems.append(f"{f} split between {file_owner[f]} "
                                f"and {r['dir']}")
            file_owner.setdefault(f, r["dir"])
    union = set(owner)
    if expected - union:
        problems.append(f"{len(expected - union)} collected test(s) ran in "
                        f"no shard, e.g. {sorted(expected - union)[0]}")
    if union - expected:
        problems.append(f"{len(union - expected)} selected test(s) are not "
                        f"in the {'collected suite' if doc is None else 'selection'}"
                        f", e.g. {sorted(union - expected)[0]}")

    summary = ["| shard | files | tests | finished | exit | seconds |",
               "|---|---|---|---|---|---|"]
    for r in sorted(reports, key=lambda r: r["shard"]):
        files = len({file_of(n) for n in r["selected"]})
        summary.append(f"| {r['shard']}/{r['shards']} | {files} | "
                       f"{len(r['selected'])} | {len(set(r['ran']))} | "
                       f"{r['exitstatus']} | {r['seconds']:.0f} |"
                       + (" idle: nothing selected" if r["idle"] else ""))
    summary.append(f"\nuniverse: {len(universe)} tests in "
                   f"{len({file_of(n) for n in universe})} files; "
                   f"union of shards: {len(union)}")
    if doc is None:
        summary.append("\n**Full suite**: every collected test ran.")
    else:
        summary.append(
            f"\n**Selection** (pull request): {len(expected)} of "
            f"{len(universe)} collected tests "
            f"({len({file_of(n) for n in expected})} of "
            f"{len({file_of(n) for n in universe})} files) on {active} of "
            f"{shards} shards; {doc.get('reason', '')}. "
            f"{len(doc.get('changed', []))} changed files. The full suite "
            "runs on main after the merge.")
    return problems, summary


def write_idle_report(out: Path | str, shard: int, shards: int,
                      selection_path: Path | str, sha: str) -> list[str]:
    """The report of a shard the selection leaves without work; problems
    (and nothing written) when it is not idle."""
    try:
        doc, digest = load_selection(selection_path)
    except (OSError, KeyError, TypeError, ValueError) as exc:
        return [f"unreadable selection ({exc!r})"]
    if doc is None:
        return ["the selection is the full suite: no shard is idle"]
    if not 1 <= shard <= shards:
        return [f"shard {shard} is outside 1..{shards}"]
    if shard <= min(int(doc["active"]), shards):
        return [f"shard {shard} has work: the selection uses shards "
                f"1..{doc['active']}"]
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    for name in ("universe.txt", "selected.txt", "ran.txt"):
        (out / name).write_text("", encoding="utf-8")
    (out / "durations.json").write_text("{}", encoding="utf-8")
    (out / SELECTION_FILE).write_bytes(Path(selection_path).read_bytes())
    (out / "meta.json").write_text(json.dumps({
        "shard": shard, "shards": shards, "sha": sha, "exitstatus": 0,
        "plan_digest": "", "idle": True, "selection": digest}, indent=1),
        encoding="utf-8")
    return []


def _declared_shards(root: Path | str):
    """The one shard count the reports under root declare, and problems.

    ``verify`` needs to be told how many shards to expect; ``durations`` reads
    it from the reports themselves rather than guessing (a wrong guess is how
    a partial download was booked as a complete one). Returns (None,
    problems) when the reports declare no single count.
    """
    root = Path(root)
    if not root.is_dir():
        return None, [f"{root}: no reports were downloaded"]
    declared = set()
    unreadable = []
    for d in sorted(p for p in root.iterdir() if p.is_dir()):
        p = d / "meta.json"
        if not p.is_file():
            unreadable.append(d.name)
            continue
        try:
            declared.add(int(json.loads(p.read_text(encoding="utf-8"))["shards"]))
        except (KeyError, TypeError, ValueError):
            unreadable.append(d.name)
    if unreadable:
        return None, [f"{len(unreadable)} report(s) without a readable "
                      f"shard count: {', '.join(unreadable[:5])}"]
    if len(declared) != 1:
        return None, [f"the reports declare no single shard count "
                      f"(found {sorted(declared) or 'none'})"]
    return declared.pop(), []


def median_durations(roots) -> dict[str, float]:
    """Seconds per file: the median over the runs (one ROOT each) that
    measured it. One run gives that run's seconds unchanged."""
    runs = [merged_durations(r) for r in roots]
    out: dict[str, float] = {}
    for f in sorted(set().union(*runs)):
        seen = sorted(run[f] for run in runs if f in run)
        mid = len(seen) // 2
        out[f] = (seen[mid] if len(seen) % 2
                  else (seen[mid - 1] + seen[mid]) / 2.0)
    return out


def merged_durations(root: Path | str) -> dict[str, float]:
    out: dict[str, float] = {}
    for d in sorted(Path(root).iterdir()):
        p = d / "durations.json"
        if p.is_file():
            for f, s in json.loads(p.read_text(encoding="utf-8")).items():
                out[f] = out.get(f, 0.0) + float(s)
    return out


def _collected(path: str) -> list[str]:
    return [l.strip() for l in Path(path).read_text(encoding="utf-8")
            .splitlines() if "::" in l]


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n", 1)[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    p = sub.add_parser("plan")
    p.add_argument("--collected", required=True)
    p.add_argument("--durations", default=str(DURATIONS))
    p.add_argument("--shards", type=int, default=4)
    p.add_argument("--overhead", type=float, default=130.0)
    p.add_argument("--list", type=int, default=None)
    v = sub.add_parser("verify")
    v.add_argument("root")
    v.add_argument("--shards", type=int, required=True)
    v.add_argument("--sha", default=None)
    v.add_argument("--event", default="",
                   help="the triggering event; pull_request allows a "
                        "selected run")
    i = sub.add_parser("idle")
    i.add_argument("--shard", type=int, required=True)
    i.add_argument("--shards", type=int, required=True)
    i.add_argument("--selection", required=True)
    i.add_argument("--out", required=True)
    i.add_argument("--sha", default=os.environ.get("GITHUB_SHA", ""))
    d = sub.add_parser("durations")
    d.add_argument("root", nargs="+",
                   help="one directory of shard reports per green run")
    a = ap.parse_args(argv)

    if a.cmd == "plan":
        ids = _collected(a.collected)
        durations = load_durations(a.durations)
        files = sorted({file_of(n) for n in ids})
        assignment = plan(files, durations, a.shards)
        if a.list is not None:
            print("\n".join(f for f in files if assignment[f] == a.list))
            return 0
        tests = Counter(assignment[file_of(n)] for n in ids)
        known = [durations[f] for f in files if f in durations]
        default = unmeasured_weight(files, durations)
        print(f"{len(ids)} tests in {len(files)} files, {a.shards} shards; "
              f"{len(files) - len(known)} files without a measured duration "
              f"(weighted {default:.1f} s, the p"
              f"{round(UNMEASURED_QUANTILE * 100)} of the known)")
        print("shard  files  tests  tests_s  wall_min")
        for k in range(1, a.shards + 1):
            fs = [f for f in files if assignment[f] == k]
            secs = sum(durations.get(f, default) for f in fs)
            print(f"{k:5d}  {len(fs):5d}  {tests[k]:5d}  {secs:7.1f}  "
                  f"{(secs + a.overhead) / 60:8.1f}")
        union = {f for f in files if 1 <= assignment[f] <= a.shards}
        print(f"files assigned: {len(assignment)}, union equals the "
              f"collected files: {union == set(files)}")
        return 0

    if a.cmd == "verify":
        problems, summary = verify(a.root, a.shards, a.sha,
                                   allow_selection=a.event == "pull_request")
        text = "\n".join(summary)
        if problems:
            text += "\n\n**Incomplete:**\n" + "\n".join(
                f"- {p}" for p in problems[:50])
        print(text)
        step_summary = os.environ.get("GITHUB_STEP_SUMMARY")
        if step_summary:
            with open(step_summary, "a", encoding="utf-8") as fh:
                fh.write("### Fast suite shards\n\n" + text + "\n")
        return 1 if problems else 0

    if a.cmd == "idle":
        problems = write_idle_report(a.out, a.shard, a.shards, a.selection,
                                     a.sha)
        for p in problems:
            print(f"refusing an idle report: {p}", file=sys.stderr)
        if not problems:
            print(f"shard {a.shard} of {a.shards}: idle, the selection "
                  "gives it nothing to run")
        return 1 if problems else 0

    if a.cmd == "durations":
        for root in a.root:
            shards, declared_problems = _declared_shards(root)
            if shards is None:
                print(f"refusing to write durations ({root}): "
                      + "; ".join(declared_problems[:10]), file=sys.stderr)
                return 1
            problems, _summary = verify(root, shards)
            if problems:
                print(f"refusing to write durations ({root}): "
                      + "; ".join(problems[:10]), file=sys.stderr)
                return 1
        merged = median_durations(a.root)
        if not merged:
            print("no durations.json under " + ", ".join(a.root),
                  file=sys.stderr)
            return 1
        json.dump({
            "about": "Seconds per test file of the fast suite (pytest -m "
                     "'not slow') on a GitHub-hosted ubuntu-latest runner. "
                     "Input to .github/ci/ci_shards.py; regenerate with its "
                     "'durations' command.",
            "files": {f: round(s, 2) for f, s in sorted(merged.items())},
        }, sys.stdout, indent=1)
        print()
        return 0
    return 2


if __name__ == "__main__":
    sys.exit(main())
