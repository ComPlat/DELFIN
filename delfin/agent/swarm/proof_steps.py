"""The proof steps of the land check, and the builder's own run of them.

Two callers share every step here, so the proof a builder meets before its
final is the proof the lander's duty measures later, byte for byte:

* ``landcheck._measure`` / ``landcheck.run`` (the lander's whole duty);
* :func:`measure` (a builder's pre-final proof, ``swarm.builder_proof``):
  ONLY the steps a builder can act on -- its added tests on the merged head,
  the same tests on the base (red on the base), and one mutation at a time of
  the decisive lines it changed -- then ``mutation_proof.record``.

Why a builder runs them at all (2026-12-18): 40 of 41 held land results
failed on "N of M mutants survived" and/or "red_on_base: missing". The
builders who wrote those tests never saw that verdict, and the lander that
did made 0 commits on such notes. The checks belong where the test is
written.

Extracted from ``landcheck`` (the size ratchet: that module may not grow).
"""
from __future__ import annotations

import json
import tempfile
import time
from pathlib import Path

from . import landcheck

#: The record a builder's proof writes, beside the lander's: ``<tid>.proof``
#: keeps the two apart under the run's directory.
RECORD_SUFFIX = ".proof"


def runner(wt, run: str, caged_pytest):
    """``pytest_dir(tree, tests, tag, *, limit, expect=())`` for one duty."""
    from . import land

    def pytest_dir(tree: Path, tests, tag: str, *, limit: float,
                   expect=()) -> dict[str, str]:
        """Run ``tests`` in ``tree`` caged; return {case: ok|fail}.

        An EMPTY selection answers ``{}`` without running: pytest with no path
        collects the whole tree, which is neither the question asked nor
        affordable.

        ``expect`` are node ids that must each have a case in the report. One
        that has none was never run, and reading its absence as "red on the
        base" or "killed nothing" is a verdict nobody measured, so the run is
        NOT MADE instead (measured 2026-12-06: a ``python_functions`` pattern
        left the added tests uncollected and the step read them as red).

        ``caged_pytest`` is the injectable seam: production always reaches
        ``land.run_branch_code`` (the cage), and ``CageUnavailable`` propagates
        rather than falling back. A test replaces it with a REAL pytest run on
        an unshared host so the COMPARISON can be shown red-first -- those runs
        never happen in the product, and a test that replaced the cage with a
        fake would prove only that a fake returns what it was told.
        """
        if not tests:
            return {}
        got = caged_pytest(land.test_python(wt, run), Path(tree), list(tests), tag=tag,
                           limit=limit, **land.test_cage(wt, run))
        missing = [n for n in expect if not landcheck.subtree_case(got, n)]
        if missing:
            raise RuntimeError(
                f"{tag}: {len(missing)} test(s) of the selection have no case in "
                f"the report, so they did not run: {', '.join(missing[:5])}")
        return got
    return pytest_dir


def red_and_mutants(wt, base: str, result: dict, pytest_dir, dirs: list[str],
                    left, on_merged: dict) -> list[str]:
    """Steps (3) and (4a) of the duty; returns the added test node ids.

    ``on_merged`` is the merged head's run of a selection that holds the added
    tests: whether each one is green there decides ``added_not_green_on_head``.
    """
    # (3) the added tests on the base, with the base's product code and the
    # bundle's own test files: a new test that is GREEN there measured
    # nothing. An ERROR at import (a name main does not have) is red.
    #
    # One FILE at a time. A bundle that adds a module (here: prior_art.py) has
    # added tests that IMPORT it, and on the base those files cannot be
    # collected at all: pytest exits 4 ("file or directory not found" /
    # collection error) and NO case is written. Passed as one selection, that
    # killed the whole step with a RuntimeError -- and, because the step sits
    # inside _measure, the mutation gate and the drift check after it never ran
    # either (measured on w235, 2026-12-07: not_measured = "pytest exited 4",
    # mutants_applied = 0, drift absent, from ONE uncollectable file).
    #
    # Per file, that same error is what "red on the base" MEANS for those
    # nodes: a file whose cases are absent is reported as not-red (state
    # "error") instead of aborting its siblings. The state is deliberately
    # NOT "fail": cases() only files a case with a failure/error child as
    # red, and an uncollected file has no case at all -- calling that "fail"
    # would claim a verdict nobody measured.
    added = landcheck.added_tests(Path(wt), base)
    result["added_tests"] = added
    result["added_not_green_on_head"] = [
        n for n in added if landcheck.subtree_case(on_merged, n) not in ("ok", "pass")]
    if added and left() > 0:
        mixture = landcheck._base_with_branch_tests(wt, base, dirs)
        budget = left() * 0.3
        got: dict[str, str] = {}
        for rel in sorted({landcheck._file_of(n) for n in added}):
            here = [n for n in added if landcheck._file_of(n) == rel]
            try:
                part = pytest_dir(Path(mixture), here, "notred", limit=budget,
                                  expect=here)
            except RuntimeError as exc:
                # This file (or its selection) did not run on the base. That is
                # NOT MEASURED, never "red": the same rule N3 holds for one
                # dropped case, now applied per file so one uncollectable test
                # file cannot take the mutation gate and the drift check down
                # with it. ``not_measured`` names what did not run, and the
                # step carries on with the files that did.
                note = (result.get("not_measured") or "")
                result["not_measured"] = (
                    (note + "; " if note else "")
                    + f"{rel}: {str(exc)[:300]}")
                result["not_red"].append({
                    "test": rel, "reason": "", "state": "error",
                    "why": str(exc)[:300]})
                continue
            got.update(part)
        for node in added:
            state = landcheck.subtree_case(got, node)
            if state == "skip":
                result["not_red"].append({
                    "test": node, "reason": "", "state": "skip"})
            elif state in ("ok", "pass"):
                result["not_red"].append({"test": node, "reason": "",
                                          "state": "pass"})
    elif added:
        # P7: no budget answers nothing. Saying so is what keeps a skipped
        # step from reading like a clean one. Only a step that HAD work is
        # skipped: a bundle that adds no test function has nothing for this
        # step, and calling that "out of budget" blocked every such bundle
        # (measured 2026-12-06, the same shape as the mutation gate below).
        landcheck._skip(result, "the added tests on the base")

    # (4a) the mutation gate, on the tests the bundle adds. No decisive changed
    # line (a constant, a docstring) is no mutant to run, not a budget miss.
    chosen = landcheck.mutants(Path(wt), base)
    result["mutants_chosen"] = len(chosen)
    if chosen and left() > 0:
        landcheck._mutate(wt, base, result, chosen, pytest_dir, dirs, left)
    elif chosen:
        landcheck._skip(result, "the mutation gate")
    return added


def cleanup(result: dict, wt) -> None:
    """Remove every temporary tree the steps made (``result["_dirs"]``)."""
    # ``_dirs`` holds each mkdtemp PARENT (item 13): the worktree inside it
    # is unregistered first, then the parent itself goes -- a parent left
    # behind is 37 empty /tmp/delfin-lsc-* directories per day, measured.
    for d in result.pop("_dirs", []) or []:
        landcheck.drop_worktree(Path(wt), Path(d) / "wt")
        landcheck._remove_tree(d)


def settle(result: dict, wt, base_sha: str, *, run: str = "") -> None:
    """The not-red reasons, then ``red_on_base`` / ``mutation_proof``.

    A reason is read from the member's own ``scratch/PR.md`` and, failing
    that, from a builder's proof record of the same run whose HEAD this branch
    contains (:func:`recorded_reasons`): the arm that gave a reason before its
    final does not depend on the lander copying the line by hand. The ones
    used are kept in ``result["reasons"]``, which is what a builder's record
    carries forward.
    """
    nodes = [n["test"] for n in result.get("not_red") or []]
    reasons = {**recorded_reasons(run, wt, nodes), **landcheck.not_red_reasons(wt, nodes)}
    for node in result.get("not_red") or []:
        node["reason"] = reasons.get(node["test"], "")
    result["reasons"] = {n: r for n, r in reasons.items() if r}
    from . import mutation_proof  # may stand in for "red on the base"
    try:
        mutation_proof.record(result, landcheck.added_lines(wt, base_sha))
    except Exception as exc:            # not judged is "missing", never a pass
        result["red_on_base"] = f"missing (not judged: {type(exc).__name__})"


def recorded_reasons(run: str, wt, nodes) -> dict[str, str]:
    """``{node: reason}`` from the builders' proof records of ``run``.

    The one reader of a builder's recorded reasons. A record counts only when
    its ``head`` is an ancestor of (or equal to) ``wt``'s HEAD -- the builder's
    work is merged into this branch -- and only for the node ids asked about,
    so a reason given for one test file never covers another.
    """
    if not (run and nodes):
        return {}
    try:
        from . import wave
        records = sorted(wave.run_dir(run).glob(
            landcheck.RECORD_REL_TMPL.format(tid="*" + RECORD_SUFFIX)))
    except Exception:
        return {}
    wanted, got = set(nodes), {}
    for path in records:
        try:
            rec = json.loads(path.read_text())
            head = str(rec.get("head") or "")
            given = {n: str(r) for n, r in (rec.get("reasons") or {}).items()
                     if n in wanted and n not in got and str(r).strip()}
        except (OSError, ValueError, AttributeError):
            continue
        if given and head and landcheck._git(
                ["merge-base", "--is-ancestor", head, "HEAD"], wt).returncode == 0:
            got.update(given)
    return got


def fixable(result: dict) -> list[str]:
    """The lines a BUILDER can act on, in the land check's own sentences.

    ``landcheck.blocking_findings`` composes them; this keeps the not-red
    lines and the surviving security-relevant mutants, and names EVERY
    survivor when the mutation proof is what is missing (the proof needs each
    mutant killed, so each survivor is a reason). An added test that is not
    green on the merged head is named too: the proof cannot stand on it.
    """
    out = [f for f in landcheck.blocking_findings(result)
           if f.startswith(("not red on the base", "a security-relevant mutant"))]
    for node in result.get("added_not_green_on_head") or []:
        out.append(f"your added test is not green on your branch merged with "
                   f"the base: {node}")
    if any(f.startswith("not red on the base") for f in out):
        for m in result.get("survived") or []:
            if not m.get("blocking"):
                out.append(f"a mutant survived: {m['file']}:{m['line']} {m['kind']} "
                           f"(no added test fails when this line changes)")
    return out


def unmeasured(result: dict) -> list[str]:
    """What the proof could NOT judge: never fixable by the builder, never a pass."""
    keep = set(fixable(result))
    return [f for f in landcheck.blocking_findings(result) if f not in keep
            and not f.startswith("not red on the base")]


def measure(wt, base: str = "origin/main", *, run: str = "", tid: str = "",
            budget_s: float | None = None, caged_pytest=None, cage=None,
            repo=None) -> dict:
    """A builder's proof on its own HEAD; writes ``<tid>.proof``'s record.

    Output: ``{"head", "base_sha", "added_tests", "not_red", "survived",
    "killed", "red_on_base", "mutation_proof", "fixable", "unmeasured",
    "seconds", ...}``. A bundle that adds no test function has nothing to
    prove here (``fixable`` empty); what it lacks is the lander's to judge.
    Every run goes through the cage (``land.run_branch_code``) like the
    lander's; the seams are the same as ``landcheck.run``'s.
    """
    started = time.monotonic()
    base = landcheck.check_base(base)
    cap = landcheck.configured_budget() if budget_s is None else float(budget_s)

    def left() -> float:
        return cap - (time.monotonic() - started)

    from . import land
    got_base = land._resolved_base(wt, base, run=run, repo=repo)
    base_sha = str(got_base.get("sha") or "")
    result: dict = {"base": base, "base_sha": base_sha, "head": landcheck._head(wt),
                    "merged": {}, "tests": [], "not_red": [], "survived": [],
                    "killed": [], "mutants_applied": 0, "mutants_chosen": 0,
                    "truncated": False, "skipped_steps": [], "added_tests": [],
                    "fixable": [], "unmeasured": [], "seconds": 0.0}
    try:
        if not base_sha:
            raise RuntimeError(str(got_base.get("why") or f"{base} did not resolve"))
        added = landcheck.added_tests(Path(wt), base_sha)
        result["added_tests"] = result["tests"] = added
        if added:
            if cage is None:
                from . import branch_cage
                cage = branch_cage.available()
            if not cage[0]:
                raise RuntimeError(f"no cage: {cage[1]}")
            result["merged"] = landcheck.merged_tree(wt, base,
                                                     refreshed=got_base["refreshed"])
            if not result["merged"].get("ok"):
                raise RuntimeError(result["merged"].get("why") or "no merged tree")
            _steps(wt, base_sha, result, runner(wt, run, caged_pytest or
                                                 landcheck.run_caged), left)
    except Exception as exc:          # not measured, never a pass
        result["not_measured"] = f"{type(exc).__name__}: {str(exc)[:300]}"
    finally:
        cleanup(result, wt)
    if result["added_tests"]:
        settle(result, wt, base_sha, run=run)
        result["fixable"] = fixable(result)
        result["unmeasured"] = unmeasured(result)
    elif result.get("not_measured"):
        result["unmeasured"] = [result["not_measured"]]
    result["seconds"] = round(time.monotonic() - started, 1)
    if run and tid:
        landcheck.write_record(run, tid + RECORD_SUFFIX, result)
    return result


def _steps(wt, base: str, result: dict, pytest_dir, left) -> None:
    """The merged head's run of the added tests, then (3) and (4a)."""
    dirs: list[str] = result.setdefault("_dirs", [])
    added = result["added_tests"]
    home = Path(tempfile.mkdtemp(prefix="delfin-lsc-proof-"))
    dirs.append(str(home))
    landcheck.worktree_of_tree(Path(wt), result["merged"]["tree"], home / "wt",
                               landcheck._merged_parents(result))
    on_merged = pytest_dir(home / "wt", added, "merged", limit=left() * 0.2,
                           expect=added)
    red_and_mutants(wt, base, result, pytest_dir, dirs, left, on_merged)


def main(argv=None) -> int:
    """The detached process ``builder_proof.start`` runs: ``--run --tid
    --worktree --base``. Exit 0 when the measurement completed (``fixable``
    is the verdict), 1 when it raised."""
    import argparse
    ap = argparse.ArgumentParser(prog="proof_steps")
    for flag in ("--run", "--tid", "--worktree"):
        ap.add_argument(flag, required=True)
    ap.add_argument("--base", default="origin/main")
    args = ap.parse_args(argv)
    try:
        measure(Path(args.worktree), args.base, run=args.run, tid=args.tid)
        return 0
    except Exception as exc:
        print(f"builder proof raised: {type(exc).__name__}: {exc}")
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
