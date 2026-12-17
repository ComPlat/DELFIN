"""The incremental land check: what a REWORK has to measure, and what it may carry.

Measured this week: a land duty takes 6000-8000 s (the ``zz-land.landtest_result.json``
records of the waves that ran), and it runs in FULL again after every rework round —
even when the rework changed one function, after a review that asked for one wording.
The full suite runs in CI on the pull request anyway; the duty's own job on a rework is
to measure what the rework changed, and to keep the verdicts it already measured.

The rule, and its limits, decided by the risk each carries:

* :func:`decide` answers ``incremental`` only when ALL of: an earlier harness record
  exists for this member (the record file is keyed by member id, so it is the record of
  the SAME land line), its ``head`` is an ANCESTOR of the current head, that record was
  CLEAN (no blocking findings), the base commit has not moved beyond N commits that
  touch files of the bundle's line (rule 2), and the delta touches nothing that decides
  what a test run REPORTS — a ``conftest.py``, a pytest configuration file, or the test
  harness's own modules. Anything else, and anything that cannot be READ, answers
  ``full`` with the reason: the same fail-closed rule the rest of the land gate holds.
* :func:`select` narrows the duty to the delta: the test files the delta adds or
  changes, plus the tests that import a module the delta touches (the static selection
  the gate already uses, :func:`delfin.agent.swarm.land.consuming_tests`, run against
  the previous head), plus the repo-wide invariants and enumerators that selection
  already carries — they ride every duty. Mutants come from
  :func:`delfin.agent.swarm.landcheck.mutants` on the delta's OWN diff, so only the
  lines the rework changed are mutated.
* :func:`merge` folds the earlier record's verdicts into the new one, each marked
  ``carried_from`` the head it was measured on. An incremental record blocks exactly
  like a full one: the findings are recomputed from the merged lists, and the mode only
  says how much was re-measured.

What the incremental check does NOT cover, stated so nobody has to discover it: a
rework that breaks a test OUTSIDE the delta's import graph is not seen by the duty —
CI on the pull request is what catches that, and the full suite runs there.

The module also holds the harness's own RESULT RECORD store (:func:`record_path`,
:func:`write_record`, :func:`read_record`, extracted from ``landcheck`` under the
size ratchet): the record file is where the earlier verdict lives, so the reader of
the earlier record and the writer of the new one belong together.
"""
from __future__ import annotations

import json
from pathlib import Path

#: How far the base may move before an incremental re-check is refused. A base that
#: moved is a new merge, and a new merge is the whole reason the duty exists (w62:
#: a bundle red against current main, measured on a stale base). The first 3 commits
#: are allowed because a busy main produces one-line merges between two rework rounds
#: constantly; 3 is the count that keeps those from costing a full duty each.
BASE_MOVED_LIMIT = 3

#: The test harness's own modules: a delta that changes one of these changes what
#: every measurement MEANS, which is the same class of change as a ``conftest.py`` —
#: a person reads it, a delta selection does not.
HARNESS_PATHS = (
    "delfin/agent/swarm/land.py",
    "delfin/agent/swarm/landcheck.py",
    "delfin/agent/swarm/junit_cases.py",
    "delfin/agent/swarm/branch_cage.py",
    "delfin/agent/swarm/mutation_proof.py",
)

#: The switch: ``agent.swarm.land_check_incremental`` in the user's settings, default
#: on. ``False`` is how a host returns to measuring every duty in full.
INCREMENTAL_KEY = "land_check_incremental"

#: The harness's own record of the last measurement, under the RUN's directory
#: (``wave.run_dir(run)``), keyed by the HEAD it measured. Written by the
#: stage's process, in the run's tree -- which no member's cage can write. The
#: member's ``RESULT_REL`` copy (landcheck) is for reading, never for the gate.
RECORD_REL_TMPL = "{tid}.landtest_result.json"


def incremental_enabled() -> bool:
    """``agent.swarm.land_check_incremental``, default True (see :data:`INCREMENTAL_KEY`)."""
    from . import land
    value = land._swarm_settings().get(INCREMENTAL_KEY)
    return True if value is None else bool(value)


def record_path(run: str, tid: str):
    """The harness's own result file for ``tid`` in ``run`` (or None).

    ``None`` when the run does not resolve (a terminal verb called with a run
    name that names no directory): the caller then measures without persisting,
    which is still a measurement -- it is just not one a final mark can read.
    """
    if not (run and tid):
        return None
    try:
        from . import wave
        return wave.run_dir(run) / RECORD_REL_TMPL.format(tid=tid)
    except Exception:
        return None


def write_record(run: str, tid: str, result: dict) -> bool:
    """Persist the result in the RUN's tree, keyed by the HEAD it measured."""
    from ..state_file import write_json_atomic
    path = record_path(run, tid)
    if path is None:
        return False
    try:
        write_json_atomic(path, result, ensure_ascii=True, indent=1, sort_keys=True,
                          newline=True)
        return True
    except OSError:
        return False


def read_record(run: str, tid: str) -> dict | None:
    """The harness's last result for ``tid``, or None -- NEVER the member's copy.

    This is the only read the gate's verdict may take (P1/P2). A result the
    member wrote in its own worktree is the member's word: the stage wrote a
    copy there for it to READ, and a member that overwrites it (P2: ``{"findings":
    []}`` after "2 blocking findings") must not change the verdict.
    """
    path = record_path(run, tid)
    if path is None:
        return None
    try:
        got = json.loads(path.read_text())
    except (OSError, ValueError):
        return None
    return got if isinstance(got, dict) else None


def _git(args, wt):
    """git on the bundle's worktree, through the land gate's own ``git``.

    Every call runs in ``wt``, never in the process's cwd: the duty's process
    starts at the swarm root, which is not the repository whose commits these
    are (``landcheck.merged_tree`` holds the same rule for its git calls).
    """
    from . import land
    return land.git(list(args), Path(wt))


def touched(wt, base_sha: str, head: str) -> set[str]:
    """Files a commit range touches, for the "did the base move MY files" question."""
    got = _git(["diff", "--name-only", f"{base_sha}..{head}"], wt)
    if got.returncode != 0:
        raise RuntimeError(f"git diff {base_sha}..{head} failed: "
                           f"{(got.stderr or '')[-200:]!r}")
    return {(l or "").strip() for l in (got.stdout or "").splitlines() if l.strip()}


def _count(wt, rev_range: str) -> int:
    """``git rev-list --count`` of a range, or -1 when git refused (fail closed:
    the caller treats -1 as "more than the limit")."""
    got = _git(["rev-list", "--count", rev_range], wt)
    if got.returncode != 0:
        return -1
    try:
        return int((got.stdout or "").split()[0])
    except (ValueError, IndexError):
        return -1


def clean_record(rec) -> bool:
    """Whether a harness record is a CLEAN verdict for the head it measured.

    An empty ``findings`` list is the answer the stage acts on (``stages._clean_for_head``);
    a record without a ``head`` names no head, so it is not a verdict for anything.
    """
    return bool(rec) and not (rec.get("findings") or []) and bool(str(rec.get("head") or ""))


def decide(wt, head: str, base_sha: str, prior: dict | None,
           *, enabled: bool | None = None) -> dict:
    """``{mode, reason, delta_base, prior_head}``: full or incremental, and WHY.

    Input: the member's worktree, its current head commit, the base COMMIT the duty
    measures against (never a ref name), and the harness's earlier record for this
    member (``read_record``, or None). Output: ``mode`` ``"full"`` or
    ``"incremental"``, ``reason`` one sentence either way, ``delta_base`` the commit
    the delta is measured from ("" in full mode) and ``prior_head`` the head the
    carried verdicts were measured on.

    Every refusal answers ``full`` — including a refusal caused by a git call that
    could not run. A check that failed to answer is not a clean answer, and a duty
    that measured only a delta it could not justify is the silent pass this gate
    exists to refuse.
    """
    out = {"mode": "full", "reason": "", "delta_base": "", "prior_head": ""}
    on = incremental_enabled() if enabled is None else bool(enabled)
    if not on:
        out["reason"] = "full: incremental re-checks are switched off"
        return out
    prior_head = str((prior or {}).get("head") or "")
    if not prior_head:
        out["reason"] = "full: no earlier land-check record for this member"
        return out
    out["prior_head"] = prior_head
    if not clean_record(prior):
        n = len(prior.get("findings") or [])
        out["reason"] = (f"full: the earlier record on {prior_head[:12]} was not "
                         f"clean ({n} blocking finding(s))")
        return out
    if prior_head == str(head or ""):
        out["reason"] = "full: nothing was reworked since that record (same head)"
        return out
    reach = _git(["merge-base", "--is-ancestor", prior_head, str(head)], wt)
    if reach.returncode == 1:
        out["reason"] = (f"full: the head does not descend from the measured head "
                         f"{prior_head[:12]} (a rebase rewrites what was measured)")
        return out
    if reach.returncode != 0:
        out["reason"] = (f"full: ancestry of {prior_head[:12]} could not be checked "
                         f"({(reach.stderr or '')[-120:]!r})")
        return out
    was = str(prior.get("base_sha") or "")
    if not was:
        out["reason"] = "full: the earlier record names no base commit"
        return out
    if was != str(base_sha):
        n_moved = _count(wt, f"{was}..{base_sha}")
        if n_moved < 0 or n_moved > BASE_MOVED_LIMIT:
            out["reason"] = (f"full: the base moved {n_moved} commit(s) since that "
                             f"record, beyond {BASE_MOVED_LIMIT} or unreadable")
            return out
        try:
            shared = touched(wt, was, str(base_sha)) & set(
                _git(["diff", "--name-only", f"{was}...{head}"],
                     wt).stdout.split())
        except RuntimeError:
            shared = {"the base's diff could not be read"}
        if shared:
            out["reason"] = (f"full: the base moved {len(shared)} file(s) this line "
                             f"also touches ({', '.join(sorted(shared)[:3])})")
            return out
    from . import landcheck
    try:
        risky = [p for p in landcheck.changed_paths(wt, prior_head)
                 if landcheck.is_config_path(p) or p in HARNESS_PATHS]
    except RuntimeError as exc:
        out["reason"] = f"full: the delta could not be read ({str(exc)[:160]})"
        return out
    if risky:
        out["reason"] = (f"full: the delta touches what decides how a test run "
                         f"reports ({', '.join(risky[:3])}) — a person reads that")
        return out
    try:
        n_files = len(touched(wt, prior_head, str(head)))
    except RuntimeError as exc:
        out["reason"] = f"full: the delta could not be counted ({str(exc)[:160]})"
        return out
    out.update(mode="incremental", delta_base=prior_head,
               reason=f"incremental: {n_files} file(s) reworked since "
                      f"{prior_head[:12]}, which the harness measured clean on the "
                      f"same base")
    return out


def select(wt, base_sha: str, delta_base: str) -> dict:
    """The duty's selection for a delta: which tests, which mutants.

    Input: the worktree, the base commit, and the commit the rework started from
    (:func:`decide`'s ``delta_base``). Output: ``{tests, mutants, added}`` —
    ``tests`` are the paths the merged tree runs, ``mutants`` the mutants of the
    DELTA's own lines, ``added`` the test node ids the delta adds or changes.

    The test selection is not written twice: :func:`land.consuming_tests` against the
    delta's commit is the same static import-graph rule the full duty already uses
    (tests the delta changes, tests importing a module the delta touches, plus the
    repo-wide invariants and ``test_every_*`` enumerators), narrowed to what the
    delta's tree has. An empty selection REFUSES — an empty list handed to pytest
    collects the whole tree, which is neither the question asked nor affordable.
    """
    from . import land, landcheck
    tests, why = land.consuming_tests(Path(wt), delta_base)
    if why:
        raise RuntimeError(f"the delta's consuming tests cannot be listed: {why}")
    listing = set(_git(["ls-tree", "-r", "--name-only", "HEAD", "tests/"],
                       wt).stdout.split())
    tests = sorted(t for t in tests if t in listing)
    if not tests:
        raise RuntimeError("the delta selects no test that the head has: the rework "
                           "changed nothing a test could notice, so the full duty runs")
    added = landcheck.added_tests(Path(wt), delta_base)
    muts = landcheck.mutants(Path(wt), delta_base)
    return {"tests": tests, "mutants": muts, "added": added}


def build_plan(wt, head: str, base_sha: str, prior: dict | None,
               *, enabled: bool | None = None) -> tuple[dict, dict | None]:
    """``(decision, plan)`` for one duty: the mode, and what the delta must run.

    :func:`decide` plus :func:`select`, with the fallback the duty needs
    already in place: a refusal to decide, a delta selection that cannot be
    built, or an empty one all answer ``("full", None)`` with the reason, so
    the caller NEVER runs a partial measurement it could not justify. The plan
    carries ``merge``: the fold-in of the earlier record's verdicts that
    ``_measure`` calls after its own runs, which is what makes the earlier
    verdicts part of THIS head's record instead of a note beside it.
    """
    try:
        decision = decide(wt, head, base_sha, prior, enabled=enabled)
    except Exception as exc:
        return ({"mode": "full", "delta_base": "", "prior_head": "",
                 "reason": f"full: the mode could not be decided "
                           f"({type(exc).__name__}: {str(exc)[:160]})"}, None)
    if decision["mode"] != "incremental":
        return decision, None
    try:
        sel = select(wt, base_sha, decision["delta_base"])
        delta_files = touched(wt, decision["delta_base"], str(head))
        carried = [t for t in (prior.get("tests") or []) if t not in sel["tests"]]

        def plan_merge(res, _p=prior, _c=carried,
                       _h=decision["prior_head"], _d=delta_files):
            merge(res, _p, _c, _h, _d)

        return decision, {"tests": sel["tests"], "added": sel["added"],
                          "mutants": sel["mutants"],
                          "delta_base": decision["delta_base"],
                          "merge": plan_merge}
    except Exception as exc:
        return ({"mode": "full", "delta_base": "",
                 "prior_head": decision.get("prior_head", ""),
                 "reason": f"full: the delta selection could not be built "
                           f"({type(exc).__name__}: {str(exc)[:200]})"}, None)


def merge(result: dict, prior: dict, carried_tests: list[str],
          prior_head: str, delta_files: set) -> None:
    """Fold the earlier record's verdicts into ``result``, marked as carried.

    Input: the duty's result so far, the earlier record, the suites the earlier
    head measured and this one did not re-run, the head the earlier verdicts
    were measured on, and the files the delta touches. ``result`` is filled in
    place; the merged lists are sorted, so the record reads the same every time.

    Only the verdict lists ``blocking_findings`` acts on are carried — a carried
    ``own`` (a failure outside the delta the earlier run blamed on the merge), a
    carried ``not_red`` (a test the person already justified, so it must not
    re-block), a carried ``pre_existing`` and ``unmeasured_on_base``. Each node
    carries ``carried_from``: the head it was measured on. This is what lets an
    incremental record block a landing EXACTLY like a full one.

    The MUTATION lists are deliberately NOT carried: the rework's mutation gate
    and its ``mutation_proof`` must be judged on the rework's OWN mutants, not
    polluted by the earlier head's. The earlier record is only ever merged after
    :func:`decide` found it CLEAN, so the carried ``own`` and ``pins_lines`` are
    empty in practice — carrying them is what refuses the record if a future
    cleaner ever let a dirty one through.
    """
    for key in ("own", "pre_existing", "unmeasured_on_base"):
        keep = {n for n in (prior.get(key) or []) if _file_of_name(n) not in delta_files}
        seen = set(result.get(key) or [])
        result[key] = sorted(seen | keep)
    result["carried"] = {
        "head": prior_head,
        "tests": len(carried_tests),
        "pre_existing": len(prior.get("pre_existing") or []),
        "not_red": len(prior.get("not_red") or []),
    }
    for node in prior.get("not_red") or []:
        if _file_of_name(str(node.get("test") or "")) in delta_files:
            continue
        merged = {**node, "carried_from": prior_head}
        if merged not in (result.get("not_red") or []):
            result.setdefault("not_red", []).append(merged)
    for node in prior.get("pins_lines") or []:
        if _file_of_name(str(node.get("test") or "")) in delta_files:
            continue
        result.setdefault("pins_lines", []).append(
            {**node, "carried_from": prior_head})
    result["tests_run"] = (int(result.get("tests_run") or 0) + len(carried_tests))


def _file_of_name(name: str) -> str:
    """The file part of a test node id (``tests/x.py::test_a`` -> ``tests/x.py``)."""
    return str(name or "").split("::", 1)[0]
