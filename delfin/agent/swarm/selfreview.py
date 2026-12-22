"""The final-tier checklist the land duty runs BEFORE it lets a lander final.

Measured over the last twelve final-tier reviews (ops/night-1210b/MORNING.md,
sections "Final-tier review" 2026-12-16/17): the blocking findings repeat in
three classes, and each one cost a full extra review plus land-check round
(~3-4 h):

1. **dead code / no real caller** -- a function, class or module-level name
   the bundle added or changed with no reference to it anywhere in ``delfin/``
   outside tests: only a test keeps it alive. The two first classes of the
   measured list are the same question from two sides (a name nothing calls;
   new code the product never reaches), so they get one check.
   :func:`uncalled_definitions`;
2. **a fix no test notices** -- a hunk the bundle changes in ``delfin/`` whose
   reversion leaves every test the bundle added green. The PR describes a fix
   the tests are indifferent to. :func:`revert_jobs` + :func:`run_reverts`;
3. **advertised but unread** -- a tool parameter the catalogue offers and
   nothing reads. The check itself exists already
   (``tests/test_a_tool_reaches_the_function_behind_it.py``); what was missing
   is that the duty RUNS it: it is in neither :data:`INVARIANT_SUITES` nor
   the derivation, so a bundle could grow an unread parameter and the duty
   would call it clean. :data:`CATALOGUE_REACHABILITY` is added to the floor
   in :mod:`delfin.agent.pre_pr_check`, where the floor lives -- the duty's
   consuming selection rides the floor onto every real diff, so this module
   only names it (the one answer to "is this suite an invariant" stays in
   pre_pr_check, and ``landcheck.removed_invariants`` already refuses a bundle
   that deletes the file).

All three are deterministic. (1) is a pure read of the bundle and answers even
where the cage cannot be built, like the other diff-and-AST classes. (2)
reuses the duty's mutation machinery end to end -- the same temporary-worktree
builder, the same per-case JUnit verdict, the same apply-and-restore byte
edit, the same budget clock -- and adds only the revert SELECTION, which is
where it differs from :func:`delfin.agent.swarm.landcheck.mutants`: mutants
flip one decisive expression inside a changed line; this reverts a whole hunk
to the base (a new function has no decisive expression to flip -- the question
is whether deleting the whole insertion is noticed).

Findings go into the same land self-check result the lander already must
answer: :func:`finding_lines` composes the lines, ``landcheck.run`` puts them
into ``result["findings"]``, and a bundle with findings cannot final because
``stages._self_check_hold`` refuses every HEAD whose recorded result has
findings (the resume message is ``stages._YOUR_SELF_CHECK``, unchanged).

Fail-closed, like every class in :mod:`.landcheck`: a check that cannot read
its diff RAISES, and the caller records the class in
``classes_not_measured`` -- which ``blocking_findings`` reports as NOT
MEASURED, never as clean. A revert that cannot be applied or gives no verdict
is likewise a finding, never a silent skip.

Prior art (why these definitions are here and not elsewhere):

* the reference scan is NOT ``tests/test_every_capability_has_a_caller.py``:
  that ratchet answers "is this NAME mentioned anywhere" over the whole tree
  including ``tests/``, with a hand-kept baseline; this answers "does the
  PRODUCT reference this bundle-touched definition, outside its own file"
  with no baseline, on the merged view. The ratchet's own docstring names the
  difference; a copy of its rule here would only disagree with it.
* ``delfin/tool_reach.py`` maps CONTROL modules to tools statically (data,
  checked by its own suite); it cannot see a bundle's diff, so it is not this
  check. The dynamic half of class (3) is the catalogue suite above.
* ``landcheck.product_untouched_tests`` asks the mirror question (does an
  ADDED TEST reach the change); class (1) asks it of DEFINITIONS. Both read
  the diff; neither answers the other.
"""
from __future__ import annotations

import ast
import tempfile
from pathlib import Path

#: How many unreverted-hunk findings one bundle is shown. Beyond this the
#: list says "rewrite", and each finding costs one pytest run to earn, so an
#: unbounded list would also eat the duty's wall clock. The count that was
#: dropped is reported with the cap, never hidden.
MAX_UNNOTICED = 12

#: The catalogue reachability suite (class 3). It is ADDED TO THE FLOOR in
#: ``delfin/agent/pre_pr_check.INVARIANT_SUITES`` -- the one place the floor
#: lives -- and named here because this package's brief is the check, and a
#: reader of this module has to find which file answers class (3).
CATALOGUE_REACHABILITY = "tests/test_a_tool_reaches_the_function_behind_it.py"


def _refused(why: str) -> RuntimeError:
    """The one raise-shape every read failure in this module answers with."""
    return RuntimeError(f"the self-review could not read the bundle: {why}")


def finding_lines(result: dict, *, include_reverts: bool = True) -> list[str]:
    """The blocking lines for what the duty recorded, one per finding.

    Input: the duty's result dict, with the keys this package's runner fills:
    ``uncalled`` (class 1 dicts), ``reverts_noticed`` / ``reverts_unnoticed``
    / ``reverts_unapplied`` / ``reverts_unmeasured`` (class 2), and the
    ``..._measured`` flags saying each ran. Output: one sentence per finding,
    in the shape the lander acts on (``no caller in delfin/: <name>
    <file:line>``; ``no test notices the revert of <file:lines>``).

    ``include_reverts`` False is for a caller that states class (2) is out of
    its scope (the pure-read serve path, :func:`serve_findings`, which has no
    cage): only the revert lines are left out, the other classes still
    refuse. The default is True, so a caller that measured nothing keeps the
    NOT-MEASURED line for every class.

    Fail-closed: a class whose ``..._measured`` flag is missing or False
    contributes a NOT-MEASURED line, not silence -- a guard that could not run
    refuses, it never returns an empty answer. ``uncalled == []`` with its
    flag True IS the clean answer, and says nothing (that is the fixture the
    acceptance criteria call "a clean bundle").
    """
    out: list[str] = []
    if not result.get("uncalled_measured"):
        out.append("the dead-code check did not run: "
                   + str(result.get("uncalled_error") or "no result")
                   + " -- NOT measured, not clean")
    for d in result.get("uncalled") or []:
        out.append(f"no caller in delfin/: {d['name']} {d['file']}:{d['line']} "
                   f"(the bundle {'adds' if d.get('added') else 'changes'} it; "
                   f"only a test keeps it alive)")
    if include_reverts:
        if not result.get("reverts_measured"):
            # No added test function is not "not run": there is nothing to judge,
            # the same rule the mutation gate holds (a bundle adding no test gets
            # its own finding there, not two here).
            if result.get("added_tests") != []:
                out.append("the revert check did not run: "
                           + str(result.get("reverts_error") or "no result")
                           + " -- NOT measured, not clean")
        for d in result.get("reverts_unnoticed") or []:
            out.append(f"no test notices the revert of {d['file']}:{d['lines']}")
        for d in result.get("reverts_unapplied") or []:
            out.append(f"the revert of {d['file']}:{d['lines']} could not be "
                       f"applied ({d.get('why', '')}) -- NOT measured, not clean")
        for d in result.get("reverts_unmeasured") or []:
            out.append(f"the revert of {d['file']}:{d['lines']} gave no verdict "
                       f"({d.get('why', '')}) -- NOT measured, not clean")
        if result.get("reverts_truncated"):
            out.append(f"the revert check ran out of budget after "
                       f"{result.get('reverts_applied', 0)} revert(s); the hunks "
                       f"after it are NOT measured, not green")
    if not result.get("catalogue_selected"):
        out.append("the catalogue reachability suite was not on the floor: "
                   + str(result.get("catalogue_error") or CATALOGUE_REACHABILITY)
                   + " -- NOT selected, not clean")
    return out


def changed_delfin_names(wt, base: str, rev: str = "HEAD") -> list[dict]:
    """Definitions the bundle adds or edits, with where they are.

    Input: the bundle's worktree, the base COMMIT, and the tip. Output:
    ``{"name", "file", "line", "kind", "added"}`` sorted, for every
    module-level function, class, method or module-level constant in a
    changed ``delfin/*.py`` whose span overlaps a line the diff adds; a whole
    new file counts every definition in it (``added`` True).

    Nested functions inside a function body are not reported: their caller is
    the enclosing function, and the class this guards is a top-level name the
    product never reaches. Dunder methods are skipped -- a class the product
    constructs calls ``__init__`` without naming it. Private names are NOT
    skipped: "only a test keeps it alive" is exactly what a private helper
    with no product caller means, and the reference rule (outside the own
    file) is what keeps a legitimately private helper inside its module alive.

    A diff git refuses raises (through :func:`landcheck.added_lines`) -- an
    empty answer bought by not looking is what this whole layer refuses.
    """
    from . import landcheck as L
    added = L.added_lines(wt, base, rev)
    whole = L._new_paths(wt, base, rev)
    out: list[dict] = []
    for path in sorted(added):
        if not path.startswith("delfin/") or not path.endswith(".py"):
            continue
        try:
            src = L._show(wt, rev, path)
            tree = ast.parse(src, filename=path)
        except (RuntimeError, SyntaxError, ValueError):
            # A path the diff lists that HEAD does not hold or does not
            # parse: a DELETED file (nothing to find a caller for) or a file
            # the suites will refuse on their own. Not an unread answer.
            continue
        once = added.get(path) or set()

        def keep(node) -> bool:
            if path in whole:
                return True
            span = range(node.lineno, (node.end_lineno or node.lineno) + 1)
            return any(n in once for n in span)

        def emit(node, kind: str, added_file: bool) -> None:
            out.append({"name": node.name, "file": path,
                        "line": int(node.lineno), "kind": kind,
                        "added": added_file or path in whole})

        for node in tree.body:
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                if keep(node):
                    emit(node, "function", False)
            elif isinstance(node, ast.ClassDef):
                if keep(node):
                    emit(node, "class", False)
                for sub in node.body:
                    if (isinstance(sub, (ast.FunctionDef, ast.AsyncFunctionDef))
                            and not sub.name.startswith("__")
                            and (path in whole
                                 or any(n in once for n in range(
                                     sub.lineno,
                                     (sub.end_lineno or sub.lineno) + 1)))):
                        emit(sub, "method", False)
            elif isinstance(node, ast.Assign) and keep(node):
                for t in node.targets:
                    if isinstance(t, ast.Name):
                        out.append({"name": t.id, "file": path,
                            "line": int(node.lineno), "kind": "constant",
                            "added": path in whole})
    return sorted(out, key=lambda d: (d["file"], d["line"], d["name"]))


def uncalled_definitions(wt, base: str, rev: str = "HEAD",
                         sources=None) -> list[dict]:
    """Class (1): definitions the bundle touches that nothing in the product calls.

    Input: the bundle's worktree, its base COMMIT, its tip, and optionally
    ``sources`` -- the merged tree's ``{path: source}`` of ``delfin/*.py``
    (``landcheck._sources_at``'s shape), which the duty passes so the scan
    sees what will actually be on main; without it the scan reads HEAD.
    Output: one dict per definition of :func:`changed_delfin_names` with no
    reference in any OTHER ``delfin/`` module:

        {"name", "file", "line", "kind", "added"}

    The reference rule: the bare name (an identifier token in the other
    module, ``def name(`` of it excluded) or its dotted path. A module that
    imports and re-exports counts (it names it); a file whose parse fails is
    scanned as words instead, so a broken file cannot hide an orphan.
    ``tests/`` never counts -- the defect is "only a test keeps it alive".
    The scan is over the OTHER modules only (a same-file caller does not
    count: the class this catches is the name the product never imports);
    :mod:`delfin.agent.swarm.landcheck` itself does not count either when
    its only mention is inside a finding string -- but a dotted call into it
    does, because that is a caller.

    Fail-closed: a diff or a blob that cannot be read raises.
    """
    from . import landcheck as L
    names = changed_delfin_names(wt, base, rev)
    if not names:
        return []
    if sources is None:
        sources = L._sources_at(wt, rev)
    else:
        sources = {p: s for p, s in sources.items()
                   if p.startswith("delfin/") and p.endswith(".py")}
    parsed: dict[str, ast.AST | None] = {}

    def tree_of(p: str):
        if p not in parsed:
            try:
                parsed[p] = ast.parse(sources[p], filename=p)
            except (SyntaxError, ValueError):
                parsed[p] = None
        return parsed[p]

    def def_lines(p: str, name: str) -> set[int]:
        t = tree_of(p)
        if t is None:
            return set()
        got = set()
        for n in ast.iter_child_nodes(t):
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)) \
                    and n.name == name:
                got.update(range(n.lineno, (n.end_lineno or n.lineno) + 1))
        return got

    def referenced(p: str, name: str) -> bool:
        """Whether module ``p`` references ``name`` outside its own def of it."""
        src = sources.get(p)
        if src is None or p == _home_of(names, name):
            return False
        t = tree_of(p)
        if t is None:
            import re
            return bool(re.search(rf"\b{re.escape(name)}\b", src))
        skip = def_lines(p, name)
        for n in ast.walk(t):
            if isinstance(n, ast.Name) and n.id == name \
                    and n.lineno not in skip:
                return True
            if isinstance(n, ast.Attribute) and n.attr == name:
                return True
            if isinstance(n, ast.Constant) and isinstance(n.value, str) \
                    and name in n.value.replace(".", "_").replace("-", "_").split("_"):
                return True     # name-based dispatch (the ratchet's lesson:
                #                 a table of name strings IS a reference)
        return False

    product = sorted(sources)
    out: list[dict] = []
    for d in names:
        hits = [p for p in product if referenced(p, d["name"])]
        # A mention only inside this module's OWN finding strings or comments
        # cannot reach a Name/Attribute/Constant check, so nothing to strip:
        # hits already excludes the def lines of the referring module.
        if hits:
            continue
        out.append(d)
    return out


def _home_of(names: list[dict], name: str) -> str:
    """The file this bundle touched that DEFINES ``name`` (the own-file)."""
    for d in names:
        if d["name"] == name:
            return d["file"]
    return ""


def revert_jobs(wt, base: str, rev: str = "HEAD") -> list[dict]:
    """Class (2) selection: the hunks to revert, with their byte edits.

    A hunk is one contiguous run of the lines the diff adds to a changed
    ``delfin/*.py`` file (``landcheck.added_lines``, the one answer to "which
    lines does the diff add"). Each job reverts ALONE:

    * ``revert "hunk"`` -- a pure insertion whose deletion leaves the file
      parseable: ``start``/``end`` are the byte range of the inserted lines in
      the HEAD file, ``new`` is ``""`` (delete them).
    * ``revert "file"`` -- a hunk in a file the diff also DELETES lines from
      (a replacement or a removal): line-surgery cannot revert that safely,
      so the whole file is replaced with the base's version (``start`` 0,
      ``end`` the file's length, ``new`` the base's bytes). A brand-new file
      is NOT reverted -- deleting a whole new module is not a hunk, and its
      definitions are class (1)'s question.

    The shape is the one ``landcheck.apply_mutation`` consumes (``file``,
    ``old``/``new`` as text, byte ``start``/``end``), so the duty applies and
    restores these exactly as it does a mutant -- one machinery, not a second.

    A hunk whose deletion does not parse (an insertion inside a signature or a
    bracket) is reported with ``"unparsable"`` and the caller lists it as
    unapplied -- never as a passing hunk.
    """
    from . import landcheck as L
    added = L.added_lines(wt, base, rev)
    whole = L._new_paths(wt, base, rev)
    jobs: list[dict] = []
    for path in sorted(added):
        if not path.startswith("delfin/") or not path.endswith(".py"):
            continue
        if path in whole:
            continue
        try:
            head_b = L._source(wt, path, rev)
            base_b = L._source(wt, path, base)
        except RuntimeError as exc:
            raise _refused(f"{path} at {rev} or {base}: {exc}") from None
        removed = _removed_run_count(wt, base, rev, path)
        once = sorted(added.get(path) or set())
        if not once:
            continue
        if removed:
            jobs.append({"file": path, "lines": _ranges(once),
                         "revert": "file", "start": 0, "end": len(head_b),
                         "old": head_b.decode("utf-8", "surrogateescape"),
                         "new": base_b.decode("utf-8", "surrogateescape")})
            continue
        starts = L._line_starts(head_b)
        for lo, hi in _pairs(once):
            a = starts[lo - 1] if lo - 1 < len(starts) else len(head_b)
            b = starts[hi] if hi < len(starts) else len(head_b)
            chunk = head_b[a:b]
            cand = head_b[:a] + head_b[b:]
            job = {"file": path, "lines": f"{lo}-{hi}", "revert": "hunk",
                   "start": a, "end": b,
                   "old": chunk.decode("utf-8", "surrogateescape"), "new": ""}
            try:
                ast.parse(cand.decode("utf-8", "surrogateescape"))
            except (SyntaxError, ValueError):
                job["unparsable"] = "deleting the hunk alone does not parse"
            jobs.append(job)
    return jobs


def _removed_run_count(wt, base: str, rev: str, path: str) -> int:
    """Lines the diff DELETES from ``path`` -- the revert-the-whole-file signal."""
    from . import landcheck as L
    got = L._git(["diff", "-U0", f"{base}...{rev}", "--", path], wt)
    if got.returncode != 0:
        raise _refused(f"git diff {base}...{rev} -- {path}: "
                       f"{(got.stderr or '')[-160:]!r}")
    return sum(1 for x in (got.stdout or "").splitlines()
               if x.startswith("-") and not x.startswith("---"))


def _ranges(sorted_lines: list[int]) -> str:
    """``[1, 2, 3, 7]`` -> ``"1-3,7"`` (what a finding line shows a person)."""
    return ",".join(f"{lo}-{hi}" if lo != hi else str(lo)
                    for lo, hi in _pairs(sorted_lines))


def _pairs(sorted_lines: list[int]) -> list[tuple[int, int]]:
    """``[1, 2, 3, 7]`` -> ``[(1, 3), (7, 7)]``: the contiguous (lo, hi) runs."""
    if not sorted_lines:
        return []
    pairs: list[tuple[int, int]] = []
    lo = prev = sorted_lines[0]
    for n in sorted_lines[1:]:
        if n == prev + 1:
            prev = n
            continue
        pairs.append((lo, prev))
        lo = prev = n
    pairs.append((lo, prev))
    return pairs


def run_reverts(wt, base: str, result: dict, pytest_dir, dirs: list,
                left, jobs=None) -> None:
    """Apply each hunk-revert to ONE branch worktree and run the added tests.

    The sibling of ``landcheck._mutate``, built from its parts, not a copy of
    its body: the same worktree builder
    (:func:`landcheck.worktree_of_tree` on the branch's OWN tree, so the
    tests are the branch's), the same restore-the-file-after-each-edit, the
    same ``pytest_dir`` verdicts, the same ``left()`` budget. What differs is
    only the edit: :func:`revert_jobs` instead of
    :func:`landcheck.mutants`, judged by the added tests the same way --
    ANY added-test case failing or erroring under the revert means a test
    noticed (a collection error counts: the revert broke the code they run
    against, which is exactly a test not being indifferent to it).

    Fills ``result`` in place: ``reverts_measured`` (bool), ``reverts_applied``
    (count), ``reverts_noticed`` / ``reverts_unnoticed`` / ``reverts_unapplied``
    / ``reverts_unmeasured`` (lists of job dicts), ``reverts_truncated`` (bool
    when the budget stopped it early -- which :func:`finding_lines` refuses),
    ``reverts_dropped`` (count of further hunks beyond :data:`MAX_UNNOTICED`,
    reported with the finding, never hidden).
    """
    from . import landcheck as L
    jobs = revert_jobs(wt, base) if jobs is None else jobs
    tests = L.added_tests(Path(wt), base)
    result["reverts_measured"] = True
    for job in [j for j in jobs if j.get("unparsable")]:
        result.setdefault("reverts_unapplied", []).append(
            {**{k: job[k] for k in ("file", "lines", "revert")},
             "why": job["unparsable"]})
    jobs = [j for j in jobs if not j.get("unparsable")]
    if not jobs:
        return                          # nothing to revert: clean, measured
    if not tests:
        # No added test function: nothing can notice. NOT measured -- the
        # mutation gate says the same thing about its own empty judge.
        result["reverts_measured"] = False
        result["reverts_error"] = ("the bundle adds no test function, so no "
                                   "revert could be judged")
        return
    unnoticed = 0
    home = Path(tempfile.mkdtemp(prefix="delfin-lsc-reverts-"))
    tree = home / "wt"
    dirs.append(str(home))
    try:
        L.worktree_of_tree(Path(wt), _head_tree(Path(wt)), tree,
                           (result.get("head") or "",))
        for job in jobs:
            if unnoticed >= MAX_UNNOTICED:
                result["reverts_truncated"] = True
                result["reverts_dropped"] = result.get("reverts_dropped", 0) + 1
                continue
            if left() <= 0:
                result["reverts_truncated"] = True
                break
            target = tree / job["file"]
            try:
                data = target.read_bytes()
                mutated = L.apply_mutation(data, job)
            except (OSError, ValueError) as exc:
                result.setdefault("reverts_unapplied", []).append(
                    {**{k: job[k] for k in ("file", "lines", "revert")},
                     "why": str(exc)[:200]})
                continue
            entry = {k: job[k] for k in ("file", "lines", "revert")}
            try:
                target.write_bytes(mutated)
                result["reverts_applied"] = result.get("reverts_applied", 0) + 1
                got = pytest_dir(tree, tests, "revert",
                                 limit=min(left(), 300), expect=tests)
            except RuntimeError as exc:
                from .branch_cage import CageUnavailable
                if isinstance(exc, CageUnavailable):
                    raise
                entry["why"] = str(exc)[:300]
                result.setdefault("reverts_unmeasured", []).append(entry)
                continue
            finally:
                target.write_bytes(data)
            if any(state in ("fail", "error") for state in got.values()):
                result.setdefault("reverts_noticed", []).append(entry)
            elif not got:
                entry["why"] = "no case ran under the revert"
                result.setdefault("reverts_unmeasured", []).append(entry)
            else:
                result.setdefault("reverts_unnoticed", []).append(entry)
                unnoticed += 1
    finally:
        from .branch_cage import remove_tree
        try:
            remove_tree(home)
        except Exception:  # best-effort: the temp dir is reaped by the caller's
            pass                        # dirs sweep too; a failed unmount here
            #                           must not lose the verdicts already filled


def _head_tree(wt: Path) -> str:
    """The bundle's own tree object (the tree :func:`run_reverts` checks out)."""
    from . import land
    got = land.git(["rev-parse", "HEAD^{tree}"], wt, timeout=60)
    if got.returncode != 0:
        raise _refused(f"HEAD tree: {(got.stderr or '')[-160:]!r}")
    return (got.stdout or "").strip()


def final_tier(wt, base: str, result: dict, pytest_dir, dirs: list,
               left, sources=None, *, reverts: bool = True) -> None:
    """Run the three final-tier checks and fill ``result`` in place.

    The one composer the land duty calls before a bundle finals: class (1)
    the dead-code scan (:func:`uncalled_definitions`), class (2) the hunk
    revert gate (:func:`run_reverts`), class (3) the catalogue reachability
    suite, which rides the floor (``pre_pr_check.INVARIANT_SUITES``) onto
    every diff and is only CONFIRMED here so the duty's record says whether
    it was selected. Fail-closed: a check that raises fills its
    ``..._measured = False`` and an ``..._error`` sentence -- never silence,
    never an empty answer read as clean.

    ``pytest_dir``, ``dirs`` and ``left`` are the duty's cage resources
    (the same pytest_dir verdicts and ``left()`` budget the mutation gate
    uses). ``sources`` is ``landcheck._sources_at``'s shape, passed through
    so the dead-code scan reads the merged tree. ``reverts`` False leaves
    class (2) out (it needs the cage, which the pure-read serve path does not
    have): the result then carries no ``reverts_*`` key and the caller tells
    :func:`finding_lines` the same thing with ``include_reverts=False``.
    """
    # Class (1): a definition the bundle touches that no product module calls.
    try:
        uncalled = uncalled_definitions(wt, base, sources=sources)
        result["uncalled"] = uncalled
        result["uncalled_measured"] = True
    except Exception as exc:
        result["uncalled_measured"] = False
        result["uncalled_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    # Class (2): a changed hunk whose reversion leaves every added test green.
    if reverts:
        try:
            run_reverts(wt, base, result, pytest_dir, dirs, left)
        except Exception as exc:
            result["reverts_measured"] = False
            result["reverts_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    # Class (3): advertised-but-unread. The suite is on the floor, so the
    # duty's own selection already runs it on the merged tree; the flag here
    # says the floor was in force for this run (fail-closed: an unset flag
    # is a NOT-measured line from :func:`finding_lines`, never "clean").
    try:
        result["catalogue_selected"] = CATALOGUE_REACHABILITY in pre_floor()
    except Exception as exc:
        result["catalogue_selected"] = False
        result["catalogue_error"] = f"{type(exc).__name__}: {str(exc)[:200]}"


def pre_floor() -> tuple[str, ...]:
    """The invariant floor, read live from ``pre_pr_check`` (not a copy)."""
    from delfin.agent import pre_pr_check
    return tuple(pre_pr_check.INVARIANT_SUITES)


def duty_findings(wt, got: dict, findings: list[str]) -> list[str]:
    """Merge the final-tier lines into the duty's findings, fail-closed.

    Extracted from ``stages._land_test_served`` (module budget: the ceiling
    is not raised). A check that could not run arrives as a NOT-measured
    line, never as silence; the base is the record's own -- the one the duty
    measured against (``got["base"]``).
    """
    try:
        findings.extend(serve_findings(wt, got.get("base") or "origin/main"))
    except Exception as exc:
        findings.append(f"the final-tier self-review could not run: "
                        f"{type(exc).__name__}: {str(exc)[:200]}"
                        " -- NOT measured, not clean")
    return findings


def serve_findings(wt, base: str, sources=None) -> list[str]:
    """The final-tier lines the stage merges into the duty's own findings.

    The wiring the land line runs before it finals: called from
    ``stages._land_test_served`` when the duty's record is served, so the
    lander is resumed with these lines beside the duty's own findings -- one
    self-check result, one resume. Classes (1) and (3) only: both are pure
    reads of the bundle (diff + AST), so a host whose cage cannot be built
    still answers them. Class (2) (the revert gate) needs the duty's cage
    resources and runs inside ``landcheck.run`` through
    :func:`final_tier`; landcheck.py sits at its size row, so that one-line
    call is the operator's (package rule 13, ``scratch/selfreview-wiring.patch``).
    """
    result: dict = {}
    final_tier(wt, base, result, None, [], lambda _b: 0, sources=sources,
               reverts=False)
    return finding_lines(result, include_reverts=False)
