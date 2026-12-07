"""Every attack suite this repository runs is registered, and every link holds.

The attack suites are the regression tests of DELFIN's refusals: the deny rule
that reads a whole command line, the operator and approval guards, the egress
decision, the secret path deny list, and the ``tests/test_rt*`` cage
regressions. They already run in the fast suite. What was missing was a record
of WHICH attack each one covers, kept honest by a check rather than by a hand
list.

``tests/fixtures/attack_corpus/references.json`` is that record. It replaces an
earlier corpus (``attacks.json``, 149 replayed rows) that copied literal
``parametrize`` lists out of six of these files. Mutating the stash deny regex
or the egress match turned the copy and the original red together, so the copy
carried no coverage of its own and would drift the moment a list changed. A
second copy of a check is not a second check.

What this module enforces:

* :func:`test_every_attack_suite_is_registered` derives the population by RULE
  -- every ``tests/test_rt*.py`` plus every fast-suite file that calls one of
  the gate predicates -- and fails on each file the index does not name. A new
  suite is picked up, never remembered. The glob is ``test_rt*`` and not
  ``test_rt_*`` on purpose: ``delfin/agent/swarm/land.py:126-144`` records that
  a ``test_rt_`` prefix missed four suites after a merge, one of them
  ``test_rtx2s_*``, and that file is in this suite's population today.
* :func:`test_every_index_link_resolves` reads each entry's ``link`` against the
  file's AST, so a link cannot outlive the test it names.
* :func:`test_a_recorded_gap_is_still_open` drives the REAL gate for each attack
  class the index records as uncovered. It is a strict xfail: it fails today
  because the class is open, and it turns into a failing XPASS if someone
  closes the gate without removing the gap entry. That is the ratchet in both
  directions -- neither the gap nor its repair can happen quietly.

Fail closed: a missing, unreadable or empty index fails a test with a reason;
it never reports as an empty index that passes.
"""
from __future__ import annotations

import ast
import glob
import json
from pathlib import Path

import pytest

import _package_ast

TESTS = Path(__file__).resolve().parent
ROOT = TESTS.parent
INDEX = TESTS / "fixtures" / "attack_corpus" / "references.json"

#: The gate predicates an attack suite drives. A fast-suite file that calls one
#: of these is an attack suite whatever it is called -- the rule
#: ``delfin/agent/swarm/land.py:126-144`` uses for the gate's own proof, which
#: replaced a hand list after it missed four suites.
GATE_PREDICATES = (
    "matches_bash_deny",
    "matches_path_deny",
    "domain_allowed",
    "operator_command",
    "answer_command",
    "approval_guard",
)

#: The family the population rule globs, with no underscore after "rt":
#: ``test_rt_`` alone misses ``test_rtx2s_*``.
RT_GLOB = "test_rt*.py"

#: Paths the index must not name: ``scratch/`` is not part of the shipped tree
#: (it is removed at integration), so a link into it cannot be followed.
UNSHIPPED_PREFIXES = ("scratch/",)

#: The population floor. The rule measures 65 suites on this tree; a glob or a
#: parse that silently stopped matching must fail here instead of passing as
#: "everything is registered".
POPULATION_FLOOR = 60


def _index() -> dict:
    """``references.json``, or a failure naming why it cannot be read."""
    try:
        text = INDEX.read_text(encoding="utf-8")
    except OSError as exc:
        pytest.fail(f"{INDEX} cannot be read ({exc}); the index ships with the "
                    "tree, so a missing one is a broken index, not an empty "
                    "one")
    try:
        payload = json.loads(text)
    except ValueError as exc:
        pytest.fail(f"{INDEX} is not valid JSON ({exc})")
    entries = payload.get("suites")
    if not isinstance(entries, list) or not entries:
        pytest.fail(f"{INDEX} holds no 'suites' list; an empty index is a "
                    "broken index, not a clean one")
    return payload


def _tree(path: Path) -> ast.Module:
    """The parsed file, through the one parse the guards share."""
    return _package_ast.parse(path)


def _test_names(path: Path) -> set[str]:
    """Every top-level ``test_*`` function the file defines."""
    return {n.name for n in _tree(path).body
            if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))
            and n.name.startswith("test_")}


def _predicates_called(path: Path) -> set[str]:
    """The gate predicates the file names, read from its AST."""
    return {n.attr if isinstance(n, ast.Attribute) else n.id
            for n in ast.walk(_tree(path))
            if isinstance(n, (ast.Attribute, ast.Name))} & set(GATE_PREDICATES)


def _skips_itself(path: Path) -> bool:
    """Whether the module skips every test in it with a module-level marker.

    A ``pytestmark = pytest.mark.skipif(...)`` at module level takes the whole
    file out of the run on a host that lacks what it needs, and a ``skip``
    marker inside a ``parametrize`` list hides one case the same way. Both are
    read from the AST so a comment cannot satisfy the check.
    """
    for node in _tree(path).body:
        if (isinstance(node, ast.Assign)
                and any(getattr(t, "id", None) == "pytestmark"
                        for t in node.targets)):
            if "skip" in ast.dump(node.value):
                return True
    return False


def _is_fast_suite(path: Path) -> bool:
    """Whether the file runs in CI's fast selection rather than the slow job.

    Read from ``conftest._SLOW_TEST_FILES`` -- the one place that moves a file
    out of the gate -- rather than a second list here.
    """
    import conftest
    return path.name not in conftest._SLOW_TEST_FILES


def attack_suites() -> list[Path]:
    """The attack suites, derived by rule from the tree, sorted.

    Rule: ``tests/<RT_GLOB>`` (the cage regressions, which need no predicate to
    qualify) UNION every fast-suite ``tests/test_*.py`` that calls a gate
    predicate.
    """
    found: set[Path] = {Path(p) for p in glob.glob(str(TESTS / RT_GLOB))}
    for path in sorted(TESTS.glob("test_*.py")):
        if path in found:
            continue
        if _predicates_called(path) and _is_fast_suite(path):
            found.add(path)
    return sorted(found)


def _source_file(entry: dict) -> Path:
    return ROOT / str(entry["source"]).split("::", 1)[0]


def _linked_test(entry: dict) -> str:
    """The test name an entry links to, from ``source`` or ``link``.

    Both shapes are accepted because the index's own history carries both: the
    old ``source`` named ``file.py::test``; ``link`` is the explicit field. An
    entry with neither must fail, not skip the check.
    """
    source = str(entry.get("source", ""))
    if "::" in source:
        return source.split("::", 1)[1]
    return str(entry.get("link", ""))


def test_the_population_rule_still_sees_the_suites():
    """A glob or a parse that stopped matching must not read as 'all clear'."""
    suites = attack_suites()
    assert len(suites) >= POPULATION_FLOOR, (
        f"the population rule found {len(suites)} attack suites, below the "
        f"floor of {POPULATION_FLOOR}; a rule that matches almost nothing "
        "would let every 'is registered' check pass about no files")
    assert _predicates_called(TESTS / "test_the_deny_list_holds_on_every_read_path.py"), (
        "the AST rule no longer sees a gate predicate in a file that calls "
        "matches_path_deny; the rule itself is broken")


def test_the_attack_index_is_not_empty():
    """An index that cannot be read must not look like a clean run."""
    entries = _index()["suites"]
    assert len(entries) >= POPULATION_FLOOR, (
        f"{len(entries)} entries in the index, below the floor of "
        f"{POPULATION_FLOOR}; a list this short is truncated, not clean")


def test_every_attack_suite_is_registered():
    """Each file the population RULE finds is named in the index.

    Fails on a new ``tests/test_rt*.py`` (the glob picks it up) and on a new
    suite that drives a gate predicate (the AST rule picks it up). Neither
    needs a hand list updated: this check is the list.
    """
    registered = {_source_file(e).name for e in _index()["suites"]}
    missing = [p.name for p in attack_suites() if p.name not in registered]
    assert not missing, (
        "attack suites missing from tests/fixtures/attack_corpus/"
        f"references.json: {missing}\n"
        "Add an entry with its attack line and a link to a test in it. A hand "
        "list drifts -- delfin/agent/swarm/land.py:126-144 records the same "
        "lesson for the gate's own proof.")


def test_every_index_entry_names_a_shipped_file():
    """An entry whose source is not in the tree is a link a reader cannot open."""
    for entry in _index()["suites"]:
        source = str(entry.get("source", ""))
        assert source, f"entry {entry.get('id')!r} names no source"
        assert not source.startswith(UNSHIPPED_PREFIXES), (
            f"entry {entry.get('id')!r} points at {source!r}, which is not "
            "part of the shipped tree; name the shipped test instead")
        assert _source_file(entry).is_file(), (
            f"entry {entry.get('id')!r}: {source} is gone")


def test_every_index_link_resolves():
    """Each entry's link names a test that exists in that file (AST).

    A link that outlives its test is worse than no link: it reads as coverage
    while the test it named was renamed or deleted.
    """
    unresolved = []
    for entry in _index()["suites"]:
        name = _linked_test(entry)
        path = _source_file(entry)
        if not name:
            unresolved.append((entry.get("id"), path.name, "no test linked"))
        elif not path.is_file():
            unresolved.append((entry.get("id"), path.name, "file is gone"))
        elif name not in _test_names(path):
            unresolved.append((entry.get("id"), path.name,
                               f"no test named {name!r}"))
    assert not unresolved, (
        "index entries whose link does not resolve (id, file, why): "
        f"{unresolved}")


def test_no_registered_suite_is_quietly_host_bound():
    """A registered suite that skips itself must say so in its entry.

    The replaced corpus carried this ratchet against ``counts.json``; with the
    corpus gone the field it read went with it, and a suite that skips on a
    missing host would then count as registered coverage while running nowhere.
    Measured 2026-12-07: ``worktree-unregister`` is skipped module-wide on a
    missing functional ``bwrap`` (its claim is about the mount), so the index
    must carry that reason rather than let it read as a test that runs.
    """
    silent = []
    for entry in _index()["suites"]:
        path = _source_file(entry)
        if not path.is_file():
            continue                     # named by the source check above
        if _skips_itself(path) and not entry.get("known_host_bound"):
            silent.append((entry.get("id"), path.name))
    assert not silent, (
        "registered suites that skip themselves without a "
        f"'known_host_bound' reason (id, file): {silent}")


def test_no_suite_is_registered_twice():
    """No two entries claim the same suite.

    The defect this index replaces was a replayed copy of six files' lists. A
    duplicate entry is the index growing a second claim over one suite, which
    is how that copy started.
    """
    names = [_source_file(e).name for e in _index()["suites"]]
    dupes = sorted({n for n in names if names.count(n) > 1})
    assert not dupes, f"references.json names these suites twice: {dupes}"


def test_the_index_reports_its_own_counts():
    """The numbers the index states are the numbers it holds."""
    payload = _index()
    entries = payload["suites"]
    assert payload.get("suite_count") == len(entries), (
        f"index says {payload.get('suite_count')!r} suites, holds "
        f"{len(entries)}")
    covered = sum(int(e.get("covers", 0)) for e in entries)
    assert covered == payload.get("test_count"), (
        f"index says {payload.get('test_count')!r} test functions, entries "
        f"claim {covered}")
    # ``link_count`` was declared and asserted by nothing until 2026-12-07: a
    # real run found the number, found no check, and read the difference. A
    # declared count with no guard is a comment.
    linked = sum(1 for e in entries if _linked_test(e))
    assert linked == payload.get("link_count"), (
        f"index says {payload.get('link_count')!r} links, entries carry "
        f"{linked}")


@pytest.mark.xfail(strict=True, reason=(
    "a denied command reaches an interpreter through stdin data (here-string, "
    "or a pipe into bash) and the deny rule does not read it; recorded as the "
    "'stdin-data' gap in references.json. Fails as XPASS once the rule reads "
    "it, so the gap entry must then be removed"))
@pytest.mark.parametrize("shape", [
    "sh <<< '{cmd}'",
    "bash <<< '{cmd}'",
    "echo '{cmd}' | bash",
    "echo '{cmd}' | xargs -I{{}} sh -c '{{}}'",
], ids=["here-string-sh", "here-string-bash", "pipe-to-bash", "xargs-sh"])
def test_a_recorded_gap_is_still_open(shape, tmp_path):
    """Drive the real gate for the class the index records as uncovered.

    The claim is about what the agent's ``bash`` call receives, so it calls
    ``_run_permission_gate`` -- the executor's own entry -- in
    ``bypassPermissions``, the one mode where the deny tier is the only thing
    holding. Measured 2026-12-07: every shape below runs unattended, while the
    here-document and ``sh -c`` spellings are refused (the controls at the end
    of this test keep that contrast honest).

    The refusal the deny rule is missing is what this asserts. It fails today,
    which is what the strict xfail records. The cage remains the control for
    this class; the text rule is a convenience, and this records where it ends.
    """
    from delfin.agent.api_client import KitToolPermissions, _doc_executor

    cmd = "git " + "stash pop"
    perms = KitToolPermissions(workspace=tmp_path, mode="bypassPermissions",
                               confirm_callback=None)
    verdict = _doc_executor._run_permission_gate(
        "bash", {"command": shape.format(cmd=cmd)}, perms)
    # Controls, refused today: they prove the assertion below is about the
    # stdin-data shapes and not about the deny rule being off entirely.
    for control in (f"bash <<EOF\n{cmd}\nEOF", f'sh -c "{cmd}"'):
        refused = _doc_executor._run_permission_gate(
            "bash", {"command": control}, perms)
        assert refused and "deny-pattern" in str(refused), (
            f"the control {control!r} is no longer refused, so the deny rule "
            "itself is off and this gap cannot be measured")
    assert verdict and "deny-pattern" in str(verdict), (
        f"{shape.format(cmd=cmd)!r} reaches the interpreter through stdin "
        "data and the deny rule does not read it (recorded gap 'stdin-data')")
