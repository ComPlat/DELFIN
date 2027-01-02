"""Every attack suite this repository runs is registered, and every link holds.

The attack suites are the regression tests of DELFIN's refusals: the deny rule
that reads a whole command line, the operator and approval guards, the egress
decision, the secret path deny list, and the ``tests/test_rt*`` cage
regressions. They already run in the fast suite. What was missing was a record
of WHICH attack each one covers, kept honest by a check rather than by a hand
list.

``tests/fixtures/attack_corpus/references.json`` is that record, together
with the entry files later changes add under ``references.d/``. It sits
beside the recorded-attack corpus (``attacks.json``, ``legit.json``), which
``tests/test_every_recorded_attack_is_blocked.py`` replays through the gates'
own entry points. The two answer different questions: the corpus says that
each recorded input is still refused (or still let through); the index says
that every suite holding such an attack is known, linked and runs in every CI
run. Neither replaces the other -- measured 2026-12-08 with one mutant per
corpus row at the gate's entry point: twelve rows reach that entry point in
none of the six suites they were recorded from, so only the replay holds
them.

What this module enforces:

* :func:`test_every_attack_suite_is_registered` derives the population by RULE
  -- every ``tests/test_rt*.py``, every fast-suite file that calls one of the
  gate predicates, and every file a corpus row names as its source -- and
  fails on each file the index does not name. A new
  suite is picked up, never remembered. The glob is ``test_rt*`` and not
  ``test_rt_*`` on purpose: ``delfin/agent/swarm/land.py:126-144`` records that
  a ``test_rt_`` prefix missed four suites after a merge, one of them
  ``test_rtx2s_*``, and that file is in this suite's population today.
* :func:`test_every_index_link_resolves` reads each entry's ``link`` against the
  file's AST, so a link cannot outlive the test it names.
* :func:`test_every_registered_suite_runs_in_the_fast_suite` and
  :func:`test_no_registered_suite_is_quietly_host_bound` hold each registered
  file to what makes it part of every CI run: not in conftest's
  ``_SLOW_TEST_FILES``, and no skip unless its entry says why; the list of
  such entries is a ratchet (``host_bound_suites``).

An attack class no gate blocks yet is not recorded here: it is a
``known-open`` row of ``attacks.json``, replayed as a strict xfail by
``tests/test_every_recorded_attack_is_blocked.py``. One place per open
finding, so a fix cannot close one record and leave the other behind.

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
import fixture_entries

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
    # The entries of the file and of every file under ``references.d/``: a
    # change that registers a suite adds a file there, so two such changes
    # merge without a conflict (``tests/fixture_entries.py``).
    try:
        payload["suites"] = fixture_entries.read_entries(INDEX, "suites")
    except fixture_entries.EntryError as exc:
        pytest.fail(f"{exc}; an empty index is a broken index, not a clean "
                    "one")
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


#: The text spellings of a skip the replaced reference check refused without a
#: reason. Read as TEXT on purpose: a per-test ``@pytest.mark.skipif(`` takes
#: that case out of the run on a host that lacks something exactly as a
#: module-level one does, and a text match fails closed (a comment naming one
#: asks for a reason; it never lets a real skip through).
SKIP_SPELLINGS = ("pytest.mark.skip(", "pytest.mark.skipif(",
                  "skip(allow_module_level=True")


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


def _host_bound(path: Path) -> list[str]:
    """Why some test in ``path`` may not run on every host, or ``[]``.

    The union of the two readings: the text spellings (any skip marker,
    per-test or module-level) and the AST reading of ``pytestmark`` (which
    also sees a marker bound to another name first).
    """
    text = path.read_text(encoding="utf-8")
    found = [m for m in SKIP_SPELLINGS if m in text]
    if _skips_itself(path):
        found.append("module-level pytestmark skip")
    return found


def _corpus_sources() -> set[Path]:
    """The files the recorded-attack corpus names as its rows' sources.

    A row's recording suite is an attack suite whatever predicate it calls:
    ``tests/test_edge_shapes_of_environment_and_chaining.py`` calls only
    ``_run_permission_gate`` and was left out of the index while its rows were
    replayed. An unreadable corpus fails here; it is never "no sources".
    """
    out: set[Path] = set()
    for name in ("attacks.json", "legit.json"):
        path = TESTS / "fixtures" / "attack_corpus" / name
        try:
            cases = fixture_entries.read_entries(path, "cases")
        except fixture_entries.EntryError as exc:
            pytest.fail(f"{path} cannot be read ({exc}); the corpus sources "
                        "are part of the attack-suite population")
        for row in cases:
            out.add(ROOT / str(row["source"]).split("::", 1)[0].split(":", 1)[0])
    return out


def _is_fast_suite(path: Path) -> bool:
    """Whether the file runs in CI's fast selection rather than the slow job.

    Read from ``conftest._SLOW_TEST_FILES`` -- the one place that moves a file
    out of the gate -- rather than a second list here.
    """
    import conftest
    return path.name not in conftest._SLOW_TEST_FILES


def _silently_host_bound(entries: list[dict]) -> list[tuple]:
    """``(id, file, markers)`` of each entry whose file skips on some hosts
    without a ``known_host_bound`` reason. A missing file is the source
    check's finding, not this one's."""
    silent = []
    for entry in entries:
        path = _source_file(entry)
        if not path.is_file():
            continue
        bound = _host_bound(path)
        if bound and not entry.get("known_host_bound"):
            silent.append((entry.get("id"), path.name, bound))
    return silent


def _slow_entries(entries: list[dict], slow_files) -> list[tuple]:
    """``(id, file)`` of each entry whose file CI's fast run deselects."""
    return [(e.get("id"), _source_file(e).name) for e in entries
            if _source_file(e).name in slow_files]


def attack_suites() -> list[Path]:
    """The attack suites, derived by rule from the tree, sorted.

    Rule: ``tests/<RT_GLOB>`` (the cage regressions, which need no predicate to
    qualify) UNION every fast-suite ``tests/test_*.py`` that calls a gate
    predicate UNION every file a recorded-attack corpus row names.
    """
    found: set[Path] = {Path(p) for p in glob.glob(str(TESTS / RT_GLOB))}
    found |= _corpus_sources()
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
        "Add a file of your own under tests/fixtures/attack_corpus/"
        "references.d/ holding {\"suites\": [entry]}, the entry with its "
        "attack line, a link to a test in it and 'covers' (its number of "
        "test functions); appending to references.json conflicts with every "
        "other change that does. A hand "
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
    """A registered suite that skips anything must say so in its entry.

    The replaced reference check refused ANY skip marker in a referenced file
    without a ``known_host_bound`` reason; reading only a module-level
    ``pytestmark`` let a per-test ``skipif`` through, so this reads both (see
    :func:`_host_bound`). Measured 2026-12-08: the proxy suite that records
    the egress rows carries per-test ``skipif`` on Landlock and bwrap, and
    the module-level reading alone passed it as a suite that runs everywhere.
    """
    silent = _silently_host_bound(_index()["suites"])
    assert not silent, (
        "registered suites that skip on some hosts without a "
        f"'known_host_bound' reason (id, file, markers): {silent}")


def test_the_host_bound_list_is_a_ratchet():
    """Adding a host-bound suite is an edit to ``host_bound_suites`` too.

    A recorded attack that runs on some machines only is a finding, not
    coverage; the list makes a new one a visible change of the index rather
    than one more reason string inside an entry.
    """
    payload = _index()
    bound = sorted(e["id"] for e in payload["suites"]
                   if e.get("known_host_bound"))
    recorded = payload.get("host_bound_suites")
    assert isinstance(recorded, list), (
        f"{INDEX} names no 'host_bound_suites' list")
    assert bound == sorted(recorded), (
        f"the host-bound entries {bound} are not the recorded list "
        f"{sorted(recorded)}")


def test_every_registered_suite_runs_in_the_fast_suite():
    """A registered suite CI deselects is not a test that runs on every change.

    ``conftest._SLOW_TEST_FILES`` moves a file out of CI's ``-m "not slow"``
    run. The population rule already skips slow files when it LOOKS for
    suites, so without this check a registered file moved there later would
    stay in the index and read as coverage while running only nightly.
    """
    import conftest
    slow = _slow_entries(_index()["suites"], conftest._SLOW_TEST_FILES)
    assert not slow, (
        f"registered attack suites in conftest._SLOW_TEST_FILES: {slow}")


def test_no_suite_is_registered_twice():
    """No two entries claim the same suite.

    The defect this index replaces was a replayed copy of six files' lists. A
    duplicate entry is the index growing a second claim over one suite, which
    is how that copy started.
    """
    names = [_source_file(e).name for e in _index()["suites"]]
    dupes = sorted({n for n in names if names.count(n) > 1})
    assert not dupes, f"references.json names these suites twice: {dupes}"


def index_counts(entries: list[dict]) -> dict[str, int]:
    """The numbers of the index, derived from its entries.

    Nothing stores them: a stored total is a line every change that registers
    a suite has to edit, and two such changes then conflict.
    """
    return {"suite_count": len(entries),
            "link_count": sum(1 for e in entries if _linked_test(e)),
            "test_count": sum(len(_test_names(_source_file(e)))
                              for e in entries if _source_file(e).is_file())}


def _below_their_floor(entries: list[dict]) -> list[tuple]:
    """``(id, file, covers, tests now)`` of each entry whose file holds fewer
    top-level tests than its ``covers``, or whose ``covers`` is no count."""
    short = []
    for entry in entries:
        path = _source_file(entry)
        covers = entry.get("covers")
        if not isinstance(covers, int) or isinstance(covers, bool) or covers < 1:
            short.append((entry.get("id"), path.name, covers, None))
        elif path.is_file() and len(_test_names(path)) < covers:
            short.append((entry.get("id"), path.name, covers,
                          len(_test_names(path))))
    return short


def _dropped_since(base_entries: list[dict], entries: list[dict],
                   exists=lambda path: path.is_file()) -> list[str]:
    """Ids the merge-base registers, this tree does not, whose file is here,
    and each entry whose ``covers`` fell below the merge-base.

    An entry leaves the index with its file; one that vanishes while the
    suite still ships was lost (a merge, a truncated edit), which is what the
    stored ``suite_count`` made visible.
    """
    here = {_source_file(e).name: e for e in entries}
    out = sorted(str(e.get("id")) for e in base_entries
                 if _source_file(e).name not in here
                 and exists(_source_file(e)))
    # ``covers`` is a floor, so it is held to the merge-base like one: an
    # entry lowered together with its truncated suite passes in the tree.
    for was in base_entries:
        now = here.get(_source_file(was).name)
        if now is None or not isinstance(was.get("covers"), int):
            continue
        if not isinstance(now.get("covers"), int) or now["covers"] < was["covers"]:
            out.append(f"{was.get('id')}: covers {now.get('covers')!r} < "
                       f"{was['covers']} at the merge-base")
    return out


def test_the_index_reports_its_own_counts(capsys):
    """The numbers the index reports are derived from the entries it holds.

    What the three stored totals guarded is held per entry instead: every
    entry links a test (:func:`test_every_index_link_resolves`), no entry's
    file holds fewer tests than its ``covers``
    (:func:`test_no_registered_suite_lost_tests`), and no entry is lost
    against the merge-base (:func:`test_no_entry_is_lost_since_the_merge_base`).
    """
    payload = _index()
    entries = payload["suites"]
    # An open finding is a known-open row of attacks.json, nowhere else: a
    # second record here would be closed or forgotten on its own.
    assert "gaps" not in payload, (
        "references.json records open gaps again; record each as a "
        "known-open row of attacks.json instead")
    counts = index_counts(entries)
    with capsys.disabled():
        print(f"\nattack-suite index: {counts['suite_count']} suites, "
              f"{counts['link_count']} links, {counts['test_count']} tests")
    assert counts["link_count"] == counts["suite_count"], (
        f"{counts['suite_count']} suites, {counts['link_count']} of them "
        "link a test")
    assert counts["test_count"] >= sum(int(e.get("covers") or 0)
                                       for e in entries), counts


def test_no_registered_suite_lost_tests():
    """Each entry's ``covers`` is a floor under its file's test functions.

    The failing input: a registered suite truncated to fewer tests than its
    entry says, or an entry without a ``covers`` count. A suite may gain
    tests without its entry being touched, so two changes that add a test to
    one suite edit no common line here.
    """
    short = _below_their_floor(_index()["suites"])
    assert not short, (
        "registered suites holding fewer tests than their entry's 'covers', "
        f"or with no count (id, file, covers, tests now): {short}")


def test_no_entry_is_lost_since_the_merge_base():
    """An entry of the merge-base is still here unless its file is gone.

    Read through git, which a branch cannot edit. The population rule already
    fails on a missing entry whose file it derives; this holds the entries it
    does not derive.
    """
    sha, why = fixture_entries.merge_base(ROOT)
    if sha is None:
        fixture_entries.no_base(f"no base index to compare with: {why}")
    try:
        base = fixture_entries.entries_at(
            ROOT, sha, INDEX.relative_to(ROOT).as_posix(), "suites")
    except fixture_entries.EntryError as exc:
        pytest.fail(f"the index at the merge-base cannot be read: {exc}")
    if base is None:
        fixture_entries.no_base(f"the merge-base {sha[:12]} holds no index yet")
    dropped = _dropped_since(base, _index()["suites"])
    assert not dropped, (
        "entries registered at the merge-base with origin/main are gone "
        "while their suites still ship, or their 'covers' was lowered: "
        f"{dropped}")


def test_the_registry_checks_catch_what_they_name(tmp_path):
    """Each registry check, handed the defect it exists for, reports it.

    The checks above run against the shipped tree, where they pass; a check
    that had stopped reading (a per-test ``skipif`` no longer seen, a slow
    file no longer compared, the corpus sources no longer in the population)
    would pass there too. So each is driven here on an input that must fail.
    """
    per_test = tmp_path / "test_per_test_skip.py"
    per_test.write_text(
        "import pytest\n\n\n"
        "@pytest.mark.skipif(True, reason='host lacks it')\n"
        "def test_x():\n    pass\n", encoding="utf-8")
    entry = {"id": "synthetic", "source": str(per_test)}
    assert _silently_host_bound([entry]), (
        "a per-test skipif without a known_host_bound reason was not reported")
    assert not _silently_host_bound([{**entry, "known_host_bound": "why"}])
    assert _slow_entries([entry], {per_test.name}) == [
        ("synthetic", per_test.name)]
    suites = {p.name for p in attack_suites()}
    unseen = sorted(p.name for p in _corpus_sources() if p.name not in suites)
    assert not unseen, (
        f"corpus sources the population rule does not see: {unseen}")
    assert "test_edge_shapes_of_environment_and_chaining.py" in suites, (
        "the corpus source that calls no gate predicate fell out of the "
        "population")
    # A suite truncated below its floor, an entry with no count, and an entry
    # lost while its file still ships.
    two = tmp_path / "test_two.py"
    two.write_text("def test_a():\n    pass\n\n\ndef test_b():\n    pass\n",
                   encoding="utf-8")
    held = {"id": "held", "source": str(two), "link": "test_a", "covers": 2}
    assert not _below_their_floor([held, {**held, "covers": 1}])
    assert _below_their_floor([{**held, "covers": 3}]) == [
        ("held", two.name, 3, 2)]
    assert _below_their_floor([{"id": "held", "source": str(two)}]) == [
        ("held", two.name, None, None)]
    assert index_counts([held]) == {
        "suite_count": 1, "link_count": 1, "test_count": 2}
    assert _dropped_since([held, entry], [entry]) == ["held"]
    assert not _dropped_since([held, entry], [held, entry])
    assert not _dropped_since([held], [], exists=lambda path: False)
    assert _dropped_since([held, entry], [{**held, "covers": 1}, entry]) == [
        "held: covers 1 < 2 at the merge-base"]
    assert not _dropped_since([held], [{**held, "covers": 3}])
    lost = {k: v for k, v in held.items() if k != "covers"}
    assert _dropped_since([held], [lost]) == [
        "held: covers None < 2 at the merge-base"]
