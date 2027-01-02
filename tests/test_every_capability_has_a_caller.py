"""A capability the product never reaches is not a capability.

The dominant defect shape in this repository is a mechanism whose parts are
each tested and which is wired to nothing. The commit trailer was one: a
line builder, a quote-aware and heredoc-aware ``--trailer`` rewriter, a
setting that defaults to on, and a passing test file of its own -- and
nothing in ``delfin/`` ever called ``set_commit_trailer_model``, so the
rewrite never fired. The line appeared on 1,858 commits all the same,
because the system prompt asks the model to type it; three of those carry
the template unexpanded, which is the signature of an instruction rather
than a mechanism. The parts were covered, the guarantee was not, and
nothing said so.

This asks the question for the whole tree. For every module-level callable
in ``delfin/agent/``, is its name mentioned anywhere else in the product?

Input: the source tree. Output: two lists, and a baseline file to compare
them against (``tests/fixtures/unmounted_capabilities.txt``).

Semantics: the baseline only shrinks. A name not in it fails the test, so a
newly orphaned mechanism is caught on the commit that orphans it; a name
that is connected or deleted has to be removed from the file, so the list
cannot quietly keep stale entries either.

Two tiers, because they are different findings:

* ``nowhere``   -- nothing in ``delfin/`` or ``tests/`` names it. Dead code,
                   or a capability that was never connected to anything.
* ``test-only`` -- only the suite reaches it. The capability exists and is
                   proven, and nothing in the running product uses it.

What this measure is NOT: a defect count. A function reached through
``getattr``, a documented entry point for outside users, and a module
loaded by filename from data all look identical to it. It says where to
look. That is why the baseline is a file of names a person has seen rather
than a number.

Four ways of asking this were measured and three were wrong:

* scanning ``tests/`` without excluding the baseline file makes every name
  in it read as reached, because the file lists them: the ``nowhere`` tier
  came out empty and all of them looked merely test-only. The instrument was
  measuring itself;
* reading only the exact spelling misses a dotted dispatch:
  ``getattr(swarm_rpc, method.replace(".", "_"))`` means the protocol
  declares ``"swarm.observe.feed"`` and ``swarm_observe_feed`` appears
  nowhere. Two names were called unreachable for that reason, and the
  first attempt to find them used a grep with an unescaped dot, which
  matches every name against itself and reported all 31;

* counting identifier tokens only reports false orphans, because
  ``doctor.py`` dispatches its checks from a table of
  ``("credentials", "_check_credentials")`` pairs and the RPC surface is
  listed as tool-name strings -- so string literals count as references;
* reading Python files only reports the benchmark pack as orphaned, because
  ``pack/benchmark/tasks.yaml`` names its setup and accept modules by
  filename -- so every text file under ``delfin/`` is read;
* asking "does another FILE name it" calls every correctly-private helper
  an orphan: 2,968 of them. For a private name the question is whether
  anything names it at all.
"""
from __future__ import annotations

import ast
import io
import re
import tokenize
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
BASELINE = Path(__file__).resolve().parent / "fixtures" / "unmounted_capabilities.txt"

#: Not source text. Reading these as text would spray random identifiers
#: into the reference count and hide real orphans.
_BINARY = frozenset({
    ".png", ".jpg", ".jpeg", ".gif", ".pdf", ".ico", ".woff", ".woff2",
    ".zip", ".gz", ".so", ".pyc", ".xlsx", ".docx", ".pptx", ".odt", ".ods",
})

_WORD = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")

#: Which trees the census asks the question of. Widened on 2026-11-25 from
#: ``delfin/agent/`` alone, because the gap this check exists to catch was
#: never agent-specific: ``delfin/tools/`` held 591 module-level callables the
#: census had never looked at, 5 of which the product did not reach (measured
#: on the tree before that widening; one has since been deleted and one
#: mounted, so 3 are recorded as rows).
#:
#: ``delfin/agent/pack/`` is listed although it is already under
#: ``delfin/agent/`` and so contributes nothing today -- measured: 143 pack
#: callables, 0 of them missing from the population, its one orphan
#: (``workflow_is``) already a row. It stays listed so that moving the packs
#: out of ``agent/`` cannot silently drop them from the census.
#:
#: Order matters: the walk is first-wins (``setdefault``), so ``agent`` goes
#: first and widening leaves every existing row's recorded file:line exactly
#: where it was.
_SCAN_DIRS = ("delfin/agent", "delfin/tools", "delfin/agent/pack")


def _definitions() -> dict[str, tuple[str, int]]:
    """``{name: (file, line)}`` for every module-level callable in the product.

    Module level only: a method is reached through its class and asking the
    same question of it would need the class's own reachability first.

    A name defined in two modules is recorded once, at the first walk that
    reaches it -- and see ``_mentions`` for what that costs.
    """
    out: dict[str, tuple[str, int]] = {}
    for sub in _SCAN_DIRS:
        for path in sorted((ROOT / sub).rglob("*.py")):
            try:
                tree = ast.parse(path.read_text(errors="replace"))
            except SyntaxError:
                continue
            for node in tree.body:
                if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) \
                        and not node.name.startswith("__"):
                    out.setdefault(node.name,
                                   (str(path.relative_to(ROOT)), node.lineno))
    return out


def _mentions(tree_root: Path, defs: dict, skip_own_definition: bool) -> dict:
    """How often each name is mentioned under ``tree_root``.

    Python files are tokenised, so a name in a comment does not count while
    a name in a string literal does -- that is name-based dispatch, which is
    a real reference. Everything else readable as text is scanned for words,
    which is how a module named from YAML is found. With
    ``skip_own_definition`` the ``def`` line itself does not count as a
    mention of the thing it defines.

    Known limit, measured 2026-11-25: only the ONE recorded ``def`` line is
    skipped, so a name defined in two modules makes the second module's
    ``def`` line count as a mention of it -- such a name can never read as an
    orphan however few callers it has. 828 of the 12,200 module-level names
    in ``delfin/`` are defined in more than one module; skipping every own
    ``def`` line instead raises the orphan count from 168 to 172, so 4 names
    are hidden by this today (``_first_float``, ``available_tools``,
    ``_reset_for_tests``, ``_jupyter_server_extension_points``). Left as it is
    deliberately: skipping every definition would also retire the reach a name
    legitimately gains from being re-exported or dispatched by name, and 4
    names do not pay for that. Widening the scan to ``delfin/tools/`` was
    verified not to add any new row of this kind.
    """
    hits = {name: 0 for name in defs}
    for path in sorted(tree_root.rglob("*")):
        if not path.is_file() or path.suffix.lower() in _BINARY:
            continue
        # The baseline lists every name it holds, and it lives under
        # tests/. Scanning it made all 90 of them read as "reached by the
        # suite" and the "nowhere" tier came out empty -- the instrument
        # measuring itself. Measured: 31 of the 90 are named nowhere.
        if path == BASELINE:
            continue
        try:
            text = path.read_text(errors="replace")
        except OSError:
            continue
        rel = str(path.relative_to(ROOT))
        if path.suffix == ".py":
            try:
                for tok in tokenize.generate_tokens(io.StringIO(text).readline):
                    if tok.type == tokenize.NAME and tok.string in hits:
                        name = tok.string
                        if (skip_own_definition and rel == defs[name][0]
                                and tok.start[0] == defs[name][1]):
                            continue
                        hits[name] += 1
                    elif tok.type == tokenize.STRING:
                        for word in _WORD.findall(tok.string):
                            if word in hits:
                                hits[word] += 1
                continue
            except (tokenize.TokenError, IndentationError, SyntaxError):
                pass        # unparseable: fall through to the word scan
        for word in _WORD.findall(text):
            if word in hits:
                hits[word] += 1
    _count_dotted_dispatch(tree_root, hits)
    return hits


def _count_dotted_dispatch(tree_root: Path, hits: dict) -> None:
    """Also count a name spelled with dots instead of underscores.

    ``supervisor`` dispatches a request with
    ``getattr(swarm_rpc, method.replace(".", "_"))``, so the protocol
    declares ``"swarm.observe.feed"`` and the underscored function name
    appears nowhere. Measured: exactly two of the 31 names this scan called
    unreachable were reached that way, and a grep that leaves the dot
    unescaped matches every name against itself, so this compares literal
    text.
    """
    dotted = {n.replace("_", "."): n for n in hits if "_" in n}
    if not dotted:
        return
    # Pull the dotted sequences out of each file once and look them up,
    # rather than searching every candidate in every file: the second shape
    # is 5,187 names against 1,500 files and does not finish.
    runs = re.compile(r"[A-Za-z_][A-Za-z0-9_]*(?:\.[A-Za-z_][A-Za-z0-9_]*)+")
    for path in sorted(tree_root.rglob("*")):
        if not path.is_file() or path.suffix.lower() in _BINARY or path == BASELINE:
            continue
        try:
            text = path.read_text(errors="replace")
        except OSError:
            continue
        for run in set(runs.findall(text)):
            name = dotted.get(run)
            if name:
                hits[name] += 1


@pytest.fixture(scope="module")
def measured():
    defs = _definitions()
    assert len(defs) > 3000, (
        f"only {len(defs)} callables found -- the scan is looking at the "
        "wrong tree, and an empty scan reports no orphans")
    in_product = _mentions(ROOT / "delfin", defs, True)
    unmounted = sorted(n for n in defs if in_product[n] == 0)
    in_suite = _mentions(ROOT / "tests", defs, False)
    return defs, unmounted, in_suite


def _ledger_rows():
    """The ledger suite's own row parser, loaded from ``tests/`` by path.

    ``tests/`` is not an importable package, so there is no import statement
    to write -- the same route ``tests/test_the_metrics_scan_agrees_with_the_ratchet.py``
    already takes to this module. The point is that the ledger's row format
    has ONE reader: the suite that checks the anchors owns it, and this census
    asks it rather than splitting the same columns a second way.
    """
    global _LEDGER_ROWS
    if _LEDGER_ROWS is None:
        import importlib.util
        path = (Path(__file__).resolve().parent
                / "test_the_unmounted_ledger_points_at_live_code.py")
        spec = importlib.util.spec_from_file_location("_the_ledger_suite", path)
        if spec is None or spec.loader is None:      # pragma: no cover
            raise RuntimeError(f"the ledger suite is not loadable: {path}")
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        _LEDGER_ROWS = module._rows
    return _LEDGER_ROWS


#: The loaded parser, memoised: loading the module runs its ``ROOT`` arithmetic
#: once, and every caller wants the same function.
_LEDGER_ROWS = None


def _baseline() -> dict[str, str]:
    """``{name: tier}`` from the ledger fixture, through the suite's parser."""
    return {name: tier for tier, name, _path in _ledger_rows()(BASELINE)}


def test_the_baseline_file_is_readable():
    rows = _baseline()
    assert rows, "the baseline is empty, so the test below asserts nothing"
    assert set(rows.values()) <= {"nowhere", "test-only"}


def test_every_scanned_tree_exists():
    """A scanned directory that stops existing silently stops being scanned.

    ``rglob`` over a missing path yields nothing and raises nothing, so moving
    one of these trees -- ``delfin/agent/pack/`` out of ``agent/`` is the live
    case -- would drop its callables from the census without a single test
    failing, which is the opposite of what widening the scan is for. The
    listing of the pack in ``_SCAN_DIRS`` is only a safeguard while this holds.
    """
    missing = [d for d in _SCAN_DIRS if not (ROOT / d).is_dir()]
    assert not missing, (
        "these trees the census claims to scan are gone, so nothing there is "
        f"censused any more: {missing}. Update _SCAN_DIRS with the move, and "
        "re-measure -- the population will have changed."
    )


def test_no_capability_is_newly_unreachable(measured):
    """The one that catches the next commit-trailer.

    A mechanism that stops being called -- or arrives without ever being
    called -- is named here, on the commit that does it.
    """
    defs, unmounted, _in_suite = measured
    known = _baseline()
    new = [n for n in unmounted if n not in known]
    assert not new, (
        "nothing in delfin/ names these, so they cannot run: "
        + ", ".join(f"{n} ({defs[n][0]}:{defs[n][1]})" for n in sorted(new))
        + ". Connect it, delete it, or -- if it is reached in a way this "
          "scan cannot see -- add it to "
          "tests/fixtures/unmounted_capabilities.txt with the reason.")


def test_the_baseline_holds_no_name_that_is_reached_again(measured):
    """The other direction: the list may not keep stale entries.

    Without this the file would grow into a permanent excuse, and the count
    would stop meaning anything.
    """
    _defs, unmounted, _in_suite = measured
    gone = sorted(set(_baseline()) - set(unmounted))
    assert not gone, (
        "these are reached from delfin/ now; take them out of "
        f"tests/fixtures/unmounted_capabilities.txt: {gone}")


def test_the_tier_of_each_name_is_right(measured):
    """``nowhere`` and ``test-only`` are different findings, and the file
    has to say which: a capability the suite proves and nobody uses is not
    the same thing as dead code."""
    _defs, unmounted, in_suite = measured
    known = _baseline()
    wrong = []
    for name in unmounted:
        tier = "test-only" if in_suite.get(name) else "nowhere"
        if known.get(name) != tier:
            wrong.append(f"{name}: file says {known.get(name)}, measured {tier}")
    assert not wrong, wrong


def test_the_count_only_goes_down(measured):
    """A ratchet. 86 on 2026-11-20, of which 29 are named nowhere at all.
    13 on 2026-12-17: the ledger holds 13 rows, every one a name the product
    does not reach, so the ceiling drops 86 -> 13 to the floor that ledger
    defends. (The wider whole-tree deletion some branches carried did not
    land with this change; it is not what lowered the ledger.)

    Paid down, not raised: a change that needs the ceiling lifted is a
    change that leaves another capability unreachable.

    This also pins the ceiling the PRODUCT reports: ``commit_metrics``
    carries its own copy (the quality row reads it at commit_metrics.py:332
    so a row can say whether the commit is inside it without reading this
    file — see quality.py:18, "the report and the ratchet cannot drift").
    Two numbers, edited apart, is exactly the drift that clause forbids, so
    the ratchet asks the product what its ceiling is and refuses a
    different answer. Red on the base of d2reacha-r1219 for that reason:
    there ``_REACHABILITY_CEILING`` still reads 86 while this file demands
    13.
    """
    from delfin.agent import commit_metrics

    _defs, unmounted, _in_suite = measured
    assert commit_metrics._REACHABILITY_CEILING == 13, (
        f"the product's ceiling ({commit_metrics._REACHABILITY_CEILING}) "
        "disagrees with the ratchet's (13): the quality row and this test "
        "would answer different questions about the same tree — change one "
        "number in commit_metrics.py:70, or both, never one")
    assert len(unmounted) <= 13, (
        f"{len(unmounted)} capabilities the product does not reach, against "
        "a ceiling of 13")


# ---------------------------------------------------------------------------
# The stricter tier: named somewhere, called nowhere
# ---------------------------------------------------------------------------
# The census above asks whether anything NAMES a function. Measured
# 2027-01-02, that passes a function named only in a docstring or in its own
# body, every class, every method and every module. ``commit_metrics.uncalled``
# asks for a CODE reference of those, and its list
# (tests/fixtures/uncalled_symbols.txt) has the ledger's semantics.

@pytest.fixture(scope="module")
def uncalled_row():
    from delfin.agent import commit_metrics

    row = commit_metrics.uncalled(ROOT)
    assert not row.get("error"), row.get("error")
    return row


def test_no_symbol_is_newly_uncalled(uncalled_row):
    new = uncalled_row["newly_uncalled"]
    names = uncalled_row["uncalled_names"]
    assert not new, (
        "something names these and nothing calls them: "
        + ", ".join(f"{names[k]} {k}" for k in new)
        + ". Wire it into the entry path that is to use it, delete it, or -- "
          "if it is reached in a way this scan cannot read -- add it to "
          "tests/fixtures/uncalled_symbols.txt with the reason.")


def test_the_uncalled_list_holds_no_symbol_that_is_called_again(uncalled_row):
    gone = uncalled_row["stale_in_ledger"]
    assert not gone, (
        "these are called now, or gone; take them out of "
        f"tests/fixtures/uncalled_symbols.txt: {gone}")


def test_the_uncalled_count_only_goes_down(uncalled_row):
    """79 on 2027-01-02: 24 functions, 2 classes, 21 methods, 23 modules and
    9 exports of the terminal client. The ledger's row count is the ceiling
    and the count must EQUAL it; ``ci_proof_of_effect._UNCALLED_MAX_ROWS`` is
    how many rows the ledger may hold, and the pull-request check fails on
    one more. Paid down, not raised: lower it with every row that leaves."""
    from delfin.agent import ci_proof_of_effect

    most = ci_proof_of_effect._UNCALLED_MAX_ROWS
    assert most <= 79, (
        f"_UNCALLED_MAX_ROWS is {most}: it was 79 on 2027-01-02 and is "
        "lowered, not raised")
    assert uncalled_row["ceiling"] <= most, (
        f"the uncalled ledger holds {uncalled_row['ceiling']} rows, against {most}")
    assert uncalled_row["uncalled"] == uncalled_row["ceiling"], (
        f"{uncalled_row['uncalled']} symbols nothing calls, and "
        f"{uncalled_row['ceiling']} ledger rows: they must be the same")


def test_every_uncalled_row_carries_its_reason(tmp_path):
    """A row without a '#' reason line directly above it is refused by the
    reader, and so is one reason line over two rows."""
    from delfin.agent import commit_metrics

    good = tmp_path / "good.txt"
    good.write_text("# header\n\n# only tests call it\nfunction\ta.py::f\n")
    assert commit_metrics.read_uncalled_ledger(good) == {"a.py::f": "function"}
    for text in ("function\ta.py::f\n",
                 "# header\n\nfunction\ta.py::f\n",
                 "#\nfunction\ta.py::f\n",
                 "# why\nfunction\ta.py::f\nfunction\ta.py::g\n",
                 "# why\nfunction a.py::f\n"):
        bad = tmp_path / "bad.txt"
        bad.write_text(text)
        with pytest.raises(ValueError):
            commit_metrics.read_uncalled_ledger(bad)
