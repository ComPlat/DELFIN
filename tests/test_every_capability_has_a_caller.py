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


def _baseline() -> dict[str, str]:
    rows: dict[str, str] = {}
    for line in BASELINE.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        tier, name, _where = line.split("\t")
        rows[name] = tier
    return rows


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

    Paid down, not raised: a change that needs the ceiling lifted is a
    change that leaves another capability unreachable.
    """
    _defs, unmounted, _in_suite = measured
    assert len(unmounted) <= 86, (
        f"{len(unmounted)} capabilities the product does not reach, against "
        "a ceiling of 86")


# ---------------------------------------------------------------------------
# The second question: is an ADVERTISED or a SPECIALIST-LISTED tool callable?
#
# The census above asks it of module-level function names, and that question
# cannot see this one: a tool is not a function, it is a string in a schema
# and a string in a preset's ``tools:`` list, and both can name a route the
# product does not have. Two changes to an allow-list passed their own tests
# and every call answered "Unknown tool"; seven shipped specialists list
# names for the generating server, and the product's own typo judge called 24
# of those names misspelt on 2026-12-06. Neither defect is visible to a
# mention count, so the same fixture file records them, with the same
# ratchet: the count only goes down and a new row needs a reason.
# ---------------------------------------------------------------------------

#: The tool surfaces the agent really dispatches, derived from the code that
#: dispatches them and never hand-listed.
#:
#: * the two MCP servers DELFIN ships, read by the readers
#:   ``commit_metrics`` already uses for its metrics row -- so a tool a
#:   server registers later is counted without touching this file;
#: * the four tool-name freezers in ``api_client`` (always-allowed, swarm
#:   lead, write, DELFIN-only);
#: * ``_DocToolExecutor``'s own ``_execute_<tool>`` methods, which is the
#:   route the executor's generic dispatch takes.
#:
#: What is deliberately NOT here: the string comparisons inside
#: ``_dispatch``. They are a branch of one function, and reading them means
#: parsing a 38,000-line file with a scanner that has to know which local
#: variable holds a tool name -- a fourth derivation of the same answer. The
#: four sources above are exact for every tool the product ships today and
#: they are the ones the product itself reads.
def _dispatchable_tool_names() -> set[str]:
    from delfin.agent import api_client as ac
    from delfin.agent import commit_metrics as cm

    names: set[str] = set()
    for read, server in ((cm._ops_server_names, "delfin-ops"),
                         (cm._tools_server_names, "delfin-tools")):
        bases = set(read(ROOT))
        names |= bases
        names |= {f"mcp__{server}__{b}" for b in bases}
    for group in (ac._ALWAYS_ALLOWED_TOOLS, ac._SWARM_LEAD_TOOL_NAMES,
                  ac._WRITE_TOOL_NAMES, ac._DELFIN_ONLY_TOOL_NAMES):
        names |= set(group)
    names |= {n[len("_execute_"):] for n in dir(ac._DocToolExecutor)
              if n.startswith("_execute_")}
    return names


def _advertised_tool_names() -> list[str]:
    """The names the model is OFFERED, from the advertised catalogue."""
    from delfin.agent import tool_catalog as tc
    return [str(entry["function"]["name"]) for entry in tc._DOC_TOOLS_OPENAI]


def _specialist_tool_lists() -> dict[str, tuple[str, ...]]:
    """Every preset's ``tools:`` list, from the registry the product builds.

    The registry, not a scan of the pack's markdown: a preset is what
    ``_build_preset_registry`` returns, so this sees exactly the lists the
    delegate path sees, including the ones the builtin presets declare in
    code.
    """
    from delfin.agent import subagents as sa
    return {name: tuple(getattr(preset, "tools", ()) or ())
            for name, preset in sorted(sa._build_preset_registry().items())}


#: ``{name: why}`` -- a tool the catalogue advertises, or a specialist lists,
#: that no route the product has can dispatch. Each row states why it is
#: still there; removing the route or the name takes the row with it.
UNREACHABLE_TOOLS_BASELINE = Path(__file__).resolve().parent / "fixtures" / \
    "unreachable_tools.txt"


def _unreachable_tools_baseline() -> dict[str, str]:
    rows: dict[str, str] = {}
    for line in UNREACHABLE_TOOLS_BASELINE.read_text().splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        name, _, why = line.partition("\t")
        rows[name.strip()] = why.strip()
    return rows


def _unreachable_tools() -> dict[str, str]:
    """``{tool name: who names it}`` for names with no dispatchable route."""
    routes = _dispatchable_tool_names()
    out: dict[str, str] = {}
    for name in _advertised_tool_names():
        if name not in routes:
            out[name] = "catalogue"
    for preset, tools in _specialist_tool_lists().items():
        for name in tools:
            if name not in routes:
                out.setdefault(name, f"specialist {preset}")
    return out


def test_the_dispatch_surfaces_are_not_empty():
    """The premise of every assertion below. A reader that finds nothing
    makes every tool look unreachable, and an empty scan reports clean.

    Anchored to the surface this change adds too: the two servers' own
    handlers are read from their decorators by ``commit_metrics``. On a
    tree where that reader returns nothing, every server tool looks
    unreachable while the three premises below still hold -- which is how
    this test passed on the base and measured nothing.
    """
    from delfin.agent import commit_metrics as cm

    routes = _dispatchable_tool_names()
    assert len(routes) > 200, (
        f"only {len(routes)} dispatchable tool names found -- a reader is "
        "looking at the wrong tree, and an empty scan reports no finding")
    advertised = _advertised_tool_names()
    assert len(advertised) > 60, f"only {len(advertised)} tools advertised"
    lists = _specialist_tool_lists()
    assert len(lists) >= 15, f"only {len(lists)} presets read"

    handlers: set[str] = set()
    for read in (cm._ops_server_names, cm._tools_server_names):
        handlers |= set(read(ROOT))
    assert len(handlers) > 20, (
        f"only {len(handlers)} server handler names found -- the decorator "
        "reader is looking at the wrong tree, and every server tool would "
        "then read as unreachable")
    # ...and each reader on its own, because a union hides one empty half: with
    # the tools reader broken, the ops reader alone still cleared the bar above
    # and this test stayed green over a surface the ratchet now relies on.
    per_reader = {read.__name__: len(set(read(ROOT)))
                  for read in (cm._ops_server_names, cm._tools_server_names)}
    empty = sorted(n for n, k in per_reader.items() if k == 0)
    assert not empty, (
        f"{', '.join(empty)} found no handler at all -- a reader that returns "
        "nothing makes every tool of its server look unreachable, and the union "
        "above cannot see it")
    # Specialists name server tools with the server prefix, so a reader that
    # returns bare handler names leaves those spellings unmatched. This is
    # the relation the ratchet depends on, asserted rather than assumed.
    prefixed = {f"mcp__{server}__{b}"
                for read, server in ((cm._ops_server_names, "delfin-ops"),
                                     (cm._tools_server_names, "delfin-tools"))
                for b in read(ROOT)}
    named = {n for tools in lists.values() for n in tools if n}
    assert prefixed & named, (
        "no specialist's tool name matched a server handler spelling")


def test_no_advertised_or_specialist_tool_is_newly_unreachable():
    """The one that catches the next allow-list entry.

    A name the model is offered, or a specialist is told it may call, whose
    only route is a string nobody dispatches answers ``Unknown tool`` on
    every call -- and that is invisible to every test that calls the
    handler directly.
    """
    known = _unreachable_tools_baseline()
    new = {n: who for n, who in _unreachable_tools().items() if n not in known}
    assert not new, (
        "these tool names reach no dispatch route in the product, so a call "
        "that uses one cannot succeed: "
        + ", ".join(f"{n} (named by {who})" for n, who in sorted(new.items()))
        + ". Connect it, or record it in "
        "tests/fixtures/unreachable_tools.txt with the reason.")


def test_the_tool_baseline_holds_no_name_that_is_reachable_again():
    """The other direction: a connected tool has to leave the file."""
    gone = sorted(set(_unreachable_tools_baseline()) - set(_unreachable_tools()))
    assert not gone, (
        "these are dispatched now; take them out of "
        f"tests/fixtures/unreachable_tools.txt: {gone}")


def test_the_tool_baseline_rows_all_carry_a_reason():
    """"Hard to reach" is not a reason. Each row says which route is missing."""
    empty = [n for n, why in _unreachable_tools_baseline().items()
             if len(why.strip()) < 8]
    assert not empty, f"rows without a reason: {empty}"


def test_the_tool_baseline_only_shrinks():
    """A ratchet, for the same reason the capability count has one.

    19 names the catalogue advertises reach no executor method and no server
    handler on 2026-12-06; each is reached by a name comparison inside
    ``_dispatch`` instead, which this scan does not read. The ceiling only
    goes down.
    """
    assert len(_unreachable_tools_baseline()) <= 19, (
        f"the baseline has grown to {len(_unreachable_tools_baseline())} rows")
