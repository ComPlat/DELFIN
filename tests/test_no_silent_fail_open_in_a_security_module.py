"""A fail-open handler cannot be added to a security module unnoticed.

Input: the security modules -- ``auto_guard._GUARD_MODULES`` (the protected
zone's own list, read from the product so there is one definition) plus the
modules the package names from outside it -- parsed with ``ast``.
Output: one number per module: broad handlers whose whole body is ``pass``
or a return of an empty, ``None``, ``True``, ``False`` or ``0`` value, and
whose ``except`` clause carries no ``# best-effort: <reason>`` marker. The
numbers are pinned in ``tests/fixtures/fail_open_census.json`` and may only
go DOWN.

Why a ratchet and not a fix. Measured 2026-12-05 on the base tree: 548 such
handlers in these 50 modules. Most are legitimate best-effort (cleanup, a
cosmetic log, an optional display) and are marked as they are classified by
the packages that own them; the dangerous ones sit on a DECISION path -- a
gate, refusal, permission, approval, redaction, secret or egress check --
where a raise lets the action through or reports clean. That classification
needs the caller read, so it lands per package. What must not wait is the
next one: a handler added tomorrow is refused here, by ``file:line``, on the
commit that adds it, instead of being found by a survey a month later.

The rule, in full, because a census nobody can re-derive is a census nobody
can correct:

* **broad** -- ``except:``, ``except Exception``, ``except BaseException``
  and any tuple containing one, plus ``ExceptionGroup``/``BaseExceptionGroup``
  (a group that is swallowed is the same silence). ``except OSError:`` is
  not counted: a narrow handler names the failures it expects, which is the
  honest fix this file asks for.
* **silent** -- the body is exactly one statement, and that statement is
  ``pass`` or a ``return`` of ``None``, ``True``, ``False``, ``0``, ``""``,
  ``b""``, an empty list/tuple/dict/set literal, or a zero-argument
  constructor of one of those types. ``return {}`` and ``return set()`` are
  the same answer, so both are counted -- a rule that counts only the first
  is passed by writing the second. ``return True`` is counted whatever the
  caller means by it: ``True`` is fail-closed for "may this run?" and
  fail-open for "is this clean?", and only the caller knows which.
* **marked** -- the ``except`` clause itself carries ``# best-effort:``
  followed by a reason (at least one word of three letters that is not a
  placeholder such as ``TODO``). A marker on the body line does not count:
  the marker has to sit where the next reader looks for it, and a comment
  beside a ``pass`` is indistinguishable from a leftover. ``# best-effort:``
  with nothing after the colon is not a reason and is counted.

Shapes deliberately NOT counted, so the next package can widen this
knowingly rather than be surprised: a body of ``continue``/``break``, a body
of ``...``, and a handler that logs and returns something non-empty. They
are silent in a weaker sense; the rule above is the one the 548 were
measured with, and it is the one this file enforces.

What each test would take to fail is in its own docstring. The two that
carry the rule are ``test_a_planted_fail_open_handler_turns_the_census_red``
(it plants one and reads it back) and
``test_a_marker_without_a_reason_does_not_count_as_marked`` -- a ratchet
whose marker rule cannot fail is a comment, not a gate.
"""

from __future__ import annotations

import ast
import json
import re
from pathlib import Path

import pytest

import fixture_entries

ROOT = Path(__file__).resolve().parents[1]
PIN = ROOT / "tests" / "fixtures" / "fail_open_census.json"

#: Security-relevant modules outside ``auto_guard._GUARD_MODULES``: the
#: package names these, so a decision that fails open in one of them is in
#: scope even though the protected zone does not cover the file.
_EXTRA = (
    "api_client", "safe_git", "web_tools", "egress_proxy", "output_guard",
    "credentials", "workspace_trust", "scrub", "watcher_floor",
    "shell_sandbox", "transport_retry", "local_tools/code_language",
    "local_tools/write_notes", "round_compaction",
)

#: The swarm's own decision modules.
_SWARM = ("branch_cage", "realrun", "land")

#: Names whose zero-argument call is an empty (or ``False``/``0``) value.
_EMPTY_CONSTRUCTORS = frozenset({
    "set", "list", "dict", "tuple", "frozenset", "str", "bytes", "bool",
    "int", "float", "complex",
})

#: A ``# best-effort:`` that says one of these says nothing.
_PLACEHOLDER_REASONS = frozenset({
    "todo", "tbd", "fixme", "xxx", "none", "n/a", "na", "later", "why",
})

_REASON = re.compile(r"#\s*best-effort:\s*(.*)$")

#: Above this many sites in one module the failure prints their line numbers
#: instead of each ``clause -> body``: the message must stay readable for the
#: module that holds hundreds of them (``api_client`` held 329 on the base).
_LIST_WHOLE_MODULE_UP_TO = 40

#: What a reader of a failure needs, in the failure itself.
RULE = (
    "A broad `except` (`Exception`, `BaseException`, bare, or in a tuple) whose "
    "whole body is `pass` or returns an empty, None, True, False or 0 value lets "
    "the action through when the guarded call raises. Either fix it to fail "
    "closed (refuse, or report 'could not be checked' with the error type and no "
    "secret), narrow the except to the errors it really expects, or -- when a "
    "failure here cannot weaken a decision -- write the reason on the except "
    "line: `except Exception:  # best-effort: <why>`."
)


# ---------------------------------------------------------------------------
# the scan
# ---------------------------------------------------------------------------

def _is_broad(handler_type) -> bool:
    if handler_type is None:                       # bare `except:`
        return True
    if isinstance(handler_type, ast.Tuple):
        return any(_is_broad(one) for one in handler_type.elts)
    name = getattr(handler_type, "id", None) or getattr(handler_type, "attr", None)
    return name in {"Exception", "BaseException", "ExceptionGroup",
                    "BaseExceptionGroup"}


def _is_empty_value(node) -> bool:
    if isinstance(node, ast.Constant):
        value = node.value
        if value is None or value is True or value is False:
            return True
        if isinstance(value, (str, bytes)) and len(value) == 0:
            return True
        return isinstance(value, (int, float, complex)) and value == 0
    if isinstance(node, (ast.List, ast.Tuple, ast.Set)):
        return len(node.elts) == 0
    if isinstance(node, ast.Dict):
        return len(node.keys) == 0
    if isinstance(node, ast.Call):
        func = node.func
        name = getattr(func, "id", None) or getattr(func, "attr", None)
        return (name in _EMPTY_CONSTRUCTORS and not node.args
                and not node.keywords)
    return False


def _is_silent(body) -> bool:
    """One statement, and it answers nothing: `pass` or an empty return."""
    if len(body) != 1:
        return False
    only = body[0]
    if isinstance(only, ast.Pass):
        return True
    if isinstance(only, ast.Return):
        return only.value is None or _is_empty_value(only.value)
    return False


def _marker(clause: str) -> bool:
    """Whether *clause* (the except header, comments included) is marked.

    The requirement is the reason: `# best-effort:` alone, or followed only
    by a placeholder, is a claim that a human did not make.
    """
    match = _REASON.search(clause)
    if not match:
        return False
    words = re.findall(r"[A-Za-z][A-Za-z'-]*", match.group(1))
    return any(len(word) >= 3 and word.lower() not in _PLACEHOLDER_REASONS
               for word in words)


def _clause(lines: list[str], handler: ast.ExceptHandler) -> str:
    """The physical lines of the except clause, from `except` to its colon.

    A parenthesised tuple of exception types spans several lines and a reader
    may write the marker on any of them, so the whole clause is the header.
    """
    first_body = handler.body[0].lineno
    if first_body <= handler.lineno:
        return lines[handler.lineno - 1]
    return "\n".join(lines[handler.lineno - 1:first_body - 1])


def _physical_lines(text: str) -> list[str]:
    """The file's lines, split the way the tokenizer counts them.

    NOT ``str.splitlines()``: that also breaks on U+2028/U+2029, which Python
    does not treat as line ends, so one such character inside a comment
    shifts every later line number by one. ``api_client`` carries both (in a
    comment about the characters a guard has to withstand) and 488 of its 880
    handlers then read a line that was not their own -- with a clause and a
    body from elsewhere in the file, which is exactly the mix-up a census
    must not make.
    """
    return text.split("\n")


def silent_handlers(path: Path) -> list[dict]:
    """Every unmarked silent broad handler of one file, by line.

    A dict per handler: ``line`` (the except), ``clause`` (it, stripped) and
    ``body`` (its single statement), so a failure can be read without
    opening the file. Raises ``SyntaxError`` on a file that does not parse:
    a module the census cannot read is a census that measured nothing, and
    silently skipping it is the failure mode this file is about.
    """
    text = path.read_text(encoding="utf-8")
    lines = _physical_lines(text)
    found: list[dict] = []
    for handler in ast.walk(ast.parse(text, filename=str(path))):
        if not isinstance(handler, ast.ExceptHandler):
            continue
        if not _is_broad(handler.type) or not _is_silent(handler.body):
            continue
        clause = _clause(lines, handler)
        if _marker(clause):
            continue
        found.append({
            "line": handler.lineno,
            "clause": clause.strip(),
            "body": lines[handler.body[0].lineno - 1].strip(),
        })
    return sorted(found, key=lambda one: one["line"])


def census(rel_paths, root: Path = ROOT) -> dict[str, list[dict]]:
    """``rel_path`` -> its unmarked silent handlers, for every path given."""
    return {rel: silent_handlers(root / rel) for rel in rel_paths}


def _scanned() -> list[str]:
    """The populated list: the guards' own, the extras, the swarm's.

    Read from ``auto_guard`` rather than restated, so a module PROMOTED into
    the protected zone is censused without editing this file. Failures name
    the move when the list is renamed.
    """
    from delfin.agent import auto_guard

    here = Path(auto_guard.__file__).resolve()
    assert here.is_relative_to(ROOT), (
        f"the census imported auto_guard from {here}, which is not this tree: "
        f"it would measure another checkout's guard list")
    guard = getattr(auto_guard, "_GUARD_MODULES", None)
    assert guard, (
        "auto_guard no longer carries _GUARD_MODULES; the census's population "
        "moved, so name the new list here instead of silently scanning fewer "
        "modules")
    paths = [f"delfin/agent/{name}.py" for name in guard]
    paths += [f"delfin/agent/{name}.py" for name in _EXTRA]
    paths += [f"delfin/agent/swarm/{name}.py" for name in _SWARM]
    return list(dict.fromkeys(paths))


def _pin() -> dict:
    return json.loads(PIN.read_text(encoding="utf-8"))


def _readable(entry: dict) -> str:
    return f"{entry['line']}: {entry['clause']} -> {entry['body']}"


@pytest.fixture(scope="module")
def measured() -> dict[str, int]:
    """The census, computed once: ``rel_path`` -> count."""
    counts = {rel: len(found) for rel, found in census(_scanned()).items()}
    assert counts, "the census scanned nothing, so the pin below asserts nothing"
    return counts


# ---------------------------------------------------------------------------
# the population
# ---------------------------------------------------------------------------

def test_the_population_is_the_guards_and_the_named_modules():
    """The failing input: a module renamed or moved out of the scan.

    ``rglob``-style scans drop a missing file without a word; this one asks
    for the file by name and says which name no longer answers. A module
    that leaves the protected zone is a decision about the census, made in
    the open.
    """
    paths = _scanned()
    assert len(paths) >= 40, paths
    missing = [rel for rel in paths if not (ROOT / rel).is_file()]
    assert not missing, (
        "these modules the census claims to scan are not there, so nothing in "
        f"them is censused any more: {missing}. Move the name with the module "
        "(or take it out of _GUARD_MODULES) and re-measure -- the pin's "
        "population changes with it.")


def test_every_scanned_module_parses():
    """The failing input: a module with a syntax error.

    ``ast.parse`` raises here instead of the census counting zero handlers
    for a file nobody could read.
    """
    unreadable = []
    for rel in _scanned():
        try:
            silent_handlers(ROOT / rel)
        except (SyntaxError, UnicodeDecodeError) as exc:
            unreadable.append(f"{rel}: {type(exc).__name__}: {exc}")
    assert not unreadable, (
        "the census could not read these security modules, so their handlers "
        "were not counted and a clean result would be a lie:\n"
        + "\n".join(unreadable))


# ---------------------------------------------------------------------------
# the pin
# ---------------------------------------------------------------------------

def test_the_pin_is_readable_and_consistent(capsys):
    """The failing input: a pin with no rows, or a row that is not a count.

    The total is the sum of the rows, derived here and printed. It is not
    stored: a stored total is a line every change to the census edits, and
    two such changes conflict. A row edited by hand is caught where it is
    compared with the measurement, in both directions, by the two tests
    below the population check.
    """
    data = _pin()
    modules = data.get("modules")
    assert isinstance(modules, dict) and modules, data
    assert all(isinstance(v, int) and not isinstance(v, bool) and v >= 0
               for v in modules.values()), data
    with capsys.disabled():
        print(f"\nfail-open census: {sum(modules.values())} unmarked silent "
              f"handlers pinned in {len(modules)} modules")


def pin_growth(base: dict[str, int], head: dict[str, int]) -> str:
    """Why ``head`` holds more than ``base`` over the rows ``base`` pins, or "".

    The ratchet the stored total stood for, held over the rows instead of
    one sum: the modules pinned at the merge-base may hold, together, no more
    than they held there. Handlers that move from one pinned module to
    another leave the sum unchanged; handlers that leave for a new module
    lower it; a handler added to a pinned module raises it whatever the pin
    and the measurement in the tree agree on.
    """
    was = sum(base.values())
    now = sum(head.get(rel, 0) for rel in base)
    if now <= was:
        return ""
    rows = sorted(rel for rel, n in base.items() if head.get(rel, 0) > n)
    return (f"the modules pinned at the merge-base held {was} unmarked silent "
            f"handlers there and hold {now} here; raised rows: "
            + ", ".join(f"{rel} {base[rel]} -> {head[rel]}" for rel in rows))


def test_the_pin_never_rises_above_the_merge_base():
    """The failing input: a handler added AND its row raised in one change.

    Every in-tree check passes on such a tree (the pin agrees with the
    measurement); the rows of the merge-base, read through git, are what a
    branch cannot edit.
    """
    sha, why = fixture_entries.merge_base(ROOT)
    if sha is None:
        fixture_entries.no_base(f"no base pin to compare with: {why}")
    try:
        base = fixture_entries.json_at(
            ROOT, sha, PIN.relative_to(ROOT).as_posix())
    except fixture_entries.EntryError as exc:
        pytest.fail(f"the pin at the merge-base cannot be read: {exc}")
    if base is None:
        fixture_entries.no_base(f"the merge-base {sha[:12]} holds no pin yet")
    grown = pin_growth(base.get("modules") or {}, _pin()["modules"])
    assert not grown, (
        grown + ". tests/fixtures/fail_open_census.json may only go down: "
        "fix or mark the added handler instead of raising its row.")


def test_the_merge_base_ratchet_catches_a_raised_row():
    """Driven on the defect: a raised row, and the moves that are not one."""
    base = {"a.py": 3, "b.py": 0}
    assert not pin_growth(base, dict(base))
    assert not pin_growth(base, {"a.py": 2, "b.py": 0})             # fixed
    assert not pin_growth(base, {"a.py": 1, "b.py": 2})             # moved
    assert not pin_growth(base, {"a.py": 1, "b.py": 0, "c.py": 2})  # moved out
    assert not pin_growth(base, {"b.py": 0})                        # row gone
    grown = pin_growth(base, {"a.py": 4, "b.py": 0})
    assert "held 3" in grown and "hold 4" in grown, grown
    assert "a.py 3 -> 4" in grown, grown
    assert pin_growth(base, {"a.py": 3, "b.py": 1, "c.py": 0})


def test_the_pin_names_every_scanned_module_and_no_other():
    """The failing input: a module scanned with no pin (or a stale pin kept).

    A module entering the census enters at its measured count -- spelled
    out in the message, so the answer is a number somebody copied from a
    run rather than a guess.
    """
    pinned = set(_pin()["modules"])
    scanned = set(_scanned())
    unpinned = sorted(scanned - pinned)
    assert not unpinned, (
        "these modules are censused but carry no pin, so their handlers are "
        f"counted and never compared: {unpinned}. Add each to "
        "tests/fixtures/fail_open_census.json at its measured count.")
    gone = sorted(pinned - scanned)
    assert not gone, (
        "these modules carry a pin but are no longer scanned: "
        f"{gone}. Take them out of tests/fixtures/fail_open_census.json, or "
        "put them back in the scan -- a pin for a module nobody reads is a "
        "number that only goes stale.")


def _growth_report(grown: dict[str, tuple[int, int]], root: Path) -> str:
    """The failure text for modules that grew, listing their sites.

    Split out so both branches can be driven from a fixture: a module with a
    handful of sites prints each one, a module with hundreds prints their
    line numbers instead of a message nobody scrolls to the end of.
    """
    lines = ["unmarked silent handlers were ADDED to a security module:", ""]
    for rel, (was, now) in sorted(grown.items()):
        lines.append(f"{rel}: {was} pinned, {now} measured (+{now - was})")
        sites = silent_handlers(root / rel)
        if len(sites) <= _LIST_WHOLE_MODULE_UP_TO:
            lines += [f"  {rel}:{_readable(one)}" for one in sites]
        else:
            # Too many sites to print in full, and the pin holds counts, not
            # lines (a count survives a reformat; a line number does not).
            # The compact list still puts every candidate in the message.
            lines.append(f"  unmarked sites in {rel}: "
                         + ", ".join(str(one["line"]) for one in sites))
            lines.append("  the added one is among them")
        lines.append("")
    lines.append(RULE)
    lines.append("")
    lines.append(
        "Then lower nothing: a new handler is a line to fix, not a pin to "
        "raise. tests/fixtures/fail_open_census.json may only go down.")
    return "\n".join(lines)


def test_no_security_module_has_more_silent_handlers_than_the_pin(measured):
    """The one that catches the next handler.

    The failing input: any broad handler added with a silent body and no
    marker. Its ``file:line`` and the rule are in the message.
    """
    pinned = _pin()["modules"]
    grown = {rel: (pinned[rel], count) for rel, count in measured.items()
             if count > pinned[rel]}
    if grown:
        pytest.fail(_growth_report(grown, ROOT))


def test_a_fixed_handler_asks_for_the_pin_to_be_lowered(measured):
    """The other direction, and why the sibling packages can land.

    The failing input: a handler fixed (or marked) without the pin being
    lowered. Without this test the pin becomes a floor a future branch could
    spend again -- ``3`` fixed, ``3`` new, count unchanged, no failure.
    """
    pinned = _pin()["modules"]
    lower = {rel: (pinned[rel], count) for rel, count in measured.items()
             if count < pinned[rel]}
    assert not lower, (
        "these security modules now have FEWER unmarked silent handlers than "
        "the pin says, so the pin is stale and would hide that many new ones:\n"
        + "\n".join(f"  {rel}: pin {was}, measured {now}"
                    for rel, (was, now) in sorted(lower.items()))
        + "\n\nLower each in tests/fixtures/fail_open_census.json to the "
          "measured count. The pin follows the fixes; "
          "it never drifts above them.")


# ---------------------------------------------------------------------------
# the rule itself, on a file this tree does not carry
# ---------------------------------------------------------------------------

_PLANTED = '''

def _planted_probe(path):
    """A handler exactly like the one this file exists to refuse."""
    try:
        return path.read_text()
    except Exception:
        pass
'''


def test_a_planted_fail_open_handler_turns_the_census_red(tmp_path):
    """The failing input: a silent broad handler in a security module.

    The real module is copied (``safe_git``, the census's smallest) so the
    scan reads the same code the ratchet reads; the plant is appended at a
    known place. The control is the FIRST half: the unplanted copy counts
    the pinned number, so a scan that had stopped seeing handlers at all
    could not pass this by reporting the plant as the only one.
    """
    rel = "delfin/agent/safe_git.py"
    base = (ROOT / rel).read_text(encoding="utf-8")
    copy = tmp_path / "safe_git.py"
    copy.write_text(base, encoding="utf-8")

    before = silent_handlers(copy)
    pinned = _pin()["modules"][rel]
    assert len(before) == pinned, (
        f"the copy counts {len(before)} unmarked handlers, the pin for {rel} "
        f"says {pinned}: the control is not the tree the pin was measured on")

    copy.write_text(base + _PLANTED, encoding="utf-8")
    after = silent_handlers(copy)

    added = [one for one in after if one["line"] not in
             {seen["line"] for seen in before}]
    assert len(after) == len(before) + 1, (
        "the planted `except Exception: pass` was not counted; a ratchet that "
        f"cannot see a handler added on purpose sees nothing: {after}")
    assert len(added) == 1, added
    plant = added[0]
    assert copy.read_text(encoding="utf-8").splitlines()[plant["line"] - 1].strip() \
        == "except Exception:", plant
    assert plant["body"] == "pass", plant
    assert plant["line"] > len(base.splitlines()), (
        "the reported line is in the original module, not in the planted tail")


def test_a_marker_without_a_reason_does_not_count_as_marked(tmp_path):
    """The failing input: `# best-effort:` with nothing behind it.

    Four spellings of a claim nobody made -- nothing after the colon, only
    blanks, a placeholder -- must all stay counted; one real reason is
    accepted. A marker rule that accepted the colon alone would let any
    author silence the census with five keystrokes.
    """
    source = '''\
def one():
    try:
        return 1
    except Exception:  # best-effort:
        pass


def two():
    try:
        return 2
    except Exception:  # best-effort:{{spaces}}
        pass


def three():
    try:
        return 3
    except Exception:  # best-effort: TODO
        pass


def four():
    try:
        return 4
    except Exception:  # best-effort: the reply is a display detail
        pass
'''
    # Blank-only behind the colon, written as a replacement so this file
    # itself carries no trailing whitespace for a linter to strip.
    source = source.replace("{{spaces}}", " " * 4)
    module = tmp_path / "planted_markers.py"
    module.write_text(source, encoding="utf-8")
    found = silent_handlers(module)
    assert [one["line"] for one in found] == [4, 11, 18], [
        (one["line"], one["clause"]) for one in found]
    assert all("best-effort:" in one["clause"] for one in found), found


def test_a_marker_on_the_body_line_alone_does_not_mark_it(tmp_path):
    """The failing input: the reason written beside the `pass` instead.

    The rule says the except clause, because that is where a reader looks
    for it. A body comment is counted, and the failure says where to move
    it -- a loud, one-line repair rather than a silent pass.
    """
    source = '''\
def probe(path):
    try:
        return path.read_text()
    except Exception:
        pass  # best-effort: not the except line
'''
    module = tmp_path / "planted_body_marker.py"
    module.write_text(source, encoding="utf-8")
    found = silent_handlers(module)
    assert len(found) == 1, found
    assert found[0]["line"] == 4, found


def test_an_empty_answer_written_as_a_constructor_is_counted(tmp_path):
    """The failing input: `return set()` written to dodge the rule.

    ``return {}`` and ``return set()`` are the same answer, so a rule that
    counts only the literal is passed by the constructor; and a non-empty
    return is the fail-closed answer and must not be counted, or the census
    would tax the fix.
    """
    source = '''\
def as_set():
    try:
        return 1
    except Exception:
        return set()


def as_frozenset():
    try:
        return 1
    except Exception:
        return frozenset()


def as_dict():
    try:
        return 1
    except Exception:
        return {}


def refused():
    try:
        return 1
    except Exception:
        return "could not be checked: ValueError"


def narrow():
    try:
        return 1
    except (OSError, ValueError):
        pass
'''
    module = tmp_path / "planted_values.py"
    module.write_text(source, encoding="utf-8")
    found = silent_handlers(module)
    assert [one["line"] for one in found] == [4, 11, 18], found
    assert {one["body"] for one in found} == {"return set()",
                                              "return frozenset()",
                                              "return {}"}


def test_the_failure_names_a_site_in_a_module_with_many_of_them(tmp_path):
    """The failing input: the compact branch printing nothing usable.

    ``api_client`` holds hundreds of these, so the failure must still name
    the module and put its candidate lines in the message; a report that
    only said "329 pinned, 330 measured" would leave the author to find the
    new one by hand. Both branches are driven here on a fixture, because
    the real tree has no grown module to exercise them.
    """
    many = "\n\n".join(
        f"def f{i}(p):\n    try:\n        return p.read_text()\n"
        f"    except Exception:\n        pass" for i in range(_LIST_WHOLE_MODULE_UP_TO + 2))
    big = tmp_path / "big_security_module.py"
    big.write_text(many + "\n", encoding="utf-8")
    small = tmp_path / "small_security_module.py"
    small.write_text("def f(p):\n    try:\n        return 1\n"
                     "    except Exception:\n        return False\n",
                     encoding="utf-8")

    report = _growth_report(
        {big.name: (len(silent_handlers(big)) - 1, len(silent_handlers(big))),
         small.name: (0, 1)}, tmp_path)

    assert f"{big.name}: " in report, report
    assert "+1" in report, report
    assert "unmarked sites in " + big.name in report, report
    # Every line number of the big module is listed, and the small module's
    # single site is spelled out with its clause and body.
    lines = silent_handlers(big)
    assert all(str(one["line"]) in report for one in lines), report
    assert f"{small.name}:" in report and "except Exception: -> return False" in report
    assert RULE in report


def test_a_u2028_in_a_comment_does_not_shift_the_reported_lines(tmp_path):
    """The failing input: `str.splitlines()` where the tokenizer's lines are meant.

    Measured on the base with the wrong split: 488 of ``api_client.py``'s 880
    handlers read a line that was not their own, so a census could report one
    site's clause with another site's body. The plant is one comment holding
    U+2028/U+2029 above a handler with a marker: the marker must still be
    found on the except's own line, which fails if the line list is short by
    one before it.
    """
    source = (
        "def f(p):\n"
        "    # the characters a guard withstands: \u2028 \u2029\n"
        "    try:\n"
        "        return p.read_text()\n"
        "    except Exception:  # best-effort: an optional display detail\n"
        "        pass\n"
        "    try:\n"
        "        return 1\n"
        "    except Exception:\n"
        "        return False\n")
    module = tmp_path / "u2028_comment.py"
    module.write_text(source, encoding="utf-8")
    found = silent_handlers(module)
    assert [one["line"] for one in found] == [9], [
        (one["line"], one["clause"], one["body"]) for one in found]
    assert found[0]["body"] == "return False", found
