"""The quota-reset body parser lives in ONE place (owner: transport_retry).

The mechanism: reading a quota 429's stated reset out of its body text -- an
absolute ``resets at YYYY-MM-DD[ T]HH:MM[:SS]`` stamp and/or a relative
``resets in Ns`` / ``(in Ns)`` fallback, resolved against a clock.

It was copied three times (2026-12-24 sweep, x-one-place): the hourly parser
in ``transport_retry._quota_429_reset``, a verbatim daily copy in
``daily_quota.parse_daily_429``, and a third lenient copy in
``swarm/quota_wait.quota_reset_wait_s``. The copies drifted the way copies
do: all three accepted the ISO ``T`` separator in their regex but parsed
only the space format, so a ``YYYY-MM-DDTHH:MM`` stamp resolved to None in
the daily and swarm copies and to the stale relative fallback in the hourly
one. Now there is one parser (``transport_retry.parse_quota_reset``) and the
per-caller differences are arguments: marker, max wait, clamp-vs-reject
policy, regex set, clock and relative age.

The rule enforced here, by walking ``delfin/`` with ``ast``:

* a string literal that spells a quota-reset pattern (the reset phrasing AND
  regex structure, docstrings excluded) may appear in the owner only;
* a ``strptime`` of a ``%Y-%m-%d`` clock format inside function text that
  speaks of a quota reset may appear in the owner only;
* the allow-listed sites below are DIFFERENT mechanisms (429 predicates, an
  epoch header, a fixed cooldown) and must not grow a copy either.

A scan that reads no file, or matches nothing in the owner, fails -- an
empty answer is not a pass.
"""
from __future__ import annotations

import ast
import re
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
PKG = REPO / "delfin"

OWNER = "delfin/agent/transport_retry.py"

# Sites that legitimately mention a quota reset with a DIFFERENT mechanism.
# Each carries the reason it is not a copy of this body parser.
KEEP: dict[str, str] = {
    "delfin/agent/endpoint_gate.py":
        "halve_for_exception -- a 429/503 classification predicate, parses "
        "no reset body.",
    "delfin/agent/api_client.py":
        "_is_transient_api_error (429 classification) and "
        "_classifier_retry_delay (the watcher's own stated delay); the reset "
        "body parser is imported from transport_retry, never re-implemented.",
    "delfin/agent/scholarly_sources.py":
        "a fixed politeness cooldown on HTTP 429; reads no reset at all.",
    "delfin/agent/search_sources.py":
        "_note_se_answer reads the API's own backoff seconds field, no body "
        "regex.",
    "delfin/agent/job_monitor.py":
        "_default_fetch reads GitHub's X-RateLimit-Reset epoch header, no "
        "body regex.",
}

# The body-parse detector: a literal carrying the reset phrasing AND regex
# structure (a character class, an escape or a group).
_RESET_PHRASE = re.compile(r"resets (?:at|in)")
_REGEX_STRUCT = re.compile(r"\\[dswb]|\[[^\]]*\]|\(\?")

# The strptime detector: parsing a wall-clock stamp into a datetime. Only a
# %Y-%m-%d-with-time format counts; a bare-date or time-only parse is a
# different job.
_CLOCK_FMT = re.compile(r"%Y-%m-%d[ :T]%H")


def _files(root: Path):
    for p in sorted(root.rglob("*.py")):
        if "__pycache__" not in p.parts:
            yield p


def _docstring_ids(tree: ast.AST) -> set[int]:
    """ids of string constants that are module/class/function docstrings."""
    ids: set[int] = set()
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef,
                             ast.AsyncFunctionDef, ast.ClassDef)):
            body = getattr(node, "body", [])
            if (body and isinstance(body[0], ast.Expr)
                    and isinstance(body[0].value, ast.Constant)
                    and isinstance(body[0].value.value, str)):
                ids.add(id(body[0].value))
    return ids


def _enclosing_source(tree: ast.AST, index: dict[int, ast.AST],
                      node: ast.AST) -> str:
    """Source text of the function a node sits in (``""`` at module scope)."""
    cur = index.get(id(node))
    while cur is not None and not isinstance(
            cur, (ast.FunctionDef, ast.AsyncFunctionDef)):
        cur = index.get(id(cur))
    if cur is None:
        return ""
    try:
        return ast.unparse(cur)
    except Exception:                                        # pragma: no cover
        return ""


def _copies(rel: str, path: Path) -> list[str]:
    """Sites in ``path`` that re-implement the quota-reset body parse."""
    try:
        text = path.read_text(encoding="utf-8")
    except (UnicodeDecodeError, OSError) as exc:
        return [f"{rel}:0 unreadable ({type(exc).__name__}) -- a file the "
                "rule cannot read never passes it: fail closed"]
    # Cheap prefilter: a file that neither spells the reset phrasing nor
    # calls strptime cannot carry this mechanism. The detector itself is
    # unchanged below -- this only skips parsing 1800 unrelated modules.
    if "resets" not in text.lower() and "strptime" not in text:
        return []
    try:
        tree = ast.parse(text)
    except SyntaxError as exc:
        return [f"{rel}:0 unreadable ({type(exc).__name__}) -- a file the "
                "rule cannot read never passes it: fail closed"]
    docs = _docstring_ids(tree)
    index: dict[int, ast.AST] = {}
    for parent in ast.walk(tree):
        for child in ast.iter_child_nodes(parent):
            index[id(child)] = parent
    found: list[str] = []
    for node in ast.walk(tree):
        if (isinstance(node, ast.Constant) and isinstance(node.value, str)
                and id(node) not in docs
                and _RESET_PHRASE.search(node.value)
                and _REGEX_STRUCT.search(node.value)):
            found.append(f"{rel}:{node.lineno} quota-reset pattern literal "
                         + repr(node.value[:48]))
    for node in ast.walk(tree):
        if not (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "strptime"
                and len(node.args) >= 2):
            continue
        fmt = node.args[1]
        if not (isinstance(fmt, ast.Constant) and isinstance(fmt.value, str)
                and _CLOCK_FMT.search(fmt.value)):
            continue
        text = _enclosing_source(tree, index, node).lower()
        if "quota" in text and _RESET_PHRASE.search(text):
            found.append(f"{rel}:{node.lineno} strptime of a quota reset "
                         f"stamp ({fmt.value!r})")
    return found


def _scan(root: Path = PKG) -> list[str]:
    """Every copy of the mechanism outside the owner and the KEEP sites."""
    if not root.is_dir():
        return [f"{root}:0 root missing -- the scan cannot pass empty"]
    offenders: list[str] = []
    read_any = False
    for p in _files(root):
        read_any = True
        rel = str(p.relative_to(root.parent)).replace("\\", "/")
        if rel == OWNER or rel in KEEP:
            continue
        offenders += _copies(rel, p)
    if not read_any:
        return [f"{root}:0 no python file found -- refusing an empty pass"]
    return offenders


def test_no_copy_of_the_quota_reset_parse_appears_outside_the_owner():
    """Fails on a fourth body parser, or on a copy left in the callers."""
    offenders = _scan()
    assert not offenders, (
        "a copy of the quota-reset body parse exists outside "
        f"{OWNER}:\n  " + "\n  ".join(offenders))
    owner_sites = _copies(OWNER, REPO / OWNER)
    assert len(owner_sites) >= 2, (
        "the owner carries only "
        f"{len(owner_sites)} of the parse sites the rule looks for "
        f"({owner_sites}) -- the scan would be passing on an empty match")


def test_the_scan_catches_a_planted_copy_and_passes_the_real_tree(tmp_path):
    """The scanner can fail: a seeded copy is named, an honest neighbour is not."""
    fake = tmp_path / "delfin"
    (fake / "agent").mkdir(parents=True)
    (fake / "agent" / "transport_retry.py").write_text(
        "import re\n"
        "_A = re.compile(r'quota resets at\\\\s+(\\\\d{4}-\\\\d{2}-\\\\d{2}"
        "[ tT]\\\\d{2}:\\\\d{2}(?::\\\\d{2})?)\\\\s*utc\\\\b')\n"
        "_B = re.compile(r'resets in\\\\s+(\\\\d+)\\\\s*s')\n",
        encoding="utf-8")
    (fake / "agent" / "honest.py").write_text(
        "import re\n_RATE = re.compile(r'429 rate')\n", encoding="utf-8")
    assert not _scan(fake), "a tree with only the owner must pass its own scan"
    seeder = fake / "agent" / "seeded_copy.py"
    seeder.write_text(
        "import re\n"
        "_R = re.compile(r'quota resets at\\s+(\\d{4}-\\d{2}-\\d{2}[ T]"
        "\\d{2}:\\d{2})\\s*utc')\n", encoding="utf-8")
    hits = _scan(fake)
    assert any("seeded_copy" in h for h in hits), (
        "the scanner saw a planted quota-reset pattern and said nothing: "
        + str(hits))
    assert not any("honest.py" in h for h in hits), hits


def test_an_unreadable_file_fails_the_scan_closed(tmp_path):
    """A file the rule cannot parse is named, never silently skipped."""
    bad = tmp_path / "delfin" / "agent"
    bad.mkdir(parents=True)
    (bad / "broken.py").write_text(
        "def oops(:\n_ = 'quota resets at'\n", encoding="utf-8")
    hits = _scan(tmp_path / "delfin")
    assert any("fail closed" in h for h in hits), hits


def test_the_two_callers_route_through_the_owner_and_keep_their_differences():
    """Imports are not callers: the CALL sites and the per-caller arguments
    are pinned here, so a re-inlined copy fails before the literal scan."""
    from delfin.agent import daily_quota, transport_retry
    from delfin.agent.swarm import quota_wait

    assert hasattr(transport_retry, "parse_quota_reset")
    assert "def parse_quota_reset(" in (REPO / OWNER).read_text(encoding="utf-8")

    # daily: its own marker and 25 h clamp, clamp policy (the default).
    daily_src = (REPO / "delfin/agent/daily_quota.py").read_text(encoding="utf-8")
    assert "parse_quota_reset(" in daily_src
    assert "DAILY_QUOTA_429_MARKER" in daily_src
    assert daily_quota.parse_daily_429.__name__ == "parse_daily_429"

    # swarm: its own lenient pattern set and reject policy.
    wait_src = (REPO / "delfin/agent/swarm/quota_wait.py").read_text(
        encoding="utf-8")
    assert "parse_quota_reset(" in wait_src
    assert 'over_wait="reject"' in wait_src
    assert callable(quota_wait.quota_reset_wait_s)


def test_the_allow_listed_sites_keep_their_reasons_and_carry_no_copy():
    """Every KEEP entry exists, states a reason, and holds no body parse."""
    for rel, reason in KEEP.items():
        assert reason, rel
        path = REPO / rel
        assert path.is_file(), f"{rel} is allow-listed but not on disk"
        bad = _copies(rel, path)
        assert not bad, (
            f"{rel} is allow-listed as a different mechanism ({reason}) "
            "but carries a copy of the quota-reset parse:\n  "
            + "\n  ".join(bad))
