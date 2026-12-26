"""A pause-until gate lives in ``delfin/common/pause_registry.py``, only there.

The mechanism: a module-level dict mapping a key to a monotonic-clock instant
after which a source may be asked again (the lookup is a pause gate, not a
cache, not request spacing, not a concurrency limit). It was built twice --
``scholarly_sources._COOLDOWN`` and ``search_sources._SE_BACKOFF_UNTIL`` --
and the Stack Exchange copy had a bug the other one did not: the site entry
won over the global ``""`` entry even when expired.

This file walks ``delfin/`` with ``ast`` and fails when a new copy of the
mechanism appears outside ``delfin/common/pause_registry.py``. The allow-list
holds only the owner and the KEEP sites named in the package brief, each with
the reason it is a different mechanism and stays separate.

Red on origin/main: the two dict copies exist there and are outside the
owner, so ``test_no_pause_dict_lives_outside_the_owner`` fails naming both
files.
"""
from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OWNER = "delfin/common/pause_registry.py"

#: Sites that stay where they are: different mechanisms (pacing, concurrency)
#: or a mechanism-specific rule, each with its reason. A pause-until dict is
#: never allowed outside the owner; these are named so the reason is recorded.
KEEP: dict[str, str] = {
    "delfin/agent/source_apis.py": (
        "KEEP: _rate_limit is a per-host minimum-interval pacer that sleeps "
        "(request spacing), and _HostSlot a BoundedSemaphore (concurrency); "
        "neither is a pause-until gate"),
    "delfin/agent/endpoint_gate.py": (
        "KEEP: EndpointGate is a cross-process concurrency semaphore, not a "
        "monotonic pause-until gate"),
    "delfin/agent/search_sources.py": (
        "KEEP: _SE_QUOTA_RESET_AT is the Stack Exchange UTC-midnight quota "
        "rule (wall clock, specific to that API), not a pause-until dict"),
}

#: Every site the scan allows to hold a pause-until dict: the owner and the
#: KEEP sites above, each with its reason. A new pause-until dict anywhere
#: else fails; a KEEP site is listed because its mechanism is different.
ALLOWED = frozenset({OWNER} | set(KEEP))


def _clock_call(node: ast.AST) -> bool:
    return (isinstance(node, ast.Call) and isinstance(node.func, ast.Attribute)
            and node.func.attr in ("monotonic", "perf_counter"))


def _has_clock(node: ast.AST) -> bool:
    return any(_clock_call(n) for n in ast.walk(node))


def _is_scalar(node: ast.AST) -> bool:
    """A value that can hold one instant; not a tuple/list/dict (a cache)."""
    return not isinstance(node, (ast.Tuple, ast.List, ast.Dict, ast.Set))


def _module_dicts(tree: ast.Module) -> set[str]:
    """Module-level names bound to an empty ``{}`` dict literal."""
    names: set[str] = set()
    for node in tree.body:
        val = node.value if isinstance(node, (ast.AnnAssign, ast.Assign)) \
            else None
        if not (isinstance(val, ast.Dict) and not val.keys):
            continue
        targets = ([node.target] if isinstance(node, ast.AnnAssign)
                   else node.targets)
        for t in targets:
            if isinstance(t, ast.Name):
                names.add(t.id)
    return names


def _pause_dict_writes(tree: ast.Module) -> dict[str, list[int]]:
    """``{dict name: [line, ...]}`` for module dicts written a clock instant.

    A write is a subscript assignment whose value is a monotonic-clock call
    (possibly through a local computed from one), and not a tuple/list --
    those are TTL caches storing (stamp, value).
    """
    dict_names = _module_dicts(tree)
    hits: dict[str, list[int]] = {}
    if not dict_names:
        return hits

    def walk_fn(fn: ast.AST) -> None:
        clock_locals: set[str] = set()
        assigns = sorted((n for n in ast.walk(fn)
                          if isinstance(n, ast.Assign)), key=lambda n: n.lineno)
        for node in assigns:
            if len(node.targets) != 1:
                continue
            target = node.targets[0]
            if isinstance(target, ast.Name) and _has_clock(node.value):
                clock_locals.add(target.id)
            elif (isinstance(target, ast.Subscript)
                  and isinstance(target.value, ast.Name)
                  and target.value.id in dict_names
                  and _is_scalar(node.value)
                  and (_has_clock(node.value) or any(
                      isinstance(n, ast.Name) and n.id in clock_locals
                      for n in ast.walk(node.value)))):
                hits.setdefault(target.value.id, []).append(node.lineno)
        for child in ast.iter_child_nodes(fn):
            if isinstance(child, (ast.FunctionDef, ast.AsyncFunctionDef)):
                walk_fn(child)

    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            walk_fn(node)
    return hits


def _pause_dicts_in(path: Path) -> list[str]:
    text = path.read_text(encoding="utf-8", errors="replace")
    if "monotonic" not in text and "perf_counter" not in text:
        return []
    try:
        tree = ast.parse(text)
    except SyntaxError:
        return []
    return sorted(_pause_dict_writes(tree))


def _all_pause_dict_sites() -> list[str]:
    found: list[str] = []
    for path in sorted((REPO / "delfin").rglob("*.py")):
        rel = path.relative_to(REPO).as_posix()
        for name in _pause_dicts_in(path):
            found.append(f"{rel}::{name}")
    return found


def test_the_scan_finds_the_pause_dict_mechanism_when_it_is_present(tmp_path):
    """Control on a tree with a copied dict: the scan sees it (passes both)."""
    sample = tmp_path / "sample.py"
    sample.write_text(
        "import time, threading\n"
        "_PAUSE: dict[str, float] = {}\n"
        "_LOCK = threading.Lock()\n"
        "def pause(key, seconds):\n"
        "    with _LOCK:\n"
        "        _PAUSE[key] = time.monotonic() + seconds\n",
        encoding="utf-8")
    assert _pause_dicts_in(sample) == ["_PAUSE"]


def test_a_ttl_cache_of_tuples_is_not_a_pause_dict(tmp_path):
    """Control: a (stamp, value) cache is a different mechanism, not flagged."""
    sample = tmp_path / "cache.py"
    sample.write_text(
        "import time\n"
        "_CACHE: dict[str, tuple[float, dict]] = {}\n"
        "def store(key, value):\n"
        "    _CACHE[key] = (time.monotonic(), value)\n",
        encoding="utf-8")
    assert _pause_dicts_in(sample) == []


def test_no_pause_dict_lives_outside_the_owner():
    """RED on main: the two old dicts live in agent/ and are not the owner."""
    sites = _all_pause_dict_sites()
    outside = [s for s in sites
               if s.split("::", 1)[0] not in ALLOWED]
    assert not outside, (
        "a pause-until dict lives outside delfin/common/pause_registry.py:\n"
        + "\n".join(outside))


def test_the_allow_list_names_only_the_keep_sites():
    """Every allowed site names its reason; nothing else is allowed."""
    assert ALLOWED == frozenset({OWNER} | set(KEEP))
    for path, reason in KEEP.items():
        assert reason.strip(), f"{path} is allowed without a KEEP reason"
        assert (REPO / path).is_file(), f"KEEP site {path} no longer exists"


def test_a_keep_site_is_allowed_but_holds_no_pause_dict_today():
    """A KEEP site is a different mechanism; it must not grow a pause dict."""
    found = [s for s in _all_pause_dict_sites()
             if s.split("::", 1)[0] in KEEP]
    assert not found, (
        "a KEEP site now holds a pause-until dict, which is the owner's job:\n"
        + "\n".join(found))


def test_the_owner_exists_and_holds_the_registry():
    """The one place is real and carries the class the callers use."""
    owner = REPO / OWNER
    assert owner.is_file()
    tree = ast.parse(owner.read_text(encoding="utf-8"))
    classes = {n.name for n in tree.body if isinstance(n, ast.ClassDef)}
    assert "PauseRegistry" in classes
