"""A process-owned temp directory is made by ``delfin.agent.scratch`` only.

Two of them — the cage's private temp dir (``delfin-cmd-tmp-``,
``shell_sandbox._private_tmp_dir``) and the benchmark's scratch home
(``bench-home-``, ``benchmark_runner._PristineWorkspace._enter_scratch_home``) —
were bare ``tempfile.mkdtemp`` calls with an ``atexit`` handler. A killed
process runs no handler, so they leaked; the owner mechanism in
``delfin/agent/scratch.py`` already answered that for the structure
editor's topology folders (1071 leaked, 2026-09-19) and the sweep covers
the deaths atexit misses. When a mechanism like that exists, a second
copy of the bare-mkdtemp shape re-introduces the leak it was built to
stop — this test is what keeps it from coming back.

What it checks, by walking ``delfin/`` with ast:

* every ``mkdtemp`` / ``mkstemp`` / ``TemporaryDirectory`` call whose
  literal prefix is one of the owned prefixes lives in the owner module
  (there is none — the owners call ``scratch.owned_dir``), and every file
  that merely names an owned prefix carries a reason in the allow-list;
* the owners sweep their prefix, so the dead owners' directories are
  cleared by the living (this is the half that was missing on main and
  makes the test red there);
* each owner reaches its directory through ``scratch.owned_dir`` — a
  caller, not an import.

"""

from __future__ import annotations

import ast
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
DELFIN = REPO / "delfin"

#: Prefixes whose directories must be process-owned (stamped, swept).
OWNED_PREFIXES = ("bench-home-", "delfin-cmd-tmp-")

#: The owner of the mechanism.
OWNER = "delfin/agent/scratch.py"

#: Files that create a temp directory under an OWNED prefix or sweep it,
#: each with the reason it is allowed to touch that prefix. Nothing here
#: makes a bare mkdtemp: the owners call scratch.owned_dir.
ALLOW = {
    "delfin/agent/scratch.py":
        "the owner: mkdtemp inside owned_dir is where the stamp goes",
    "delfin/agent/shell_sandbox.py":
        "names its prefix to call owned_dir and to sweep it at session start",
    "delfin/agent/benchmark_runner.py":
        "names its prefix to call owned_dir and to sweep it per attempt",
}


def _rel(path: Path) -> str:
    return str(path.relative_to(REPO))


def _py_files():
    """Regular .py files of delfin/. Non-regular nodes are skipped: a
    test sandbox masks some secret files over with /dev/null (a char
    device), and those carry no delfin code to walk. A real checkout
    has none of them; the test below that reads the owners directly
    still fails if the files that matter cannot be read at all."""
    import stat
    out = []
    for path in sorted(DELFIN.rglob("*.py")):
        try:
            if stat.S_ISREG(path.stat().st_mode):
                out.append(path)
        except OSError:
            continue
    return out


def _calls_named(tree: ast.AST, names: set[str]):
    """Call nodes whose function is `name` or `mod.name`."""
    for node in ast.walk(tree):
        if not isinstance(node, ast.Call):
            continue
        fn = node.func
        if isinstance(fn, ast.Attribute) and fn.attr in names:
            yield node
        elif isinstance(fn, ast.Name) and fn.id in names:
            yield node


_TEMPMAKERS = {"mkdtemp", "mkstemp", "TemporaryDirectory"}


def _literal_prefix(call: ast.Call) -> str | None:
    """The literal `prefix=` (or first positional) of a tempmaker call."""
    prefix = None
    if call.args:
        first = call.args[0]
        if isinstance(first, ast.Constant) and isinstance(first.value, str):
            prefix = first.value
    for kw in call.keywords:
        if kw.arg == "prefix" and isinstance(kw.value, ast.Constant):
            if isinstance(kw.value.value, str):
                prefix = kw.value.value
    return prefix


def test_no_bare_tempmaker_makes_an_owned_prefix():
    """No module outside the owner creates an owned-prefix directory
    with a bare tempmaker — that is the leak class this package fixed —
    and no unallow-listed file even names such a prefix. Red on the
    base: benchmark_runner.py makes bench-home- and shell_sandbox.py
    makes delfin-cmd-tmp- with tempfile.mkdtemp.
    The allow-list assert lives here too: on its own it would already
    hold on the base and measure nothing."""
    offenders = []
    for path in _py_files():
        rel = _rel(path)
        text = path.read_text(encoding="utf-8")
        names_prefix = any(p in text for p in OWNED_PREFIXES)
        if names_prefix and rel not in ALLOW:
            offenders.append(f"{rel} names an owned prefix without a reason")
        if rel == OWNER:
            continue
        tree = ast.parse(text)
        for call in _calls_named(tree, _TEMPMAKERS):
            prefix = _literal_prefix(call)
            if prefix and prefix in OWNED_PREFIXES:
                offenders.append(f"{rel}:{call.lineno} prefix={prefix!r}")
    assert not offenders, (
        "these create or name an owned-prefix scratch outside the owner "
        "and will leak when their process is killed: "
        + "; ".join(offenders) + " — if that is deliberate, add the file "
        "to ALLOW with its reason")


def test_the_owned_prefix_is_swept_by_a_living_caller():
    """The stamp is only half the mechanism: somebody who is still
    running has to sweep the stamped dirs whose owner is gone. This is
    the half main lacked (mkdtemp + atexit, no sweep), so this assert is
    red there and green here."""
    swept: dict[str, list[str]] = {p: [] for p in OWNED_PREFIXES}
    for path in _py_files():
        rel = _rel(path)
        if rel == OWNER:
            continue
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for call in _calls_named(tree, {"sweep"}):
            if call.args and isinstance(call.args[0], ast.Constant):
                value = call.args[0].value
                if value in OWNED_PREFIXES:
                    swept[value].append(f"{rel}:{call.lineno}")
    for prefix, callers in swept.items():
        assert callers, (
            f"nothing sweeps {prefix!r}: a killed owner's stamped "
            "directories would outlive every session after it")


def test_the_owners_create_their_dirs_through_the_owner_mechanism():
    """Each owner file reaches its temp dir through scratch.owned_dir —
    a caller is required, not an import. Red on the base: both owners
    call mkdtemp there, not owned_dir."""
    for rel, prefix in (("delfin/agent/benchmark_runner.py", "bench-home-"),
                        ("delfin/agent/shell_sandbox.py", "delfin-cmd-tmp-")):
        tree = ast.parse((REPO / rel).read_text(encoding="utf-8"))
        made = [call for call in _calls_named(tree, {"owned_dir"})
                if _literal_prefix(call) == prefix]
        assert made, f"{rel} never calls scratch.owned_dir({prefix!r})"
