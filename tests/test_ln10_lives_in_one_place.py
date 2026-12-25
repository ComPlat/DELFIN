"""One place holds ln(10): ``delfin/stability_constant.LN10``.

The owner is ``delfin/stability_constant.LN10`` == ``math.log(10.0)``.  Every
site that turns ΔG into log K in that module reads the owner, not a rounded
literal (2.303, 1.8e-4 relative away from ln 10) and not a second inline
``math.log(10)``.  A copy of the mechanism anywhere else in delfin/ drifts.

The allow-list holds ONLY the owner and the two KEEP sites, each with its
reason:
  * delfin/stability_constant.py -- the owner, the one place LN10 is bound
  * delfin/pka.py -- the pKa mechanism's ln(10)*R*T unit (pka_kcal_per_pk_unit)
  * delfin/dashboard/gfn_optimize.py -- the GFN optimiser's RT ln(10) threshold

Each test that guards the scan carries its own control (a seeded copy in a
temporary tree) and also asserts the owner itself: on the base tree the owner
has no LN10 binding, so every test here is red there.
"""
from __future__ import annotations

import ast
from functools import lru_cache
from pathlib import Path

REPO = Path(__file__).resolve().parent.parent
OWNER = "delfin/stability_constant.py"
OWNER_NAME = "LN10"

# Sites allowed to compute ln(10) themselves, with the reason it is allowed.
ALLOW = {
    OWNER: "owner of LN10 (the one math.log(10) binding the log K divides by); "
           "no rounded literal is allowed here either",
    "delfin/pka.py": "pKa mechanism's own ln(10)*R*T rule "
                     "(pka_kcal_per_pk_unit)",
    "delfin/dashboard/gfn_optimize.py": "GFN optimiser's RT ln(10) threshold",
}

# A numeric literal in this range is a rounded ln(10) (ln 10 = 2.302585...).
ROUNDED = (2.3025, 2.3035)


def _is_ln10_call(node: ast.AST) -> bool:
    """``math.log(10)`` / ``math.log(10.0)`` / ``log(10)``."""
    if not isinstance(node, ast.Call) or len(node.args) != 1:
        return False
    fn = node.func
    name = fn.attr if isinstance(fn, ast.Attribute) else getattr(fn, "id", "")
    if name != "log":
        return False
    arg = node.args[0]
    return (isinstance(arg, ast.Constant) and isinstance(arg.value, (int, float))
            and not isinstance(arg.value, bool) and arg.value == 10)


def _owner_ln10_call_linenos(tree: ast.Module) -> set[int]:
    """Line numbers of the ``math.log(10)`` call that binds OWNER_NAME."""
    allowed: set[int] = set()
    for node in tree.body:
        if isinstance(node, ast.Assign):
            for target in node.targets:
                if isinstance(target, ast.Name) and target.id == OWNER_NAME:
                    for sub in ast.walk(node.value):
                        if isinstance(sub, ast.Call):
                            allowed.add(sub.lineno)
    return allowed


def _scan_tree(root: Path) -> list[tuple[str, str]]:
    """Return ``(kind, message)`` for each defect found under *root*.

    Kinds: ``rounded`` (a rounded ln(10) literal), ``copy`` (a second inline
    math.log(10)), ``unscanned`` (a file that could not be read or parsed).
    Fails closed: an unreadable file is reported, never silently skipped.
    """
    hits: list[tuple[str, str]] = []
    for path in sorted(root.rglob("*.py")):
        rel = path.relative_to(root.parent).as_posix() if root.parent in path.parents \
            else path.as_posix()
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeDecodeError) as exc:
            hits.append(("unscanned",
                         f"{rel}: cannot be scanned ({type(exc).__name__}: {exc})"))
            continue
        owner_allowed = _owner_ln10_call_linenos(tree) if rel == OWNER else set()
        for node in ast.walk(tree):
            if (isinstance(node, ast.Constant)
                    and isinstance(node.value, (int, float))
                    and not isinstance(node.value, bool)
                    and ROUNDED[0] <= float(node.value) <= ROUNDED[1]):
                hits.append(("rounded",
                             f"{rel}:{node.lineno} rounded ln(10) literal "
                             f"{node.value!r} (use LN10 from {OWNER})"))
            if not _is_ln10_call(node):
                continue
            if rel == OWNER:
                # Only the binding line of LN10 itself is the owner's one
                # place; a second math.log(10) inside the owner is a copy.
                if node.lineno in owner_allowed:
                    continue
            elif rel in ALLOW:
                continue
            hits.append(("copy",
                         f"{rel}:{node.lineno} own math.log(10) copy "
                         f"(use LN10 from {OWNER})"))
    return hits


@lru_cache(maxsize=1)
def _delfin_hits() -> tuple[tuple[str, str], ...]:
    return tuple(_scan_tree(REPO / "delfin"))


def _hits_of(kind: str) -> list[str]:
    return [msg for k, msg in _delfin_hits() if k == kind]


def _owner_tree() -> ast.Module:
    return ast.parse((REPO / OWNER).read_text(encoding="utf-8"))


def test_no_rounded_ln10_literal_in_delfin(tmp_path):
    """No rounded ln(10) literal; control: the scan reports a seeded 2.303."""
    pkg = tmp_path / "delfin"
    pkg.mkdir()
    (pkg / "other.py").write_text("LOG_10 = 2.303\n", encoding="utf-8")
    seeded = _scan_tree(pkg)
    assert any(k == "rounded" and "2.303" in msg for k, msg in seeded), seeded
    # the owner holds the one LN10 binding (red on the base: it has none)
    assert _owner_ln10_call_linenos(_owner_tree()), (
        f"{OWNER} must bind {OWNER_NAME} to math.log(10)")
    hits = _hits_of("rounded")
    assert not hits, "\n".join(hits)


def test_no_second_copy_of_ln10_in_delfin(tmp_path):
    """Only the owner computes ln(10); control: a seeded copy is reported."""
    pkg = tmp_path / "delfin"
    pkg.mkdir()
    (pkg / "other.py").write_text(
        "import math\n"
        "def f(x):\n"
        "    return x / (math.log(10.0) * 1.0)\n",
        encoding="utf-8",
    )
    seeded = _scan_tree(pkg)
    assert any(k == "copy" for k, msg in seeded), seeded
    # the owner is the one place: it binds LN10 to math.log(10) (red on base)
    assert _owner_ln10_call_linenos(_owner_tree()), (
        f"{OWNER} must bind {OWNER_NAME} to math.log(10)")
    hits = _hits_of("copy")
    assert not hits, "\n".join(hits)


def test_every_delfin_file_was_scanned(tmp_path):
    """The scan fails closed; control: a broken seeded file is reported."""
    pkg = tmp_path / "delfin"
    pkg.mkdir()
    (pkg / "broken.py").write_text("def oops(:\n", encoding="utf-8")
    seeded = _scan_tree(pkg)
    assert any(k == "unscanned" for k, msg in seeded), seeded
    # the scan that proves the rule also saw the one place: the owner's
    # LN10 binding line (red on the base, where the owner has no binding)
    assert _owner_ln10_call_linenos(_owner_tree()), (
        f"{OWNER} must bind {OWNER_NAME} to math.log(10)")
    hits = _hits_of("unscanned")
    assert not hits, "\n".join(hits)


def test_the_allow_list_holds_only_the_owner_and_the_keep_sites():
    assert set(ALLOW) == {
        OWNER,
        "delfin/pka.py",
        "delfin/dashboard/gfn_optimize.py",
    }
    assert all(reason.strip() for reason in ALLOW.values())
    assert OWNER in ALLOW
    assert OWNER_NAME == "LN10"
    # the owner's exemption is one line -- the LN10 = math.log(10) binding
    # (red on the base: the owner has no binding line to exempt)
    owner_lines = _owner_ln10_call_linenos(_owner_tree())
    assert len(owner_lines) == 1, sorted(owner_lines)


def test_ln10_is_defined_once_in_the_owner():
    tree = ast.parse((REPO / OWNER).read_text(encoding="utf-8"))
    definitions = [
        node.lineno
        for node in tree.body
        for target in getattr(node, "targets", [])
        if isinstance(target, ast.Name) and target.id == OWNER_NAME
    ]
    assert len(definitions) == 1, definitions


def test_every_log_k_assignment_reads_the_owner():
    """Every ``log_k = ...`` in the owner divides by LN10, not a literal."""
    tree = ast.parse((REPO / OWNER).read_text(encoding="utf-8"))
    found = 0
    for node in ast.walk(tree):
        if not isinstance(node, ast.Assign):
            continue
        if not any(isinstance(t, ast.Name) and t.id == "log_k"
                   for t in node.targets):
            continue
        found += 1
        names = {n.id for n in ast.walk(node.value) if isinstance(n, ast.Name)}
        assert OWNER_NAME in names, (
            f"{OWNER}:{node.lineno} assigns log_k without {OWNER_NAME}: "
            f"{ast.unparse(node)}")
    assert found >= 2, "expected the cycle-mode and reaction-mode log_k sites"
