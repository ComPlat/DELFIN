"""The cage a shell command runs in is built in ``delfin.agent.shell_sandbox``.

The construction was moved there from ``api_client``. A compatibility
re-export keeps a *caller* of ``api_client._bwrap_functional`` working, but
not a *patch* of it: the moved functions resolve one another in their own
module, so a value set on ``api_client`` would never be read and the test
that set it would go on passing for the wrong reason. These tests state the
rule that prevents it:

* every moved name is defined in ``shell_sandbox``, and ``api_client`` holds
  the same object -- or no binding at all, for the values a function rebinds
  with ``global`` (a second binding would be a copy that goes stale);
* ``api_client`` reads a moved name only as ``_shell_sandbox.<name>``;
* nothing in ``tests/`` or ``delfin/`` sets, deletes or patches a moved name
  on any object but ``shell_sandbox``;
* a patch of ``shell_sandbox`` is what ``api_client``'s own code sees;
* ``shell_sandbox`` imports without ``api_client``.
"""
from __future__ import annotations

import ast
import re
import subprocess
import sys
import warnings
from pathlib import Path

import pytest
from conftest import child_env

from delfin.agent import api_client
from delfin.agent import shell_sandbox

REPO = Path(__file__).resolve().parent.parent
SANDBOX_SRC = REPO / "delfin" / "agent" / "shell_sandbox.py"
API_SRC = REPO / "delfin" / "agent" / "api_client.py"

# What the carve moved. A name added to shell_sandbox later is covered by
# every test below without being listed; a name that leaves it fails here.
EXPECTED = frozenset({
    "_bwrap_functional", "_landlock_functional", "_landlock_hide_paths",
    "_sandbox_network_args", "_guard_without_cage", "_landlock_argv",
    "_announce_isolation_via_landlock", "_process_cage_functional",
    "_process_cage_enabled", "_process_cage_options", "_in_process_cage",
    "_private_tmp_dir", "_session_scratch_dir", "_home_secret_paths",
    "_git_metadata_roots", "_in_multi_node_allocation",
    "_agent_service_door", "_ctun_doors", "_session_doors",
    "_undo_store_binds",
    "_GIT_ROOTS_CACHE", "_PROCESS_CAGE_ENV", "_PROCESS_CAGE_UNSET",
    "_BWRAP_FUNCTIONAL", "_LANDLOCK_FUNCTIONAL", "_PRIVATE_TMP",
    "_SESSION_SCRATCH", "_SLURM_CONTROLLERS", "_LANDLOCK_ANNOUNCED",
    "_PROCESS_CAGE_FUNCTIONAL", "_PROCESS_CAGE_GAP_ANNOUNCED",
})


def _defined(tree: ast.Module) -> set[str]:
    """Names a module defines at top level (not the ones it imports)."""
    out: set[str] = set()
    for node in tree.body:
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef,
                             ast.ClassDef)):
            out.add(node.name)
        elif isinstance(node, ast.Assign):
            out |= {n.id for t in node.targets for n in ast.walk(t)
                    if isinstance(n, ast.Name)}
        elif isinstance(node, ast.AnnAssign) and isinstance(node.target,
                                                            ast.Name):
            out.add(node.target.id)
    return out


def _rebound(tree: ast.Module) -> set[str]:
    """Module names a function rebinds through ``global``."""
    return {name for node in ast.walk(tree) if isinstance(node, ast.Global)
            for name in node.names}


_SANDBOX_TREE = ast.parse(SANDBOX_SRC.read_text(encoding="utf-8"))
MOVED = frozenset(_defined(_SANDBOX_TREE))
STATE = frozenset(_rebound(_SANDBOX_TREE) & MOVED)
SHARED = MOVED - STATE


def test_the_moved_names_are_the_ones_the_carve_named():
    assert EXPECTED <= MOVED, sorted(EXPECTED - MOVED)
    assert STATE >= {"_BWRAP_FUNCTIONAL", "_LANDLOCK_FUNCTIONAL",
                     "_PROCESS_CAGE_FUNCTIONAL", "_SESSION_SCRATCH"}


@pytest.mark.parametrize("name", sorted(SHARED))
def test_api_client_holds_the_same_object(name):
    """Defined in shell_sandbox; ``api_client.<name>`` is that object."""
    here = getattr(shell_sandbox, name)
    assert getattr(api_client, name) is here
    if callable(here):
        assert here.__module__ == "delfin.agent.shell_sandbox"
        assert here.__globals__ is vars(shell_sandbox)


@pytest.mark.parametrize("name", sorted(STATE))
def test_a_rebound_value_has_no_second_binding(name):
    """A probe result or a said-once flag exists in shell_sandbox only, so
    an old ``api_client.<name>`` fails loudly instead of reading a copy."""
    assert hasattr(shell_sandbox, name)
    assert not hasattr(api_client, name)


def test_api_client_reads_a_moved_name_only_through_the_module():
    """No bare use of a moved name is left in api_client: its one mention
    is the re-export, and every read is ``_shell_sandbox.<name>``."""
    tree = ast.parse(API_SRC.read_text(encoding="utf-8"))
    assert not (_defined(tree) & MOVED), sorted(_defined(tree) & MOVED)
    bare = sorted({(node.lineno, node.id) for node in ast.walk(tree)
                   if isinstance(node, ast.Name) and node.id in MOVED})
    assert not bare, bare
    reexported: set[str] = set()
    for node in ast.walk(tree):
        if not isinstance(node, ast.ImportFrom):
            continue
        names = {a.name for a in node.names}
        if node.module == "shell_sandbox" and node.level == 1:
            assert all(a.asname is None for a in node.names)
            reexported |= names
        else:
            assert not (names & MOVED), (node.lineno, sorted(names & MOVED))
    assert reexported == SHARED, sorted(reexported ^ SHARED)
    assert api_client._shell_sandbox is shell_sandbox


def _is_the_sandbox(node: ast.AST) -> bool:
    """``shell_sandbox``, ``_shell_sandbox`` or ``<x>._shell_sandbox``."""
    if isinstance(node, ast.Name):
        return node.id in ("shell_sandbox", "_shell_sandbox")
    if isinstance(node, ast.Attribute):
        return node.attr in ("shell_sandbox", "_shell_sandbox")
    return False


_OLD_TARGET = re.compile(
    r"\bapi_client[.:](%s)\b" % "|".join(sorted(MOVED, key=len, reverse=True)))


def _tree_naming_a_moved_name(path: Path):
    """The parsed file, or None when it names no moved name at all."""
    try:
        text = path.read_text(encoding="utf-8")
    except UnicodeDecodeError:
        return None
    if not any(name in text for name in MOVED):
        return None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return ast.parse(text)
    except SyntaxError:
        return None


def _misplaced_writes(path: Path, base: Path = REPO) -> list[str]:
    """Places in ``path`` that set, delete or patch a moved name on an
    object that is not shell_sandbox."""
    tree = _tree_naming_a_moved_name(path)
    if tree is None:
        return []
    found: list[str] = []

    def _note(node, what):
        found.append("%s:%d %s" % (path.relative_to(base), node.lineno, what))

    for node in ast.walk(tree):
        if isinstance(node, ast.Call):
            fn = node.func
            fn_name = (fn.attr if isinstance(fn, ast.Attribute)
                       else getattr(fn, "id", ""))
            args = node.args
            # setattr(obj, "name", ...), monkeypatch.setattr/delattr,
            # patch.object(obj, "name", ...), setitem(vars(obj), "name", ..)
            if (fn_name in ("setattr", "delattr", "object", "setitem",
                            "delitem")
                    and len(args) >= 2
                    and isinstance(args[1], ast.Constant)
                    and args[1].value in MOVED
                    and not _is_the_sandbox(args[0])):
                _note(node, "%s(%s, %r)" % (fn_name, ast.unparse(args[0]),
                                            args[1].value))
            # setattr("pkg.mod.name", ...), patch("pkg.mod.name")
            if (fn_name in ("setattr", "delattr", "patch") and args
                    and isinstance(args[0], ast.Constant)
                    and isinstance(args[0].value, str)
                    and _OLD_TARGET.search(args[0].value)):
                _note(node, "%s(%r)" % (fn_name, args[0].value))
        targets: list[ast.AST] = []
        if isinstance(node, ast.Assign):
            targets = list(node.targets)
        elif isinstance(node, (ast.AugAssign, ast.AnnAssign)):
            targets = [node.target]
        elif isinstance(node, ast.Delete):
            targets = list(node.targets)
        for target in targets:
            for sub in ast.walk(target):
                if (isinstance(sub, ast.Attribute) and sub.attr in MOVED
                        and isinstance(sub.ctx, (ast.Store, ast.Del))
                        and not _is_the_sandbox(sub.value)):
                    _note(sub, "%s = ..." % ast.unparse(sub))
    return found


_SETTERS = ("setattr", "delattr", "object")


def _computed_name_patches(path: Path, base: Path = REPO) -> list[str]:
    """Moved names a function hands to a patch through a variable:
    ``for name in ("_bwrap_functional", ...): setattr(A, name, ...)``.
    The scan above reads literal names only, so in a function that patches
    under a computed name every moved name must be a literal argument of a
    patch, or stand beside its owner as ``(shell_sandbox, "<name>")``."""
    tree = _tree_naming_a_moved_name(path)
    if tree is None:
        return []
    found: list[str] = []
    for func in ast.walk(tree):
        if not isinstance(func, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        computed = False
        accounted: set[int] = set()
        for node in ast.walk(func):
            if isinstance(node, ast.Call):
                fn = node.func
                fn_name = (fn.attr if isinstance(fn, ast.Attribute)
                           else getattr(fn, "id", ""))
                if fn_name in _SETTERS and len(node.args) >= 3 - (
                        fn_name == "delattr"):
                    if isinstance(node.args[1], ast.Constant):
                        accounted.add(id(node.args[1]))
                    else:
                        computed = True
            elif (isinstance(node, ast.Tuple) and node.elts
                  and _is_the_sandbox(node.elts[0])):
                accounted |= {id(e) for e in node.elts}
        if not computed:
            continue
        for node in ast.walk(func):
            if (isinstance(node, ast.Constant) and node.value in MOVED
                    and id(node) not in accounted):
                found.append("%s:%d %r in %s()" % (
                    path.relative_to(base), node.lineno, node.value,
                    func.name))
    return sorted(set(found))


def test_no_patch_reaches_a_moved_name_through_a_variable():
    found = [hit for path in sorted((REPO / "tests").rglob("*.py"))
             if path != Path(__file__).resolve()
             for hit in _computed_name_patches(path)]
    assert not found, "\n".join(found)


def test_the_scan_sees_a_name_patched_through_a_variable(tmp_path):
    looped = (
        "def test_x(monkeypatch):\n"
        "    for name in ('_bwrap_functional', '_seatbelt_functional'):\n"
        "        monkeypatch.setattr(A, name, lambda: False)\n")
    paired = (
        "def test_x(monkeypatch):\n"
        "    for owner, name in ((shell_sandbox, '_bwrap_functional'),\n"
        "                        (A, '_seatbelt_functional')):\n"
        "        monkeypatch.setattr(owner, name, lambda: False)\n"
        "    monkeypatch.setattr(shell_sandbox, '_landlock_functional', f)\n")
    for text, expected in ((looped, 1), (paired, 0)):
        path = tmp_path / "case.py"
        path.write_text(text, encoding="utf-8")
        assert len(_computed_name_patches(path, tmp_path)) == expected, text


def _python_files():
    for top in ("tests", "delfin"):
        for path in sorted((REPO / top).rglob("*.py")):
            if path != Path(__file__).resolve():
                yield path


def test_nothing_patches_a_moved_name_outside_shell_sandbox():
    """A value set on ``api_client`` (or any other object) under a moved
    name is read by nobody. Patch ``shell_sandbox``."""
    found = [hit for path in _python_files() for hit in _misplaced_writes(path)]
    assert not found, "\n".join(found)


def _reads_through_api_client(path: Path) -> list[str]:
    """Places in a product module that take a moved name from api_client:
    ``from .api_client import <name>`` or ``<alias of api_client>.<name>``.
    Such a read returns the object bound at import, not a patched one."""
    tree = _tree_naming_a_moved_name(path)
    if tree is None:
        return []
    found: list[str] = []
    aliases: set[str] = set()
    for node in ast.walk(tree):
        if isinstance(node, ast.ImportFrom):
            module = node.module or ""
            if module.split(".")[-1] == "api_client":
                found += ["%s:%d from api_client import %s" % (
                    path.relative_to(REPO), node.lineno, a.name)
                    for a in node.names if a.name in MOVED]
            aliases |= {a.asname or a.name for a in node.names
                        if a.name == "api_client"}
        elif isinstance(node, ast.Import):
            aliases |= {a.asname for a in node.names
                        if a.name.endswith(".api_client") and a.asname}
    for node in ast.walk(tree):
        if (isinstance(node, ast.Attribute) and node.attr in MOVED
                and isinstance(node.value, ast.Name)
                and node.value.id in aliases):
            found.append("%s:%d %s" % (path.relative_to(REPO), node.lineno,
                                       ast.unparse(node)))
    return found


def test_no_product_module_reads_a_moved_name_through_api_client():
    """The callers in ``delfin/`` moved with the code: each takes the name
    from shell_sandbox, where a patch is seen."""
    found = [hit for path in sorted((REPO / "delfin").rglob("*.py"))
             if path != API_SRC for hit in _reads_through_api_client(path)]
    assert not found, "\n".join(found)


def _recorder_patches(path: Path) -> tuple[int, int]:
    """How often ``path`` patches ``_record_security_event`` on api_client,
    and how often on shell_sandbox."""
    text = path.read_text(encoding="utf-8", errors="replace")
    if '"_record_security_event"' not in text:
        return 0, 0
    old = new = 0
    for node in ast.walk(ast.parse(text)):
        if (isinstance(node, ast.Call)
                and isinstance(node.func, ast.Attribute)
                and node.func.attr == "setattr" and len(node.args) >= 2
                and isinstance(node.args[1], ast.Constant)
                and node.args[1].value == "_record_security_event"):
            if _is_the_sandbox(node.args[0]):
                new += 1
            else:
                old += 1
    return old, new


def test_a_patched_recorder_is_patched_for_the_cage_too():
    """``_record_security_event`` did not move, but two of its callers did
    (``_process_cage_enabled``, ``_announce_isolation_via_landlock``), and
    they record through the name in shell_sandbox. A test that replaces the
    recorder on api_client replaces it there as well, or those two events
    reach the real recorder unseen."""
    uneven = []
    for path in sorted((REPO / "tests").rglob("*.py")):
        old, new = _recorder_patches(path)
        if old != new:
            uneven.append("%s: %d on api_client, %d on shell_sandbox" % (
                path.relative_to(REPO), old, new))
    assert not uneven, "\n".join(uneven)


def test_the_scan_sees_each_way_of_patching(tmp_path):
    """The scan above is not blind: each spelling is found, and the right
    one is not."""
    cases = {
        'monkeypatch.setattr(A, "_bwrap_functional", f)': 1,
        'monkeypatch.setattr(\n    api_client,\n    "_landlock_functional",\n    f)': 1,
        'monkeypatch.setattr("delfin.agent.api_client._in_process_cage", f)': 1,
        'mock.patch("delfin.agent.api_client._landlock_argv")': 1,
        'mock.patch.object(ac, "_process_cage_enabled", f)': 1,
        'A._BWRAP_FUNCTIONAL = None': 1,
        'ac._sandbox_network_args = f': 1,
        'del A._PROCESS_CAGE_FUNCTIONAL': 1,
        'setattr(A, "_SESSION_SCRATCH", "x")': 1,
        'monkeypatch.setattr(shell_sandbox, "_bwrap_functional", f)': 0,
        'monkeypatch.setattr(A._shell_sandbox, "_bwrap_functional", f)': 0,
        'shell_sandbox._BWRAP_FUNCTIONAL = None': 0,
        'x = A._bwrap_functional()': 0,
        'monkeypatch.setattr(A, "_bash_isolation_argv", f)': 0,
    }
    for i, (code, expected) in enumerate(cases.items()):
        path = tmp_path / ("case_%d.py" % i)
        path.write_text(code + "\n", encoding="utf-8")
        hits = _misplaced_writes(path, tmp_path)
        assert len(hits) == expected, (code, hits)


def test_a_patch_of_shell_sandbox_reaches_the_code_that_stayed(monkeypatch):
    """``_bash_isolation_decision`` stayed in api_client. It decides from
    the probes it finds in shell_sandbox, so a patch there is what it
    sees -- for every answer the probes can give."""
    monkeypatch.setattr(api_client, "_seatbelt_functional", lambda: False)
    try:
        from delfin.agent import managed_policy
        monkeypatch.setattr(managed_policy, "load", lambda: None)
    except ImportError:
        pass

    class _Perms:
        scope_locked = False
        mode = "default"

    for bwrap, landlock, kind in ((True, False, "bwrap"),
                                  (False, True, "landlock"),
                                  (False, False, "none")):
        monkeypatch.setattr(shell_sandbox, "_bwrap_functional",
                            lambda v=bwrap: v)
        monkeypatch.setattr(shell_sandbox, "_landlock_functional",
                            lambda v=landlock: v)
        assert api_client._bash_isolation_decision(_Perms(), "auto") == (
            kind, "auto")


def test_a_patch_of_shell_sandbox_reaches_the_code_that_moved(
        monkeypatch, tmp_path):
    """Called through the old entry ``api_client._in_process_cage``, the
    moved function still takes its helpers from shell_sandbox."""
    monkeypatch.delenv(shell_sandbox._PROCESS_CAGE_ENV, raising=False)
    monkeypatch.setattr(shell_sandbox, "_process_cage_enabled", lambda: True)
    monkeypatch.setattr(shell_sandbox, "_process_cage_options",
                        lambda: ["--marker"])
    argv = api_client._in_process_cage(["/bin/bash", "-c", "true"], tmp_path)
    assert argv == ["bwrap", "--dev-bind", "/", "/", "--proc", "/proc",
                    "--marker", "--chdir", str(tmp_path.resolve()),
                    "/bin/bash", "-c", "true"]


def test_a_patch_of_api_client_would_not_have_been_read(monkeypatch,
                                                         tmp_path):
    """The reason for the rule, measured: the same patch set on api_client
    changes nothing."""
    monkeypatch.delenv(shell_sandbox._PROCESS_CAGE_ENV, raising=False)
    monkeypatch.setattr(shell_sandbox, "_process_cage_enabled", lambda: True)
    monkeypatch.setattr(shell_sandbox, "_process_cage_options",
                        lambda: ["--real"])
    monkeypatch.setitem(vars(api_client), "_process_cage_options",
                        lambda: ["--unread"])
    argv = api_client._in_process_cage(["/bin/bash", "-c", "true"], tmp_path)
    assert "--real" in argv and "--unread" not in argv


def _protected_lists() -> dict[str, list[str]]:
    from delfin.agent import knowledge_check
    from delfin.agent.swarm import landcheck, spec
    ci = (REPO / ".github" / "ci" / "security-modules.txt").read_text(
        encoding="utf-8")
    return {
        "knowledge_check._PROTECTED_NAMES":
            list(knowledge_check._PROTECTED_NAMES),
        "security-modules.txt": ci.split(),
        "spec.PROTECTED_GLOBS": list(spec.PROTECTED_GLOBS),
        "landcheck.SECURITY_RELEVANT_MODULES":
            list(landcheck.SECURITY_RELEVANT_MODULES),
        "api_client._DEFAULT_PATH_PROTECTED_GLOBS":
            list(api_client._DEFAULT_PATH_PROTECTED_GLOBS),
    }


@pytest.mark.parametrize("where", sorted(_protected_lists()))
def test_the_cage_is_protected_wherever_api_client_is(where):
    """The cage code was guarded as part of api_client: against an agent's
    own edit, as a write scope a swarm spec may not claim, as a module whose
    surviving mutant blocks a landing, and in the coverage report. It keeps
    each of those in its new file."""
    names = _protected_lists()[where]
    assert any(str(n).endswith("api_client.py") for n in names), where
    assert any(str(n).endswith("shell_sandbox.py") for n in names), (
        f"{where} does not name shell_sandbox.py")


def test_shell_sandbox_does_not_name_api_client_in_an_import():
    """No import of api_client, at module level or inside a function."""
    for node in ast.walk(_SANDBOX_TREE):
        if isinstance(node, ast.ImportFrom):
            assert "api_client" not in (node.module or ""), node.lineno
            assert all(a.name != "api_client" for a in node.names), node.lineno
        elif isinstance(node, ast.Import):
            assert all("api_client" not in a.name for a in node.names), (
                node.lineno)


def test_shell_sandbox_imports_alone_in_a_fresh_interpreter(tmp_path):
    """Imported by itself, it does not pull api_client in: no cycle. The
    child gets ``child_env``, so its own state stays out of the real home."""
    code = (
        "import sys\n"
        "import delfin.agent.shell_sandbox as s\n"
        "assert 'delfin.agent.api_client' not in sys.modules, 'pulled in'\n"
        "assert callable(s._in_process_cage)\n"
        "import delfin.agent.api_client as a\n"
        "assert a._in_process_cage is s._in_process_cage\n"
        "print('alone')\n")
    env = child_env(tmp_path)
    env["PYTHONPATH"] = str(REPO)
    done = subprocess.run([sys.executable, "-c", code], cwd=str(REPO), env=env,
                          capture_output=True, text=True, timeout=300)
    assert done.returncode == 0, done.stderr[-2000:]
    assert done.stdout.strip() == "alone"
