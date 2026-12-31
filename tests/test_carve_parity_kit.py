"""The carve kit says "identical" only for a carve that is.

Every check runs on a synthetic package in a git repository under
``tmp_path``: a base commit holding ``pkg/old.py``, then a working tree that
carves part of it into ``pkg/new.py``. Nothing here reads the real
``api_client.py`` or ``origin/main``, so the tests mean the same on every
checkout and every machine.

The first test is the control: a correct carve (names moved byte for byte,
re-exported by the old module, the logger name kept) must compare identical.
Without it, a kit that always answers "different" would pass every plant.
Each plant after it changes one thing a carve could get wrong -- the ways
the kit's first draft was shown to be fooled, and the ones that were not
tried on it yet -- and asserts the report names that thing.
"""
from __future__ import annotations

import subprocess
from pathlib import Path

import pytest

from carve_parity import (
    back_refs,
    imports_alone,
    module_identity_readers,
    moved_nodes_identical,
    patch_audit,
    reexport_identity,
)

BASE_OLD = '''\
"""The old module."""
import logging
from pkg import helpers
from .helpers import twice

TIMEOUT = 30
SENTINEL = None
CONFIG = {"k": 1}
COUNTER = 0
log = logging.getLogger(__name__)
REGISTRY = []


class CarveError(Exception):
    pass


def fetch(x, retries=3):
    log.info("fetch")
    if x < 0:
        raise CarveError("negative")
    return twice(x) + TIMEOUT + retries


REGISTRY.append(fetch)
REGISTRY.append("second")
if TIMEOUT > 10:
    REGISTRY.append("slow")
REGISTRY += ["aug"]


class A:
    def run(self):
        return 1


class B:
    def run(self):
        return 2


def where():
    return __name__


def namespace():
    return globals()["TIMEOUT"]


def bump():
    global COUNTER
    COUNTER += 1
    return COUNTER


def stays():
    return fetch(1) + helpers.thrice(1)
'''

HELPERS = '''\
def twice(x):
    return 2 * x


def thrice(x):
    return 3 * x
'''

#: The correct carve: five names move, the old module re-exports them.
NEW = '''\
"""The new module."""
import logging
from .helpers import twice

TIMEOUT = 30
SENTINEL = None
log = logging.getLogger("pkg.old")


class CarveError(Exception):
    pass


def fetch(x, retries=3):
    log.info("fetch")
    if x < 0:
        raise CarveError("negative")
    return twice(x) + TIMEOUT + retries
'''

MOVED = ["TIMEOUT", "SENTINEL", "log", "CarveError", "fetch"]

TREE_OLD = (BASE_OLD
            .replace('TIMEOUT = 30\nSENTINEL = None\n', '')
            .replace('log = logging.getLogger(__name__)\n', '')
            .replace('\n\nclass CarveError(Exception):\n    pass\n', '')
            .replace('''

def fetch(x, retries=3):
    log.info("fetch")
    if x < 0:
        raise CarveError("negative")
    return twice(x) + TIMEOUT + retries
''', '')
            .replace('from .helpers import twice\n',
                     'from .helpers import twice\n'
                     'from pkg.new import TIMEOUT, SENTINEL, log, CarveError, fetch\n'))


def _git(root: Path, *args):
    subprocess.run(["git", "-c", "user.name=kit", "-c", "user.email=kit@example.invalid",
                    "-c", "core.hooksPath=/dev/null", "-c", "commit.gpgsign=false", *args],
                   cwd=str(root), check=True, capture_output=True, timeout=60)


@pytest.fixture
def repo(tmp_path):
    """Base commit: the old module. Working tree: the correct carve."""
    root = tmp_path / "repo"
    (root / "pkg").mkdir(parents=True)
    (root / "pkg" / "__init__.py").write_text("")
    (root / "pkg" / "helpers.py").write_text(HELPERS)
    (root / "pkg" / "old.py").write_text(BASE_OLD)
    _git(root, "init", "-q")
    _git(root, "add", "pkg")
    _git(root, "commit", "-qm", "base")
    (root / "pkg" / "old.py").write_text(TREE_OLD)
    (root / "pkg" / "new.py").write_text(NEW)
    return root


def _edit(path: Path, old: str, new: str):
    text = path.read_text()
    assert old in text, f"the plant does not apply to {path.name}: {old!r}"
    path.write_text(text.replace(old, new, 1))


def _compare(root, names=MOVED):
    return moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], names, cwd=str(root))


def _line(text: str, needle: str) -> int:
    """1-based line of the first line of ``text`` holding ``needle``."""
    return next(n for n, ln in enumerate(text.splitlines(), 1) if needle in ln)


def _bad(rep) -> dict:
    return {k: v["reasons"] for k, v in rep["names"].items() if not v["identical"]}


def _clean(rep, **allowed):
    """Every finding list of ``rep`` except the ``allowed`` ones is empty."""
    for key in ("missing", "duplicated", "dropped_names", "dropped_imports",
                "rebound", "external_changed"):
        if key not in allowed:
            assert rep[key] == [], (key, rep[key])
    for key, rows in rep["statements"].items():
        if key not in allowed:
            assert rows == [], (key, rows)


# -------------------------------------------------------------------------
# compare: the control


def test_the_correct_carve_compares_identical(repo):
    rep = _compare(repo)
    assert _bad(rep) == {}
    _clean(rep)
    assert rep["identical"] is True
    # every base name was compared: five moved, the rest stayed
    assert {k for k, v in rep["names"].items() if v["where"] == "stayed"} == {
        "logging", "helpers", "twice", "CONFIG", "COUNTER", "REGISTRY",
        "A", "B", "where", "namespace", "bump", "stays"}
    assert {k for k, v in rep["names"].items() if v["where"].startswith("moved")} == set(MOVED)


# -------------------------------------------------------------------------
# compare: what the first draft let through


def test_a_changed_moved_constant(repo):
    _edit(repo / "pkg/new.py", "TIMEOUT = 30", "TIMEOUT = 5")
    rep = _compare(repo)
    assert rep["identical"] is False
    assert set(_bad(rep)) >= {"TIMEOUT", "fetch"}
    assert any("TIMEOUT" in r for r in _bad(rep)["fetch"])


def test_a_copied_constant_is_not_the_moved_one(repo):
    """``TIMEOUT`` is not listed as moved; the new module carries its own
    copy, with the same text. ``fetch`` now reads a different object."""
    _edit(repo / "pkg/old.py", "TIMEOUT, SENTINEL,", "SENTINEL,")
    _edit(repo / "pkg/old.py", "COUNTER = 0\n", "COUNTER = 0\nTIMEOUT = 30\n")
    rep = _compare(repo, [n for n in MOVED if n != "TIMEOUT"])
    assert rep["identical"] is False
    assert list(_bad(rep)) == ["fetch", "stays"]       # stays calls fetch
    assert "a second definition" in _bad(rep)["fetch"][0]
    assert _bad(rep)["fetch"][0].startswith("TIMEOUT: ")


def test_a_logger_built_from_dunder_name(repo):
    _edit(repo / "pkg/new.py", 'logging.getLogger("pkg.old")', "logging.getLogger(__name__)")
    rep = _compare(repo)
    assert rep["identical"] is False
    assert set(_bad(rep)) >= {"log", "fetch"}


def test_a_lost_registration(repo):
    _edit(repo / "pkg/old.py", "REGISTRY.append(fetch)\n", "")
    rep = _compare(repo)
    assert rep["identical"] is False
    assert rep["statements"]["dropped"] == [
        f"pkg/old.py:{_line(BASE_OLD, 'REGISTRY.append(fetch)')} REGISTRY.append(fetch)"]
    _clean(rep, dropped=True)


def test_a_changed_method_in_one_of_two_classes_of_the_same_shape(repo):
    """Class A and class B both have ``run``; only A's changes. Keyed by
    method name alone, B's run hid A's."""
    names = MOVED + ["A", "B"]
    for cls, ret in (("A", 1), ("B", 2)):
        block = f"\n\nclass {cls}:\n    def run(self):\n        return {ret}\n"
        _edit(repo / "pkg/old.py", block, "")
        (repo / "pkg/new.py").write_text((repo / "pkg/new.py").read_text() + block)
    _edit(repo / "pkg/old.py", "CarveError, fetch\n", "CarveError, fetch, A, B\n")
    assert _compare(repo, names)["identical"] is True       # the moved classes, unchanged
    _edit(repo / "pkg/new.py", "return 1", "return 999")
    rep = _compare(repo, names)
    assert rep["identical"] is False
    assert list(_bad(rep)) == ["A"]
    assert _bad(rep)["A"] == ["class A differs in A.run"]
    keyed = _compare(repo, MOVED + ["A.run", "B.run"])
    assert keyed["names"]["A.run"]["identical"] is False
    assert keyed["names"]["B.run"]["identical"] is True


def test_a_changed_default(repo):
    _edit(repo / "pkg/new.py", "retries=3", "retries=4")
    rep = _compare(repo)
    assert list(_bad(rep)) == ["fetch", "stays"]
    assert _bad(rep)["fetch"] == ["definition of fetch differs"]
    assert _bad(rep)["stays"] == ["fetch: definition of fetch differs"]


def test_a_changed_exception_type(repo):
    _edit(repo / "pkg/new.py", "class CarveError(Exception)", "class CarveError(ValueError)")
    rep = _compare(repo)
    assert {"CarveError", "fetch"} <= set(_bad(rep))


def test_a_copied_exception_class(repo):
    """The new module defines its own ``CarveError``, the old keeps its own:
    the same text, two classes -- ``except old.CarveError`` no longer
    catches what ``fetch`` raises."""
    _edit(repo / "pkg/old.py", "CarveError, fetch\n", "fetch\n")
    _edit(repo / "pkg/old.py", "\nclass A:", "\nclass CarveError(Exception):\n    pass\n\n\nclass A:")
    rep = _compare(repo, [n for n in MOVED if n != "CarveError"])
    assert list(_bad(rep)) == ["fetch", "stays"]
    assert _bad(rep)["fetch"][0].startswith("CarveError: ")


def test_reordered_side_effects(repo):
    _edit(repo / "pkg/old.py", 'REGISTRY.append(fetch)\nREGISTRY.append("second")\n',
          'REGISTRY.append("second")\nREGISTRY.append(fetch)\n')
    rep = _compare(repo)
    assert rep["identical"] is False
    assert len(rep["statements"]["reordered"]) == 1
    _clean(rep, reordered=True)


def test_reordered_statements_inside_a_moved_body(repo):
    _edit(repo / "pkg/new.py", '    log.info("fetch")\n    if x < 0:\n        raise CarveError("negative")\n',
          '    if x < 0:\n        raise CarveError("negative")\n    log.info("fetch")\n')
    assert list(_bad(_compare(repo))) == ["fetch", "stays"]


def test_a_changed_or_dropped_if_block_and_augmented_assignment(repo):
    _edit(repo / "pkg/old.py", "if TIMEOUT > 10:", "if TIMEOUT > 20:")
    _edit(repo / "pkg/old.py", 'REGISTRY += ["aug"]\n', "")
    rep = _compare(repo)
    assert rep["statements"]["dropped"] == [
        f"pkg/old.py:{_line(BASE_OLD, 'if TIMEOUT > 10')} if TIMEOUT > 10: REGISTRY.append('slow')",
        f"pkg/old.py:{_line(BASE_OLD, 'REGISTRY += ')} REGISTRY += ['aug']"]
    tree = (repo / "pkg/old.py").read_text()
    assert rep["statements"]["added"] == [
        f"pkg/old.py:{_line(tree, 'if TIMEOUT > 20')} if TIMEOUT > 20: REGISTRY.append('slow')"]


SECOND = 'REGISTRY.append("second")'


def test_a_registration_moved_to_the_new_module(repo):
    _edit(repo / "pkg/old.py", 'REGISTRY.append("second")\n', "")
    (repo / "pkg/new.py").write_text((repo / "pkg/new.py").read_text()
                                     + '\n\nREGISTRY = []\nREGISTRY.append("second")\n')
    rep = _compare(repo)
    assert rep["statements"]["relocated"] == [
        f"pkg/old.py:{_line(BASE_OLD, SECOND)} REGISTRY.append('second')"]
    assert rep["identical"] is False


def test_a_changed_stayed_function(repo):
    _edit(repo / "pkg/old.py", "return fetch(1)", "return fetch(2)")
    assert list(_bad(_compare(repo))) == ["stays"]


def test_dunder_name_and_globals_read_in_a_moved_function(repo):
    for fn in ("where", "namespace"):
        src = (repo / "pkg/old.py").read_text()
        start = src.index(f"\n\ndef {fn}():")
        end = src.index("\n\n\n", start + 3)
        block = src[start:end] + "\n"
        (repo / "pkg/old.py").write_text(src.replace(block, ""))
        (repo / "pkg/new.py").write_text((repo / "pkg/new.py").read_text() + "\n" + block)
    _edit(repo / "pkg/old.py", "CarveError, fetch\n", "CarveError, fetch, where, namespace\n")
    rep = _compare(repo, MOVED + ["where", "namespace"])
    assert set(_bad(rep)) == {"where", "namespace"}
    assert _bad(rep)["where"] == ["definition of where differs"]
    assert _bad(rep)["namespace"][0].startswith("globals: reads globals of pkg.new")


def test_a_moved_name_the_old_module_still_rebinds(repo):
    _edit(repo / "pkg/old.py", "COUNTER = 0\n", "")
    _edit(repo / "pkg/new.py", "SENTINEL = None\n", "SENTINEL = None\nCOUNTER = 0\n")
    _edit(repo / "pkg/old.py", "CarveError, fetch\n", "CarveError, fetch, COUNTER\n")
    rep = _compare(repo, MOVED + ["COUNTER"])
    assert rep["rebound"] == [
        "COUNTER: rebound at run time by pkg.old.['bump']; the re-export in pkg.old goes stale"]
    assert rep["identical"] is False


def test_a_moved_name_the_old_module_no_longer_binds(repo):
    """Moving a value a function rebinds and dropping it from the old module
    avoids the stale copy, and removes ``old.COUNTER``: reported."""
    _edit(repo / "pkg/old.py", "COUNTER = 0\n", "")
    _edit(repo / "pkg/new.py", "SENTINEL = None\n", "SENTINEL = None\nCOUNTER = 0\n")
    rep = _compare(repo, MOVED + ["COUNTER"])
    assert rep["dropped_names"] == ["pkg.old.COUNTER (moved, not re-exported)"]
    assert rep["rebound"] == []
    assert rep["identical"] is False


def test_a_definition_kept_beside_its_move(repo):
    _edit(repo / "pkg/old.py", "\n\nclass A:", '\n\ndef fetch(x, retries=3):\n    return 0\n\n\nclass A:')
    rep = _compare(repo)
    assert rep["duplicated"] == ["fetch: pkg.old still binds it beside pkg.new (a copy, not a re-export)"]


def test_a_dropped_name_and_a_dropped_import(repo):
    _edit(repo / "pkg/old.py", "SENTINEL, log,", "SENTINEL,")
    _edit(repo / "pkg/old.py", "from pkg import helpers\n", "")
    _edit(repo / "pkg/old.py", "helpers.thrice(1)", "1")
    rep = _compare(repo)
    assert rep["dropped_names"] == ["pkg.old.log (moved, not re-exported)", "pkg.old.helpers"]
    assert rep["dropped_imports"] == [
        "pkg/old.py:3 from pkg import helpers -- lost [('from', 'pkg', 'helpers', None)]"]
    assert "stays" in _bad(rep)


def test_a_changed_module_outside_the_carve_set(repo):
    _edit(repo / "pkg/helpers.py", "return 2 * x", "return 3 * x")
    rep = _compare(repo)
    assert rep["external_changed"] == ["pkg/helpers.py"]
    assert rep["identical"] is False


def test_an_import_from_another_module_under_the_same_name(repo):
    _edit(repo / "pkg/new.py", "from .helpers import twice", "from .helpers import thrice as twice")
    rep = _compare(repo)
    assert list(_bad(rep)) == ["fetch", "stays"]
    assert _bad(rep)["fetch"][0].startswith("twice: base: pkg.helpers.twice")


# -------------------------------------------------------------------------
# compare: what the second draft let through (each probe ran on a real
# interpreter: the behaviour differs, the kit said "identical")


def _mini(tmp_path, base_old: str, new: str, tree_old: str) -> Path:
    """A second synthetic repo for plants that need their own old module."""
    root = tmp_path / "mini"
    (root / "pkg").mkdir(parents=True)
    (root / "pkg" / "__init__.py").write_text("")
    (root / "pkg" / "old.py").write_text(base_old)
    _git(root, "init", "-q")
    _git(root, "add", "pkg")
    _git(root, "commit", "-qm", "base")
    (root / "pkg" / "old.py").write_text(tree_old)
    (root / "pkg" / "new.py").write_text(new)
    return root


DC_HEAD = "from __future__ import annotations\nimport dataclasses\n"
DC_CLASS = ("@dataclasses.dataclass\nclass D:\n    x: int = 0\n"
            "    LIMIT: ClassVar[int] = 5\n")


def test_a_class_body_annotation_the_new_module_cannot_resolve(tmp_path):
    """Under ``from __future__ import annotations`` the symbol table does not
    list annotation names. ``dataclass`` still resolves ``ClassVar`` in the
    class's module: without the import there, ``LIMIT`` becomes a field."""
    root = _mini(tmp_path,
                 DC_HEAD + "from typing import ClassVar\n" + DC_CLASS,
                 DC_HEAD + DC_CLASS,
                 DC_HEAD + "from typing import ClassVar\nfrom pkg.new import D\n")
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["D"], cwd=str(root))
    assert rep["identical"] is False
    assert _bad(rep)["D"][0].startswith("ClassVar: base: typing.ClassVar (imported)")


def test_argument_and_return_annotations_count_as_read(tmp_path):
    """``get_type_hints`` resolves a method's annotations in its module."""
    head = "from __future__ import annotations\n"
    defs = ("\n\nclass g:\n    def m(self, x: Cfg):\n        return x\n\n\n"
            "class h:\n    def m(self) -> Out:\n        return 1\n")
    root = _mini(tmp_path, head + "from typing import Any as Cfg, Any as Out" + defs,
                 head + defs,
                 head + "from typing import Any as Cfg, Any as Out\nfrom pkg.new import g, h\n")
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["g", "h"], cwd=str(root))
    assert {n: r[0].split(":")[0] for n, r in _bad(rep).items()} == {"g": "Cfg", "h": "Out"}


NS_BASE = '''\
import sys
LIMIT = 1


def configure(v):
    globals()["LIMIT"] = v


def configure_any(**kw):
    setattr(sys.modules[__name__], next(iter(kw)), kw.popitem()[1])


def f():
    return LIMIT
'''
NS_NEW = "LIMIT = 1\n\n\ndef f():\n    return LIMIT\n"
NS_TREE = NS_BASE.replace("LIMIT = 1\n", "from pkg.new import LIMIT, f\n").replace(
    "\n\ndef f():\n    return LIMIT\n", "")


def test_a_moved_name_rebound_through_the_module_namespace(tmp_path):
    """``globals()[name] = v`` and ``setattr(sys.modules[__name__], ...)``
    rebind the old module's copy, which the moved ``f`` no longer reads."""
    root = _mini(tmp_path, NS_BASE, NS_NEW, NS_TREE)
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["LIMIT", "f"], cwd=str(root))
    assert rep["identical"] is False
    assert rep["rebound"] == [
        "LIMIT: rebound at run time by pkg.old.['configure', 'configure_any']; "
        "the re-export in pkg.old goes stale",
        # the computed name may rebind any moved name
        "f: rebound at run time by pkg.old.['configure_any']; "
        "the re-export in pkg.old goes stale"]
    assert set(_bad(rep)) == {"LIMIT", "f"}


def test_a_namespace_mutator_call_rebinds(tmp_path):
    """``globals().setdefault(n, v)`` and ``vars(sys.modules[...]).pop(n)``
    rebind ``n`` as an assignment does."""
    base = ("import sys\nLIMIT = 1\n\n\ndef reset():\n    globals().setdefault('LIMIT', 0)\n\n\n"
            "def wipe():\n    vars(sys.modules[__name__]).pop('LIMIT')\n")
    tree = base.replace("LIMIT = 1\n", "from pkg.new import LIMIT\n")
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["LIMIT"],
                                cwd=str(_mini(tmp_path, base, "LIMIT = 1\n", tree)))
    assert rep["rebound"] == ["LIMIT: rebound at run time by pkg.old.['reset', 'wipe']; "
                              "the re-export in pkg.old goes stale"]


def test_a_namespace_snapshot_taken_before_the_reexport(tmp_path):
    """``__all__`` built from ``dir()`` sees only what is bound above it: a
    re-export placed below it drops the moved name from ``import *``."""
    root = _mini(tmp_path,
                 'def f():\n    return 1\n\n\n__all__ = [n for n in dir() if n[0] != "_"]\n',
                 "def f():\n    return 1\n",
                 '__all__ = [n for n in dir() if n[0] != "_"]\nfrom pkg.new import f\n')
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["f"], cwd=str(root))
    assert rep["identical"] is False
    assert rep["namespace_snapshots"] == [
        "pkg/old.py:1 __all__ = [n for n in dir() if n[0] != '_'] "
        "(sees [] more, ['f'] less than at the base)"]


def test_a_namespace_snapshot_below_the_reexport_is_not_counted(tmp_path):
    """The control for the snapshot check: the re-export sits above the
    snapshot, so it holds what it held at the base. The namespace a write
    goes through (``globals()[...] = v``) is not a snapshot either."""
    root = _mini(tmp_path,
                 "def f():\n    return 1\n\n\nglobals()['K'] = 1\n"
                 "__all__ = [n for n in dir() if n[0] != '_']\n",
                 "def f():\n    return 1\n",
                 "globals()['K'] = 1\nfrom pkg.new import f\n"
                 "__all__ = [n for n in dir() if n[0] != '_']\n")
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["f"], cwd=str(root))
    assert (rep["namespace_snapshots"], rep["rebound"]) == ([], [])
    assert rep["identical"] is True


def test_a_namespace_write_under_a_literal_prefix_rebinds_only_that_prefix(tmp_path):
    """``globals()["_flag_" + n] = v`` may rebind any ``_flag_*`` name, not
    the moved ``f``; a moved ``_flag_x`` goes stale."""
    base = ("def set_flag(n, v):\n    globals()['_flag_' + n] = v\n\n\n"
            "_flag_x = 0\n\n\ndef f():\n    return _flag_x\n")
    new = "_flag_x = 0\n\n\ndef f():\n    return _flag_x\n"
    tree = "from pkg.new import _flag_x, f\n\n\ndef set_flag(n, v):\n    globals()['_flag_' + n] = v\n"
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["_flag_x", "f"],
                                cwd=str(_mini(tmp_path, base, new, tree)))
    assert rep["rebound"] == ["_flag_x: rebound at run time by pkg.old.['set_flag']; "
                              "the re-export in pkg.old goes stale"]
    # f is not rebound itself; it reads the stale _flag_x
    assert _bad(rep)["f"][0].startswith("_flag_x: ")


def test_an_import_time_namespace_write_in_the_new_module_is_not_stale(tmp_path):
    """A module-level ``globals()[n] = v`` in the new module runs before the
    old module's re-export binds: the re-export holds the written value."""
    base = "def f():\n    return 1\n\n\nglobals()['f'] = f\n"
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["f"],
                                cwd=str(_mini(tmp_path, base, base, "from pkg.new import f\n")))
    assert rep["rebound"] == []
    assert rep["statements"]["relocated"] == ["pkg/old.py:5 globals()['f'] = f"]


def test_a_moved_assignment_that_calls_code_is_listed(tmp_path):
    """``A = register("a")`` now runs when the new module is imported. The
    kit cannot order that against the old module's statements; it lists
    the assignment so the claim "identical" is read with it."""
    root = _mini(tmp_path,
                 'from pkg.reg import register\nA = register("a")\nB = register("b")\n',
                 'from pkg.reg import register\nA = register("a")\n',
                 'from pkg.reg import register\nB = register("b")\nfrom pkg.new import A\n')
    rep = moved_nodes_identical("HEAD", "pkg/old.py", ["pkg/new.py"], ["A"], cwd=str(root))
    assert rep["import_time_calls"] == ["pkg/new.py:2 A = register('a')"]


# -------------------------------------------------------------------------
# patch audit

TEST_PATCHES = '''\
import importlib
from unittest import mock
from unittest.mock import patch

import pytest

from pkg import old
import pkg.old as po
import pkg.new as pn
from pkg.old import A

mod = importlib.import_module("pkg.old")


@pytest.fixture
def the_old():
    return old


def test_a(monkeypatch):
    monkeypatch.setattr(old, "TIMEOUT", 0)  # S:old:TIMEOUT:False
    monkeypatch.setattr(po, "fetch", None)  # S:po:fetch:False
    monkeypatch.setattr("pkg.old.fetch", None)  # S:string:fetch:False
    monkeypatch.setattr(old, "stays", None)  # S:old:stays:True
    monkeypatch.setattr(pn, "TIMEOUT", 0)  # S:pn:TIMEOUT:True
    monkeypatch.setattr(A, "run", None)  # S:A:A:True
    monkeypatch.setattr(old.A, "run", None)  # S:old:A:True
    monkeypatch.setattr(mod, "log", None)  # S:mod:log:False
    monkeypatch.delattr(old, "CarveError")  # S:old:CarveError:False
    monkeypatch.delattr("pkg.old.fetch")  # S:string:fetch:False
    monkeypatch.setitem(old.__dict__, "fetch", None)  # S:old:fetch:False
    monkeypatch.setitem(old.CONFIG, "k", 2)  # S:old:CONFIG:True
    monkeypatch.setattr(old, "gone", None)  # S:old:gone:False


def test_b():
    with mock.patch.object(old, "fetch"):  # S:old:fetch:False
        pass
    with mock.patch("pkg.old.fetch"):  # S:string:fetch:False
        pass
    with mock.patch.dict(old.__dict__, {"fetch": None}):  # S:old:fetch:False
        pass
    with mock.patch.dict("pkg.old.CONFIG", {"k": 2}):  # S:string:CONFIG:True
        pass
    with mock.patch.multiple("pkg.old", fetch=None, stays=None):  # S:string:fetch:False S:string:stays:True
        pass


@patch("pkg.old.log")  # S:string:log:False
def test_c(m):
    old.TIMEOUT = 1  # S:old:TIMEOUT:False


@pytest.mark.parametrize("name", ["fetch", "log"])
def test_d(monkeypatch, name):
    monkeypatch.setattr(old, name, None)  # S:old:fetch:False S:old:log:False


def test_e(monkeypatch):
    for name in ("TIMEOUT", "CarveError"):
        monkeypatch.setattr(old, name, None)  # S:old:TIMEOUT:False S:old:CarveError:False


def test_f(monkeypatch, attr_from_elsewhere):
    monkeypatch.setattr(old, attr_from_elsewhere, None)  # S:old:?:None


def test_g(monkeypatch, some_module):
    monkeypatch.setattr(some_module, "fetch", None)  # S:some_module:fetch:None


def test_h(monkeypatch, the_old):
    monkeypatch.setattr(the_old, "fetch", None)  # S:the_old:fetch:False


def test_i(monkeypatch):
    for owner, attr in ((old, "fetch"), (pn, "fetch")):
        monkeypatch.setattr(owner, attr, None)  # S:old:fetch:False S:pn:fetch:False


def test_j(monkeypatch):
    monkeypatch.setattr(target=old, name="fetch", value=None)  # S:old:fetch:False
    monkeypatch.setattr(target="pkg.old.stays", value=None)  # S:string:stays:True
    with mock.patch.object(target=old, attribute="fetch"):  # S:old:fetch:False
        pass
    with mock.patch(target="pkg.old.log"):  # S:string:log:False
        pass
    with mock.patch.multiple(old, **{"fetch": None}):  # S:old:?:None
        pass
    with mock.patch.dict(old.__dict__, fetch=None):  # S:old:fetch:False
        pass
    with mock.patch.dict(old.__dict__, clear=True):  # S:old:?:None
        pass
    with mock.patch.dict(old.__dict__, values={"fetch": None}):  # S:old:fetch:False
        pass
    with mock.patch.multiple(old, fetch=None, autospec=True):  # S:old:fetch:False
        pass


def test_k():
    from unittest.mock import patch as mp
    with mp("pkg.old.fetch"):  # S:string:fetch:False
        pass
    with mp.object(old, "fetch"):  # S:old:fetch:False
        pass


def test_not_a_patch(client):
    client.patch("/v1/thing")
    monkeypatch_like = {"pkg.old.fetch": 1}
    return monkeypatch_like
'''

INSIDE = '''\
from . import old as o


def poke(mp):
    mp.setattr(o, "fetch", None)  # S:o:fetch:False
'''


def _expected(text: str, rel: str) -> set:
    out = set()
    for n, line in enumerate(text.splitlines(), 1):
        for tag in line.split("# ", 1)[1].split() if "# S:" in line else ():
            _, via, name, applies = tag.split(":")
            out.add((rel, n, via, name, {"True": True, "False": False, "None": None}[applies]))
    return out


def _found(audit) -> set:
    return {(s.file, s.line, s.via, s.name, s.applies) for s in audit["sites"]}


@pytest.fixture
def audited(repo):
    (repo / "tests").mkdir()
    (repo / "tests" / "test_patches.py").write_text(TEST_PATCHES)
    (repo / "pkg" / "inside.py").write_text(INSIDE)
    return repo


def test_every_patch_form_is_found_and_judged(audited):
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED)
    expected = _expected(TEST_PATCHES, "tests/test_patches.py") | _expected(INSIDE, "pkg/inside.py")
    assert _found(audit) == expected
    assert audit["unreadable"] == []
    assert audit["unpatched"] == ["SENTINEL"]
    assert {(s.line, s.name) for s in audit["undecided"]} == {
        (_line(TEST_PATCHES, "attr_from_elsewhere, None"), "?"),
        (_line(TEST_PATCHES, "some_module, \"fetch\""), "fetch"),
        (_line(TEST_PATCHES, "**{"), "?"),
        (_line(TEST_PATCHES, "clear=True"), "?")}
    assert all(s.applies is False for s in audit["not_biting"])
    assert audit["by_alias"]["string"] == TEST_PATCHES.count("S:string:")


def test_a_patch_on_the_reexport_names_where_the_moved_code_reads(audited):
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED)
    site = next(s for s in audit["sites"]
                if s.line == _line(TEST_PATCHES, 'setattr(old, "TIMEOUT", 0)'))
    assert (site.name, site.applies) == ("TIMEOUT", False)
    assert site.note == "pkg.old.TIMEOUT is a re-export: moved code reads it in its new module"


def test_a_patch_on_the_new_home_misses_the_old_modules_own_readers(audited):
    """``stays`` stayed in the old module and calls ``fetch`` through the
    re-export: a patch on ``pkg.new.fetch`` reaches the moved callers but
    not ``stays``, which the same patch on ``pkg.old.fetch`` reached at the
    base."""
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED)
    site = next(s for s in audit["sites"]
                if s.line == _line(TEST_PATCHES, "setattr(owner, attr") and s.module == "pkg.new")
    assert (site.name, site.applies) == ("fetch", False)
    assert site.note == "pkg.old reads fetch through its re-export (in stays): the patch misses it"
    assert [s.applies for s in audit["sites"]
            if s.line == _line(TEST_PATCHES, "setattr(pn, \"TIMEOUT\"")] == [True]


def test_unreadable_files_are_listed_not_skipped(audited):
    (audited / "tests" / "test_broken.py").write_text("def broken(:\n    old.fetch\n")
    (audited / "tests" / "test_latin.py").write_bytes(b"x = '\xe9'  # old\n")
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED, max_bytes=len(INSIDE))
    reasons = {u["file"]: u["reason"].split(":")[0] for u in audit["unreadable"]}
    assert reasons["tests/test_broken.py"] == "SyntaxError"
    assert reasons["tests/test_latin.py"] == "UnicodeDecodeError"
    assert reasons["tests/test_patches.py"].endswith(f"over {len(INSIDE)}")
    assert "pkg/inside.py" not in reasons


def test_a_file_over_a_megabyte_is_parsed(audited):
    """The old module itself is near 2 MB: a size cap at 1 MB hid it."""
    big = audited / "realrun" / "base-copy" / "test_big.py"
    big.parent.mkdir(parents=True)
    big.write_text('PAD = """' + "x" * 1_200_000 + '"""\n\n'
                   "def test_big(monkeypatch):\n"
                   "    from pkg import old\n"
                   '    monkeypatch.setattr(old, "fetch", None)\n')
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED)
    assert ("realrun/base-copy/test_big.py", 5, "old", "fetch", False) in _found(audit)
    assert audit["unreadable"] == []


def test_the_walk_is_git_ls_files(audited):
    """Tracked and untracked-but-not-ignored files are audited, whatever
    directory they sit in; ignored files are not."""
    (audited / ".gitignore").write_text("ignored/\n")
    for d in ("ignored", "scratch/arms"):
        (audited / d).mkdir(parents=True)
        (audited / d / "test_x.py").write_text(
            "from pkg import old\n\n\ndef t(mp):\n    mp.setattr(old, 'fetch', None)\n")
    files = {s.file for s in patch_audit(audited, "pkg.old", ["pkg.new"], MOVED)["sites"]}
    assert "scratch/arms/test_x.py" in files
    assert "ignored/test_x.py" not in files


def _at(audit, needle):
    return [(s.path, s.applies) for s in audit["sites"] if s.line == _line(TEST_PATCHES, needle)]


def test_a_copy_in_the_old_module_does_not_take_an_in_place_patch(audited):
    _edit(audited / "pkg/new.py", "SENTINEL = None\n", 'SENTINEL = None\nCONFIG = {"k": 1}\n')
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED)
    site = next(s for s in audit["sites"]
                if s.line == _line(TEST_PATCHES, 'setitem(old.CONFIG'))
    assert site.applies is False
    assert "copies, not one object" in site.note
    assert _at(audit, 'patch.dict("pkg.old.CONFIG"') == [("[]", False)]


def test_an_in_place_patch_on_a_moved_dict_bites_through_the_reexport(audited):
    """``patch.dict`` and ``setitem`` change the one dict object, so a patch
    through the old module's re-export reaches the moved code; rebinding
    the old module's name does not."""
    _edit(audited / "pkg/old.py", 'CONFIG = {"k": 1}\n', "")
    _edit(audited / "pkg/old.py", "CarveError, fetch\n", "CarveError, fetch, CONFIG\n")
    _edit(audited / "pkg/new.py", "SENTINEL = None\n", 'SENTINEL = None\nCONFIG = {"k": 1}\n')
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED + ["CONFIG"])
    assert _at(audit, 'patch.dict("pkg.old.CONFIG"') == [("[]", True)]
    assert _at(audit, "setitem(old.CONFIG") == [("k", True)]
    (audited / "tests" / "test_rebind.py").write_text(
        "from pkg import old\n\n\ndef t(mp):\n    mp.setattr(old, 'CONFIG', {})\n")
    audit = patch_audit(audited, "pkg.old", ["pkg.new"], MOVED + ["CONFIG"])
    assert [s.applies for s in audit["sites"] if s.file == "tests/test_rebind.py"] == [False]


# -------------------------------------------------------------------------
# imports

LEAF = '''\
from .old import fetch
from . import old
from pkg import old as o2
import pkg.old
import pkg.old_extra
from pkg import old_extra
from .old_extra import y
import importlib


def later():
    from pkg.old import stays
    return importlib.import_module("pkg.old"), stays
'''


def test_back_refs_reads_relative_and_exact_names(audited):
    (audited / "pkg" / "old_extra.py").write_text("y = 1\n")
    (audited / "pkg" / "leaf.py").write_text(LEAF)
    refs = back_refs(audited / "pkg" / "leaf.py", "pkg.old", root=audited)
    assert [(r["line"], r["module"], r["deferred"]) for r in refs] == [
        (1, "pkg.old", False), (2, "pkg.old", False), (3, "pkg.old", False),
        (4, "pkg.old", False), (12, "pkg.old", True), (13, "pkg.old", True)]
    (audited / "pkg" / "sub").mkdir()
    (audited / "pkg" / "sub" / "__init__.py").write_text("from .. import old\n")
    (audited / "pkg" / "sub" / "deep.py").write_text("from ..old import fetch\nfrom . import x\n")
    assert [r["module"] for r in back_refs(audited / "pkg/sub/deep.py", "pkg.old", root=audited)] == ["pkg.old"]
    assert [r["module"] for r in back_refs(audited / "pkg/sub/__init__.py", "pkg.old", root=audited)] == ["pkg.old"]
    assert back_refs(audited / "pkg" / "new.py", "pkg.old", root=audited) == []


def test_imports_alone_reports_only_the_old_module(audited, tmp_path):
    (audited / "pkg" / "cyc.py").write_text("from pkg import helpers\nfrom pkg import old\n")
    clean = imports_alone("pkg.new", "pkg.old", cwd=audited)
    assert (clean["ok"], clean["back_refs"], clean["via_parent"]) == (True, [], [])
    cyc = imports_alone("pkg.cyc", "pkg.old", cwd=audited)
    assert (cyc["ok"], cyc["back_refs"]) == (True, ["pkg.old"])
    (audited / "pkg2").mkdir()
    (audited / "pkg2" / "__init__.py").write_text("import pkg.old\n")
    (audited / "pkg2" / "leaf.py").write_text("X = 1\n")
    leaf = imports_alone("pkg2.leaf", "pkg.old", cwd=audited)
    assert (leaf["back_refs"], leaf["via_parent"]) == ([], ["pkg.old"])


def test_imports_alone_honours_extra_sys_path(audited, tmp_path):
    other = tmp_path / "elsewhere" / "extpkg"
    other.mkdir(parents=True)
    (other / "__init__.py").write_text("")
    (other / "mod.py").write_text("import pkg.helpers\n")
    assert imports_alone("extpkg.mod", "pkg.old", cwd=audited)["ok"] is False
    rep = imports_alone("extpkg.mod", "pkg.old", extra_sys_path=[other.parent], cwd=audited)
    assert (rep["ok"], rep["back_refs"]) == (True, [])
    assert rep["file"] == str(other / "mod.py")


def test_reexport_identity_catches_a_copy(audited):
    good = reexport_identity("pkg.old", ["pkg.new"], MOVED, cwd=audited)
    assert good["identical"] is True, good
    assert good["names"]["SENTINEL"]["identical"] is True
    _edit(audited / "pkg/old.py", "CarveError, fetch\n", "fetch\n")
    _edit(audited / "pkg/old.py", "\nclass A:", "\nclass CarveError(Exception):\n    pass\n\n\nclass A:")
    bad = reexport_identity("pkg.old", ["pkg.new"], MOVED, cwd=audited)
    assert bad["identical"] is False
    assert [k for k, v in bad["names"].items() if not v["identical"]] == ["CarveError"]


# -------------------------------------------------------------------------
# module identity: a report the carve PR names row by row

IDENT = '''\
"""Names pkg.old.fetch and pkg/old.py in a docstring: not a reader."""
import inspect
import pickle as pk
from inspect import getmodule

from pkg import old
from pkg import old as legacy

KEY = f"{old.fetch.__module__}.{old.fetch.__name__}"  # I:registry_key:True
WHERE = old.fetch.__module__  # I:dunder_module:True
QUAL = getattr(old.fetch, "__qualname__")  # I:dunder_qualname:True
BLOB = pk.dumps(old.fetch)  # I:pickle:True
MOD = getmodule(old.fetch)  # I:getmodule:True
FILE = inspect.getfile(legacy)  # I:getmodule:True
NAME = "pkg.old.fetch"  # I:dotted_string:True
ENTRY = "pkg.old:fetch"  # I:dotted_string:True
STAYED = "pkg.old.stays"
MODNAME = "pkg.old"  # I:module_string:True
SOURCE = "pkg/old.py"  # I:path_string:True
LOOKALIKE = ("pkg.older.fetch", "xpkg.old", "xpkg.old.fetch", "pkg/old.pyc")
SAFE = repr(old.fetch.__doc__) + inspect.getdoc(old)


class Ticket:
    def __reduce__(self):  # I:pickle:False
        return (Ticket, ())


def key(fn):
    return fn.__module__ + "." + fn.__qualname__  # I:registry_key:False
'''

IDENT_TEXT = {
    "pyproject.toml": ('[project.entry-points."pkg.steps"]\nfetch = "pkg.old:fetch"\n'
                       'stays = "pkg.old:stays"\n\n[tool.ruff.lint.per-file-ignores]\n'
                       '"pkg/old.py" = ["E501"]\n'),
    "setup.cfg": "[options.entry_points]\nconsole_scripts =\n    f = pkg.old:fetch\n",
    "reg/steps.yaml": "steps:\n  - handler: pkg.old.fetch\n  - handler: pkg.old.stays\n",
    "reg/modules.json": '{"module": "pkg.old", "other": "pkg.older"}\n',
    "docs/notes.md": "pkg.old.fetch moved\n",
    "ignored/x.yaml": "h: pkg.old.fetch\n",
}


@pytest.fixture
def identity_repo(tmp_path):
    root = tmp_path / "ident"
    (root / "pkg").mkdir(parents=True)
    (root / "pkg" / "__init__.py").write_text("")
    (root / "pkg" / "old.py").write_text("def fetch():\n    pass\n\n\ndef stays():\n    pass\n")
    (root / "pkg" / "ident.py").write_text(IDENT)
    (root / "pkg" / "plain.py").write_text("import os\n\n\ndef f():\n    return os.sep\n")
    for rel, text in IDENT_TEXT.items():
        (root / rel).parent.mkdir(parents=True, exist_ok=True)
        (root / rel).write_text(text)
    (root / "reg" / "latin.yaml").write_bytes(b"h: '\xe9'\n")
    (root / ".gitignore").write_text("ignored/\n")
    _git(root, "init", "-q")
    return root


def _identity_expected() -> set:
    out = set()
    for n, line in enumerate(IDENT.splitlines(), 1):
        if "# I:" in line:
            _, kind, mentions = line.split("# ", 1)[1].split(":")
            out.add(("pkg/ident.py", n, kind, mentions == "True"))
    return out | {
        ("pyproject.toml", 2, "dotted_string", True),
        ("pyproject.toml", 6, "path_string", True),
        ("setup.cfg", 3, "dotted_string", True),
        ("reg/steps.yaml", 2, "dotted_string", True),
        ("reg/modules.json", 1, "module_string", True)}


def test_every_kind_of_module_identity_read_is_listed(identity_repo):
    """One plant per kind, each where a carve changes what it reads. Not
    listed: a docstring, a name that did not move, look-alike strings,
    documentation, ignored files, a file that reads no identity."""
    rep = module_identity_readers(identity_repo, "pkg.old", ["fetch"])
    assert {(r.file, r.line, r.kind, r.mentions) for r in rep["rows"]} == _identity_expected()
    assert rep["by_kind"] == {"dotted_string": 5, "dunder_module": 1, "dunder_qualname": 1,
                              "getmodule": 2, "module_string": 2, "path_string": 2,
                              "pickle": 2, "registry_key": 2}
    assert len(rep["mentioning"]) == len(rep["rows"]) - 2
    assert [u["file"] for u in rep["unreadable"]] == ["reg/latin.yaml"]
    row = next(r for r in rep["rows"] if r.kind == "pickle" and r.file == "pkg/ident.py"
               and r.line == _line(IDENT, "pk.dumps"))
    assert row.text == "BLOB = pk.dumps(old.fetch) # I:pickle:True"


def test_without_moved_names_every_old_module_name_counts(identity_repo):
    rep = module_identity_readers(identity_repo, "pkg.old")
    got = {(r.file, r.line) for r in rep["rows"] if r.kind == "dotted_string"}
    assert ("pkg/ident.py", _line(IDENT, "STAYED")) in got
    assert ("pyproject.toml", 3) in got and ("reg/steps.yaml", 3) in got
