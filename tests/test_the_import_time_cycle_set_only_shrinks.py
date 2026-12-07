"""The import-time cycle set of delfin/ may only shrink.

Splitting the agent core (docs/ARCHITECTURE_CORE.md) turns on one rule: the
extracted module imports nothing from the module it came out of, and that
module imports from the extracted one. The reverse is an import-time cycle,
and an import-time cycle is what breaks an import. Nothing measured the set
before this file: ``delfin/agent/dev_map.py`` counts cycles *containing the
five core modules*, which is a different question from the set over the whole
package, and it answered 0 for both the five and the package -- a number
nobody could notice turning into 1.

The ratchet: the measured set is compared with
``tests/fixtures/import_time_cycles.txt``, and both directions fail.

* a cycle measured and **not** in the fixture is a new cycle -- the defect;
* a cycle in the fixture and **not** measured is stale -- the file has to
  keep describing the tree, or it grants permission for something nobody
  re-measured.

Both directions are exercised below on a synthetic tree with planted cycles,
so the ratchet is known to be able to fail for the reason it claims. A test
that only compared the real tree with a fixture it was generated from would
be green by construction on the day it was written and could never have
shown anything.

Why the graph is measured over ``delfin/`` and not over ``tests/`` too: a
cycle inside the suite breaks a test run, not ``import delfin``, and the
suite must not be able to force the fixture to grow for its own reasons.
"""
from __future__ import annotations

from pathlib import Path

import pytest

try:
    from delfin.agent import import_map
except ImportError:  # a tree without the module: every test below must FAIL
    class _MissingModule:
        """Stands in for a module this tree does not have.

        A raising proxy rather than ``pytest.importorskip``: a skip would let
        this file report "not applicable" on a tree that simply lacks the
        ratchet, and green-by-absence is the result this file exists to make
        impossible. ``mypy``/``ruff`` see the name bound either way, so the
        tests below are unchanged.
        """

        def __getattr__(self, name):
            raise AssertionError(
                "delfin.agent.import_map does not exist on this tree, so the "
                "import-time cycle ratchet cannot be measured or exercised")

    import_map = _MissingModule()

ROOT = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def real_graph():
    """The graph of the real package, built once (about 17 s each before)."""
    return import_map.ImportGraph(str(ROOT))


# --------------------------------------------------------------------------
# a tree to plant cycles in
# --------------------------------------------------------------------------

def _write(root: Path, rel: str, body: str) -> None:
    path = root / rel
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(body, encoding="utf-8")


def _planted_package(root: Path, *, cycle: bool) -> None:
    """A four-module package: one clean module, and (optionally) a cycle.

    ``a`` imports ``b`` at import time; ``b`` imports ``a`` at import time
    only when ``cycle`` is set, and otherwise imports ``a`` inside a function
    -- which is the shape a split uses to break a cycle, and which must NOT
    be reported as one.
    """
    _write(root, "delfin/__init__.py", "")
    _write(root, "delfin/alpha.py", "from . import beta\n")
    if cycle:
        _write(root, "delfin/beta.py", "from . import alpha\n")
    else:
        _write(root, "delfin/beta.py",
               "def use():\n    from . import alpha\n    return alpha\n")
    _write(root, "delfin/gamma.py", "VALUE = 1\n")


def test_a_planted_import_time_cycle_is_found(tmp_path):
    """Planting ``beta -> alpha`` at import time must be reported.

    The input that makes this fail: a graph builder that folds deferred
    imports into import-time ones (or one that reads only module-level
    statements and misses a relative ``from . import``) answers ``[]`` here.
    """
    _planted_package(tmp_path, cycle=True)
    graph = import_map.ImportGraph(str(tmp_path))
    assert graph.cycles() == [("delfin.alpha", "delfin.beta")]


def test_the_same_code_with_a_deferred_import_is_not_a_cycle(tmp_path):
    """The control for the test above: same modules, import moved into a
    function, and the answer must be no cycle.

    This is the pair that proves the finding is about import *time* and not
    about two modules naming each other. Without it, a builder that simply
    reported every pair of mutually-naming modules would pass the test above
    and be wrong about every split that breaks a cycle the documented way.
    """
    _planted_package(tmp_path, cycle=False)
    graph = import_map.ImportGraph(str(tmp_path))
    assert graph.cycles() == []
    # The deferred edge is still recorded, just not as a cycle.
    assert graph.deferred_edges() == {"delfin.beta": {"delfin.alpha"}}


def test_a_new_cycle_is_refused_by_the_ratchet(tmp_path):
    """A measured cycle that is not in the fixture fails."""
    _planted_package(tmp_path, cycle=True)
    graph = import_map.ImportGraph(str(tmp_path))
    verdict = import_map.ratchet_report(graph, allowed=set())
    assert verdict["new"] == [("delfin.alpha", "delfin.beta")]
    assert verdict["stale"] == []


def test_a_fixture_entry_that_no_longer_exists_is_refused(tmp_path):
    """The ratchet may shrink, and the file must shrink with it.

    The input that makes this fail: a ratchet that only asks "is every
    measured cycle allowed". It would let the fixture accumulate a second
    copy of the tree's history, so a removed cycle would read as still
    present and the next reader would believe it.
    """
    _planted_package(tmp_path, cycle=False)
    graph = import_map.ImportGraph(str(tmp_path))
    verdict = import_map.ratchet_report(
        graph, allowed={("delfin.alpha", "delfin.beta")})
    assert verdict["stale"] == [("delfin.alpha", "delfin.beta")]
    assert verdict["new"] == []


def test_an_allowed_cycle_passes(tmp_path):
    """The allowed case: measured and listed, so nothing is reported."""
    _planted_package(tmp_path, cycle=True)
    graph = import_map.ImportGraph(str(tmp_path))
    verdict = import_map.ratchet_report(
        graph, allowed={("delfin.alpha", "delfin.beta")})
    assert verdict["new"] == [] and verdict["stale"] == []


def test_a_member_order_does_not_change_a_cycle(tmp_path):
    """Two files listing the same cycle differently are the same cycle.

    Members are sorted on the way out, so a fixture line written in another
    order does not read as one stale entry plus one new one -- which would
    report the same cycle twice, once as a failure and once as a defect.
    """
    _planted_package(tmp_path, cycle=True)
    graph = import_map.ImportGraph(str(tmp_path))
    verdict = import_map.ratchet_report(
        graph, allowed={("delfin.beta", "delfin.alpha")})
    assert verdict["new"] == [] and verdict["stale"] == []


# --------------------------------------------------------------------------
# fail closed
# --------------------------------------------------------------------------

def test_a_file_that_does_not_parse_refuses_instead_of_measuring_partially(tmp_path):
    """An unparsed file is an exception, never a silently smaller graph.

    A skipped module can be a member of every cycle it joins, so a partial
    graph reports *fewer* cycles -- the one direction a cycle ratchet must
    never be wrong in.
    """
    _planted_package(tmp_path, cycle=True)
    _write(tmp_path, "delfin/broken.py", "def f(:\n")
    with pytest.raises(import_map.ImportGraphError) as exc:
        import_map.ImportGraph(str(tmp_path))
    assert "broken.py" in str(exc.value)


def test_an_empty_tree_refuses_instead_of_reporting_no_cycles(tmp_path):
    """No modules at all is a broken instrument, not a clean package."""
    (tmp_path / "delfin").mkdir()
    with pytest.raises(import_map.ImportGraphError):
        import_map.ImportGraph(str(tmp_path))


def test_the_fixture_refuses_a_one_module_line():
    """A single name is not a cycle, and a file saying so must not be read."""
    with pytest.raises(ValueError):
        import_map.parse_fixture("delfin.solo\n")


def test_comments_and_blank_lines_in_the_fixture_are_ignored():
    parsed = import_map.parse_fixture(
        "# a comment\n\n  delfin.a delfin.b  # trailing\n")
    assert parsed == {("delfin.a", "delfin.b")}


# --------------------------------------------------------------------------
# the real tree
# --------------------------------------------------------------------------

def test_no_import_time_cycle_touches_api_client(real_graph):
    """The split's binding rule, measured on the tree as it stands.

    ``delfin/agent/api_client.py`` is the module being extracted from. A new
    module that imports it at import time while it imports that module is
    exactly the cycle this package exists to prevent, so this fails on the
    commit that introduces it rather than after the split has landed.
    """
    graph = real_graph
    touching = graph.cycles_involving(import_map.API_CLIENT)
    assert touching == [], (
        "an import-time cycle now contains "
        f"{import_map.API_CLIENT}: {touching}. The extracted module must not "
        "import api_client at import time while api_client imports it; "
        "defer the import or invert the direction.")


def test_the_measured_cycle_set_matches_the_fixture(real_graph):
    """The ratchet itself, on the real package."""
    graph = real_graph
    allowed = import_map.read_fixture(str(ROOT))
    verdict = import_map.ratchet_report(graph, allowed)
    assert not verdict["new"], (
        "new import-time cycle(s) in delfin/, not in "
        f"{import_map.FIXTURE_REL}: {verdict['new']}")
    assert not verdict["stale"], (
        f"{import_map.FIXTURE_REL} lists cycle(s) that no longer exist: "
        f"{verdict['stale']} -- remove them, the ratchet only shrinks")



def test_the_package_has_no_import_time_cycle_and_keeps_none(real_graph):
    """The fixture is empty, so the ratchet's floor is zero: a fixture
    rewritten with --write-fixture after planting a cycle cannot make the
    tree pass (review of #1110)."""
    assert import_map.read_fixture(str(ROOT)) == set()
    assert real_graph.cycles() == []


def test_an_import_in_a_class_body_is_import_time(tmp_path):
    """A class body runs when the module is imported: a cycle through it
    raises 'partially initialized module' and is a cycle."""
    _write(tmp_path, "delfin/__init__.py", "")
    _write(tmp_path, "delfin/alpha.py", "from . import beta\n")
    _write(tmp_path, "delfin/beta.py",
           "class Holder:\n    from . import alpha\n")
    assert import_map.ImportGraph(str(tmp_path)).cycles() == [
        ("delfin.alpha", "delfin.beta")]


def test_a_cycle_inside_manta_is_not_gated(tmp_path):
    """delfin/manta is another session's frozen code: not this ratchet's."""
    _planted_package(tmp_path, cycle=False)
    _write(tmp_path, "delfin/manta/__init__.py", "")
    _write(tmp_path, "delfin/manta/x.py", "from . import y\n")
    _write(tmp_path, "delfin/manta/y.py", "from . import x\n")
    assert import_map.ImportGraph(str(tmp_path)).cycles() == []


def test_write_fixture_refuses_to_add_a_cycle(tmp_path, capsys):
    from delfin.agent import import_map_cli
    _planted_package(tmp_path, cycle=True)
    _write(tmp_path, import_map.FIXTURE_REL, "")
    code = import_map_cli.main(["--repo", str(tmp_path), "--write-fixture"])
    assert code != 0, capsys.readouterr()
    assert import_map.read_fixture(str(tmp_path)) == set()
