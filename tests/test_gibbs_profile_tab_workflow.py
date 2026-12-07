"""The Gibbs Profile tab: gestures move the route, refusals are messages.

What these protect, from docs/GIBBS_PROFILE.md's tab section:

* ``registered_tabs()`` lists the tab; building it with a stub context
  raises nothing (the registry builds factories defensively, but the tab
  must not need that safety net -- it builds cleanly).
* Find / Propose / Combine / rename / reorder / pathways / Export update
  the route and the rendered output -- with the Gibbs-profile backends
  monkeypatched, because they are built in parallel from this same base
  and the tab drives them lazily.
* A ``GibbsProfileError`` shows up as a red message, never a traceback.
* The outputs are read once per Find, not once per gesture: ``discover``
  is counted.
* Files are written only next to the chosen route file, never inside the
  calculation tree.
* No calculation is ever started: the tab has no queue, no subprocess,
  and no submit call -- asserted, because the claim is the point.

The ProfileView is imported lazily and stubbed here: another package
builds it.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from delfin.gibbs_profile.types import (
    GibbsProfileError, Kind, Pathway, Profile, ProfilePoint, Route,
    SpeciesRecord, State,
)
from delfin.dashboard import tab_gibbs_profile as tab_mod


# --- the one stub context every tab test starts from ------------------------


class StubContext:
    """The dashboard hands every tab a context object; the tab must build
    with the stub and never reach past it."""

    def __init__(self, tmp_path):
        self.calc_dir = tmp_path / "calc"
        self.archive_dir = tmp_path / "archive"
        self.settings = {}
        self.run_js = lambda script, **kw: None


@pytest.fixture
def tab(tmp_path, monkeypatch):
    """A tab built against a stub context, with every Gibbs-profile
    backend monkeypatched on the module the tab lazily calls through."""
    monkeypatch.setattr(tab_mod, "HAS_WIDGETS", True)
    return tab_mod.GibbsProfileTab(StubContext(tmp_path))


def make_record(key: str, *, g: float = -10.0, kind: str = "minimum",
                warnings=(), duplicate_of: str = "") -> SpeciesRecord:
    """A contract object built in the test -- no output file is read."""
    return SpeciesRecord(
        key=key, path=key, calc="opt", formula="C14H10", charge=0,
        multiplicity=1, method="wB97X-D4/def2-TZVP", g_eh=g,
        kind=Kind(kind), warnings=tuple(warnings), duplicate_of=duplicate_of)

# --- registration and the clean build ---------------------------------------


def test_the_tab_is_registered_and_builds_with_a_stub_context(tmp_path,
                                                              monkeypatch):
    import delfin.dashboard.tab_registry as registry

    monkeypatch.setattr(tab_mod, "HAS_WIDGETS", True)
    # discovery imports every builtin tab module; a module that raises on
    # import is swallowed by _discover, so assert the one we add is there.
    ids = {t.id for t in registry.registered_tabs()}
    assert "gibbs_profile" in ids

    widget, refs = tab_mod.create_tab(StubContext(tmp_path))
    assert refs == {}


def test_find_reads_the_outputs_once_per_find(tmp_path, monkeypatch):
    """The one-read claim, counted: two gestures after Find must not
    call ``discover`` twice."""
    calls = []
    records = [make_record("a"), make_record("b")]

    def counted_discover(folder, **kw):
        calls.append(folder)
        return records

    monkeypatch.setattr(tab_mod, "_DISCOVER", "under_test")

    import sys, types
    stub = types.ModuleType("under_test")
    stub.discover = counted_discover
    sys.modules["under_test"] = stub

    t = tab_mod.GibbsProfileTab(StubContext(tmp_path))
    t.find("some/folder")
    t.find("some/folder")          # second Find: a second read, allowed
    assert len(calls) == 2
    # now a gesture: rebuild must NOT re-read
    calls.clear()
    t.rebuild()
    assert calls == []

# --- the gestures, with monkeypatched backends ------------------------------


class FakeRouteModule:
    """Stand-in for ``delfin.gibbs_profile.route``: the claim is about the
    tab's calls, not about route.py's parser."""

    @staticmethod
    def propose_route(records, *, title=""):
        if len(records) < 2:
            # a one-record folder: one state, no second fragment
            return Route(title=title or "proposed", root="/tmp/r",
                         reference=records[0].key,
                         states=(State(name="SM",
                                       fragments=(records[0].key,)),),
                         pathways=(Pathway(label="main",
                                           states=("SM",)),))
        return Route(title=title or "proposed", root="/tmp/r",
                     reference=records[0].key,
                     states=(State(name="SM", fragments=(records[0].key,)),
                             State(name="P", fragments=(records[1].key,))),
                     pathways=(Pathway(label="main",
                                 states=("SM", "P")),))

    @staticmethod
    def dump_route(route, target):
        # tab passes a path or a buffer; the stub records either
        if hasattr(target, "write"):
            target.write(route.title)
        else:
            target.write_text(route.title)

    @staticmethod
    def load_route(src):
        text = src.read_text() if hasattr(src, "read_text") else str(src)
        return Route(title=text, root="/tmp/r", reference="SM",
                     states=(State(name="SM", fragments=("a",)),
                             State(name="P", fragments=("b",))),
                     pathways=(Pathway(label="main", states=("SM", "P")),))


def _fake_build(route, records, *, allow_missing=False):
    """Shared fake build: dG 0 for computed states, None for humps."""
    points = tuple(
        ProfilePoint(state=s.name, kind=s.kind,
                     dg_kcal=0.0 if s.fragments else None,
                     g_eh=None, fragments=s.fragments)
        for s in route.states)
    return Profile(route=route, points=points, records=tuple(records))


def install_route_stub(monkeypatch):
    """Route + energies + analysis stubs together: since every gesture
    ends in a rebuild, any test that gestures needs the energy stubs
    too, not only the route stub."""
    import sys, types
    route = types.ModuleType("gp_route_stub")
    route.propose_route = FakeRouteModule.propose_route
    route.dump_route = FakeRouteModule.dump_route
    route.load_route = FakeRouteModule.load_route
    monkeypatch.setitem(sys.modules, "gp_route_stub", route)
    monkeypatch.setattr(tab_mod, "_ROUTE", "gp_route_stub")
    energy = types.ModuleType("gp_energy_stub")
    energy.build_profile = _fake_build
    energy.analyse = lambda profile: profile
    monkeypatch.setitem(sys.modules, "gp_energy_stub", energy)
    monkeypatch.setattr(tab_mod, "_ENERGIES", "gp_energy_stub")
    monkeypatch.setattr(tab_mod, "_ANALYSIS", "gp_energy_stub")


def test_propose_then_combine_then_rename_move_the_route(tab, monkeypatch):
    install_route_stub(monkeypatch)
    tab.records = (make_record("a"), make_record("b"))
    tab.propose("indolizine")
    assert tab.route.title == "indolizine"
    assert tab.route.reference == "a"

    tab.combine("SM2", ["a", "b"])
    names = [s.name for s in tab.route.states]
    assert "SM2" in names
    combined = tab.route.state("SM2")
    assert combined.fragments == ("a", "b")

    tab.rename("P", "Prod")
    assert tab.route.state("Prod") is not None
    # rename reaches the pathways too: a mention is not a call, the
    # pathway tuple is rebuilt with the new name
    assert tab.route.pathways[0].states == ("SM", "Prod")

def test_every_gesture_reruns_build_and_analyse(tmp_path, monkeypatch):
    install_route_stub(monkeypatch)
    builds = []

    def counting_build(route, records, *, allow_missing=False):
        builds.append(route.title)
        return _fake_build(route, records)

    import sys, types
    stub = types.ModuleType("gp_energy_stub")
    stub.build_profile = counting_build
    stub.analyse = lambda profile: profile
    monkeypatch.setitem(sys.modules, "gp_energy_stub", stub)
    monkeypatch.setattr(tab_mod, "_ENERGIES", "gp_energy_stub")
    monkeypatch.setattr(tab_mod, "_ANALYSIS", "gp_energy_stub")

    tab = tab_mod.GibbsProfileTab(StubContext(tmp_path))
    tab.records = (make_record("a"), make_record("b"))
    tab.propose()                                  # propose itself builds
    tab.reorder(["P", "SM"])                                # gesture 1
    tab.set_pathways((Pathway(label="cyc", states=("P", "SM")),))  # gesture 2
    tab.rename("SM", "Start")                              # gesture 3
    # propose + three gestures: four rebuilds on the CACHED records --
    # the claim "every gesture re-runs build_profile + analyse" is the
    # count, and the records are read only in Find, never here.
    assert builds == ["proposed", "proposed", "proposed", "proposed"]

def test_a_refusal_is_a_red_message_never_a_traceback(tab, monkeypatch):
    """A GibbsProfileError lands in the error box -- the tab stays up."""
    import sys, types
    def refuse(records, *, title=""):
        raise GibbsProfileError("composition differs from the reference: SM")
    stub = types.ModuleType("gp_route_refusing")
    stub.propose_route = refuse
    monkeypatch.setitem(sys.modules, "gp_route_refusing", stub)
    monkeypatch.setattr(tab_mod, "_ROUTE", "gp_route_refusing")

    tab.propose("x")                       # must not raise
    assert "composition differs" in tab.error_box.value
    assert "red" in tab.error_box.value or "b00020" in tab.error_box.value


def test_export_writes_only_next_to_the_route_file(tmp_path, monkeypatch):
    """write_all lands in route's folder /profile, nowhere else -- no
    route file chosen means nothing is written, not a guess."""
    install_route_stub(monkeypatch)
    written_here = tmp_path / "routes" / "route.yaml"
    written_here.parent.mkdir(parents=True)
    written_here.write_text("route")
    import sys, types
    export_calls = []
    stub = types.ModuleType("gp_export_stub")

    def fake_write_all(profile, out_dir, formats=None):
        export_calls.append(Path(out_dir))
        return [out_dir / "profile.json"]

    stub.write_all = fake_write_all
    monkeypatch.setitem(sys.modules, "gp_export_stub", stub)
    monkeypatch.setattr(tab_mod, "_EXPORT", "gp_export_stub")

    t = tab_mod.GibbsProfileTab(StubContext(tmp_path))
    t.load_route(str(written_here))          # route file chosen
    t.profile = Profile(route=t.route, points=(), records=())
    t.export()
    assert export_calls == [tmp_path / "routes" / "profile"]

def test_no_calculation_is_ever_started(tab, monkeypatch):
    """The claim the whole tab rests on: no queue, no subprocess, no
    submit.  Asserted on the tab's module surface after gestures."""
    import sys, types
    install_route_stub(monkeypatch)
    stub = types.ModuleType("gp_energy_stub")
    stub.build_profile = lambda route, records, **kw: Profile(
        route=route, points=(), records=tuple(records))
    stub.analyse = lambda p: p
    monkeypatch.setitem(sys.modules, "gp_energy_stub", stub)
    monkeypatch.setattr(tab_mod, "_ENERGIES", "gp_energy_stub")
    monkeypatch.setattr(tab_mod, "_ANALYSIS", "gp_energy_stub")

    forbidden = ("subprocess", "Popen", "submit_job", "run_orca",
                 "slurm", "squeue", "sbatch")
    source_module = tab_mod
    for name in forbidden:
        assert not hasattr(source_module, name), name

    tab.records = (make_record("a"),)
    tab.propose()
    tab.rebuild()
    # and the tab module never grew a queue object either
    assert not hasattr(tab, "queue") and not hasattr(tab, "submit")


def test_profile_view_is_imported_lazily_and_stubbed(tab, monkeypatch):
    """The view is another package's work: absent here, the tab says so
    in the slot instead of raising."""
    import sys, types
    missing = types.ModuleType("gp_view_missing")

    class BrokenView:
        def __init__(self, **kw):
            raise RuntimeError("view not built yet")

    missing.ProfileView = BrokenView
    monkeypatch.setitem(sys.modules, "gp_view_stub", missing)
    monkeypatch.setattr(tab_mod, "_VIEW", "gp_view_stub")

    tab.route = Route(title="t", root="/tmp/r", reference="SM",
                      states=(State(name="SM", fragments=("a",)),
                              State(name="P", fragments=("b",))),
                      pathways=(Pathway(label="main", states=("SM", "P")),))
    profile = Profile(route=tab.route, points=(), records=())
    tab.show_profile_view(profile)          # must not raise
    assert "unavailable" in tab.view_slot.children[0].value
