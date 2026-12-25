"""delfin.manta.topo_isomers is split by pure moves; the old module stays as the facade.

Two things must hold after every move:

* every name that left the module is still reachable as
  ``delfin.manta.topo_isomers.<name>`` and is the very object of its new home, so
  ``from delfin.manta.topo_isomers import <name>`` (smiles_converter, binding_modes,
  _oxo_resonance, the tests) keeps working;
* the functions that look up ``_verify_topology_from_graph`` while
  ``smiles_converter._smiles_to_xyz_isomers_impl`` has it temporarily replaced through
  ``sys.modules["delfin.manta.topo_isomers"]`` (the general-isomer enumeration,
  DELFIN_GENERAL_ISOMER_ENUM) still resolve their globals in topo_isomers. A function
  moved to another module would read that module's binding and miss the replacement --
  the output would change without any line of the function changing.

Failing input for the second: move ``_build_topology_xyz_from_template`` into a new
module; its ``__globals__`` is then that module's namespace and the assertion names it.
"""
import importlib

import pytest

pytest.importorskip("rdkit")

ti = importlib.import_module("delfin.manta.topo_isomers")

# name -> module it was moved to (one row per moved name, kept when later moves add rows)
MOVED = {
    "_one_sub_lp_has_seat": "delfin.manta._topo_isomer_helpers",
    "_ONE_SUB_LP_GATE_CATS": "delfin.manta._topo_isomer_helpers",
    "_one_sub_lp_sibling_keeps": "delfin.manta._topo_isomer_helpers",
    "_one_sub_trace": "delfin.manta._topo_isomer_helpers",
    "_legconf_trace": "delfin.manta._topo_isomer_helpers",
    "_legconf_census": "delfin.manta._topo_isomer_helpers",
    "_u5_vwhy": "delfin.manta._topo_isomer_helpers",
    "_u5_vfail": "delfin.manta._topo_isomer_helpers",
}

# Read _verify_topology_from_graph inside the window in which smiles_converter replaces it
# on this module: the enumerator and the template builder it reaches through _build_topology_xyz.
PATCH_WINDOW_READERS = (
    "_generate_topological_isomers",
    "_build_topology_xyz",
    "_build_topology_xyz_from_template",
)


@pytest.mark.parametrize("name", sorted(MOVED))
def test_a_moved_name_is_the_same_object_through_the_facade(name):
    home = importlib.import_module(MOVED[name])
    assert hasattr(ti, name), f"delfin.manta.topo_isomers no longer answers for {name}"
    assert getattr(ti, name) is getattr(home, name), name


@pytest.mark.parametrize("name", PATCH_WINDOW_READERS)
def test_the_readers_inside_the_verify_patch_window_stay_in_topo_isomers(name):
    fn = getattr(ti, name)
    assert fn.__module__ == "delfin.manta.topo_isomers", fn.__module__
    assert fn.__globals__ is vars(ti), (
        f"{name} resolves _verify_topology_from_graph in {fn.__module__}, so the temporary "
        "replacement on delfin.manta.topo_isomers would not reach it")


def test_the_verify_patch_reaches_the_window_readers(monkeypatch):
    """The replacement as smiles_converter makes it is what those readers see."""
    def sentinel(*a, **k):
        return True

    monkeypatch.setattr(ti, "_verify_topology_from_graph", sentinel)
    for name in PATCH_WINDOW_READERS:
        assert getattr(ti, name).__globals__["_verify_topology_from_graph"] is sentinel, name
