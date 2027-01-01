"""Molassembler's stereoisomers are enumerated as the paper benchmark's v3 runner enumerates them.

Molassembler's ranking can depend on a stereodescriptor being set: a carbon that carries two
pyridine rings of one chelate is stereogenic only once the metal's arrangement tells the two
rings apart, and the metal's arrangement is ranked through that carbon.  Assigning one can hand
the molecule back with the other unassigned again.  The recursive enumeration DELFIN had until
now re-assigned them for ever: RecursionError after minutes, or the shape's time share used up,
and with it every frame of that shape.  ``smiles_tools.masm_enumerate`` is the iterative v3
enumeration that detects such a feedback loop (a child equal to a state on its own path), so
the same molecule ends in seconds with every shape.

Also pinned here: isomers without an unassigned stereopermutator are embedded first and feedback
leaves last (as the v3 runner does), and a shape stopped by its time share keeps the isomers it
had finished instead of losing them all.

The molecules are made up for the test (di(2-pyridyl)methanol on PdCl2); the real builds run
only where Molassembler is installed.
"""

from __future__ import annotations

import collections
import json
import os
import subprocess
import time

import pytest

from delfin.cluster_bench.tool_workers import smiles_tools as st

#: Di(2-pyridyl)methanol, both nitrogens on PdCl2, charge-separated (Molassembler's form).
FEEDBACK = "OC1c2cccc[n+]2[Pd-2](Cl)(Cl)[n+]2ccccc12"


# -- without Molassembler -------------------------------------------------------------------

class _Perm:
    def __init__(self, assigned, n):
        self.assigned, self.num_assignments, self.placement = assigned, n, object()


class _Perms:
    def __init__(self, atoms):
        self._atoms = atoms

    def atom_stereopermutators(self):
        return list(self._atoms)

    def bond_stereopermutators(self):
        return []


class _Isomer:
    def __init__(self, name, open_):
        self.name = name
        self.stereopermutators = _Perms([_Perm(None if open_ else 0, 2)])


def test_feedback_leaves_are_embedded_last_in_enumeration_order():
    isomers = [_Isomer("a", False), _Isomer("leaf1", True), _Isomer("b", False),
               _Isomer("leaf2", True), _Isomer("c", False)]
    assert [i.name for i in st._masm_embedding_order(isomers)] == ["a", "b", "c", "leaf1", "leaf2"]


def test_an_unassigned_stereopermutator_with_one_assignment_is_not_open():
    iso = _Isomer("x", False)
    iso.stereopermutators = _Perms([_Perm(None, 1), _Perm(0, 3)])
    assert st._masm_unassigned(iso) == []


def _masm_test_frame(k):
    return {"label": "s-iso%d-conf0" % k, "symbols": ["H"], "coords": [[0.0, 0.0, float(k)]],
            "energy": None}


def _masm_write_progress(path, n_isomers, done, cut=False):
    with open(path + ".jsonl", "w") as fh:
        fh.write(json.dumps({"isomers": n_isomers, "capped": False, "n_states": 1, "loop_children": 0,
                             "feedback_leaves": 0}) + "\n")
        for k in range(done):
            fh.write(json.dumps({"frames": [_masm_test_frame(k)], "n_dg_errors": 1}) + "\n")
        if cut:
            fh.write('{"frames": [{"label": "s-iso9')


def test_a_stopped_shape_keeps_the_isomers_it_finished(tmp_path):
    out = str(tmp_path / "shape0.json")
    _masm_write_progress(out, 5, 2, cut=True)
    res, error = st._masm_shape_result(out)
    assert error is None
    assert [f["label"] for f in res["frames"]] == ["s-iso0-conf0", "s-iso1-conf0"]
    assert (res["n_isomers"], res["embedded"], res["n_dg_errors"], res["complete"]) == (5, 2, 2, False)


def test_a_finished_shape_is_complete_and_a_failed_one_keeps_nothing(tmp_path):
    out = str(tmp_path / "shape0.json")
    _masm_write_progress(out, 2, 2)
    with open(out, "w") as fh:
        json.dump({"done": True}, fh)
    res, error = st._masm_shape_result(out)
    assert error is None and res["complete"] and len(res["frames"]) == 2
    with open(out, "w") as fh:
        json.dump({"error": "ValueError: boom"}, fh)
    assert st._masm_shape_result(out) == (None, "ValueError: boom")


def test_a_shape_stopped_during_its_enumeration_has_no_result(tmp_path):
    assert st._masm_shape_result(str(tmp_path / "never.json")) == (None, "")


def test_the_time_share_kill_keeps_the_finished_isomers_of_that_shape(tmp_path, monkeypatch):
    """The parent kills a shape over its share; the frames it had written are kept and the
    next shape numbers its isomers after all of the stopped shape's isomers."""
    seen_iso0 = str(tmp_path / "iso0.txt")

    def fake_one_shape(_masm, _mol, _setting, prefix, iso0, _opts, out_path):
        with open(seen_iso0, "a") as fh:
            fh.write("%s %d\n" % (prefix, iso0))
        if prefix == "slow-":
            _masm_write_progress(out_path, 4, 1)
            time.sleep(60)
        _masm_write_progress(out_path, 1, 1)
        with open(out_path, "w") as fh:
            json.dump({"done": True}, fh)

    monkeypatch.setattr(st, "_masm_one_shape", fake_one_shape)
    combos = [("slow", {}), ("fast", {})]
    t0 = time.time()
    frames, extra = st._masm_all_shapes(None, None, combos, str(tmp_path), {"wall_s": 4})
    assert time.time() - t0 < 30
    assert len(frames) == 2
    per = extra["per_geometry"]
    assert per["slow"].startswith("4 isomers, 1 frames; time share of")
    assert per["slow"].endswith("(embedded 1 of 4 isomers)")
    assert per["fast"] == "1 isomers, 1 frames"
    assert extra["n_isomers"] == 5
    with open(seen_iso0) as fh:
        assert fh.read().split() == ["slow-", "0", "fast-", "4"]


def test_a_single_shape_is_forked_and_keeps_its_finished_isomers_when_killed(tmp_path, monkeypatch):
    """shapes='default' (or a site count with one shape) runs through the same child with the
    whole time left as its share: a distance geometry that hangs on a feedback leaf costs that
    isomer, not the ones before it.  Labels carry no shape prefix there."""
    seen = str(tmp_path / "prefix.txt")

    def fake_one_shape(_masm, _mol, _setting, prefix, _iso0, _opts, out_path):
        with open(seen, "w") as fh:
            fh.write(repr(prefix))
        _masm_write_progress(out_path, 3, 2)
        time.sleep(60)

    monkeypatch.setattr(st, "_masm_one_shape", fake_one_shape)
    t0 = time.time()
    frames, extra = st._masm_all_shapes(None, None, [("octahedron", {})], str(tmp_path), {"wall_s": 3})
    assert time.time() - t0 < 30
    assert [f["label"] for f in frames] == ["s-iso0-conf0", "s-iso1-conf0"]
    assert extra["per_geometry"]["octahedron"].endswith("(embedded 2 of 3 isomers)")
    with open(seen) as fh:
        assert fh.read() == "''"


# -- masm_enumerate on a stand-in molecule (no Molassembler needed) ------------------------

class _IndexedPerm:
    def __init__(self, mol, i):
        self.assigned, self.num_assignments, self.placement = mol.assigned[i], mol.n[i], i


class _FakePerms:
    def __init__(self, mol):
        self._mol = mol

    def atom_stereopermutators(self):
        return [_IndexedPerm(self._mol, i) for i in range(len(self._mol.n))]

    def bond_stereopermutators(self):
        return []

    def option(self, placement):
        return _IndexedPerm(self._mol, placement)


class _FakeMol:
    """Stereopermutators 0..k-1 (``n[i]`` assignments each), with Molassembler's interface as
    masm_enumerate uses it.  ``needs``: stereopermutator i can only be assigned once
    stereopermutator ``needs[i]`` holds assignment 1 (else assigning it hands the molecule back
    unchanged -- a ranking feedback).  ``meso``: the canonical form sorts the assignments, so
    (0, 1) and (1, 0) are one isomer."""

    def __init__(self, n, assigned=None, needs=None, meso=False):
        self.n, self.needs, self.meso = list(n), dict(needs or {}), meso
        self.assigned = list(assigned) if assigned is not None else [None] * len(n)
        self.stereopermutators = _FakePerms(self)

    def __copy__(self):
        return _FakeMol(self.n, self.assigned, self.needs, self.meso)

    def assign_stereopermutator(self, i, k):
        j = self.needs.get(i)
        if j is None or self.assigned[j] == 1:
            self.assigned[i] = k

    def canonicalize(self):
        if self.meso and None not in self.assigned:
            self.assigned.sort()
        return list(range(len(self.n)))

    def hash(self):
        return hash(tuple(self.assigned))

    def __eq__(self, other):
        return self.assigned == other.assigned

    __hash__ = None


def test_masm_enumerate_lists_every_combination_depth_first_and_caps_in_that_order():
    isomers, stats = st.masm_enumerate(_FakeMol([2, 2]), 10)
    assert [m.assigned for m in isomers] == [[0, 0], [0, 1], [1, 0], [1, 1]]
    assert stats["capped"] is False and stats["loop_children"] == 0
    first3, stats = st.masm_enumerate(_FakeMol([2, 2]), 3)
    assert [m.assigned for m in first3] == [[0, 0], [0, 1], [1, 0]] and stats["capped"] is True


def test_masm_enumerate_counts_a_meso_form_once():
    isomers, _stats = st.masm_enumerate(_FakeMol([2, 2], meso=True), 10)
    assert sorted(tuple(m.assigned) for m in isomers) == [(0, 0), (0, 1), (1, 1)]


def test_masm_enumerate_ends_on_a_ranking_feedback_and_embeds_the_feedback_leaf_last():
    """Stereopermutator 1 only holds once 0 is 1: under 0 = 0 every assignment of 1 hands the
    molecule back unchanged.  The recursive enumeration re-assigned it until RecursionError;
    v3 drops those children as loops and keeps (0, unassigned) as a feedback leaf."""
    isomers, stats = st.masm_enumerate(_FakeMol([2, 2], needs={1: 0}), 10)
    assert [m.assigned for m in isomers] == [[0, None], [1, 0], [1, 1]]
    assert stats["loop_children"] == 2 and stats["feedback_leaves"] == 1
    assert [m.assigned for m in st._masm_embedding_order(isomers)] == [[1, 0], [1, 1], [0, None]]


# -- the real builds, where Molassembler is -----------------------------------------------

def _molassembler_python():
    from delfin.common import external_builders as eb

    python = eb.tool_python("molassembler")
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    env["PYTHONNOUSERSITE"] = "1"
    try:
        ok = subprocess.run([python, "-c", "import scine_molassembler"], timeout=300, env=env,
                            capture_output=True).returncode == 0
    except (OSError, subprocess.TimeoutExpired):
        ok = False
    if not ok:
        pytest.skip("Molassembler is not installed in %s" % python)
    return python


def test_a_ranking_feedback_ends_in_seconds_with_every_shape(monkeypatch):
    """The recursive enumeration never ended on the seesaw and trigonal-pyramid shapes of this
    molecule; v3 finds four isomers on each, and the build is seeded."""
    pytest.importorskip("rdkit")
    from delfin.common import external_builders as eb

    monkeypatch.setenv("DELFIN_MOLASSEMBLER_PYTHON", _molassembler_python())
    t0 = time.time()
    frames, error = eb.build_frames("molassembler", FEEDBACK, timeout=600)
    assert error is None, error
    assert time.time() - t0 < 300
    isomers = collections.defaultdict(set)
    for _body, _n, label in frames:
        shape, iso, _conf = label.split()[1].split("-")
        isomers[shape].add(iso)
    assert list(isomers) == ["tetrahedron", "square", "seesaw", "trigonal_pyramid"]
    assert len(isomers["seesaw"]) == 4 and len(isomers["trigonal_pyramid"]) == 4
    again, _ = eb.build_frames("molassembler", FEEDBACK, timeout=600)
    assert again == frames, "the same build twice is the same"
