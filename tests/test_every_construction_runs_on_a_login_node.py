"""Every construction runs on a login node again, inside DELFIN's own budget.

The login-node guard (delfin.hpc_guard) stopped every dashboard build: it
added up all of the person's processes, an editor server already kept two
cores busy, and so any one-core MANTA or rxembed build put the person over
the budget and was stopped (SIGSTOP) -- after which the dashboard waited for
it forever. Now only DELFIN's own processes count, an idle process is never
the one stopped, an ssh connection whose path contains "delfin" is not DELFIN,
every build on a login node keeps to one core, and a stopped build says so.
"""

from __future__ import annotations

import os
import signal
import subprocess
import sys
import time

import pytest

from conftest import child_env

from delfin import hpc_guard
from delfin.agent import calc_policy

LOGIN = {"PATH": "/usr/bin"}
WORKSTATION = {"PATH": "/usr/bin"}


@pytest.fixture()
def cluster(monkeypatch):
    monkeypatch.setattr(calc_policy, "host_kind",
                        lambda env=None: "slurm_job" if (env or {}).get("SLURM_JOB_ID") else "login_node")


def _samples(*rounds):
    it = iter([[hpc_guard.Proc(p, c, cmd) for p, c, cmd in r] for r in rounds])
    return lambda: next(it)


EDITOR = "/home/u/.vscode-server/cli/servers/Stable/server/node --start-server"
BUILD = "/venv/bin/python -c import json, sys\nfrom delfin.smiles_converter import smiles_to_xyz_isomers"
RXEMBED = "/home/u/.delfin/ai_tools/.mamba_env/rxembed/bin/python -m delfin.common.external_builders rxembed"
SSH = "ssh: /home/u/.ssh/cm-delfin-example@192.0.2.10:22 [mux]"


def _watch(sample, **kw):
    stopped, notes = [], []
    hpc_guard.watch(interval=30, strikes=2, rounds=kw.pop("rounds", 2), sample=sample,
                    stop=stopped.append, note=notes.append, sleep=lambda s: None,
                    env=LOGIN)
    return stopped, notes


def test_a_one_core_build_beside_a_busy_editor_is_left_alone(cluster):
    sample = _samples(
        [(1, 0, EDITOR), (2, 0, BUILD), (3, 0, RXEMBED)],
        [(1, 150, EDITOR), (2, 30, BUILD), (3, 0, RXEMBED)],    # editor 5 cores, build 1
        [(1, 300, EDITOR), (2, 60, BUILD), (3, 0, RXEMBED)],
    )
    stopped, notes = _watch(sample)
    assert stopped == []
    assert "1.0 of them DELFIN (within its budget)" in notes[-1]


def test_delfin_over_its_own_budget_is_still_stopped(cluster):
    sample = _samples(
        [(2, 0, BUILD), (3, 0, RXEMBED)],
        [(2, 90, BUILD), (3, 45, RXEMBED)],                     # 3 + 1.5 cores
        [(2, 180, BUILD), (3, 90, RXEMBED)],
    )
    stopped, notes = _watch(sample)
    assert stopped == [2] and "busy with DELFIN" in notes[-1]


def test_an_ssh_connection_and_an_idle_process_are_never_stopped(cluster):
    assert not hpc_guard.is_delfin(SSH)
    assert hpc_guard.is_delfin(BUILD) and hpc_guard.is_delfin(RXEMBED)
    idle = "/venv/bin/python -m delfin.ops_server"
    sample = _samples(
        [(2, 0, BUILD), (4, 0, idle)],
        [(2, 150, BUILD), (4, 3, idle)],                        # 5 + 0.1
        [(2, 300, BUILD), (4, 6, idle)],
    )
    stopped, _notes = _watch(sample)
    assert stopped == [2]


def test_a_build_on_a_login_node_keeps_to_one_core(cluster, monkeypatch):
    env = hpc_guard.login_build_env(LOGIN)
    assert env["DELFIN_MAX_PROCESS_WORKERS"] == "1" and env["OMP_NUM_THREADS"] == "1"
    assert hpc_guard.login_build_env({"SLURM_JOB_ID": "1", "PATH": "/usr/bin"}) == {}


def test_both_kinds_of_build_take_the_login_limits():
    import inspect

    from delfin.common import external_builders, manta_build

    assert "hpc_guard.login_build_env()" in inspect.getsource(manta_build.run_isomers_isolated)
    # build_frames registers an in-process build's cancel token and hands
    # every build, in-process or not, to the worker that sets the limits.
    assert "_build_frames_with_token(" in inspect.getsource(external_builders.build_frames)
    assert "hpc_guard.login_build_env()" in inspect.getsource(
        external_builders._build_frames_with_token)


@pytest.mark.skipif(not os.path.isdir("/proc"), reason="reads /proc")
def test_a_stopped_build_says_so_instead_of_waiting_forever(tmp_path):
    from delfin.common import manta_build

    proc = subprocess.Popen([sys.executable, "-c", "import sys,time; sys.stdin.read(); time.sleep(120)"], env=child_env(tmp_path),
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                            stderr=subprocess.PIPE, text=True, start_new_session=True)
    try:
        time.sleep(0.5)
        os.kill(proc.pid, signal.SIGSTOP)
        started = time.monotonic()
        out, err, why = manta_build._communicate_watching(proc, "", None)
        assert "login-node guard" in why and "The build" in why
        assert time.monotonic() - started < 30
    finally:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except OSError:
            pass


@pytest.mark.skipif(not os.path.isdir("/proc"), reason="reads /proc")
def test_a_stopped_builder_says_so_too(tmp_path):
    from delfin.common import external_builders

    proc = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"], env=child_env(tmp_path),
                            start_new_session=True)
    try:
        time.sleep(0.5)
        os.kill(proc.pid, signal.SIGSTOP)
        with pytest.raises(external_builders._Stopped):
            external_builders._wait_watching(proc, 60)
    finally:
        try:
            os.killpg(proc.pid, signal.SIGKILL)
        except OSError:
            pass


def test_a_new_build_ends_the_one_before_it(tmp_path):
    from delfin.common import build_registry

    first = subprocess.Popen([sys.executable, "-c", "import time; time.sleep(120)"], env=child_env(tmp_path),
                             start_new_session=True)
    try:
        with build_registry.owned_by("editor-a"):
            build_registry.started(first)
        with build_registry.owned_by("editor-b"):
            pass
        assert build_registry.cancel("editor-b") == 0          # another editor's build stays
        assert first.poll() is None
        assert build_registry.cancel("editor-a") == 1
        first.wait(timeout=10)
        assert first.returncode is not None
    finally:
        if first.poll() is None:
            first.kill()


def test_a_finished_build_is_not_ended_twice(tmp_path):
    from delfin.common import build_registry

    done = subprocess.Popen([sys.executable, "-c", "pass"], env=child_env(tmp_path),
                            start_new_session=True)
    done.wait(timeout=10)
    with build_registry.owned_by("editor-c"):
        build_registry.started(done)
    build_registry.finished(done)
    assert build_registry.cancel("editor-c") == 0


def test_the_editor_ends_its_previous_build_before_a_new_one():
    from pathlib import Path

    source = Path(__file__).resolve().parents[1].joinpath(
        "delfin", "dashboard", "structure_editor.py").read_text(encoding="utf-8")
    assert source.count("_build_registry.cancel(submit_scope_id)") == 2
    assert source.count("_build_registry.owned_by(submit_scope_id)") == 2


def test_on_a_login_node_rxembed_builds_its_default_polyhedron(cluster, monkeypatch):
    from delfin.dashboard import structure_editor

    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: True)
    assert structure_editor.login_node_shapes("rxembed") == {"geometries": "default"}
    assert structure_editor.login_node_shapes("molassembler") == {"shapes": "all", "num_confs": 1}
    assert structure_editor.login_node_shapes("mecobi") is None
    seen = {}
    from delfin.common import external_builders
    monkeypatch.setattr(external_builders, "build_frames",
                        lambda tool, smiles, options=None: seen.update(options=options) or ([], None))
    structure_editor._run_external_build("C", "rxembed")
    assert seen["options"] == {"geometries": "default"}
    structure_editor._run_external_build("C", "molassembler")
    assert seen["options"] == {"shapes": "all", "num_confs": 1}
    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: False)
    assert structure_editor.login_node_shapes("rxembed") is None


#: Charge-separated cis-[PtCl2(NH3)2]: Molassembler infers a tetrahedron for the Pt.
PT_AMMINE = "[NH3+][Pt-2](Cl)(Cl)[NH3+]"


def _molassembler_stand_in():
    """Molassembler's shape register for four sites and a Pt whose inferred shape is the
    tetrahedron -- the part of scine_molassembler that masm_shape_combos reads."""
    import enum
    from types import SimpleNamespace

    Shape = enum.Enum("Shape", ["Tetrahedron", "Square", "Seesaw", "TrigonalPyramid",
                                "Octahedron"])
    size = {Shape.Octahedron: 6}
    masm = SimpleNamespace(shapes=SimpleNamespace(Shape=Shape, size=lambda s: size.get(s, 4)))
    elements = ["Pt", "N", "N", "Cl", "Cl"]
    mol = SimpleNamespace(
        graph=SimpleNamespace(V=len(elements), element_type=lambda i: "ElementType." + elements[i]),
        stereopermutators=SimpleNamespace(
            option=lambda i: SimpleNamespace(shape=Shape.Tetrahedron) if i == 0 else None))
    return masm, mol


def test_on_a_login_node_molassembler_keeps_every_shape_of_the_site_count():
    """The login-node option keeps the square beside the inferred tetrahedron; the old
    'default' built the tetrahedron alone, so cis/trans square-planar Pt(II) was lost."""
    from delfin.cluster_bench.tool_workers.smiles_tools import masm_shape_combos
    from delfin.dashboard import structure_editor

    masm, mol = _molassembler_stand_in()
    mode = structure_editor.LOGIN_NODE_SHAPES["molassembler"]["shapes"]
    labels = [label for label, _setting in masm_shape_combos(masm, mol, mode)]
    assert labels[0] == "Tetrahedron"                       # the inferred shape first, as off it
    assert "Square" in labels and "Octahedron" not in labels
    assert [label for label, _s in masm_shape_combos(masm, mol, "default")] == ["Tetrahedron"]
    # Cheap all the same: one conformer per isomer, not Molassembler's ten.
    from delfin.cluster_bench.tool_workers.smiles_tools import MOLASSEMBLER_DEFAULTS
    assert structure_editor.LOGIN_NODE_SHAPES["molassembler"]["num_confs"] == 1
    assert MOLASSEMBLER_DEFAULTS["num_confs"] == 10


def _square_planar(xyz_body, metal="Pt"):
    """Four donors coplanar around *metal* (the four cis angles add up to 360 degrees) and
    both trans angles near 180."""
    import math

    atoms = [(line.split()[0], [float(c) for c in line.split()[1:4]])
             for line in xyz_body.strip().splitlines()]
    centre = next(xyz for sym, xyz in atoms if sym == metal)
    vectors = sorted(([a - b for a, b in zip(xyz, centre)] for sym, xyz in atoms if sym != metal),
                     key=lambda v: math.hypot(*v))[:4]
    angles = sorted(math.degrees(math.acos(max(-1.0, min(1.0, sum(p * q for p, q in zip(u, v))
                                                         / math.hypot(*u) / math.hypot(*v)))))
                    for i, u in enumerate(vectors) for v in vectors[i + 1:])
    return abs(sum(angles[:4]) - 360.0) < 10.0 and min(angles[4:]) > 165.0


@pytest.mark.slow
def test_on_a_login_node_molassembler_builds_square_planar_pt(cluster, monkeypatch):
    """The real Molassembler, on a faked login node, through the dashboard's build."""
    from delfin.common import external_builders
    from delfin.dashboard import structure_editor

    python = external_builders.managed_python("molassembler")
    if not (python and os.access(python, os.X_OK)):
        pytest.skip("Molassembler's environment is not installed")
    monkeypatch.setattr(hpc_guard, "on_login_node", lambda env=None: True)
    result = structure_editor._run_external_build(PT_AMMINE, "molassembler")
    assert not result["error"], result["error"]
    frames = result["isomers"]
    assert any(_square_planar(body) for body, _n, _label in frames), \
        [label for _body, _n, label in frames]
    assert not _square_planar(frames[0][0])                 # the inferred tetrahedron, first
