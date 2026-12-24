"""WEDDELL frame query: one frame per isomer, through bench/isomer_key2 (switch WEDDELL2_ISOKEY2).

Three synthetic frames of PtCl2(NH3)2: two conformers of the trans isomer (the
NH3 groups turned by 60 degrees, the distances and one angle moved a little)
and the cis isomer.  With the switch on, ``--one-per-isomer`` keeps two
frames (one per isomer); with it off the query behaves as without the option
(three frames), the option is refused, and isomer_key2 is never imported.
The switch-on legs run in a fresh child process (conftest.child_env), so the
switch never leaks into the test process.
"""
from __future__ import annotations

import math
import os
import subprocess
import sys

import numpy as np
import pytest

import _weddell2_fine_support as sup
from conftest import child_env

REPO = os.path.dirname(sup.HERE)
SWITCH = "WEDDELL2_ISOKEY2"


def _iso_nh3(n_pos, metal, turn):
    """The three H of an NH3 whose N sits at *n_pos*, pointing away from the metal."""
    axis = n_pos - metal
    axis = axis / np.linalg.norm(axis)
    helper = np.array([0.0, 0.0, 1.0]) if abs(axis[2]) < 0.9 else np.array([1.0, 0.0, 0.0])
    u = np.cross(axis, helper)
    u /= np.linalg.norm(u)
    v = np.cross(axis, u)
    out = []
    for k in range(3):
        a = turn + 2.0 * math.pi * k / 3.0
        out.append(n_pos + 0.34 * axis + 0.95 * (math.cos(a) * u + math.sin(a) * v))
    return out


def _iso_frame(cis, turn=0.0, stretch=0.0, tilt_deg=0.0):
    """(symbols, coords) of square planar PtCl2(NH3)2; *cis* puts the two Cl next to each other."""
    t = math.radians(tilt_deg)
    dirs = [np.array([1.0, 0, 0]), np.array([-1.0, 0, 0]),
            np.array([0, math.cos(t), math.sin(t)]), np.array([0, -1.0, 0])]
    donors = ["Cl", "N", "Cl", "N"] if cis else ["Cl", "Cl", "N", "N"]
    dist = {"Cl": 2.30 + stretch, "N": 2.05 + stretch}
    metal = np.zeros(3)
    syms, pts = ["Pt"], [metal]
    for e, d in zip(donors, dirs):
        syms.append(e)
        pts.append(d * dist[e])
    for e, p in list(zip(syms[1:], pts[1:])):
        if e == "N":
            for h in _iso_nh3(p, metal, turn):
                syms.append("H")
                pts.append(h)
    return syms, np.array(pts, float)


def _iso_ensemble():
    return [_iso_frame(False), _iso_frame(False, turn=math.pi / 3.0, stretch=0.02, tilt_deg=4.0),
            _iso_frame(True)]


def _iso_write(tmp_path):
    ens = tmp_path / "ptcl2nh3.xyz"
    ens.write_text("".join(sup.xyz_text(s, p, f"frame {k}") for k, (s, p) in enumerate(_iso_ensemble())))
    return ens


def _iso_child(tmp_path, switch, *extra):
    env = child_env(tmp_path)
    env.pop(SWITCH, None)
    if switch:
        env[SWITCH] = "1"
    return subprocess.run([sys.executable, "-X", "importtime", "-m", "delfin.weddell.bench.frame_query",
                           str(_iso_write(tmp_path)), "--where", "CN=4", "--sort", "input", "--no-judge",
                           *extra],
                          capture_output=True, text=True, env=env, cwd=REPO, timeout=300)


def _iso_frames_printed(run):
    return [int(ln.split()[0]) for ln in run.stdout.splitlines() if ln and not ln.startswith("#")]


def test_switch_on_one_frame_per_isomer_gives_two_groups(tmp_path):
    run = _iso_child(tmp_path, True, "--one-per-isomer")
    assert run.returncode == 0, run.stdout + run.stderr[-2000:]
    assert _iso_frames_printed(run) == [0, 2], run.stdout
    assert "2 isomer(s) among 3 frame(s)" in run.stdout, run.stdout
    lines = [ln for ln in run.stdout.splitlines() if ln and not ln.startswith("#")]
    assert lines[0].split()[-2] == "isomer=1" and lines[1].split()[-2] == "isomer=2", lines


def test_switch_on_without_the_option_keeps_every_frame(tmp_path):
    run = _iso_child(tmp_path, True)
    assert run.returncode == 0, run.stdout + run.stderr[-2000:]
    assert _iso_frames_printed(run) == [0, 1, 2]
    assert "isomer=" not in run.stdout


def test_switch_off_the_query_is_unchanged_and_never_imports_the_key(tmp_path):
    run = _iso_child(tmp_path, False)
    assert run.returncode == 0, run.stdout + run.stderr[-2000:]
    assert _iso_frames_printed(run) == [0, 1, 2]
    assert "isomer=" not in run.stdout
    assert "isomer_key2" not in run.stderr          # -X importtime lists every imported module


def test_switch_off_the_option_is_refused_and_never_imports_the_key(tmp_path):
    run = _iso_child(tmp_path, False, "--one-per-isomer")
    assert run.returncode == 2, run.stdout
    assert "WEDDELL2_ISOKEY2=1" in run.stdout and _iso_frames_printed(run) == []
    assert "isomer_key2" not in run.stderr


def test_switch_off_in_process_pick_is_unchanged_and_refuses_the_option(monkeypatch):
    monkeypatch.delenv(SWITCH, raising=False)
    import delfin.weddell.bench.frame_query as fq
    frames = _iso_ensemble()
    got = fq.pick(frames, "CN=4", sort="input", judge=False)
    assert got["picked"] == [0, 1, 2]
    assert not {"isomer_groups", "isomer_keys", "isomer_level"} & set(got)
    assert set(got) == {"picked", "records", "rejected", "conditions", "note"}
    with pytest.raises(ValueError, match="WEDDELL2_ISOKEY2"):
        fq.pick(frames, "CN=4", one_per_isomer=True)
    with pytest.raises(ValueError, match="WEDDELL2_ISOKEY2"):
        fq.isomer_groups(frames)
