"""Review blockers 1 and 5: the registry path.

Blocker 1: build_frames("etkdg", ...) is the public registry path the
funnel's _build_one takes.  It must return real frames for a metal-free
SMILES, not raise KeyError: 'python_env'.

Blocker 5: the build must not leak its delfin_<key>_ temp dir.
"""
import os

import pytest

pytest.importorskip("rdkit")

from delfin.common.external_builders import build_frames


def test_build_frames_etkdg_returns_frames():
    frames, error = build_frames("etkdg", "CCO")
    assert not error, error
    assert frames, "etkdg returned no frames through build_frames"
    # Frame contract: (xyz body, n_atoms, label) — the same tuple the
    # subprocess builders return.
    body, n_atoms, label = frames[0]
    assert n_atoms > 0
    assert "ETKDG" in label


def test_build_frames_etkdg_does_not_leak_tmp(tmp_path):
    frames, error = build_frames("etkdg", "CCO", workdir=str(tmp_path))
    assert not error, error
    assert frames
    left = [p for p in os.listdir(tmp_path) if p.startswith("delfin_etkdg_")]
    assert not left, f"temp dirs leaked: {left}"
