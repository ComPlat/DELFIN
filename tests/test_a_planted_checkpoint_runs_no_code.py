"""A model checkpoint is loaded without running code from it.

Input: torch checkpoints written under ``tmp_path`` -- one whose unpickling
writes a marker file (``__reduce__``), a state_dict of tensors, a whole
module object -- and a stand-in ``schnetpack`` module, so the SchNetPack
factory runs its real loading path without the package.
Output: ``delfin.mlp_tools.calculators.load_checkpoint``'s result or
refusal, and the calculator the factory builds.

Semantics pinned here: the planted checkpoint is refused and writes no
marker, also with ``TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD`` set (what an older
torch does by default); tensors load; a whole model object loads only with
its sha256 listed as trusted, and the calculator carries that sha256;
the bytes hashed are the bytes loaded; a torch without a weights_only load
that runs no code (none, or before 2.6) loads only trusted files.
"""

from __future__ import annotations

import hashlib
import os
import sys
import types

import pytest

torch = pytest.importorskip("torch")

from delfin.mlp_tools import calculators  # noqa: E402


class _Planted:
    def __init__(self, marker):
        self.marker = str(marker)

    def __reduce__(self):
        return (os.mkdir, (self.marker,))


@pytest.fixture
def planted(tmp_path):
    path = tmp_path / "best_model.pt"
    marker = tmp_path / "MARKER"
    torch.save({"model": _Planted(marker)}, path)
    return path, marker


@pytest.fixture
def stand_in_schnetpack(monkeypatch):
    class SpkCalculator(calculators.Calculator):
        def __init__(self, model, **kw):
            super().__init__()
            self.model = model
    module = types.ModuleType("schnetpack")
    module.interfaces = types.SimpleNamespace(SpkCalculator=SpkCalculator)
    module.transform = types.SimpleNamespace(ASENeighborList=lambda cutoff: None)
    monkeypatch.setitem(sys.modules, "schnetpack", module)


def test_a_planted_checkpoint_is_refused_and_runs_nothing(planted, monkeypatch,
                                                           stand_in_schnetpack):
    path, marker = planted
    # An older torch unpickles in full by default; this variable does the same now.
    monkeypatch.setenv("TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD", "1")
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match=f"beyond tensors \\(sha256 {digest}\\)"):
        calculators.create_calculator("schnetpack", model_path=str(path))
    assert not marker.exists()
    with pytest.raises(ValueError, match="run code from the file"):
        calculators.load_checkpoint(path, trusted_sha256=("0" * 64,))
    assert not marker.exists()


def test_a_state_dict_loads_with_its_sha256(tmp_path):
    path = tmp_path / "weights.pt"
    torch.save({"layer.weight": torch.ones(2, 3), "layer.bias": torch.zeros(2)}, path)
    state, digest = calculators.load_checkpoint(path)
    assert torch.equal(state["layer.weight"], torch.ones(2, 3))
    assert digest == hashlib.sha256(path.read_bytes()).hexdigest()


def test_a_whole_model_loads_only_when_its_sha256_is_trusted(tmp_path, monkeypatch,
                                                             stand_in_schnetpack):
    path = tmp_path / "best_model.pt"
    torch.save(torch.nn.Linear(3, 2), path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    with pytest.raises(ValueError, match=digest):
        calculators.create_calculator("schnetpack", model_path=str(path))
    calc = calculators.create_calculator("schnetpack", model_path=str(path),
                                         trusted_sha256=[digest.upper()])
    assert isinstance(calc.model, torch.nn.Linear)
    assert calc.delfin_model_sha256 == digest


def test_a_torch_whose_weights_only_runs_code_refuses_untrusted_files(planted, tmp_path,
                                                                     monkeypatch):
    # Before torch 2.6 weights_only=True could still run code (CVE-2025-32434).
    path, marker = planted
    weights = tmp_path / "weights.pt"
    torch.save({"w": torch.ones(2)}, weights)
    monkeypatch.setattr(torch, "__version__", "2.5.1")
    for each in (path, weights):
        digest = hashlib.sha256(each.read_bytes()).hexdigest()
        with pytest.raises(ValueError, match=f"2.6.*{digest}"):
            calculators.load_checkpoint(each)
    assert not marker.exists()
    state, _ = calculators.load_checkpoint(
        weights, trusted_sha256=hashlib.sha256(weights.read_bytes()).hexdigest())
    assert torch.equal(state["w"], torch.ones(2))


def test_a_torch_without_weights_only_refuses_untrusted_files(planted, monkeypatch):
    path, marker = planted
    real = torch.load

    def old_load(f, map_location=None, pickle_module=None):   # torch < 1.13
        return real(f, map_location=map_location, weights_only=False)
    monkeypatch.setattr(torch, "load", old_load)
    with pytest.raises(ValueError, match="weights_only"):
        calculators.load_checkpoint(path)
    assert not marker.exists()


def test_one_trusted_sha256_may_be_given_as_a_string(tmp_path):
    path = tmp_path / "best_model.pt"
    torch.save(torch.nn.Linear(3, 2), path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    model, got = calculators.load_checkpoint(path, trusted_sha256=digest)
    assert isinstance(model, torch.nn.Linear) and got == digest


def test_the_bytes_hashed_are_the_bytes_loaded(tmp_path, monkeypatch):
    import io
    path = tmp_path / "best_model.pt"
    torch.save(torch.nn.Linear(3, 2), path)
    digest = hashlib.sha256(path.read_bytes()).hexdigest()
    import functools
    real, seen = torch.load, []

    @functools.wraps(real)
    def spy(f, *a, **kw):                     # a reopen of the path could read other bytes
        assert isinstance(f, io.BytesIO)
        seen.append(hashlib.sha256(f.getvalue()).hexdigest())
        return real(f, *a, **kw)
    monkeypatch.setattr(torch, "load", spy)
    calculators.load_checkpoint(path, trusted_sha256=[digest])
    with pytest.raises(ValueError):
        calculators.load_checkpoint(path)
    assert seen == [digest, digest]
