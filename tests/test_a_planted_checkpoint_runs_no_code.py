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
its sha256 listed as trusted, and the calculator carries that sha256.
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
