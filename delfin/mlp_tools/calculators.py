"""Unified ASE calculator factory for ML potentials.

Usage::

    from delfin.mlp_tools.calculators import create_calculator

    calc = create_calculator("ani2x")          # ANI-2x
    calc = create_calculator("aimnet2")        # AIMNet2
    calc = create_calculator("mace_off")       # MACE-OFF

    atoms.calc = calc
    energy = atoms.get_potential_energy()       # eV
    forces = atoms.get_forces()                # eV/Å
"""

from __future__ import annotations

from pathlib import Path
from typing import Optional

from ase.calculators.calculator import Calculator

from delfin.common.logging import get_logger

logger = get_logger(__name__)

# Supported backend names → internal key
_BACKEND_ALIASES: dict[str, str] = {
    "ani2x": "ani2x",
    "ani-2x": "ani2x",
    "torchani": "ani2x",
    "aimnet2": "aimnet2",
    "aimnet": "aimnet2",
    "mace_off": "mace_off",
    "mace-off": "mace_off",
    "mace": "mace_off",
    "chgnet": "chgnet",
    "m3gnet": "m3gnet",
    "matgl": "m3gnet",
    "megnet": "m3gnet",
    "schnetpack": "schnetpack",
    "schnet": "schnetpack",
    "painn": "schnetpack",
    "nequip": "nequip",
    "allegro": "nequip",
    "alignn": "alignn",
}


def _create_ani2x(device: str = "cpu", **kwargs) -> Calculator:
    """Create an ANI-2x ASE calculator via TorchANI."""
    import torch
    import torchani

    model = torchani.models.ANI2x(periodic_table_index=True)
    if device != "cpu":
        model = model.to(torch.device(device))
    calc = model.ase()
    logger.info("Created ANI-2x calculator (device=%s)", device)
    return calc


def _create_aimnet2(
    device: str = "cpu",
    charge: int = 0,
    mult: int = 1,
    **kwargs,
) -> Calculator:
    """Create an AIMNet2 ASE calculator."""
    from aimnet2calc import AIMNet2ASE

    calc = AIMNet2ASE("aimnet2", charge=charge, mult=mult, device=device)
    logger.info("Created AIMNet2 calculator (device=%s, charge=%d, mult=%d)", device, charge, mult)
    return calc


def _create_mace_off(
    device: str = "cpu",
    model_size: str = "medium",
    **kwargs,
) -> Calculator:
    """Create a MACE-OFF ASE calculator."""
    from mace.calculators import mace_off

    calc = mace_off(model=model_size, device=device)
    logger.info("Created MACE-OFF calculator (size=%s, device=%s)", model_size, device)
    return calc


def _create_chgnet(device: str = "cpu", **kwargs) -> Calculator:
    """Create a CHGNet ASE calculator (universal potential for materials)."""
    from chgnet.model.dynamics import CHGNetCalculator

    calc = CHGNetCalculator(use_device=device)
    logger.info("Created CHGNet calculator (device=%s)", device)
    return calc


def _create_m3gnet(device: str = "cpu", **kwargs) -> Calculator:
    """Create an M3GNet ASE calculator via MatGL."""
    import torch
    import matgl
    from matgl.ext.ase import M3GNetCalculator

    potential = matgl.load_model("M3GNet-MP-2021.2.8-PES")
    if device != "cpu":
        potential = potential.to(torch.device(device))
    calc = M3GNetCalculator(potential=potential)
    logger.info("Created M3GNet calculator (device=%s)", device)
    return calc


def load_checkpoint(model_path, device: str = "cpu", *,
                    trusted_sha256=()) -> tuple:
    """(object, sha256) of a torch checkpoint, loaded without running code.

    A checkpoint is a pickle: unpickled in full it runs whatever it names
    (``__reduce__``). It is read once into memory and hashed, so the bytes
    hashed are the bytes loaded, and loaded with ``weights_only=True``
    (tensors and plain containers only; an explicit argument, which
    ``TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD`` and an older torch's default do
    not change). A checkpoint that holds a whole model object is unpickled
    in full only when its sha256 is one of ``trusted_sha256`` (one digest
    or several), the digests the user lists for the files they trust; else
    it is refused, its sha256 named. A torch whose ``weights_only`` load is
    missing or still runs code (before 2.6: CVE-2025-32434) loads only
    trusted files.
    """
    import hashlib
    import inspect
    import io
    import pickle
    import re

    import torch

    data = Path(model_path).read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if isinstance(trusted_sha256, (str, bytes)):
        trusted_sha256 = (trusted_sha256,)
    trusted = {(d.decode() if isinstance(d, bytes) else str(d)).strip().lower()
               for d in (trusted_sha256 or ())}
    try:
        has_weights_only = "weights_only" in inspect.signature(torch.load).parameters
    except (TypeError, ValueError):
        has_weights_only = False
    if digest in trusted:
        full = {"weights_only": False} if has_weights_only else {}
        return torch.load(io.BytesIO(data), map_location=device, **full), digest
    version = re.match(r"(\d+)\.(\d+)", str(torch.__version__))
    if not has_weights_only or not version or tuple(map(int, version.groups())) < (2, 6):
        raise ValueError(
            f"torch {torch.__version__} has no weights_only load that runs no code "
            f"(it needs torch 2.6 or newer, CVE-2025-32434), so {model_path} "
            f"(sha256 {digest}) is not loaded. Update torch, or if you trust this "
            "file, pass its sha256 in trusted_sha256.")
    try:
        return torch.load(io.BytesIO(data), map_location=device,
                          weights_only=True), digest
    except pickle.UnpicklingError as exc:
        raise ValueError(
            f"{model_path} holds Python objects beyond tensors (sha256 "
            f"{digest}); unpickling it in full would run code from the file. "
            "If you trust this file, pass its sha256 in trusted_sha256."
        ) from exc


def _create_schnetpack(device: str = "cpu", model_path: str = "",
                       trusted_sha256=(), **kwargs) -> Calculator:
    """Create a SchNetPack ASE calculator.

    Requires a trained model. Use model_path to specify the model checkpoint.
    For pre-trained models, see: schnetpack.org. A saved model object (what
    training writes) loads only with its sha256 in ``trusted_sha256``
    (:func:`load_checkpoint`); the calculator carries the sha256 of the
    weights it was built from (``delfin_model_sha256``).
    """
    import schnetpack

    if not model_path:
        raise ValueError(
            "SchNetPack requires a trained model. Provide model_path kwarg.\n"
            "Train with: spktrain experiment=... or download pre-trained models."
        )
    model, digest = load_checkpoint(model_path, device,
                                    trusted_sha256=trusted_sha256)
    calc = schnetpack.interfaces.SpkCalculator(
        model=model,
        neighbor_list=schnetpack.transform.ASENeighborList(cutoff=5.0),
        energy_key="energy",
        force_key="forces",
        device=device,
    )
    calc.delfin_model_sha256 = digest
    logger.info("Created SchNetPack calculator from %s (sha256 %s, device=%s)",
                model_path, digest, device)
    return calc


def _create_nequip(device: str = "cpu", model_path: str = "", **kwargs) -> Calculator:
    """Create a NequIP ASE calculator.

    Requires a trained model. Use model_path to specify the deployed model.
    """
    from nequip.ase import NequIPCalculator

    if not model_path:
        raise ValueError(
            "NequIP requires a trained/deployed model. Provide model_path kwarg.\n"
            "Deploy with: nequip-deploy build ..."
        )
    calc = NequIPCalculator.from_deployed_model(model_path, device=device)
    logger.info("Created NequIP calculator from %s (device=%s)", model_path, device)
    return calc


def _create_alignn(device: str = "cpu", model_name: str = "jv_formation_energy_peratom_alignn", **kwargs) -> Calculator:
    """Create an ALIGNN ASE calculator with a pre-trained model."""
    from alignn.ff.ff import AlignnAtomwiseCalculator

    calc = AlignnAtomwiseCalculator(device=device, model_name=model_name)
    logger.info("Created ALIGNN calculator (model=%s, device=%s)", model_name, device)
    return calc


_FACTORIES = {
    "ani2x": _create_ani2x,
    "aimnet2": _create_aimnet2,
    "mace_off": _create_mace_off,
    "chgnet": _create_chgnet,
    "m3gnet": _create_m3gnet,
    "schnetpack": _create_schnetpack,
    "nequip": _create_nequip,
    "alignn": _create_alignn,
}


def create_calculator(
    backend: str,
    *,
    device: str = "cpu",
    charge: int = 0,
    mult: int = 1,
    **kwargs,
) -> Calculator:
    """Create an ASE calculator for the requested ML potential backend.

    Parameters
    ----------
    backend : one of "ani2x", "aimnet2", "mace_off" (aliases accepted)
    device : "cpu" or "cuda" (GPU acceleration)
    charge : molecular charge (only AIMNet2; nonzero refused elsewhere)
    mult : spin multiplicity (only AIMNet2; mult != 1 refused elsewhere)

    Returns
    -------
    ASE Calculator instance ready for atoms.calc = ...
    """
    key = _BACKEND_ALIASES.get(backend.lower().strip())
    if key is None:
        available = ", ".join(sorted(_BACKEND_ALIASES.keys()))
        raise ValueError(
            f"Unknown MLP backend '{backend}'. Available: {available}"
        )

    factory = _FACTORIES.get(key)
    if factory is None:
        raise ValueError(
            f"Backend '{key}' is registered but has no factory implementation."
        )
    # Every factory but aimnet2 would drop charge/mult into **kwargs.
    from delfin.mlp_tools.registry import refuse_unsupported_charge_spin
    refuse_unsupported_charge_spin(key, charge, mult)
    # Test hook: swap the factory without importing torch (tests only).
    override = kwargs.pop("_factory_override", None)
    if override is not None:
        factory = override if callable(override) else (lambda **kw: override)
    # Validate CUDA device availability
    if device != "cpu" and device.startswith("cuda"):
        try:
            import torch
            if not torch.cuda.is_available():
                logger.warning(
                    "CUDA requested (device=%s) but not available — falling back to CPU", device
                )
                device = "cpu"
        except ImportError:
            logger.warning("PyTorch not installed — falling back to CPU")
            device = "cpu"
    return factory(device=device, charge=charge, mult=mult, **kwargs)


def single_point(
    atoms,
    backend: str = "ani2x",
    *,
    device: str = "cpu",
    charge: int = 0,
    mult: int = 1,
) -> dict:
    """Run a single-point energy/forces calculation.

    Parameters
    ----------
    atoms : ase.Atoms
    backend : MLP backend name
    device : "cpu" or "cuda"
    charge : molecular charge
    mult : spin multiplicity

    Returns
    -------
    dict with keys: energy (eV), forces (ndarray eV/Å), backend, n_atoms
    """
    calc = create_calculator(
        backend, device=device, charge=charge, mult=mult
    )
    atoms.calc = calc
    energy = atoms.get_potential_energy()
    forces = atoms.get_forces()
    return {
        "energy": float(energy),
        "forces": forces,
        "backend": backend,
        "n_atoms": len(atoms),
    }


def rank_structures(
    structures: list,
    backend: str = "ani2x",
    *,
    device: str = "cpu",
    charge: int = 0,
    mult: int = 1,
) -> list[tuple[int, float]]:
    """Rank a list of ASE Atoms by MLP energy (lowest first).

    Parameters
    ----------
    structures : list of ase.Atoms
    backend : MLP backend name

    Returns
    -------
    list of (original_index, energy_eV) sorted by energy ascending
    """
    calc = create_calculator(
        backend, device=device, charge=charge, mult=mult
    )
    results = []
    for i, atoms in enumerate(structures):
        atoms.calc = calc
        try:
            energy = atoms.get_potential_energy()
            results.append((i, float(energy)))
        except Exception as exc:
            logger.warning("MLP evaluation failed for structure %d: %s", i, exc)
            results.append((i, float("inf")))
    results.sort(key=lambda pair: pair[1])
    return results


def optimize_geometry(
    atoms,
    backend: str = "ani2x",
    *,
    device: str = "cpu",
    charge: int = 0,
    mult: int = 1,
    fmax: float = 0.05,
    steps: int = 200,
    optimizer: str = "LBFGS",
):
    """Optimize geometry using an MLP calculator.

    Parameters
    ----------
    atoms : ase.Atoms (modified in place)
    backend : MLP backend name
    fmax : force convergence criterion (eV/Å)
    steps : max optimization steps
    optimizer : "LBFGS" or "BFGS"

    Returns
    -------
    dict with keys: converged, energy, n_steps, backend
    """
    from ase.optimize import BFGS, LBFGS

    calc = create_calculator(
        backend, device=device, charge=charge, mult=mult
    )
    atoms.calc = calc

    opt_cls = LBFGS if optimizer.upper() == "LBFGS" else BFGS
    opt = opt_cls(atoms, logfile=None)
    converged = opt.run(fmax=fmax, steps=steps)
    energy = atoms.get_potential_energy()

    logger.info(
        "MLP optimization (%s): %s after %d steps, E=%.4f eV",
        backend,
        "converged" if converged else "not converged",
        opt.nsteps,
        energy,
    )
    return {
        "converged": converged,
        "energy": float(energy),
        "n_steps": opt.nsteps,
        "backend": backend,
    }
