"""Strict JSON contracts. Energies are Hartree internally, targets kcal/mol."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass, field
from pathlib import Path

from delfin.common.units import (
    HARTREE_TO_KCAL_MOL,  # noqa: F401  (re-exported for runner.py)
)


def digest(value):
    return hashlib.sha256(
        json.dumps(
            value, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()


def parse_json(payload):
    """Parse one captured JSON payload, rejecting duplicate object keys."""

    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f"Duplicate JSON key: {key}")
            result[key] = value
        return result

    return json.loads(payload, object_pairs_hook=pairs)


def read_json(path):
    return parse_json(Path(path).read_text())


def fields(data, required, optional=()):
    if not isinstance(data, dict):
        raise ValueError("Expected an object")
    missing = set(required) - data.keys()
    extra = data.keys() - set(required) - set(optional)
    if missing or extra:
        raise ValueError(
            f"Invalid fields: missing={sorted(missing)}, extra={sorted(extra)}"
        )


def number(value, name, positive=False):
    if isinstance(value, bool) or not isinstance(value, (int, float)):
        raise ValueError(f"{name} must be a finite number")
    if not math.isfinite(value) or (positive and value <= 0):
        raise ValueError(f"Invalid {name}: {value}")
    return float(value)


def integer(value, name, minimum=None):
    if type(value) is not int or (minimum is not None and value < minimum):
        raise ValueError(f"Invalid integer {name}")
    return value


def label(value, name):
    if not isinstance(value, str) or not value.strip():
        raise ValueError(f"{name} must be a nonempty string")
    return value


def version(data):
    if type(data["schema_version"]) is not int or data["schema_version"] != 1:
        raise ValueError("Only schema_version=1 is supported")


@dataclass(frozen=True)
class Candidate:
    name: str
    family: str
    xc: str = "PBE"
    mu: float = 0.2195149727645171
    kappa: float = 0.804
    parameters: dict = field(default_factory=dict)

    @classmethod
    def parse(cls, data):
        fields(
            data,
            ("schema_version", "name", "family"),
            ("xc", "mu", "kappa", "parameters"),
        )
        version(data)
        name = label(data["name"], "name")
        family = label(data["family"], "family")
        if family == "libxc":
            if any(k in data for k in ("mu", "kappa", "parameters")):
                raise ValueError("libxc candidates cannot carry PBE parameters")
            return cls(name, family, xc=label(data.get("xc", "PBE"), "xc"))
        if family == "pbe_x":
            if "xc" in data or "parameters" in data:
                raise ValueError("pbe_x uses fixed Libxc PBE correlation")
            mu = number(data.get("mu", cls.mu), "mu", positive=True)
            kappa = number(data.get("kappa", cls.kappa), "kappa", positive=True)
            if mu > 1 or kappa > 0.804:
                raise ValueError("Draft search bounds: 0 < mu <= 1, 0 < kappa <= 0.804")
            return cls(name, family, mu=mu, kappa=kappa)
        from .families import get_family

        if any(k in data for k in ("xc", "mu", "kappa")):
            raise ValueError("Plugin families use only parameters")
        spec = get_family(family)
        return cls(name, family, parameters=spec.validate(data.get("parameters", {})))

    def record(self):
        record = {"schema_version": 1, "name": self.name, "family": self.family}
        if self.family == "libxc":
            record["xc"] = self.xc
        elif self.family == "pbe_x":
            record.update(mu=self.mu, kappa=self.kappa)
        else:
            record["parameters"] = self.parameters
        return record


@dataclass(frozen=True)
class Settings:
    basis: str = "def2-svp"
    grid_level: int = 3
    conv_tol: float = 1e-9
    max_cycle: int = 100
    threads: int = 1
    mode: str = "scf"
    reference_xc: str = "PBE"
    workers: int = 1
    memory_mb: int = 4096  # total trial RSS budget, not per worker
    backend: str = "cpu"
    gpu_device: int = 0  # index within CUDA_VISIBLE_DEVICES
    solver: str = "diis"
    fallback: str = "none"
    init_guess: str = "minao"
    conv_tol_grad: float = 1e-5
    damping: float = 0.0
    level_shift: float = 0.0
    density_fit: bool = False
    auxbasis: str | None = None
    stability: bool = False
    warmup_runs: int = 0
    repeats: int = 1

    def __post_init__(self):
        label(self.basis, "basis")
        label(self.reference_xc, "reference_xc")
        integer(self.grid_level, "grid_level", 0)
        if self.grid_level > 9:
            raise ValueError("grid_level must be <= 9")
        number(self.conv_tol, "conv_tol", positive=True)
        integer(self.max_cycle, "max_cycle", 1)
        integer(self.threads, "threads", 1)
        for name in ("workers", "memory_mb", "repeats"):
            integer(getattr(self, name), name, 1)
        integer(self.warmup_runs, "warmup_runs", 0)
        integer(self.gpu_device, "gpu_device", 0)
        if self.workers > 64 or self.repeats > 20 or self.warmup_runs > 5:
            raise ValueError("Limits: workers <= 64, repeats <= 20, warmup_runs <= 5")
        if self.backend not in ("cpu", "gpu"):
            raise ValueError("backend must be cpu or gpu")
        if self.backend == "gpu" and self.workers != 1:
            raise ValueError(
                "One GPU worker per trial; parallelize trials across devices"
            )
        if self.solver not in ("diis", "ediis", "adiis", "newton"):
            raise ValueError("Unknown SCF solver")
        if self.fallback not in ("none", "adiis", "newton"):
            raise ValueError("Unknown SCF fallback")
        if self.fallback == self.solver:
            raise ValueError("Fallback must differ from primary solver")
        if self.init_guess not in ("minao", "atom", "huckel", "1e", "vsap"):
            raise ValueError("Unsupported initial guess")
        number(self.conv_tol_grad, "conv_tol_grad", positive=True)
        if not 0 <= number(self.damping, "damping") < 1:
            raise ValueError("damping must be in [0, 1)")
        if number(self.level_shift, "level_shift") < 0:
            raise ValueError("level_shift must be nonnegative")
        for name in ("density_fit", "stability"):
            if type(getattr(self, name)) is not bool:
                raise ValueError(f"{name} must be boolean")
        if self.auxbasis is not None:
            label(self.auxbasis, "auxbasis")
            if not self.density_fit:
                raise ValueError("auxbasis requires density_fit")
        if self.mode not in ("scf", "frozen"):
            raise ValueError("mode must be scf or frozen")


def validate_dataset(data):
    fields(
        data,
        ("schema_version", "name", "source", "species", "reactions"),
        ("benchmark",),
    )
    version(data)
    label(data["name"], "name")
    label(data["source"], "source")
    if not isinstance(data["species"], dict) or not data["species"]:
        raise ValueError("species must be a nonempty mapping")
    for key, item in data["species"].items():
        label(key, "species ID")
        fields(item, ("atoms", "charge", "spin"), ("group",))
        if "group" in item:
            label(item["group"], "species group")
        integer(item["charge"], "charge")
        integer(item["spin"], "spin = N_alpha - N_beta", 0)
        if not isinstance(item["atoms"], list) or not item["atoms"]:
            raise ValueError("atoms must be a nonempty list in Angstrom")
        for atom in item["atoms"]:
            if not isinstance(atom, list) or len(atom) != 4:
                raise ValueError("Each atom must be [symbol, x, y, z]")
            symbol = label(atom[0], "element")
            if not symbol.isalpha() or len(symbol) > 2:
                raise ValueError("Use element symbols, not ghost atoms or atom labels")
            for xyz in atom[1:]:
                number(xyz, "coordinate")
    if not isinstance(data["reactions"], list) or not data["reactions"]:
        raise ValueError("reactions must be a nonempty list")
    seen = set()
    species_splits = {}
    structure_splits = {}
    group_splits = {}
    for reaction in data["reactions"]:
        fields(
            reaction, ("id", "subset", "split", "stoichiometry", "reference_kcal_mol")
        )
        rid = label(reaction["id"], "reaction ID")
        if rid in seen:
            raise ValueError(f"Duplicate reaction ID: {rid}")
        seen.add(rid)
        label(reaction["subset"], "subset")
        split = reaction["split"]
        if split not in ("train", "validation", "test"):
            raise ValueError("split must be train, validation or test")
        number(reaction["reference_kcal_mol"], "reference_kcal_mol")
        stoich = reaction["stoichiometry"]
        if not isinstance(stoich, dict) or not stoich:
            raise ValueError("stoichiometry must be a nonempty mapping")
        for key, coeff in stoich.items():
            if key not in data["species"]:
                raise ValueError(f"Unknown species: {key}")
            if number(coeff, "stoichiometric coefficient") == 0:
                raise ValueError("Zero stoichiometric coefficients are not allowed")
            previous = species_splits.setdefault(key, split)
            if previous != split:
                raise ValueError(f"Species {key} leaks across splits")
            identity = structure_digest(data["species"][key])
            if structure_splits.setdefault(identity, split) != split:
                raise ValueError(
                    f"Structure {key} leaks across splits (including renamed copies)"
                )
            group = data["species"][key].get("group")
            if group is not None and group_splits.setdefault(group, split) != split:
                raise ValueError(f"Chemical group {group} leaks across splits")
    if "benchmark" in data:
        from .benchmark import validate_benchmark

        validate_benchmark(data["benchmark"], data["reactions"])
    return data


def structure_digest(species):
    """Permutation/rotation/translation-invariant distance fingerprint at 1e-6 A.

    A conservative overlap detector, not a chemical graph/isomer identifier.
    Importers must additionally group related conformers/reaction families.
    """
    atoms = species["atoms"]
    environments = []
    for atom in atoms:
        neighbors = sorted(
            (other[0].capitalize(), round(math.dist(atom[1:], other[1:]), 6))
            for other in atoms
        )
        environments.append((atom[0].capitalize(), neighbors))
    return digest(
        {
            "charge": species["charge"],
            "spin": species["spin"],
            "environments": sorted(environments),
        }
    )
