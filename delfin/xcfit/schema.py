"""Strict JSON contracts. Energies are Hartree internally, targets kcal/mol."""

from __future__ import annotations

import hashlib
import json
import math
from dataclasses import dataclass
from pathlib import Path

HARTREE_TO_KCAL_MOL = 627.5094740631


def digest(value):
    return hashlib.sha256(
        json.dumps(
            value, sort_keys=True, separators=(",", ":"), allow_nan=False
        ).encode()
    ).hexdigest()


def read_json(path):
    def pairs(items):
        result = {}
        for key, value in items:
            if key in result:
                raise ValueError(f"Duplicate JSON key: {key}")
            result[key] = value
        return result

    return json.loads(Path(path).read_text(), object_pairs_hook=pairs)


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

    @classmethod
    def parse(cls, data):
        fields(data, ("schema_version", "name", "family"), ("xc", "mu", "kappa"))
        version(data)
        name = label(data["name"], "name")
        family = data["family"]
        if family == "libxc":
            if "mu" in data or "kappa" in data:
                raise ValueError("libxc candidates cannot carry PBE parameters")
            return cls(name, family, xc=label(data.get("xc", "PBE"), "xc"))
        if family == "pbe_x":
            if "xc" in data:
                raise ValueError("pbe_x uses fixed Libxc PBE correlation")
            mu = number(data.get("mu", cls.mu), "mu", positive=True)
            kappa = number(data.get("kappa", cls.kappa), "kappa", positive=True)
            if mu > 1 or kappa > 0.804:
                raise ValueError("Draft search bounds: 0 < mu <= 1, 0 < kappa <= 0.804")
            return cls(name, family, mu=mu, kappa=kappa)
        raise ValueError(f"Unsupported family: {family}")

    def record(self):
        record = {"schema_version": 1, "name": self.name, "family": self.family}
        if self.family == "libxc":
            record["xc"] = self.xc
        else:
            record.update(mu=self.mu, kappa=self.kappa)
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

    def __post_init__(self):
        label(self.basis, "basis")
        label(self.reference_xc, "reference_xc")
        integer(self.grid_level, "grid_level", 0)
        if self.grid_level > 9:
            raise ValueError("grid_level must be <= 9")
        number(self.conv_tol, "conv_tol", positive=True)
        integer(self.max_cycle, "max_cycle", 1)
        integer(self.threads, "threads", 1)
        if self.mode not in ("scf", "frozen"):
            raise ValueError("mode must be scf or frozen")


def validate_dataset(data):
    fields(data, ("schema_version", "name", "source", "species", "reactions"))
    version(data)
    label(data["name"], "name")
    label(data["source"], "source")
    if not isinstance(data["species"], dict) or not data["species"]:
        raise ValueError("species must be a nonempty mapping")
    for key, item in data["species"].items():
        label(key, "species ID")
        fields(item, ("atoms", "charge", "spin"))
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
    return data
