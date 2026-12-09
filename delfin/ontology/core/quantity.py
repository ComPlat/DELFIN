"""A number with its unit, its uncertainty, and the conditions it was measured under.

The rule from the draft's section 4 that this type makes unavoidable: *every
number carries a unit, and a comparison is only made between quantities of one
dimension*. A :class:`Quantity` therefore has no default unit and no bare
float form -- a plane ``float`` cannot be turned into a ``Quantity``, because
the unit would have to be invented.

Uncertainty is a separate axis from precision. A program prints a number to eight
decimals; that says nothing about how far it is from the truth. A prediction
whose accuracy against a benchmark is unknown states ``uncertainty=None``,
which the domain's uncertainty rule reports as a warning -- the draft's
requirement that a prediction states its uncertainty.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Any, Mapping, Optional

from . import units


@dataclass(frozen=True)
class Quantity:
    """A value in a unit, optionally with an uncertainty and its conditions.

    ``value`` is the number as the source states it, in ``unit`` -- no
    conversion happens here, so a value read out of a program's output stays
    the number the program printed until somebody asks for another unit with
    :meth:`to`. That keeps the number reproducible from the output.

    ``uncertainty`` is a standard uncertainty in the SAME unit and has no
    default: a caller that does not know it passes ``None`` and says so,
    rather than passing ``0.0``, which would claim certainty.

    ``conditions`` holds what the value depends on and is not part of it: the
    temperature a free energy was computed at, the solvent model, the
    reference electrode of a potential. Free-form on purpose -- the core
    cannot know which conditions a domain has -- but every entry is a string
    key to a JSON-serialisable value so that it round-trips.
    """

    value: float
    unit: str
    uncertainty: Optional[float] = None
    conditions: Mapping[str, Any] = None      # type: ignore[assignment]

    def __post_init__(self) -> None:
        if isinstance(self.value, bool) or not isinstance(self.value, (int, float)):
            raise units.UnitError(
                f"a quantity's value must be a number, got {type(self.value).__name__}")
        object.__setattr__(self, "value", float(self.value))
        # Refuses an unknown unit at construction time, not at report time:
        # a quantity that exists is one whose unit code is in the table.
        object.__setattr__(self, "unit", units.canonical(self.unit))
        if self.uncertainty is not None:
            if isinstance(self.uncertainty, bool) or not isinstance(
                    self.uncertainty, (int, float)):
                raise units.UnitError("an uncertainty must be a number or None")
            if self.uncertainty < 0:
                raise units.UnitError(
                    "an uncertainty is a magnitude and cannot be negative; "
                    "a signed deviation is a difference, not an uncertainty")
            object.__setattr__(self, "uncertainty", float(self.uncertainty))
        if self.conditions is None:
            object.__setattr__(self, "conditions", {})
        elif not isinstance(self.conditions, Mapping):
            raise units.UnitError("conditions must be a mapping")
        else:
            object.__setattr__(self, "conditions", dict(self.conditions))

    # -- conversion ---------------------------------------------------------

    def to(self, unit: str) -> "Quantity":
        """The same quantity expressed in ``unit``; refuses another dimension.

        The uncertainty is carried across with the value (and therefore scaled
        by the same factor), because it is stated in the value's unit.
        """
        converted = units.convert(self.value, self.unit, unit)
        unc = (None if self.uncertainty is None
               else units.convert_delta(self.uncertainty, self.unit, unit))
        return Quantity(converted, unit, unc, dict(self.conditions))

    def compatible_with(self, other: "Quantity") -> bool:
        """Whether the two can be compared at all (same dimension)."""
        return units.convertible(self.unit, other.unit)

    def equal_within(self, other: "Quantity", tolerance: Quantity) -> bool:
        """Whether ``other`` equals this quantity within a stated tolerance.

        The tolerance is a Quantity, not a bare float: "within 0.1" is
        meaningless without saying 0.1 of what, and that has been the bug.

        ``other`` is converted into THIS quantity's unit BEFORE the
        subtraction. Subtracting two numbers that are stated on different
        scales and converting the difference afterwards is a wrong answer that
        reads as a right one: 1 m and 1e9 nm are the same length, and the
        difference of the two raw numbers is about 1e9, which no tolerance in
        nm forgives. Measured on this module before this line existed (with a
        domain's energy units, the same arithmetic).
        """
        if not self.compatible_with(other):
            raise units.UnitError(
                f"{self.unit} and {other.unit} are different dimensions; "
                "they cannot be compared")
        if not tolerance.compatible_with(self):
            raise units.UnitError(
                f"the tolerance is in {tolerance.unit} and the quantity in "
                f"{self.unit}; a tolerance needs the quantity's dimension")
        other_value = units.convert(other.value, other.unit, self.unit)
        delta = abs(other_value - self.value)
        return delta <= abs(units.convert(tolerance.value, tolerance.unit,
                                          self.unit))

    # -- JSON ---------------------------------------------------------------

    def to_json(self) -> dict[str, Any]:
        """A JSON-ready dict; the shape the generated schema describes."""
        out: dict[str, Any] = {"value": self.value, "unit": self.unit}
        if self.uncertainty is not None:
            out["uncertainty"] = self.uncertainty
        if self.conditions:
            out["conditions"] = {str(k): v for k, v in self.conditions.items()}
        return out

    @classmethod
    def from_json(cls, data: Mapping[str, Any]) -> "Quantity":
        """The inverse of :meth:`to_json`; a missing unit is refused."""
        return cls(
            value=data["value"],
            unit=data["unit"],
            uncertainty=data.get("uncertainty"),
            conditions=data.get("conditions"),
        )


def quantity_schema() -> dict[str, Any]:
    """The JSON Schema of :class:`Quantity`, built from the unit registry NOW.

    A function, not a module-level constant, because the ``unit`` enum has to
    follow the registry: a constant computed at import time froze the list to
    whatever a domain had registered before ``quantity`` happened to be
    imported, so a materials pack importing the core first got a schema whose
    enum refused a unit registered later -- a schema that validated the wrong
    thing, silently.
    Called per schema derivation, it describes the table as it is.
    """
    return {
        "type": "object",
        "required": ["value", "unit"],
        "properties": {
            "value": {"type": "number"},
            "unit": {
                "type": "string",
                "enum": sorted(units.known()),
                "description": "a registered UCUM code; a domain adds its own "
                               "with Registry.register_unit",
            },
            "uncertainty": {"type": "number"},
            "conditions": {"type": "object"},
        },
        "additionalProperties": False,
    }
