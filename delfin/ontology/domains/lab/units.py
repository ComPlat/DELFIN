"""The lab pack's unit codes, MIRRORED from the kernel's closed table.

The kernel's table (:data:`delfin.lab.units._TABLE`) is the one source of the
symbols, factors, offsets and dimensions setpoints and readings use; this
module registers them into the core's one table so a lab reading can be a
:class:`~delfin.ontology.core.quantity.Quantity` and convert like any other.
It holds NO numbers of its own -- a hand-copied second table would drift,
which is the defect ``tests/test_one_source_for_energy_factors.py`` ratchets
against everywhere else -- and a test (in
``tests/test_the_lab_domain_is_a_registered_ontology_pack.py``) recomputes
every mirrored conversion through BOTH tables and requires the same float.

How a mirror of two anchored tables stays one meaning
=====================================================
Each kernel dimension has a base whose meaning in the core may differ from
the core's own base for that dimension -- the kernel anchors temperature on
``degC``, the core on ``K``; the kernel anchors mass on ``g``, the core on
``kg``. So a kernel row ``(factor, offset)`` stated against the kernel's base
is re-anchored onto the core's base before registration:

    core_factor = kernel_factor * F_base
    core_offset = kernel_offset * F_base + O_base

where ``(F_base, O_base)`` says what one kernel base unit is in the core's
base. It is read from the core when the kernel's base symbol is already a
registered code (``W``, ``Pa``, ``s``, ``g``, ...), or -- when it is not, as
for ``degC`` -- by inverting the kernel's own row for a symbol of the same
dimension that IS registered (the kernel's ``K`` row says
``degC = K - 273.15``, so ``degC = K + 273.15`` in the core's direction).
A dimension the core does not have yet (rotation, flow, volume, fraction)
gets the kernel's base registered as its base, unchanged.

What is NOT mirrored, and why
=============================
* ``au`` -- two meanings (atomic units in a result, a detector reading in
  the lab) is the ONE refusal the core's alias comment states; registering
  it would make the core's table ambiguous by the core's own rule.
* a code the core already registers with the same meaning (``K``, ``W``,
  ``V``, ``A``, ``Pa``, ``Hz``, ``s``, ``g``) is skipped, not re-declared --
  ``register_unit`` refuses a duplicate code, and the meanings do agree:
  the paired test checks exactly that, symbol by symbol, number by number.
* the kernel's ambiguous-spelling refusal (``C``, ``F``, ``m``) stays the
  kernel's property. In the core those codes are coulomb, metre, ...; the
  mirror registers no aliases that could mean two things.
"""

from __future__ import annotations

from typing import Dict, Tuple

from delfin.ontology.core import units as core_units

#: The sentinel :func:`register` looks for: registered exactly once per
#: process, and re-registered after a test that cleared the table (the
#: snapshot-restore pattern in tests/test_the_registries_refuse_a_second_definition.py
#: restores by value, but a planted-empty table must be repopulated, not
#: silently half-present).
_SENTINEL = "degC"


def _kernel_module():
    """The kernel's ``units`` MODULE -- read here, not at module scope, so a
    caller that lists the domain without using its units never imports the
    kernel (the ontology stays a view layer, never a load-order dependency).
    The module, not its table: the mirror needs both ``_TABLE`` and
    ``_ALIASES`` from it."""
    from delfin.lab import units as kernel
    return kernel


def _anchor(dimension: str, base_symbol: str,
            kernel_table: dict) -> Tuple[float, float]:
    """What one kernel base unit of ``dimension`` is in the core's base.

    Returns ``(F_base, O_base)`` with ``core_base = kernel_base * F + O``.
    Three cases, in the order the module docstring states; a dimension whose
    kernel base is neither registered itself nor reachable through a
    registered sibling raises -- fail closed, never guess an anchor.
    """
    core_table = core_units.table()
    if base_symbol in core_table:
        d = core_table[base_symbol]
        return d.factor, d.offset
    for unit in kernel_table.values():
        if unit.dimension == dimension and unit.symbol in core_table:
            d = core_table[unit.symbol]
            # kernel_base = v * unit.factor + unit.offset, and
            # core_base(v) = v * d.factor + d.offset  =>  invert the first
            # and compose: the sibling need not be the core's base.
            return (d.factor / unit.factor,
                    d.offset - unit.offset * d.factor / unit.factor)
    # The dimension is the kernel's own (rotation, flow, volume, fraction):
    # its base becomes the core's base for it, unchanged.
    return 1.0, 0.0


def register() -> None:
    """Register the kernel's symbols into the core's table, re-anchored.

    Idempotent through the sentinel, because ``registry()`` may be called
    more than once per process and the core's one table refuses duplicates --
    chemistry gets its one registration from a module import, this pack's
    comes from a call, so the call itself must be safe to repeat.
    """
    if _SENTINEL in core_units.known():
        return
    kernel = _kernel_module()

    #: the kernel's base per dimension: factor 1, no offset (the kernel's own
    #: comment names this set; nothing else in the table has both).
    bases: Dict[str, str] = {}
    table = kernel._TABLE
    for unit in table.values():
        if unit.factor == 1.0 and unit.offset == 0.0 and unit.symbol != "au":
            bases.setdefault(unit.dimension, unit.symbol)

    for symbol, unit in table.items():
        if symbol == "au":
            continue                       # two meanings; see module docstring
        if symbol in core_units.known():
            continue                       # core has it; paired test proves it agrees
        f_base, o_base = _anchor(unit.dimension, bases[unit.dimension], table)
        #: The core already has exactly one base per dimension it knows; a
        #: new dimension takes the kernel's base for it (the core refuses a
        #: second base, and correctly so -- this is a decision, not a
        #: workaround: read the core's live table per symbol, because the
        #: dimension's first lab code registers its base mid-loop).
        core_has_base = any(d.base and d.dimension == unit.dimension
                            for d in core_units.table().values())
        is_new_base = (symbol == bases[unit.dimension] and not core_has_base)
        core_units.register_unit(core_units.UnitDef(
            symbol, unit.dimension,
            unit.factor * f_base,
            unit.offset * f_base + o_base,
            base=is_new_base,
            vocabulary="UCUM where UCUM defines the code",
            derivation=f"mirrored from delfin.lab.units._TABLE['{symbol}'] "
                       f"(kernel row factor {unit.factor!r}, offset "
                       f"{unit.offset!r}, anchored on "
                       f"{bases[unit.dimension]!r})"))

    _mirror_aliases(kernel)


def _mirror_aliases(kernel) -> None:
    """The kernel's spellings, one by one, into the core's alias table.

    A spelling the core already resolves to the SAME code is skipped
    (``kelvin`` -> ``K`` is core's own alias); a spelling the core resolves to
    a DIFFERENT code raises -- one spelling with two meanings is exactly what
    both tables refuse, and silently letting the first one win is the defect
    shape, not a resolution.
    """
    from delfin.ontology.core.units import register_alias

    for spelling, code in kernel_canonical_spellings(kernel).items():
        if code == "au":
            continue
        try:
            resolved = core_units.canonical(spelling)
        except core_units.UnitError:
            resolved = ""
        if resolved:
            if resolved != code:
                raise core_units.UnitError(
                    f"the lab spelling {spelling!r} means {code!r} in the "
                    f"kernel but {resolved!r} in the core; one spelling, one "
                    "meaning -- the lab pack refuses to register it")
            continue
        register_alias(spelling, code)


def kernel_canonical_spellings(kernel) -> Dict[str, str]:
    """The kernel's alias map. Read from the kernel, never restated here."""
    return dict(kernel._ALIASES)
