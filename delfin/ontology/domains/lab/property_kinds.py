"""The property kinds a lab run produces, and what each is stated in.

The same contract the chemistry pack's kinds honour: each kind declares the
unit it is stated in, and :class:`~delfin.ontology.core.registry.PropertyKind`
derives the dimension from that unit -- so a kind can only be declared in a
code the core's table knows after :mod:`.units` has registered the kernel's
symbols. Two consequences worth stating:

* every unit here is a symbol ``delfin/lab/examples/demo_lab.yaml`` actually
  puts on a channel (degC, mL/min, W, %, rpm, min) -- a kind no channel can
  produce would describe a value no run can supply, the rule the chemistry
  pack's file states and this one keeps;
* there is no ``signal`` kind, because a detector reading is in ``au`` and
  ``au`` is the one symbol this pack refuses to register (two meanings; see
  :mod:`.units`). A reader who wants the kind must first give the detector a
  calibrated unit, which is the honest order of operations.
"""

from __future__ import annotations

from delfin.ontology.core.registry import PropertyKind

PROPERTY_KINDS = (
    PropertyKind(
        "temperature", "degC",
        "A temperature as the apparatus states it: a bath, a column, an "
        "ambient reading. The kernel's anchor, not the SI one -- the kernel "
        "and the operators work in degC, and the conversion to K is a call."),
    PropertyKind(
        "flow_rate", "mL/min",
        "A pump's flow: what the pump reports, not what a calibration later "
        "says it delivered (that correction is its own measurement)."),
    PropertyKind(
        "power", "W",
        "Electrical or heating power as the plug or module reads it."),
    PropertyKind(
        "rotation_rate", "rpm",
        "A stirrer's or spinner's rate."),
    PropertyKind(
        "fraction", "%",
        "A percentage the apparatus reports -- a yield computed by a module, "
        "a duty cycle, a saturation."),
    PropertyKind(
        "duration", "min",
        "A run or hold time as the operator set it. ``min`` is the kernel's "
        "minute, not the core's second -- a setpoint the lab states in "
        "minutes stays stated in minutes."),
)
