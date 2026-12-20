"""The lab pack's consistency rules, in the same shape as chemistry's.

Two rules, both fail-closed like the chemistry pack's: a check that could not
look is an ERROR naming why, never a pass.

* **A measurement states when it was taken.** A reading without a timestamp
  cannot be placed against a recipe, a staleness window, or another reading;
  "the bath was at 80 degC" with no time is not a reproducible claim. The
  model allows ``taken_at == ""`` to mean *not recorded* (an Activity says
  the same), so the check belongs in a rule, where it reports, rather than in
  the constructor, where it would refuse a record a driver can legitimately
  produce and push callers to invent a time.
* **A measurement lies inside its channel's envelope.** The kernel enforces
  envelopes on SETPOINTS; a READING can legitimately leave one (a runaway),
  and a record of it is then exactly what a report must show -- but a
  measurement that names a channel whose envelope is known and does not
  contain the value, while carrying ``ok=True``, is two records about one
  event disagreeing, which is the defect shape every rule here guards.
  The channel is looked up in the ``context`` mapping (id -> record), the
  same hand-over the chemistry rules use; a measurement naming a channel the
  context does not hold is an ERROR because the rule could not look, not a
  pass because nothing was there to see.
"""

from __future__ import annotations

from typing import Any, Mapping, Optional

from delfin.ontology.core.rules import Rule, error, ok, warning

from .model import Channel, Measurement


def _channel_of(measurement: Measurement,
                context: Optional[Mapping[str, Any]]) -> Optional[Channel]:
    """The Channel a measurement names, when the context holds it."""
    if not context or not measurement.channel:
        return None
    found = context.get(measurement.channel)
    return found if isinstance(found, Channel) else None


def measurement_is_timed(measurement: Measurement, context=None):
    """A reading without a timestamp is reported, not defaulted to 'now'."""
    name = "rule_measurement_is_timed"
    if not isinstance(measurement, Measurement):
        return error(name, f"the subject is a {type(measurement).__name__}, "
                           "not a Measurement")
    if measurement.taken_at.strip():
        return ok(name, (("taken_at", measurement.taken_at),))
    return error(
        name,
        "the measurement records no time it was taken (taken_at is empty); a "
        "reading that cannot be placed in time cannot be checked against a "
        "staleness window or ordered against another reading",
        (("channel", measurement.channel), ("value", measurement.value)))


def measurement_within_channel_envelope(measurement: Measurement, context=None):
    """A reading outside its channel's stated envelope must not read as fine.

    Only the record's own claim is checked -- the envelope from the Channel
    record, the ``ok`` flag the kernel set. Nothing here re-runs the kernel.
    """
    name = "rule_measurement_within_channel_envelope"
    if not isinstance(measurement, Measurement):
        return error(name, f"the subject is a {type(measurement).__name__}, "
                           "not a Measurement")
    if not measurement.channel:
        return warning(name, "the measurement names no channel, so no "
                             "envelope can be checked against it",
                       (("value", measurement.value),))
    channel = _channel_of(measurement, context)
    if channel is None:
        return error(
            name,
            f"the measurement names channel {measurement.channel!r} but the "
            "context does not hold a Channel record for it; the rule could "
            "not look, which is not the same as the value being inside",
            (("channel", measurement.channel),))
    if channel.min is None and channel.max is None:
        return ok(name, (("channel", channel.id), ("envelope", "none"),))
    low = channel.min if channel.min is not None else float("-inf")
    high = channel.max if channel.max is not None else float("inf")
    inside = low <= measurement.value <= high
    if inside or not measurement.ok:
        # Either fine, or the kernel already said it was not: the record
        # agrees with itself, which is all a consistency rule may ask.
        return ok(name, (("channel", channel.id), ("inside", inside),
                         ("kernel_ok", measurement.ok)))
    return error(
        name,
        f"value {measurement.value!r} lies outside channel {channel.id!r}'s "
        f"envelope [{channel.min!r}, {channel.max!r}] while the record "
        "claims ok=True; the reading and its verdict disagree",
        (("channel", channel.id), ("value", measurement.value),
         ("min", channel.min), ("max", channel.max)))


#: Every consistency rule this domain contributes to its registry.
LAB_RULES = (
    Rule(
        name="rule_measurement_is_timed",
        applies_to="Measurement",
        check=measurement_is_timed,
        description="A measurement states the time it was taken.",
        source="delfin/ontology/core/prov.py: empty time means not recorded, "
               "never 'now' (the Activity rule, applied to readings)"),
    Rule(
        name="rule_measurement_within_channel_envelope",
        applies_to="Measurement",
        check=measurement_within_channel_envelope,
        description="A reading outside its channel's envelope does not read "
                    "as ok.",
        source="delfin/lab/manifest.py Channel envelope (min/max/max_step)"),
)
