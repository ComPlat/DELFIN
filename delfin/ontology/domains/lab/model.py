"""The lab domain's classes, built from the core's PROV types.

Four classes, the acceptance's four kinds: a **Device** (something that can
be commanded and read), a **Channel** (one commandable/readable face of a
device, with its envelope), a **Sample** (what an experiment is about --
the lab's counterpart of the chemistry pack's Species), and a **Measurement**
(one reading of a channel over a sample, the counterpart of the chemistry
pack's Property). Like chemistry's, they are frozen dataclasses subclassing
:class:`delfin.ontology.core.prov.Entity`, so a lab record sits in the same
provenance graph as a computed one: a Measurement ``generated_by`` an
Activity, ``attributed_to`` a driver Agent.

The field names follow ``delfin/lab/manifest.py`` where the kernel already
names a concept (``level``, ``min``/``max``, ``safe_state``, ``stale_after_s``)
-- an ontology that renames what the kernel states forces every adapter to
translate, and a translation nobody checks is where two records start to
mean different things. Three deliberate departures, each because the ONTOLOGY
record answers a different question than the manifest row:

* the manifest's ``address``/``reads``/``writes`` driver plumbing is absent:
  the ontology describes what a run MEANs, not how to reach the wire. The
  kernel's manifest stays the source for driving; a duplicate of the address
  here would be a second thing to keep true.
* ``value`` on a Measurement is a plain number plus ``unit`` as the KERNEL's
  symbol, not a core Quantity, whenever the reading is in ``au`` (an
  arbitrary detector reading -- the core refuses the code; see
  :mod:`.units`). The pair (``value``, ``unit``) is still the shape a Quantity
  has, and for a unit the core knows, :meth:`Measurement.quantity` returns one.
* ``ok`` carries the kernel's verdict instead of being recomputed here: a rule
  re-deciding safety would be a second safety kernel, and the two disagreeing
  is the worst possible failure of a view layer.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Optional

from delfin.ontology.core.prov import Entity
from delfin.ontology.core.quantity import Quantity


@dataclass(frozen=True)
class Device(Entity):
    """A physical thing the lab can command: a pump, a bath, a reader.

    ``model``/``module`` identify what is bolted where, but as LABELS for a
    report, not as routing data -- the manifest is what the drivers read
    (see this module's docstring). ``safe_state`` is stated as text: what
    "safe" means for one device is driver-specific, and a dict copied from
    the manifest here would silently drift from it.
    """

    kind: str = "Device"
    label: str = ""
    #: The manifest module id this device belongs to (its rack/valve module).
    module: str = ""
    #: The device model as the manifest states it, for reporting only.
    model: str = ""
    #: One line: what the device parks at when the kernel disarms it.
    safe_state: str = ""
    #: A read older than this is reported stale, per the manifest's rule.
    stale_after_s: float = 0.0


@dataclass(frozen=True)
class Channel(Entity):
    """One commandable or readable face of a device, with its envelope.

    ``min``/``max``/``max_step`` carry the manifest's envelope so a report can
    show the limits a reading or setpoint was judged against; the kernel
    still OWNS the enforcement -- this is the record of what the envelope was,
    not a second check. ``level`` is the approval level name as the manifest
    spells it ("free", "confirmed", ...), for the same reason.
    """

    kind: str = "Channel"
    label: str = ""
    #: Id of the Device this is a face of.
    device: str = ""
    #: The kernel's unit symbol for this channel, or "" for a discrete/state
    #: channel. Stated as the kernel's symbol: an unknown symbol is the
    #: kernel's refusal to make, not this record's to guess.
    unit: str = ""
    #: The envelope the kernel judges setpoints against.
    min: Optional[float] = None
    max: Optional[float] = None
    max_step: Optional[float] = None
    #: The channel's own approval level, as the manifest spells it.
    level: str = "free"


@dataclass(frozen=True)
class Sample(Entity):
    """What a run is about: one batch, one fraction, one thing measured.

    The lab counterpart of the chemistry pack's Species: identity for
    matching is the ``identifiers`` field PROV records carry nowhere, so
    this stays with the free-text ``label`` plus an optional external id
    (an ELN sample key) in ``external_id`` -- the ELN is the identity
    authority for a lab sample, not this record.
    """

    kind: str = "Sample"
    label: str = ""
    #: An external registry id (Chemotion sample key, inventory code), empty
    #: when the sample exists only inside one run.
    external_id: str = ""
    #: What it is, in the words the operator used. Not for matching.
    description: str = ""


@dataclass(frozen=True)
class Measurement(Entity):
    """One reading: a value of one channel, of one sample, at one time.

    ``taken_at`` is an ISO-8601 string for the reason :class:`Activity`
    gives: a datetime that round-trips through JSON can change through a
    timezone conversion, and an empty string means "not recorded", never
    "now". ``ok`` is the KERNEL's verdict on the reading's plausibility and
    staleness at the time; the rule in :mod:`.rules` checks that the record
    STATES it, and does not second-guess what it states.
    """

    kind: str = "Measurement"
    label: str = ""
    #: Id of the Channel that produced the value.
    channel: str = ""
    #: Id of the Sample the reading belongs to, empty for a channel read
    #: that is about the apparatus itself (a bath temperature).
    sample: str = ""
    #: The reading as the driver stated it, in ``unit`` -- no conversion
    #: happens here, the Quantity rule (reproduce the printed number until
    #: somebody asks for another unit).
    value: float = 0.0
    #: The kernel's unit symbol the value is in ("" for a discrete state).
    unit: str = ""
    #: ISO-8601; "" means not recorded, and the rule reports that.
    taken_at: str = ""
    #: The safety kernel's verdict, carried, not recomputed.
    ok: bool = True

    def quantity(self) -> Quantity:
        """This reading as a core :class:`Quantity`.

        Raises the core's ``UnitError`` for a unit the core does not know --
        which includes ``au`` by decision (see :mod:`.units`): an arbitrary
        detector reading has no conversion to state, and a Quantity that
        cannot convert is a Quantity that misleads. Callers that only display
        readings use ``value``/``unit`` directly.
        """
        return Quantity(value=self.value, unit=self.unit)


#: What :class:`delfin.ontology.core.registry.Registry` registers, keyed by
#: kind name -- the same shape as the chemistry pack's mapping.
CLASSES = {
    "Device": Device,
    "Channel": Channel,
    "Sample": Sample,
    "Measurement": Measurement,
}
