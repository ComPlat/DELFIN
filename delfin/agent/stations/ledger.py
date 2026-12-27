"""The persistent HARNESS JOB LEDGER and its record types (specialist frame S1).

The frame's guarantee: no number reaches an answer as a result unless the
harness itself read it from the output of a job the harness started, from
an input that matches an accepted spec. That needs records the specialist
cannot write or rewrite, which survive context compaction, a resume and a
crash. This module defines those records and their invariants.

Record types (frozen dataclasses, canonical JSON round trip)
-----------------------------------------------------------

``SpecAccepted``
    One accepted spec: ``spec_id``, ``spec_hash``, ``structure_hash``.
``JobStarted``
    A job the harness started from one accepted spec: ``job_id``,
    ``spec_hash``, ``input_hash``, ``work_dir``,
    ``work_dir_initial_listing_hash`` (the hash of an EMPTY listing: the
    harness creates the directory empty), ``command``.
``JobEnded``
    The job's end: ``job_id``, ``exit_code``, ``outputs`` (a mapping of
    relative path -> sha256 of the bytes the harness read back).
``Receipt``
    A number the harness READ from a finished job's output: ``receipt_id``,
    ``job_id``, ``artifact``, ``artifact_hash``, ``reader``, ``quantity``
    (the kind), ``species``, ``method``, ``value``, ``unit``,
    ``checks_ran``, ``checks_not_applicable``, ``meaning`` (always
    ``evidenced``).
``Refusal``
    Why a value was refused: ``subject_id``, ``reason_codes``,
    ``check_names``, ``artifact_id``. A Refusal has NO field that can hold
    the refused value -- no ``value``, no free text copied from the output
    (see :class:`Refusal`, whose ``__init__`` refuses an unknown keyword).

Binding as a hash chain
-----------------------

accepted spec -> executed input -> output is enforced by the invariants
below, checked BOTH when a record is appended and when the ledger is read
back:

* at most ONE ``JobStarted`` per ``spec_hash`` -- a second is refused;
* a ``JobStarted`` names a ``spec_hash`` that has a ``SpecAccepted``
  earlier in the chain;
* ``work_dir_initial_listing_hash`` equals the hash of an empty listing
  (:func:`empty_listing_hash`): the harness creates the directory empty;
* a ``JobEnded`` follows its ``JobStarted`` (one end per job, and no end
  for a job that never started);
* a ``Receipt`` names a job with a ``JobEnded`` record and one of that
  job's output hashes -- a number is evidenced only from an output the
  harness hashed;
* a ``Refusal`` names a subject that exists in the chain (a spec, job or
  receipt id already recorded).

Storage
-------

The ledger IS an append-only file written THROUGH
``audit_log.append(record, log_path=<ledger path>)`` and verified through
``audit_log.verify(<ledger path>)`` -- the existing keyed hash chain, head
file, flock and anchor; there is no second hash-chain implementation here.
A broken chain (an edited, removed or inserted line, a cut tail) makes
:meth:`Ledger.load` return an EMPTY, explicitly BROKEN ledger: nothing in
it counts as evidence (fail closed).

The ledger path is supplied by the caller (step S3 decides where; the
tests use a temporary directory). :meth:`Ledger.refuse_location` refuses a
path inside a given workspace root or matching given write globs, so the
module cannot be pointed at a location a specialist can write.
"""

from __future__ import annotations

import json
from dataclasses import dataclass, field as _dc_field, fields as _dc_fields
from pathlib import Path
from types import MappingProxyType
from typing import Any, Mapping, Optional

#: The meaning a Receipt carries: the harness itself read the value from a
#: finished job's output. There is no other meaning for a receipt.
RECEIPT_MEANING = "evidenced"

#: The version tag each record carries in the chain (decoded back to a
#: record class by :func:`record_from_dict`).
_KINDS = ("SpecAccepted", "JobStarted", "JobEnded", "Receipt", "Refusal")

#: What the harness's freshly created, empty work directory hashes to: the
#: sha256 of the canonical JSON of an empty listing (``{}``). Stated as a
#: function so the invariant compares against ONE value and no second
#: spelling can drift -- a caller cannot pass a listing hash of its own.
def empty_listing_hash() -> str:
    """The hash of an empty directory listing (the harness creates it empty)."""
    from ..change_journal import sha256_bytes
    return sha256_bytes(canonical_json({}).encode("utf-8"))


class LedgerError(ValueError):
    """A record refused by an invariant (or a path refused as a location)."""


def _frozen_map(value: Mapping[str, Any]) -> Mapping[str, Any]:
    return MappingProxyType({str(k): v for k, v in value.items()})


@dataclass(frozen=True)
class SpecAccepted:
    """One accepted spec: the root of a hash chain, accepted before any job."""

    spec_id: str
    spec_hash: str
    structure_hash: str

    kind = "SpecAccepted"

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "spec_id": self.spec_id,
                "spec_hash": self.spec_hash,
                "structure_hash": self.structure_hash}


@dataclass(frozen=True)
class JobStarted:
    """A job the harness started from an accepted spec."""

    job_id: str
    spec_hash: str
    input_hash: str
    work_dir: str
    work_dir_initial_listing_hash: str
    command: str

    kind = "JobStarted"

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "job_id": self.job_id,
                "spec_hash": self.spec_hash, "input_hash": self.input_hash,
                "work_dir": self.work_dir,
                "work_dir_initial_listing_hash":
                    self.work_dir_initial_listing_hash,
                "command": self.command}


@dataclass(frozen=True)
class JobEnded:
    """The end of a started job, with the sha256 of every output it left."""

    job_id: str
    exit_code: int
    outputs: Mapping[str, str] = _dc_field(
        default_factory=lambda: MappingProxyType({}))

    kind = "JobEnded"

    def __post_init__(self) -> None:
        if not isinstance(self.outputs, Mapping):
            raise LedgerError("outputs must be a mapping of relative path "
                              "to sha256")
        object.__setattr__(self, "outputs", _frozen_map(self.outputs))

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "job_id": self.job_id,
                "exit_code": self.exit_code,
                "outputs": dict(self.outputs)}


@dataclass(frozen=True)
class Receipt:
    """A number the harness READ from a finished job's output.

    ``meaning`` is always ``evidenced``; constructing one with another
    value raises -- the type carries the one meaning the frame gives a
    number that reached an answer.
    """

    receipt_id: str
    job_id: str
    artifact: str
    artifact_hash: str
    reader: str
    quantity: str
    species: str
    method: str
    value: float
    unit: str
    checks_ran: tuple[str, ...] = ()
    checks_not_applicable: tuple[tuple[str, str], ...] = ()
    meaning: str = RECEIPT_MEANING

    kind = "Receipt"

    def __post_init__(self) -> None:
        if self.meaning != RECEIPT_MEANING:
            raise LedgerError(
                f"a Receipt's meaning is always {RECEIPT_MEANING!r}, got "
                f"{self.meaning!r}")
        object.__setattr__(self, "checks_ran", tuple(self.checks_ran))
        object.__setattr__(self, "checks_not_applicable",
                           tuple(tuple(x) for x in self.checks_not_applicable))

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "receipt_id": self.receipt_id,
                "job_id": self.job_id, "artifact": self.artifact,
                "artifact_hash": self.artifact_hash,
                "reader": self.reader, "quantity": self.quantity,
                "species": self.species, "method": self.method,
                "value": self.value, "unit": self.unit,
                "checks_ran": list(self.checks_ran),
                "checks_not_applicable": [list(x) for x in
                                          self.checks_not_applicable],
                "meaning": self.meaning}


#: The fields a Refusal may carry. A Refusal has NO field that can hold the
#: refused value: no ``value``, no free text copied from the output (review
#: item (g)). Unknown keyword arguments are refused at construction.
_REFUSAL_FIELDS = frozenset({"subject_id", "reason_codes", "check_names",
                             "artifact_id"})


@dataclass(frozen=True, init=False)
class Refusal:
    """Why a value was refused -- and nothing that can hold the value."""

    subject_id: str
    reason_codes: tuple[str, ...]
    check_names: tuple[str, ...]
    artifact_id: str

    kind = "Refusal"

    def __init__(self, **kwargs: Any) -> None:
        extra = sorted(set(kwargs) - _REFUSAL_FIELDS)
        if extra:
            raise LedgerError(
                "a Refusal carries only " + ", ".join(sorted(_REFUSAL_FIELDS))
                + f"; refused keyword(s): {', '.join(extra)} (a refusal "
                  "cannot hold the refused value or free text from it)")
        for name in _REFUSAL_FIELDS:
            value = kwargs.get(name, ())
            if name in ("subject_id", "artifact_id"):
                object.__setattr__(self, name, str(value or ""))
            else:
                object.__setattr__(self, name,
                                   tuple(str(x) for x in (value or ())))

    def to_dict(self) -> dict[str, Any]:
        return {"kind": self.kind, "subject_id": self.subject_id,
                "reason_codes": list(self.reason_codes),
                "check_names": list(self.check_names),
                "artifact_id": self.artifact_id}


_RECORD_CLASSES = {
    "SpecAccepted": SpecAccepted,
    "JobStarted": JobStarted,
    "JobEnded": JobEnded,
    "Receipt": Receipt,
    "Refusal": Refusal,
}


def canonical_json(record: Any) -> str:
    """The canonical JSON text of a record (sorted keys, no spaces)."""
    data = record.to_dict() if hasattr(record, "to_dict") else record
    return json.dumps(data, sort_keys=True, separators=(",", ":"))


def record_from_dict(data: Mapping[str, Any]) -> Any:
    """Rebuild a record from its chain dict; unknown kinds raise."""
    kind = str(data.get("kind") or "")
    cls = _RECORD_CLASSES.get(kind)
    if cls is None:
        raise LedgerError(f"unknown ledger record kind {kind!r} "
                          f"(known: {', '.join(_KINDS)})")
    if cls is Refusal:
        return Refusal(
            subject_id=data.get("subject_id", ""),
            reason_codes=tuple(data.get("reason_codes", ()) or ()),
            check_names=tuple(data.get("check_names", ()) or ()),
            artifact_id=data.get("artifact_id", ""),
        )
    if cls is Receipt:
        return Receipt(
            receipt_id=str(data["receipt_id"]),
            job_id=str(data["job_id"]),
            artifact=str(data["artifact"]),
            artifact_hash=str(data["artifact_hash"]),
            reader=str(data["reader"]),
            quantity=str(data["quantity"]),
            species=str(data["species"]),
            method=str(data["method"]),
            value=float(data["value"]),
            unit=str(data["unit"]),
            checks_ran=tuple(data.get("checks_ran", ()) or ()),
            checks_not_applicable=tuple(
                tuple(x) for x in (data.get("checks_not_applicable", ())
                                   or ())),
            meaning=str(data.get("meaning", RECEIPT_MEANING)),
        )
    if cls is JobEnded:
        return JobEnded(
            job_id=str(data["job_id"]),
            exit_code=int(data["exit_code"]),
            outputs=dict(data.get("outputs", {}) or {}),
        )
    known = {f.name for f in _dc_fields(cls)}
    return cls(**{k: str(data[k]) for k in known if k in data})


def _invariant_errors(existing: list[dict], new: Any) -> list[str]:
    """Why ``new`` may not follow ``existing`` in the chain; [] = allowed.

    The same function runs on append and on load, so a ledger on disk that
    an older writer produced cannot read back as valid (both sides are
    judged by ONE rule).
    """
    kind = new.kind if hasattr(new, "kind") else str(new.get("kind") or "")
    if kind == "SpecAccepted":
        if new.spec_hash in {r.get("spec_hash") for r in existing
                             if r.get("kind") == "SpecAccepted"}:
            return [f"SpecAccepted: spec_hash {new.spec_hash!r} is already "
                    "accepted in this ledger (at most one accept per spec)"]
        return []
    if kind == "JobStarted":
        accepted = {r.get("spec_hash") for r in existing
                    if r.get("kind") == "SpecAccepted"}
        if new.spec_hash not in accepted:
            return [f"JobStarted: spec_hash {new.spec_hash!r} has no "
                    "SpecAccepted earlier in the chain"]
        for rec in existing:
            if rec.get("kind") == "JobStarted" \
                    and rec.get("spec_hash") == new.spec_hash:
                return [f"JobStarted: spec_hash {new.spec_hash!r} already "
                        "started a job (at most one JobStarted per "
                        "spec_hash)"]
        if new.work_dir_initial_listing_hash != empty_listing_hash():
            return ["JobStarted: work_dir_initial_listing_hash must equal "
                    "the hash of an empty listing "
                    f"({empty_listing_hash()}): the harness creates the "
                    "work directory empty"]
        return []
    if kind == "JobEnded":
        started = {r.get("job_id") for r in existing
                   if r.get("kind") == "JobStarted"}
        if new.job_id not in started:
            return [f"JobEnded: job_id {new.job_id!r} has no JobStarted "
                    "earlier in the chain"]
        if any(r.get("kind") == "JobEnded"
               and r.get("job_id") == new.job_id for r in existing):
            return [f"JobEnded: job_id {new.job_id!r} already ended "
                    "(at most one JobEnded per job)"]
        return []
    if kind == "Receipt":
        ended = {r.get("job_id"): r for r in existing
                 if r.get("kind") == "JobEnded"}
        end = ended.get(new.job_id)
        if end is None:
            return [f"Receipt: job_id {new.job_id!r} has no JobEnded record "
                    "earlier in the chain"]
        outputs = end.get("outputs") or {}
        if new.artifact_hash not in set(outputs.values()):
            return [f"Receipt: artifact_hash {new.artifact_hash!r} is not "
                    f"one of job {new.job_id!r}'s output hashes"]
        return []
    if kind == "Refusal":
        subjects = {r.get("spec_id") for r in existing
                    if r.get("kind") == "SpecAccepted"}
        subjects |= {r.get("job_id") for r in existing
                     if r.get("kind") in ("JobStarted", "JobEnded")}
        subjects |= {r.get("receipt_id") for r in existing
                     if r.get("kind") == "Receipt"}
        if new.subject_id not in subjects:
            return [f"Refusal: subject_id {new.subject_id!r} is not a "
                    "spec, job or receipt id earlier in the chain"]
        return []
    return [f"record: unknown kind {kind!r}"]


class Ledger:
    """The harness job ledger: an append-only, hash-chained file on disk.

    Construct with the caller's path (:meth:`Ledger` then :meth:`append`
    and :meth:`load`), or set :attr:`path` on the class/instance as the
    module-level helpers do. ``broken`` is True when the chain did not
    verify at load: such a ledger is empty and nothing in it counts.
    """

    def __init__(self, path: "str | Path") -> None:
        self.path = Path(path)
        self.records: list[Any] = []
        self.broken = False
        self.problems: list[dict] = []

    # -- location guard ---------------------------------------------------

    def refuse_location(self, *, workspace_root: "str | Path | None" = None,
                        write_globs: "Mapping[str, Any] | None" = None,
                        ) -> Optional[str]:
        """Why this ledger path may not be used, or None when it may.

        Refuses a path inside ``workspace_root`` (a specialist can write
        there) and one matching any of ``write_globs`` (the executor's own
        glob semantics, ``api_client._write_glob_regex``). The ledger lives
        outside every specialist's write scope.
        """
        from delfin.common.paths import is_within
        if workspace_root is not None:
            if is_within(self.path, workspace_root, include_root=True):
                return (f"ledger path {self.path} lies inside the workspace "
                        f"root {workspace_root}; the ledger lives outside "
                        "every specialist's write scope")
        if write_globs:
            try:
                from ..api_client import _write_glob_regex
            except Exception:  # fail closed: cannot check -> refuse
                return ("ledger location check could not load the executor's "
                        "glob matcher; the path is refused")
            rel = str(self.path)
            try:
                rel = self.path.resolve().relative_to(
                    Path(workspace_root).resolve()).as_posix() if (
                        workspace_root is not None) else rel
            except Exception:
                pass
            for g in write_globs:
                if _write_glob_regex(str(g)).fullmatch(rel) or \
                        _write_glob_regex(str(g)).fullmatch(
                            self.path.resolve().as_posix()):
                    return (f"ledger path {self.path} matches write glob "
                            f"{g!r}: a ledger a specialist can write is not "
                            "evidence")
        return None

    # -- write side -------------------------------------------------------

    def append(self, record: Any) -> None:
        """Validate ``record`` against the chain, then append it.

        Invariants are checked against the chain AS READ FROM DISK when the
        file exists (a second process may have appended since this object
        was built), so the append path and the load path judge the same
        record list. A record that breaks an invariant raises
        :class:`LedgerError` and is NOT written. The write goes through
        ``audit_log.append(record, log_path=...)`` -- the keyed chain.
        """
        from .. import audit_log
        existing = self._chain_from_disk()
        problems = _invariant_errors(existing, record)
        if problems:
            raise LedgerError("; ".join(problems))
        data = record.to_dict() if hasattr(record, "to_dict") else dict(record)
        audit_log.append(dict(data), log_path=self.path)
        self.records = existing + [data]
        self.broken = False
        self.problems = []

    def _chain_from_disk(self) -> list[dict]:
        """The chain as ``audit_log.verify`` sees it; raises if broken."""
        from .. import audit_log
        if not self.path.exists():
            return []
        report = audit_log.verify(self.path)
        if not report.get("ok"):
            self.broken = True
            self.problems = list(report.get("problems") or [])
            raise LedgerError(
                "the ledger chain on disk is broken, so an append cannot "
                "extend it: " + json.dumps(self.problems[:3]))
        records, _rep = audit_log._scan(self.path)
        return [r for r in records if isinstance(r, dict)]

    # -- read side --------------------------------------------------------

    @classmethod
    def load(cls, path: "str | Path") -> "Ledger":
        """Read the ledger back; empty and ``broken`` unless the chain holds.

        This is what lets the ledger survive compaction, a resume and a
        crash: it is re-read from disk, never rebuilt from a transcript.
        If ``audit_log.verify`` reports the chain not intact (an edited,
        removed or inserted line, a cut tail), the returned ledger is
        EMPTY and ``broken`` is True -- nothing in it counts as evidence.
        """
        from .. import audit_log
        ledger = cls(path)
        if not ledger.path.exists():
            return ledger
        report = audit_log.verify(ledger.path)
        if not report.get("ok"):
            ledger.broken = True
            ledger.problems = list(report.get("problems") or [])
            return ledger
        raw_records, _rep = audit_log._scan(ledger.path)
        chain: list[dict] = []
        parsed: list[Any] = []
        for raw in raw_records:
            if not isinstance(raw, dict):
                continue
            try:
                rec = record_from_dict(raw)
            except Exception as exc:      # an unreadable record voids the chain
                ledger.broken = True
                ledger.problems.append(
                    {"kind": "record", "detail": f"{type(exc).__name__}: "
                     f"{exc}"})
                ledger.records = []
                return ledger
            problems = _invariant_errors(chain, rec)
            if problems:
                ledger.broken = True
                ledger.problems.extend(
                    {"kind": "invariant", "detail": p} for p in problems)
                ledger.records = []
                return ledger
            chain.append(raw)
            parsed.append(rec)
        ledger.records = parsed
        return ledger

    def of_kind(self, kind: str) -> list[Any]:
        """The loaded records of one record kind."""
        return [r for r in self.records if getattr(r, "kind", "") == kind]


#: The record classes the ledger defines. A caller importing one of these
#: names gets the frozen dataclass; a caller reaching them through the
#: module name does not count as a product caller, so the names are listed
#: in tests/fixtures/unmounted_capabilities.txt (mounted by S3).
RECORD_CLASSES = _RECORD_CLASSES
