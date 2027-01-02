"""What the ELN really answers: a probe, and the captures that verify a shape.

Input: a client (:class:`delfin.lab.eln_api.Client`) and a directory. Output:
one JSON fixture per request SHAPE, plus one record of the run.

WHY THIS EXISTS. :data:`delfin.lab.eln_api.UNVERIFIED` names the request and
answer shapes that were NOT established from the API's source: the attributes
a reaction create requires, the container nesting a fresh sample needs, the
body that maps uploaded keys onto an element. Every one of them was, until
this module, a shape DELFIN wrote on faith. A guess that happens to be
accepted is indistinguishable from a wrong one until a person looks at the
created element, and "it must have worked because no error came back" is how
a wrong body reaches a real collection.

So a shape is verified by exactly one thing: a capture of what a real
instance answered. :func:`verified` reads those captures; the writer
(:func:`delfin.lab.eln_write.create_draft`) refuses to SEND a body whose
shape has no capture. Nothing here decides anything from a promise -- a
capture whose integrity check fails, whose status was an error, or whose
answer carries no body verifies nothing.

WHAT A CAPTURE HOLDS, and why that is the redaction. A :func:`shape_of`
descriptor keeps KEYS, TYPES, string LENGTHS and list COUNTS. No string
VALUE is ever recorded, no header value but the server's own version string,
and no credential is written at all. A token, an e-mail address or a person's
name in an answer therefore cannot reach a fixture: there is no slot for a
value to travel in. Free text that does have to be kept -- the server's error
sentence, its version -- goes through :func:`scrub` first, and
:func:`_refuse_to_leak` is the last gate: a record that still contains a
credential, the person's name or an e-mail is NOT written, it is an error.
The scan is the guard against a later change that starts recording values.

WHAT THE PROBE DOES ON A REAL INSTANCE. Reads by default (collections and
three searches). Creates only when the caller passed ``allow_writes`` AND a
``confirm`` callable answered True for the base URL -- the command line
(:func:`delfin.lab.eln_cli.main`) makes that the person typing the address of
their test instance. Everything it creates is created inside a collection it
creates itself, named :data:`PROBE_LABEL_PREFIX` + the date, and listed in
the capture; each element is deleted again where the API has a delete route
for it, and whatever could not be removed is listed by name in the record and
printed. An attachment has no delete route read from the source, so it is
listed there rather than claimed removed.

WHAT THIS IS NOT. It is not a permission boundary against the local account:
a capture directory is installation state, readable by whatever runs as that
user. The protection on a real write is still the person's approval per
request (:mod:`delfin.lab.eln_write`); a capture only decides whether DELFIN
knows the shape well enough to offer the request at all.
"""

from __future__ import annotations

import hashlib
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Callable, Optional

from . import eln_api

#: The capture format these files carry. A reader refuses an older one
#: rather than guessing which fields it lacked.
FORMAT = "delfin.lab.eln_capture/1"

#: One shape's fixture.
SHAPE_FORMAT = "delfin.lab.eln_capture.shape/1"

#: The environment variable that points at capture directories (``os.pathsep``
#: separates several). Without it, the lab directory's :data:`CAPTURE_DIRNAME`
#: is read -- the same place the command line writes to by default.
CAPTURE_ENV = "DELFIN_ELN_CAPTURE"

#: The subdirectory of the lab directory that holds captures.
CAPTURE_DIRNAME = "eln_captures"

#: The probe's own collection is named this plus the date, so a person can
#: find (and delete) anything a probe left behind.
PROBE_LABEL_PREFIX = "delfin-probe-"

#: The shapes the probe can establish at a real instance, and the request it
#: makes for each. The keys ARE :data:`delfin.lab.eln_api.UNVERIFIED`'s keys:
#: one vocabulary, so "verified" cannot be true of a shape nobody named.
SHAPE_ROUTES = {
    "reaction.create": ("POST", "/api/v1/reactions"),
    "sample.create": ("POST", "/api/v1/samples"),
    "attachment.attach": ("PUT", "/api/v1/containers/container"),
    "sample.update": ("PUT", "/api/v1/samples/:id"),
    "reaction.update": ("PUT", "/api/v1/reactions/:id"),
    "research_plan.create": ("POST", "/api/v1/research_plans"),
    "research_plan.update": ("PUT", "/api/v1/research_plans/:id"),
    "collection.create": ("POST", "/api/v1/collections"),
    "collection.add": ("POST", "/api/v1/collection_elements"),
    "collection.remove": ("DELETE", "/api/v1/collection_elements/:id"),
    "wellplate.create": ("POST", "/api/v1/wellplates"),
    "wellplate.update": ("PUT", "/api/v1/wellplates/:id"),
    "wellplate.resize": ("PUT", "/api/v1/wellplates/resize/:id"),
    "screen.create": ("POST", "/api/v1/screens"),
    "screen.update": ("PUT", "/api/v1/screens/:id"),
    "cell_line.create": ("POST", "/api/v1/cell_lines"),
    "cell_line.update": ("PUT", "/api/v1/cell_lines"),
    "device_description.create": ("POST", "/api/v1/device_descriptions"),
    "device_description.update": ("PUT", "/api/v1/device_descriptions/:id"),
    "vessel.create": ("POST", "/api/v1/vessels/instances/create"),
    "vessel.update": ("PUT", "/api/v1/vessels/:id"),
    "macromolecule_sample.create": (
        "POST", "/api/v1/sequence_based_macromolecule_samples"),
    "macromolecule_sample.update": (
        "PUT", "/api/v1/sequence_based_macromolecule_samples/:id"),
    "generic_element.create": ("POST", "/api/v1/generic_elements"),
    "generic_element.update": ("PUT", "/api/v1/generic_elements/:id"),
    "reaction.variations": ("PUT", "/api/v1/reactions/:id"),
    "literature.add": ("POST", "/api/v1/literatures"),
    "report.create": ("POST", "/api/v1/reports"),
}

#: The one shape whose success has no body (``status 204; body false``).
NO_BODY = ("collection.remove",)

#: The read shapes a capture always establishes: what the list endpoints
#: answer today. Not gated (a read needs no shape), recorded so an operator
#: sees the server's real answer next to the shapes that ARE gated.
#: ``optional`` marks a route a server VERSION may not serve: the shape is
#: still asked for and still recorded, but a 404 is filed as "route absent on
#: this server" rather than as a shape that failed. ``research_plans`` has no
#: search namespace in the API source (``search_api.rb`` declares samples,
#: reactions, wellplates, screens, cell_lines and the macromolecule/device
#: ones, and no research_plans), which is what a probe measured as a 404 on
#: 2026-12-09 -- an absence to report, not a defect to fail the run on.
READ_SHAPES = {
    "collections.list": ("GET", "/api/v1/collections"),
    "samples.search": ("POST", "/api/v1/search/samples"),
    "reactions.search": ("POST", "/api/v1/search/reactions"),
    "research_plans.search": ("POST", "/api/v1/search/research_plans"),
}

#: The read shapes a server may answer 404 for, with the reason recorded
#: instead of a failure. A shape listed here is still measured; only its
#: 404 stops being counted against the run.
ROUTE_ABSENT_OK = {
    "research_plans.search": "this server version serves no research-plan "
                            "search route (search_api.rb declares no "
                            "research_plans namespace)",
}

#: The search body the probe reads with. It is built by
#: :func:`delfin.lab.eln_api.search_body` -- the SAME builder ``eln_find``
#: and ``Client.search`` use -- so the probe can never again send a body the
#: route refuses: a probe that sent only ``{page, per_page}`` was answered
#: 400 'selection is missing, collection_id is missing' and verified nothing.
#: The page size stays small: the probe reads one page to establish a shape.
_SEARCH_PER_PAGE = 5

#: Deepest nesting a shape descriptor walks. A Chemotion container tree is
#: deeper than this in principle and cyclic in practice (a container's
#: children are containers); the cap is what keeps a descriptor finite.
_MAX_DEPTH = 12

#: The attachment the probe uploads when it establishes ``attachment.attach``.
#: Small, fixed bytes: a capture must not depend on a file on this machine.
PROBE_UPLOAD = b"delfin eln probe\n"
PROBE_UPLOAD_NAME = "delfin_probe.txt"

#: Every field the everyday tool can send, so that one capture covers them.
PROBE_SAMPLE = {
    "smiles": "CCO", "amount": "250 mg", "real_amount": "251 mg",
    "description": "delfin probe", "external_label": "probe",
    "location": "probe", "purity": "98 %", "density": 0.789,
    "molarity": "1 M", "solvent": "Water", "dry_solvent": False,
    "boiling_point": [78, 79], "melting_point": [-115, -114],
    "cas": "64-17-5", "top_secret": False}
PROBE_REACTION = {
    "status": "Planned", "description": "delfin probe",
    "observation": "delfin probe", "conditions": "probe",
    "temperature": "80 °C", "duration": "16 h", "start": "2026-01-01 08:00",
    "stop": "2026-01-02 00:00", "purification": ["TLC"],
    "tlc_solvents": "probe", "tlc_description": "probe", "rf_value": "0.5",
    "rxno": ""}

#: Patterns scrubbed out of free text. A token, a JWT and an e-mail address.
_SCRUB_PATTERNS = (
    re.compile(r"chemtoken[_-]?[A-Za-z0-9_\-]{4,}"),
    re.compile(r"eyJ[A-Za-z0-9_\-\.]{10,}"),
    re.compile(r"[A-Za-z0-9._%+\-]+@[A-Za-z0-9.\-]+\.[A-Za-z]{2,}"),
)

_REDACTED = "<redacted>"


# ---------------------------------------------------------------------------
# Shapes
# ---------------------------------------------------------------------------

def shape_of(value: Any, depth: int = 0) -> dict:
    """A descriptor of ``value``: keys, types, string lengths, list counts.

    No string VALUE is recorded. A dict becomes ``{"object": {key: shape}}``
    with sorted keys, a list ``{"array": {"n": len, "of": <first element>}}``
    (a list is described by its length and the shape of its first element:
    one rule, so two captures of the same route compare equal), a string
    ``{"type": "string", "len": n}``, a number/bool/null ``{"type": ...}``.

    ``depth`` caps the walk at :data:`_MAX_DEPTH`; deeper nesting is recorded
    as ``{"type": "deeper"}`` rather than followed, because a container tree
    can be cyclic.
    """
    if depth > _MAX_DEPTH:
        return {"type": "deeper"}
    if isinstance(value, dict):
        return {"object": {str(k): shape_of(v, depth + 1)
                           for k, v in sorted(value.items(), key=lambda kv: str(kv[0]))}}
    if isinstance(value, (list, tuple)):
        items = list(value)
        return {"array": {"n": len(items),
                          "of": shape_of(items[0], depth + 1) if items
                          else None}}
    if isinstance(value, bool):
        return {"type": "boolean"}
    if isinstance(value, (int, float)):
        return {"type": "number"}
    if isinstance(value, str):
        return {"type": "string", "len": len(value)}
    if value is None:
        return {"type": "null"}
    return {"type": type(value).__name__}


def keys_of(shape: dict) -> list:
    """The top-level keys a shape descriptor lists, for a one-line report."""
    return sorted((shape or {}).get("object") or {})


# ---------------------------------------------------------------------------
# Redaction
# ---------------------------------------------------------------------------

#: A needle at least this long is a credential and is matched anywhere; a
#: shorter one is a person's name and is matched as a whole word only -- a
#: person called "per" or "sam" must not match ``per_page`` or ``samples``.
_CREDENTIAL_LEN = 16


def _word(needle: str) -> "re.Pattern[str]":
    return re.compile(rf"(?<![A-Za-z0-9]){re.escape(needle)}(?![A-Za-z0-9])",
                      re.IGNORECASE)


def _values(obj: Any):
    """Every string leaf of ``obj`` -- dictionary KEYS are not values."""
    if isinstance(obj, dict):
        for value in obj.values():
            yield from _values(value)
    elif isinstance(obj, (list, tuple)):
        for value in obj:
            yield from _values(value)
    elif obj is not None:
        yield str(obj)


def scrub(text: Any, secrets: Any = ()) -> str:
    """``text`` with every credential, the person's name and e-mail removed.

    The VALUE-level redaction is :func:`shape_of` (it records no value at
    all). This is for the free text that has to be kept -- the server's error
    sentence, its version string -- where a name arrives inside a sentence no
    descriptor can take apart.
    """
    out = str(text or "")
    for secret in secrets or ():
        needle = str(secret or "")
        if len(needle) >= _CREDENTIAL_LEN:
            out = out.replace(needle, _REDACTED)
        elif len(needle) >= 3:
            out = _word(needle).sub(_REDACTED, out)
    for pattern in _SCRUB_PATTERNS:
        out = pattern.sub(_REDACTED, out)
    return out


def _secrets_of(client: "eln_api.Client") -> list:
    """The strings that must never appear in a capture, for :func:`scrub`.

    The client's own token (the one string this module must never write) and
    the person's name. Read here rather than passed in so every capture path
    gets the same list.
    """
    found: list = []
    try:
        found.append(client.token())
    except Exception:                                   # noqa: BLE001
        pass                                            # no credential: no needle
    try:
        from . import store
        person = store.person()
        # A shared account named after the program: that word is in every
        # record this module writes and names nobody.
        if person.lower() != "delfin":
            found.append(person)
    except Exception:                                   # noqa: BLE001
        pass
    return [s for s in found if s]


def _refuse_to_leak(record: Any, secrets: Any = ()) -> None:
    """Raise if ``record``'s JSON still carries a secret. The last gate.

    Called on the exact text :func:`_write` is about to put on disk. It does
    not repair: a record that reached this point with a credential in it is a
    bug in what was recorded, and a silently repaired fixture would hide it.
    """
    text = json.dumps(record, sort_keys=True, default=str)
    values = "\n".join(_values(record))
    for secret in secrets or ():
        needle = str(secret or "")
        if len(needle) >= _CREDENTIAL_LEN:
            hit = needle in text
        else:
            hit = len(needle) >= 3 and bool(_word(needle).search(values))
        if hit:
            raise RuntimeError(
                "refusing to write an ELN capture that would contain a "
                "credential or a person's name")
    for pattern in _SCRUB_PATTERNS:
        if pattern.search(text):
            raise RuntimeError(
                "refusing to write an ELN capture that would contain a "
                "token or an e-mail address")


# ---------------------------------------------------------------------------
# Capture directories, and reading a verified shape back
# ---------------------------------------------------------------------------

def capture_dirs() -> list:
    """Where captures are read from: the environment, else the lab directory.

    ``DELFIN_ELN_CAPTURE`` is the per-installation (or per-test) override;
    ``os.pathsep`` separates more than one. Without it the lab directory's
    :data:`CAPTURE_DIRNAME` is used -- the default destination of
    ``delfin-agent eln probe --capture`` when a person omits nothing.
    """
    env = os.environ.get(CAPTURE_ENV, "").strip()
    if env:
        return [Path(part).expanduser()
                for part in env.split(os.pathsep) if part.strip()]
    try:
        from . import store
        return [store.lab_dir() / CAPTURE_DIRNAME]
    except Exception:                                   # noqa: BLE001
        return []


def default_capture_dir() -> Path:
    """The directory a probe run writes to when the person names none."""
    dirs = capture_dirs()
    return dirs[0] if dirs else Path.cwd() / CAPTURE_DIRNAME


def _canonical(record: dict) -> str:
    return json.dumps({k: v for k, v in record.items() if k != "sha256"},
                      sort_keys=True, separators=(",", ":"), default=str)


def _digest(record: dict) -> str:
    return hashlib.sha256(_canonical(record).encode("utf-8")).hexdigest()


def _record_ok(record: Any) -> tuple:
    """``(ok, why)`` for one loaded fixture: intact, successful, and shaped."""
    if not isinstance(record, dict):
        return False, "not a capture record"
    if record.get("format") != SHAPE_FORMAT:
        return False, f"format {record.get('format')!r} is not {SHAPE_FORMAT}"
    if record.get("verified") is not True:
        return False, "the probe recorded this shape as NOT established"
    status = record.get("status")
    if not isinstance(status, int) or status >= 400:
        return False, f"the server answered {status}, not a success"
    response = record.get("response")
    if status == 204 and record.get("shape") in NO_BODY:
        pass
    elif not isinstance(response, dict) or "object" not in response:
        return False, "the answer carried no object body to describe"
    if record.get("sha256") != _digest(record):
        return False, "the fixture's sha256 does not cover its own content"
    return True, ""


def _fixtures(dirs: Any = None) -> list:
    """Every fixture file in ``dirs``, newest first."""
    found: list = []
    for directory in (dirs if dirs is not None else capture_dirs()):
        try:
            paths = sorted(Path(directory).glob("*.json"))
        except OSError:
            continue
        found.extend(paths)
    found.sort(key=lambda p: (p.name,), reverse=True)
    return found


def verified(shape: str, dirs: Any = None) -> Optional[dict]:
    """The newest capture of ``shape`` when it verifies the shape, else None.

    Only the NEWEST readable fixture of a shape is asked: when the server
    starts refusing a shape (a newer probe recorded a 422), an older passing
    capture must not keep the gate open. A fixture whose recorded ``shape``
    is not the one its file name says is refused, so a file cannot be
    renamed into another shape's evidence.

    ``request_keys`` are the top-level body keys the capture SENT: a write
    may carry only those (:func:`delfin.lab.eln_write._unverified`), because
    a key no capture sent is a request shape nobody established.

    A capture is not tied to the instance it was taken on: a shape probed on
    a test instance verifies the same shape against the production instance
    of the same ELN, which is the intended use (probe where nothing breaks).
    Every send still needs a person's approval of the exact request.
    """
    wanted = str(shape or "").strip()
    if not wanted:
        return None
    for path in _fixtures(dirs):
        if not path.name.endswith(f".{wanted}.json"):
            continue
        try:
            record = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            continue
        ok, _why = _record_ok(record)
        if not ok or record.get("shape") != wanted:
            return None
        return {"shape": wanted, "date": str(record.get("date") or ""),
                "server_version": str(record.get("server_version") or ""),
                "path": str(path),
                "request_keys": keys_of(record.get("request") or {}),
                "response_keys": keys_of(record.get("response") or {})}
    return None


def status(dirs: Any = None) -> dict:
    """One row per shape in :data:`delfin.lab.eln_api.UNVERIFIED`.

    ``{"shape": {"verified": bool, "date": ..., "server_version": ...,
    "reason": <the UNVERIFIED text>, "why_not": <why the best fixture was
    refused, or "">}}``. This is what a refusal quotes, so a person reads
    which shape is missing and what the capture said about it.
    """
    out: dict = {}
    for shape, reason in sorted(eln_api.UNVERIFIED.items()):
        row = {"verified": False, "date": "", "server_version": "",
               "reason": reason, "why_not": ""}
        got = verified(shape, dirs)
        if got is not None:
            row.update({"verified": True, "date": got["date"],
                        "server_version": got["server_version"]})
            out[shape] = row
            continue
        # Why not: the newest fixture for THIS shape, if there was one.
        for path in _fixtures(dirs):
            if not path.name.endswith(f".{shape}.json"):
                continue
            try:
                record = json.loads(path.read_text(encoding="utf-8"))
            except (OSError, ValueError):
                row["why_not"] = f"{path.name}: not readable"
            else:
                why = _record_ok(record)[1]
                if not why and record.get("shape") != shape:
                    why = (f"it records the shape {record.get('shape')!r}, "
                           f"not {shape!r}")
                row["why_not"] = f"{path.name}: {why}"
            break
        out[shape] = row
    return out


def unverified_reason(shape: str, dirs: Any = None) -> str:
    """One sentence naming what is missing for ``shape``, for a refusal."""
    row = status(dirs).get(str(shape or ""))
    if row is None:
        return (f"{shape!r} is not a shape the probe establishes; it is not "
                f"in eln_api.UNVERIFIED either, so nothing refused it")
    if row["verified"]:
        return ""
    why = f" (last fixture: {row['why_not']})" if row["why_not"] else ""
    return (f"the {shape} request shape has never been captured from an "
            f"instance: {row['reason']}{why}")


# ---------------------------------------------------------------------------
# Writing a capture
# ---------------------------------------------------------------------------

def _utcnow() -> datetime:
    return datetime.now(timezone.utc)


def _write(path: Path, record: dict, secrets: Any = ()) -> Path:
    """Put one record on disk, after :func:`_refuse_to_leak` has allowed it."""
    _refuse_to_leak(record, secrets)
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(record, indent=1, sort_keys=True,
                               default=str) + "\n", encoding="utf-8")
    return path


def _server_version(headers: Any, secrets: Any = ()) -> tuple:
    """``(version, source)``: what the server says about itself, scrubbed.

    A capture records the server's version when the server states one, and
    says so plainly when it does not -- a version taken from a guess would
    make two captures from different servers look comparable.
    """
    got = ""
    if isinstance(headers, dict):
        for key, value in (headers or {}).items():
            if str(key).lower() == "server" and value:
                got = scrub(value, secrets)[:80]
                break
    return (got, "the server's Server header" if got
            else "the server stated no version")


class _Run:
    """One probe run: the calls made, the files written, what is left over."""

    def __init__(self, client: "eln_api.Client", capture_dir: Path,
                 *, allow_writes: bool, confirm: Optional[Callable],
                 now: datetime) -> None:
        self.client = client
        self.dir = Path(capture_dir)
        self.secrets = _secrets_of(client)
        self.stamp = now.strftime("%Y%m%dT%H%M%SZ")
        self.date = now.replace(microsecond=0).isoformat()
        self.allow_writes = bool(allow_writes)
        self.confirm = confirm
        self.record = {
            "format": FORMAT,
            "captured": self.date,
            "base_url": eln_api.display_url(client.base_url),
            "server_version": "",
            "version_source": "",
            "writes_allowed": self.allow_writes,
            "confirmed": False,
            "probe_collection": "",
            "calls": [],
            "created": [],
            "removed": [],
            "not_removed": [],
            "shapes": {},
        }

    # -- one request ------------------------------------------------------

    def call(self, method: str, path: str, *, shape: str = "",
             body: Any = None, as_person: bool = False,
             form: Optional[dict] = None, files: Any = ()) -> Any:
        """Send one request, record its shape, and return the parsed answer.

        A :class:`delfin.lab.eln_api.ClientError` is a MEASUREMENT here, not
        a failure: the server's refusal is what the probe came to learn. It
        is recorded (status + scrubbed sentence) and ``None`` is returned, so
        the run continues to the next call.
        """
        entry = {"method": method, "path": path, "shape": shape,
                 "request": shape_of(body) if body is not None else None,
                 "status": None, "detail": ""}
        status_code: Optional[int] = None
        parsed: Any = None
        detail = ""
        headers: Any = {}
        try:
            if as_person:
                answer = self.client.send_as_person(method, path, body=body,
                                                    form=form, files=files)
                status_code, parsed, headers = answer.status, answer.body, \
                    answer.headers
            else:
                answer = self.client._send(method, path, body=body)  # noqa: SLF001
                status_code, parsed, headers = answer.status, answer.body, \
                    answer.headers
        except eln_api.ClientError as exc:
            status_code = exc.status
            detail = scrub(exc.detail or str(exc), self.secrets)
            parsed = None
        entry["status"] = status_code
        entry["detail"] = detail
        entry["response"] = shape_of(parsed) if parsed is not None else None
        if not self.record["server_version"] and headers:
            version, source = _server_version(dict(headers or {}), self.secrets)
            self.record["server_version"] = version
            self.record["version_source"] = source
        self.record["calls"].append(entry)
        if shape:
            self._write_shape(shape, entry)
        return parsed

    def _write_shape(self, shape: str, entry: dict) -> None:
        body = entry.get("response")
        status = entry.get("status")
        # A 404 on a route this server version does not serve is an ABSENCE,
        # not a failed shape: it is recorded with the reason, and the run's
        # exit code does not count it (eln_cli reads ``absent`` from here).
        absent = ""
        if status == 404 and shape in ROUTE_ABSENT_OK:
            absent = f"route absent on this server: {ROUTE_ABSENT_OK[shape]}"
        record = {
            "format": SHAPE_FORMAT,
            "shape": shape,
            "verified": bool(status is not None
                             and status < 400
                             and ((isinstance(body, dict) and "object" in body)
                                  or (status == 204 and shape in NO_BODY))),
            "absent": absent,
            "date": self.date,
            "server_version": self.record["server_version"],
            "version_source": self.record["version_source"],
            "base_url": self.record["base_url"],
            "method": entry["method"],
            "path": entry["path"],
            "request": entry.get("request"),
            "status": status,
            "response": body,
            "detail": entry.get("detail") or "",
            "probe": f"{self.stamp}.capture.json",
        }
        record["sha256"] = _digest(record)
        path = _write(self.dir / f"{self.stamp}.{shape}.json", record,
                      self.secrets)
        self.record["shapes"][shape] = {
            "verified": record["verified"], "status": status,
            "absent": absent,
            "file": path.name, "response_keys": keys_of(body or {}),
        }

    def created(self, what: str, element_id: Any, note: str = "") -> None:
        self.record["created"].append(
            {"what": what, "id": element_id, "note": note})

    def removed(self, what: str, element_id: Any) -> None:
        self.record["removed"].append({"what": what, "id": element_id})

    def not_removed(self, what: str, element_id: Any, why: str) -> None:
        self.record["not_removed"].append(
            {"what": what, "id": element_id, "why": why})


# ---------------------------------------------------------------------------
# The probe
# ---------------------------------------------------------------------------

def run(client: "eln_api.Client", capture_dir: Any, *,
        allow_writes: bool = False,
        confirm: Optional[Callable[[str], bool]] = None,
        now: Optional[datetime] = None) -> dict:
    """Probe ``client`` and write the captures under ``capture_dir``.

    Reads always: the collection list and one search per element. Writes only
    when ``allow_writes`` is True AND ``confirm(base_url)`` answers True --
    the confirmation is asked BEFORE the first request, and its refusal is
    recorded, not raised, so a person who says no still gets the read
    capture. Returns the run record (also written as ``<stamp>.capture.json``).
    """
    run_ = _Run(client, capture_dir, allow_writes=allow_writes,
                confirm=confirm, now=now or _utcnow())
    display = run_.record["base_url"]

    # The confirmation is asked BEFORE the first request, as the docstring of
    # this function promises; the create phase then owns one collection the
    # reads are scoped to.
    wants_writes = bool(allow_writes) and bool(confirm) and \
        bool(confirm(display))
    run_.record["confirmed"] = wants_writes

    collection_id = _probe_collection(run_) if wants_writes else None
    # A search body carries a collection (``search_api.rb`` requires it), so
    # the probe searches inside the collection it just made; a read-only run
    # makes none and searches the first collection the account owns, which
    # the listing below answers. Either way the body comes from
    # :func:`delfin.lab.eln_api.search_body`.
    scope = collection_id
    for shape, (method, path) in sorted(READ_SHAPES.items()):
        body = (eln_api.search_body(collection_id=scope, page=1,
                                    per_page=_SEARCH_PER_PAGE)
                if path.startswith("/api/v1/search/") else None)
        answer = run_.call(method, path, shape=shape, body=body)
        if scope is None and shape == "collections.list":
            scope = _first_own_id(answer)

    failed: Optional[BaseException] = None
    if collection_id is not None:
        try:
            _probe_writes(run_, collection_id)
        except Exception as exc:                        # noqa: BLE001
            failed = exc
            run_.record["error"] = scrub(f"{type(exc).__name__}: {exc}",
                                         run_.secrets)

    try:
        path = _write(run_.dir / f"{run_.stamp}.capture.json", run_.record,
                      run_.secrets)
    except Exception:
        # The record itself could not be written: what was created and what
        # was removed still reach the person (ids only, no values).
        import sys
        print("eln probe: the run record could not be written; created "
              f"{run_.record['created']}, removed {run_.record['removed']}, "
              f"not removed {run_.record['not_removed']}", file=sys.stderr)
        raise
    if failed is not None:
        raise failed
    out = dict(run_.record)
    out["capture_file"] = str(path)
    return out


def _probe_collection(run_: _Run) -> Optional[int]:
    """The collection everything this probe creates is made inside.

    Returns its id, or ``None`` with the reason recorded in ``not_removed``:
    a collection that could not be made means nothing may be created, and a
    probe that went ahead would put its elements in a person's own tree.
    """
    label = f"{PROBE_LABEL_PREFIX}{run_.date[:10]}"
    made = run_.call("POST", "/api/v1/collections", body={"parent_id": None,
                                                         "label": label},
                     shape="collection.create", as_person=True)
    collection_id = _id_in(made, "collection")
    run_.record["probe_collection"] = (
        f"{label} (id {collection_id})" if collection_id is not None else label)
    if collection_id is None:
        run_.record["not_removed"].append(
            {"what": "probe collection", "id": None,
             "why": "it could not be created, so nothing was created in it"})
    return collection_id


def _first_own_id(listing: Any) -> Optional[int]:
    """The id of the first collection the account owns, from the listing.

    A read-only probe still has to search inside SOME collection, because the
    route requires one. The listing answers which collections this account may
    read (``collection_api.rb``), so the first of those is a collection the
    probe may search -- never an id it made up.
    """
    rows = (listing or {}).get("own") if isinstance(listing, dict) else None
    for row in rows or []:
        if isinstance(row, dict):
            got = _as_id(row.get("id"))
            if got is not None:
                return got
    return None


def _probe_writes(run_: _Run, collection_id: int) -> None:
    """The create phase: one sample, one reaction, one attach.

    Everything is created INSIDE the collection :func:`_probe_collection`
    made, so a person's existing collections never hold a probe's element.
    Each delete is a separate measurement: a refused delete lands in
    ``not_removed`` with the server's own reason, which is how the probe
    reports what it could not clean up instead of claiming it did.

    The bodies come from :func:`delfin.lab.eln_write.draft_body` -- the SAME
    builder a draft sends -- so a capture establishes exactly the request a
    later draft will make, and a field the routes require cannot be missing
    from one and present in the other.
    """
    from . import eln_details, eln_work

    label = f"{PROBE_LABEL_PREFIX}{run_.date[:10]}"
    home = {"id": collection_id, "label": label}
    sample_id = reaction_id = None

    def send(plan: Any) -> Any:
        step = plan.steps[0]
        return run_.call(step.method, step.path, body=step.body,
                         shape=step.shape, as_person=True)

    def made(plan: Any) -> Any:
        got = _id_in(send(plan), plan.element)
        if got is not None:
            run_.created(plan.element, got)
        return got

    try:
        sample_id = made(eln_work.create_sample(
            run_.client, {**PROBE_SAMPLE, "name": f"{label}-sample"}, home))
        given: list = [{"smiles": "CC(=O)O", "name": f"{label}-acid",
                        "amount": "60 mg"}]
        if sample_id is not None:
            given.append({"sample_id": sample_id, "equivalent": 1.5})
        reaction_id = made(eln_work.create_reaction(
            run_.client, {**PROBE_REACTION, "name": f"{label}-reaction",
                          "materials": {
                              "starting_materials": given,
                              "products": [{"smiles": "CCOC(C)=O",
                                            "name": f"{label}-ester",
                                            "real_amount": "44 mg"}]}}, home))
        plan_id = made(eln_work.create_research_plan(
            run_.client, {"name": f"{label}-plan", "text": "delfin probe"},
            home))
        if sample_id is not None:
            changed = {k: v for k, v in PROBE_SAMPLE.items() if k != "smiles"}
            send(eln_work.update_sample(
                run_.client, sample_id, {**changed, "name": f"{label}-sample"}))
            _attach(run_, sample_id)
            _collections(run_, sample_id, home)
        if reaction_id is not None:
            send(eln_work.update_reaction(
                run_.client, reaction_id,
                {**PROBE_REACTION, "name": f"{label}-reaction"}))
            eln_details.probe_shapes(run_, reaction_id)
        if sample_id is not None:
            _report(run_, sample_id, label)
            _other_elements(run_, sample_id, home)
        if plan_id is not None:
            send(eln_work.update_research_plan(
                run_.client, plan_id,
                {"name": f"{label}-plan", "text": "a second text"}))
    finally:
        # Cleanup runs whatever the create phase raised (a refused capture
        # write, a disk error): an element the probe made is removed, or
        # named as not removed, never left behind unrecorded.
        _cleanup(run_, collection_id, sample_id, reaction_id)


def _report(run_: _Run, sample_id: int, label: str) -> None:
    """Have the server make one report about the probe's sample."""
    from . import eln_files

    step = eln_files.plan_report(run_.client, {
        "name": f"{label}-report", "samples": [sample_id]}).steps[0]
    made = _id_in(run_.call(step.method, step.path, body=step.body,
                            shape=step.shape, as_person=True), "report")
    if made is not None:
        run_.created("report", made)


def _other_elements(run_: _Run, sample_id: int, home: dict) -> None:
    """Wellplates, screens and the rest (:mod:`eln_elements_probe`).

    A shape its read-back contradicts is not established, whatever status
    the server answered; one that could not be tried is recorded with why.
    """
    from . import eln_elements_probe

    out = eln_elements_probe.probe(
        run_.client, home, sample_id,
        lambda step: run_.call(step.method, step.path, body=step.body,
                               shape=step.shape, as_person=True))
    why_left = {(what, made): why for what, made, why in out["leftovers"]}
    for what, made, path in out["created"]:
        run_.created(what, made, note=path or why_left[(what, made)])
    for shape, why in out["contradicted"].items():
        entry = next(c for c in reversed(run_.record["calls"])
                     if c["shape"] == shape)
        run_._write_shape(shape, {
            **entry, "status": None,
            "detail": scrub("; ".join(map(str, why)), run_.secrets)})
    for shape, why in out["skipped"].items():
        run_.record["shapes"].setdefault(shape, {
            "verified": False, "status": None, "file": "",
            "absent": scrub(why, run_.secrets), "response_keys": []})


def _collections(run_: _Run, sample_id: int, home: dict) -> None:
    """Put the probe's sample into a second collection of its own and back."""
    from . import eln_work

    label = f"{home['label']}-second"
    second = _id_in(run_.call("POST", "/api/v1/collections",
                              body={"parent_id": None, "label": label},
                              as_person=True), "collection")
    if second is None:
        return
    run_.created("collection", second)
    target = {"id": second, "label": label}
    # Out of the first collection last: a sample a reaction there uses is
    # kept back by the server, which is an answer and not a failure.
    for plan in (eln_work.to_collection(run_.client, "sample", [sample_id],
                                        target, None),
                 eln_work.to_collection(run_.client, "sample", [sample_id],
                                        home, target)):
        step = plan.steps[-1]
        run_.call(step.method, step.path, body=step.body, shape=step.shape,
                  as_person=True)


def _cleanup(run_: _Run, collection_id: Any, sample_id: Any,
             reaction_id: Any) -> None:
    """Delete what the probe created, newest first as the API allows.

    An attachment has no delete route read from the source; it is named as
    not removed, never claimed. Each delete is its own attempt: one that
    raises does not stop the next.
    """
    steps = []
    if reaction_id is not None:
        # Its materials are samples of their own; they go with it.
        steps.append(("reaction", f"/api/v1/reactions/{reaction_id}",
                      reaction_id))
        for material_id in _materials_of(run_, reaction_id):
            steps.append(("material", f"/api/v1/samples/{material_id}",
                          material_id))
    for row in run_.record["created"]:
        if row["what"] == "attachment":
            run_.not_removed("attachment", row["id"],
                             "no attachment delete route was read from the "
                             "API source; it goes when its element does")
        elif row["what"] == "research_plan":
            run_.not_removed("research_plan", row["id"],
                             "the API has no delete for one research plan; "
                             "delete it in the notebook")
        elif row["what"] == "report":
            run_.not_removed("report", row["id"],
                             "the server is still making it; delete it in "
                             "the notebook's reports")
        elif row["note"].startswith("/api/v1/"):
            steps.append((row["what"], row["note"], row["id"]))
        elif row["what"] in ("screen", "cell_line", "generic_element"):
            run_.not_removed(row["what"], row["id"], row["note"])
        elif row["what"] == "collection":
            steps.append(("collection", f"/api/v1/collections/{row['id']}",
                          row["id"]))
    if sample_id is not None:
        steps.append(("sample", f"/api/v1/samples/{sample_id}", sample_id))
    steps.append(("collection", f"/api/v1/collections/{collection_id}",
                  collection_id))
    for what, path, element_id in steps:
        try:
            _delete(run_, what, path, element_id)
        except Exception as exc:                        # noqa: BLE001
            run_.not_removed(what, element_id,
                             scrub(f"{type(exc).__name__}: {exc}",
                                   run_.secrets))


def _materials_of(run_: _Run, reaction_id: Any) -> list:
    """The ids of the samples the probe's reaction made for itself."""
    from . import eln_work
    try:
        row = run_.client.element("reactions", reaction_id)
    except eln_api.ClientError:
        return []
    return [m["id"] for group in eln_work.GROUPS for m in row.get(group) or []
            if isinstance(m, dict) and _as_id(m.get("id")) is not None]


def _attach(run_: _Run, sample_id: int) -> None:
    """A file's way onto a sample: chunks, checksum, then a new analysis.

    The requests :func:`delfin.lab.eln_work.submit` makes, from the same
    plan, so the shape captured here is the one a later write sends.
    """
    import uuid

    from . import eln_work

    plan = eln_work.add_analysis(
        run_.client, "sample", sample_id,
        {"name": "delfin probe", "kind": "IR", "text": "delfin probe"},
        [(PROBE_UPLOAD_NAME, PROBE_UPLOAD, "")])
    key = str(uuid.uuid4())
    run_.call("POST", "/api/v1/attachments/upload_chunk", as_person=True,
              form={"key": key, "counter": "0"},
              files=[("file", PROBE_UPLOAD_NAME, PROBE_UPLOAD)])
    run_.call("POST", "/api/v1/attachments/upload_chunk_complete",
              body={"key": key, "filename": PROBE_UPLOAD_NAME,
                    "checksum": hashlib.md5(PROBE_UPLOAD).hexdigest()},  # noqa: S324
              as_person=True)
    step = plan.steps[0]
    run_.call(step.method, step.path, shape=step.shape, as_person=True,
              body=eln_work.with_keys(step.body, {eln_work._KEY_MARK % 0: key}))
    run_.created("attachment", key, note=f"on sample {sample_id}")
    missing = eln_work.read_back(run_.client, plan, sample_id)
    if missing:
        # The link answers 200 whether or not it found the upload.
        entry = next(c for c in reversed(run_.record["calls"])
                     if c["shape"] == step.shape)
        run_._write_shape(step.shape, {
            **entry, "status": None,
            "detail": scrub("; ".join(missing), run_.secrets)})


def _delete(run_: _Run, what: str, path: str, element_id: Any) -> None:
    """Delete one element, and record WHICH of the two happened.

    A 2xx is "removed". Anything else -- the server's refusal, or no answer at
    all -- is "not removed" with the reason that was measured, because a
    cleanup list that reports an unreachable server as a successful delete is
    worse than no list.
    """
    run_.call("DELETE", path, as_person=True)
    last = run_.record["calls"][-1]
    status = last.get("status")
    if isinstance(status, int) and 200 <= status < 300:
        run_.removed(what, element_id)
        return
    run_.not_removed(
        what, element_id,
        (f"the server answered {status}: {last.get('detail') or 'no detail'}"
         if status is not None
         else "the request produced no answer (the server could not be "
              "reached)"))


def _as_id(value: Any) -> Optional[int]:
    """``value`` as an integer id, or ``None`` -- never a fabricated one.

    The server answers an id as a number or as a digit string depending on
    the entity; both are the same id, and anything else is not an id at all.
    """
    if isinstance(value, int) and not isinstance(value, bool):
        return value
    if isinstance(value, str) and value.isdigit():
        return int(value)
    return None


def _id_in(answer: Any, root: str) -> Optional[int]:
    """The ``id`` of ``answer[root]`` -- the value the probe needs, not a shape."""
    if not isinstance(answer, dict):
        return None
    row = answer.get(root)
    if isinstance(row, dict):
        return _as_id(row.get("id"))
    return None


def summary_lines(record: dict) -> list:
    """The run as lines a person reads, one per fact that matters."""
    lines = [f"capture: {record.get('capture_file', '')}",
             f"server: {record.get('base_url', '')}"
             + (f" (version {record['server_version']})"
                if record.get("server_version") else
                " (the server stated no version)")]
    shapes = record.get("shapes") or {}
    for shape in sorted(shapes):
        row = shapes[shape]
        if row.get("absent"):
            lines.append(f"  {shape}: {row['absent']}")
            continue
        lines.append(f"  {shape}: "
                     + ("verified" if row.get("verified")
                        else f"NOT established (status {row.get('status')})")
                     + f" -> {row.get('file')}")
    if not record.get("writes_allowed"):
        lines.append("creates: not attempted (--test-instance was not given); "
                     "reads only")
    elif not record.get("confirmed"):
        lines.append("creates: not attempted (the confirmation was not given)")
    else:
        lines.append(f"probe collection: {record.get('probe_collection')}")
    for row in record.get("created") or []:
        lines.append(f"  created {row['what']} {row['id']} {row.get('note','')}"
                     .rstrip())
    for row in record.get("removed") or []:
        lines.append(f"  removed {row['what']} {row['id']}")
    for row in record.get("not_removed") or []:
        lines.append(f"  NOT removed {row['what']} {row['id']}: {row['why']}")
    return lines
