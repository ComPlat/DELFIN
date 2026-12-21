"""A write to the ELN, and the person's approval that has to precede it.

Input: what the caller wants written (a reaction or a sample, as a DRAFT)
and, on the second call, the approval id a person granted. Output: the
created element, or a refusal that says exactly what would have been
written and what is now missing.

WHY THIS IS NOT A PERMISSION-MODE QUESTION. DELFIN's confirmation dialog
follows the permission mode, and ``bypassPermissions`` answers it without
asking (``delfin/lab/approvals.py`` records the same reasoning for a
device write). A permission mode is a session posture a person chose once;
the ELN write is a different act every time, with a different body, and
an element the API cannot undelete (``acts_as_paranoid``, no undelete
route -- ``eln_routes.SERVER_FACTS``). So the mode is never consulted
here. ``approve`` reads no permission mode and cannot be satisfied by
one.

WHAT THE APPROVAL IS BOUND TO. The SHA-256 of the exact request: base
URL, verb, path, and the JSON body as it would be sent, with sorted keys
so an equivalent dict is the same request. A grant for one draft cannot
carry another -- a changed name, a changed collection, a changed material
list, a different server. The grant is signed with the account key
derived for the purpose :data:`PURPOSE` (``trust_store.mac``), which is
EMPTY inside an agent session, so a grant written by an agent's own shell
does not verify. It is single use and expires (:data:`TTL_S`).

WHAT A REFUSAL SAYS. The draft in full -- element, name, collection, the
number of materials -- and the exact command a person runs to approve it,
including the id and the digest's first 12 characters so a person can see
that the thing they approve is the thing that was shown. It never says
"permission denied" and stops.

WHAT IS NOT WRITTEN. A body :data:`delfin.lab.eln_api.UNVERIFIED` names
is refused rather than guessed at: a create whose required attributes
were not established from the API source would be a plausible-looking
element on a real server, which is exactly the failure this repository
refuses.
"""

from __future__ import annotations

import hashlib
import json
import secrets
from typing import Any, Callable, Optional

from . import eln_api
from .chemotion import root_container

#: The key purpose the grant is signed under. One purpose, separate from
#: ``lab_approval``, so a grant for one cannot verify as the other.
PURPOSE = "eln_write"

#: How long a filed request stays approvable, seconds. Shorter than the
#: lab's 300 s: an ELN draft is composed in a conversation, and an
#: approval that outlives the conversation is an approval of something
#: the person no longer remembers seeing.
TTL_S = 240.0

#: The elements a DRAFT can be made of. A list, not a dict of shapes: the
#: shape of each is decided by :func:`draft_body`, and adding one there
#: without adding it here is what the test refuses.
DRAFT_ELEMENTS = ("reaction", "sample")

#: Where each draft element is created. Read from the API's mount and
#: resource (:data:`eln_api.SOURCES`), not guessed from the name.
_CREATE_PATH = {
    "reaction": "/api/v1/reactions",
    "sample": "/api/v1/samples",
}

#: The attributes ``POST /api/v1/samples`` declares ``requires``, with the
#: neutral value a draft carries when the caller passed none. The route's
#: ``params`` block (``sample_api.rb`` @3657b15, lines 433-480) marks these
#: required and Grape's presence validator refuses a body without them --
#: measured against a test instance 2026-12-09 as HTTP 400
#: "target_amount_value, target_amount_unit, description, purity, location,
#: is_top_secret, container are missing". The values are the ones the
#: server's own schema defaults to (``db/schema.rb``: ``target_amount_value``
#: 0.0, ``target_amount_unit`` 'g', ``description`` '', ``purity`` 1.0,
#: ``location`` '', ``is_top_secret`` false), so a draft says what a sample
#: created by hand would say and nothing about a quantity nobody measured.
SAMPLE_DEFAULTS = {
    "target_amount_value": 0,
    "target_amount_unit": "g",
    "description": "",
    "purity": 1.0,
    "location": "",
    "is_top_secret": False,
}


class WriteRefused(RuntimeError):
    """A write that did not happen, with the draft that would have been."""

    def __init__(self, message: str, *, code: str = "",
                 draft: Optional[dict] = None,
                 request_id: str = "", digest: str = "") -> None:
        super().__init__(message)
        self.code = code
        self.draft = draft or {}
        self.request_id = request_id
        self.digest = digest


def draft_body(element: str, fields: dict) -> dict:
    """The exact JSON body a draft create would send.

    Only the fields established from source, plus the caller's own. The
    envelope is ``name`` + ``collection_id`` (both read from
    ``sample_api.rb``/``reaction_api.rb``), ``body`` for a research-plan
    style element, and ``materials`` for a reaction (the route reads
    ``materials`` and hands it to ``Usecases::Reactions::UpdateMaterials``).
    A key this function does not know is passed through UNCHANGED rather
    than dropped: a caller that learned a field from the API source must
    not have it silently removed here.
    """
    kind = str(element or "").strip().lower()
    if kind not in DRAFT_ELEMENTS:
        raise WriteRefused(
            f"cannot draft a {kind or 'nameless'} element: this writer "
            f"creates {', '.join(DRAFT_ELEMENTS)} as drafts",
            code="refused_unknown_element")
    data = dict(fields or {})
    if not str(data.get("name") or "").strip():
        raise WriteRefused(
            "a draft needs a name: it is what a person sees in the "
            "collection before anything else about it",
            code="refused_unnamed")
    out: dict = {"name": str(data.pop("name")).strip()}
    collection = data.pop("collection_id", None)
    if collection is not None:
        out["collection_id"] = collection
    if "scheme_check" in data:
        # The RDKit verdict is DELFIN's own record, not a Chemotion field:
        # the create endpoints accept name/collection_id/materials/body,
        # never a verdict. Passing it through sent the whole dict to the
        # server, and -- worse -- made the verdict FORGEABLE: fields came
        # from the tool call, so a caller could put {"ok": true} in them
        # and the ledger would file scheme_checked: true for a scheme
        # nobody checked. The verdict now travels to the writer through a
        # separate, caller-unreachable channel (create_draft's
        # scheme_verdict argument, set by eln_tools._draft after the real
        # check), and this body carries only API fields.
        raise WriteRefused(
            "fields carries scheme_check, which is not an API field: the "
            "create endpoint would get a verdict it does not understand. "
            "The scheme verdict belongs to the scheme argument of "
            "eln_draft, which files it in the local record; it is not "
            "something a caller can assert in fields.",
            code="refused_not_api_field")
    if kind == "reaction":
        materials = data.pop("materials", None)
        if isinstance(materials, dict) and materials:
            out["materials"] = materials
        elif materials:
            # A non-empty materials that is not an object is REFUSED, never
            # dropped: dropping it filed a draft with no materials while the
            # caller believed it had supplied them, and the scheme-mismatch
            # guard -- which reads this value -- had already seen nothing to
            # compare, so it certified an empty draft. That happened through
            # the documented JSON-string shape before the entry point parsed
            # it; a second route to this function must not reopen it.
            raise WriteRefused(
                "materials must be a JSON object (for example "
                '{"reactants": [{"smiles": "..."}]}); a reaction draft '
                "cannot carry it in any other shape, and it is not dropped "
                "silently because the approval a person signs shows the "
                "material counts.",
                code="bad_materials")
        # A reaction with no materials is still a legal draft on the
        # server (its materials are an empty list); it is NOT treated as
        # an error, because a person may want the empty vessel first.
    # ``container`` is REQUIRED by both create routes and was the other
    # half of the same 400 ("container is missing"). It is the same root
    # container the exporter's run sample carries, empty: an element needs
    # a root to hang its analyses on, and a draft has none yet.
    # ``fresh_id=False``: this body is digested for a person's approval, so it
    # must be byte-identical between filing and approving. The server creates
    # the root itself from ``is_new`` (``update_datamodel.rb`` resolve_root).
    out.setdefault("container", root_container(fresh_id=False))
    if kind == "sample":
        for key, value in SAMPLE_DEFAULTS.items():
            out.setdefault(key, value)
    out.update(data)
    return out


def create_shape(element: str) -> str:
    """The :data:`delfin.lab.eln_api.UNVERIFIED` key a create of ``element`` is.

    One vocabulary for the gate and the data: the key is built from the
    element by the same rule :data:`_CREATE_PATH` uses, and
    :func:`_unverified` refuses when that key is one :data:`UNVERIFIED`
    names. A shape the data does not name (a future element) is not gated
    here -- an element nobody wrote a shape for is refused by
    :func:`draft_body` first, which is where its own refusal belongs.
    """
    return f"{str(element or '').strip().lower()}.create"


def _unverified(shape: str, dirs: Any = None, body: Optional[dict] = None) -> str:
    """Why ``shape`` may not be sent, or "" when a capture verifies it.

    With ``body``, the capture must also have SENT every top-level key the
    body carries: a capture of ``{name, collection_id}`` does not establish a
    request with ``materials`` or a key nobody probed.

    ``dirs`` is where captures are read from (``None`` reads
    :func:`delfin.lab.eln_probe.capture_dirs`). Kept as a parameter so a test
    can point at its own directory without touching the environment the
    product reads.
    """
    from . import eln_api, eln_probe

    if shape not in eln_api.UNVERIFIED:
        return ""
    got = eln_probe.verified(shape, dirs)
    if got is None:
        return (f"{shape}: {eln_probe.unverified_reason(shape, dirs)}. Run "
                "`delfin-agent eln probe --capture DIR --test-instance` in "
                "your own terminal against a test instance, then "
                "`delfin-agent eln probe --status` to see the shape as "
                "verified.")
    if body is not None:
        unseen = sorted(set(body) - set(got.get("request_keys") or ()))
        if unseen:
            return (f"{shape}: the request would carry {', '.join(unseen)}, "
                    f"which the capture of {got['date'] or 'this shape'} never "
                    f"sent (it sent {', '.join(got.get('request_keys') or ()) or 'no body'}). "
                    "A key no capture sent is a request shape nobody "
                    "established; leave it out, or take a new capture that "
                    "sends it.")
    return ""


def digest_for(base_url: str, element: str, body: dict) -> str:
    """SHA-256 over the exact request a create would make.

    The body is serialised with sorted keys, so two callers that built
    the same request in a different key order agree; anything that
    changes the body changes the digest, which is what makes a grant
    single-purpose without a second table.
    """
    kind = str(element or "").strip().lower()
    path = _CREATE_PATH.get(kind, f"/api/v1/{kind}s")
    blob = json.dumps([eln_api.display_url(base_url), "POST", path, body],
                      sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def describe(element: str, body: dict) -> str:
    """What will be written, in one sentence a person can check."""
    kind = str(element or "").strip().lower()
    name = str(body.get("name") or "").strip() or "(unnamed)"
    att = body.get("attachment")
    if isinstance(att, dict):
        src = str(att.get("source") or "").strip() or "bytes the agent held"
        return (f"attachment {name!r} from {src} ({att.get('bytes')} bytes, "
                f"sha256 {str(att.get('sha256') or '')[:12]}) onto {kind} "
                f"{att.get('element_id')}")
    bits = [f"{kind} draft {name!r}"]
    if body.get("collection_id") is not None:
        bits.append(f"in collection {body['collection_id']}")
    materials = body.get("materials")
    if isinstance(materials, dict) and materials:
        counts = ", ".join(f"{len(v) if isinstance(v, list) else 1} {k}"
                           for k, v in sorted(materials.items()))
        bits.append(f"with {counts}")
    return " ".join(bits)


# ---------------------------------------------------------------------------
# The approval ledger: file, grant, consume. The kernel's shape, ELN's keys
# ---------------------------------------------------------------------------

def _payload(rec: dict) -> bytes:
    return json.dumps([rec["id"], rec["digest"], rec["expires"],
                       rec["approver"]], separators=(",", ":")).encode()


def _now() -> float:
    from . import store
    return store.now()


def file_request(*, digest_: str, person: str, session: str,
                 element: str, body: dict, base_url: str,
                 scheme_verdict: Optional[dict] = None) -> dict:
    """File (or return the still-pending) request for this exact write."""
    from . import store
    now = _now()
    with store.state() as doc:
        ledger = doc.setdefault("eln_writes", {})
        for rec in ledger.values():
            if (rec.get("digest") == digest_
                    and rec.get("status") in ("pending", "granted")
                    and rec.get("expires", 0) > now):
                return dict(rec)
        rid = "eln-" + secrets.token_hex(4)
        rec = {
            "id": rid, "digest": digest_, "person": person,
            "session": session, "element": str(element),
            "name": str(body.get("name") or ""),
            "collection_id": body.get("collection_id"),
            "base_url": eln_api.display_url(base_url),
            "created": now, "expires": now + TTL_S, "status": "pending",
            "approver": "", "mac": "",
        }
        # An attachment: the person approving it sees which file it is
        # (the model chooses the filename separately; the record used to
        # name only that, so 'ir_spectrum.csv' could carry any file).
        att = body.get("attachment")
        if isinstance(att, dict):
            rec["attachment"] = {k: att.get(k) for k in
                                 ("source", "bytes", "sha256", "element_id")}
        if isinstance(scheme_verdict, dict):
            # A draft whose structures were read off a page/figure and
            # checked by the REAL path (eln_tools._draft refuses an
            # unchecked one, and draft_body refuses a caller-supplied
            # scheme_check key, so nothing here is forgeable): the record
            # the person runs `eln show` on names the source, so the
            # approval is given knowing where the structures came from and
            # that they were RDKit-checked. The verdict itself is not in
            # the sent body -- it is not a Chemotion field.
            rec["scheme_source"] = str(scheme_verdict.get("source") or "")
            rec["scheme_checked"] = bool(scheme_verdict.get("ok"))
        ledger[rid] = rec
        return dict(rec)


def grant(request_id: str, *, approver: Optional[str] = None) -> dict:
    """The person's grant. Refused inside an agent session, and for a
    request filed by someone else.

    The same two gates as ``delfin.lab.approvals.grant``, for the same
    measured reason: an agent's own shell must not be able to sign its own
    write, and one person's grant must not release another person's.
    """
    from delfin.agent.approval_guard import inside_agent_session
    from delfin.agent import trust_store
    from . import store

    if inside_agent_session():
        raise WriteRefused(
            "only a person approves an ELN write; this process was started "
            "by an agent session", code="refused_agent_session")
    who = approver or store.person()
    now = _now()
    with store.state() as doc:
        ledger = doc.setdefault("eln_writes", {})
        rec = ledger.get(str(request_id or ""))
        if rec is None:
            raise WriteRefused(
                f"no ELN write request {request_id!r}", code="refused_no_such")
        if rec.get("person") != who:
            raise WriteRefused(
                f"{request_id} is {rec.get('person')}'s request; only that "
                "person approves it", code="refused_not_yours")
        if rec.get("status") != "pending":
            raise WriteRefused(
                f"{request_id} is {rec.get('status')}", code="refused_not_pending")
        if rec.get("expires", 0) <= now:
            rec["status"] = "expired"
            raise WriteRefused(f"{request_id} has expired",
                               code="refused_expired")
        rec["approver"] = who
        tag = trust_store.mac(PURPOSE, _payload(rec))
        if not tag:
            raise WriteRefused(
                "no signing key available here; nothing approved",
                code="refused_no_key")
        rec["mac"] = tag
        rec["status"] = "granted"
        rec["granted"] = now
        return dict(rec)


def consume(doc: dict, request_id: str, *, digest_: str, person: str,
            now: float) -> Optional[str]:
    """Check and consume one grant inside the caller's transaction.

    Returns None when the grant is valid (and marks it consumed), else the
    refusal reason. Mirrors ``delfin.lab.approvals.consume``: a replayed
    grant, a grant for another body, an expired one and an unsigned one
    each say which they are.
    """
    from delfin.agent import trust_store

    rec = doc.get("eln_writes", {}).get(str(request_id or ""))
    if rec is None:
        return (f"approval {request_id!r} does not exist; an ELN write is "
                "approved only by a person through `delfin-agent eln approve "
                "<id>`")
    if rec.get("status") == "consumed":
        return f"approval {request_id} was already used (replay refused)"
    if rec.get("status") != "granted":
        return f"approval {request_id} is {rec.get('status')}, not granted"
    if rec.get("expires", 0) <= now:
        rec["status"] = "expired"
        return f"approval {request_id} has expired"
    if rec.get("digest") != digest_:
        return (f"approval {request_id} was given for a different write "
                f"({rec.get('element')} {rec.get('name')!r} in collection "
                f"{rec.get('collection_id')}); the body has changed since")
    if rec.get("person") != person or rec.get("approver") != person:
        return f"approval {request_id} belongs to {rec.get('person')}"
    if trust_store.check_mac(PURPOSE, _payload(rec), rec.get("mac")) is not True:
        return (f"approval {request_id} does not carry a valid signature "
                "(not granted by a person)")
    rec["status"] = "consumed"
    rec["consumed"] = now
    return None


def pending() -> list[dict]:
    """The requests a person may approve now."""
    from . import store
    doc = store.snapshot()
    now = _now()
    return [dict(r) for r in doc.get("eln_writes", {}).values()
            if r.get("status") == "pending" and r.get("expires", 0) > now]


# ---------------------------------------------------------------------------
# The writer: the one route by which a draft reaches the server
# ---------------------------------------------------------------------------

def create_draft(client: "eln_api.Client", element: str, fields: dict,
                 *, approval: str = "", person: str = "",
                 session: str = "",
                 scheme_verdict: Optional[dict] = None) -> dict:
    """Create one DRAFT, but only against a person's approval.

    Two calls, deliberately. Without ``approval`` the request is FILED and
    the refusal carries everything a person needs to decide (the draft in
    full, the id, the digest prefix, and the command). With a valid
    ``approval`` the same body is sent once, and the grant is consumed.

    The permission mode is not a parameter and is never read: a caller
    cannot pass one, and ``bypassPermissions`` reaches the same refusal as
    every other mode.
    """
    from . import store

    body = draft_body(element, fields)
    kind = str(element).strip().lower()
    shape = create_shape(kind)
    digest_ = digest_for(client.base_url, kind, body)
    who = person or store.person()
    sid = session or ""

    if not approval:
        # The SHAPE is asked BEFORE the request is filed, so a person is never
        # handed an approval id for a write that would then be refused. The
        # refusal names what a capture would establish it and the command
        # that takes one.
        why = _unverified(shape, body=body)
        if why:
            raise WriteRefused(
                f"{why} Nothing was filed and nothing was sent.",
                code="refused_shape_unverified",
                draft={"element": kind, "body": body})
        rec = file_request(digest_=digest_, person=who, session=sid,
                           element=kind, body=body, base_url=client.base_url,
                           scheme_verdict=scheme_verdict)
        raise WriteRefused(
            f"needs a person's approval. It would write "
            f"{describe(kind, body)} to {eln_api.display_url(client.base_url)}"
            f" (request {rec['id']}, digest {digest_[:12]}). A person runs: "
            f"`delfin-agent eln approve {rec['id']}`, then this is repeated "
            f"with approval={rec['id']!r}. Nothing was sent.",
            code="needs_approval", draft={"element": kind, "body": body},
            request_id=rec["id"], digest=digest_)

    # Consumed in one short transaction and the send made OUTSIDE it: the
    # state lock is the lab's, held by every device operation on this
    # installation, and a create against a slow server inside it would
    # stall them all for the request's whole timeout. Consuming first keeps
    # the property that matters -- one grant, one send, even when the send
    # raises -- without holding a lock across the network.
    with store.state() as doc:
        why = consume(doc, approval, digest_=digest_, person=who, now=_now())
    if why:
        raise WriteRefused(
            f"{why}. Nothing was sent; the draft was "
            f"{describe(kind, body)}.",
            code="refused_approval", draft={"element": kind, "body": body},
            request_id=str(approval), digest=digest_)
    # Asked again, after the grant: a capture can be removed between the
    # filing and the approval, and the approval was given for a body whose
    # shape was then established. Refusing here (rather than sending) keeps
    # the one rule the gate exists for, and the consumed grant is reported
    # so a retry needs a new approval instead of silently reusing this one.
    why = _unverified(shape, body=body)
    if why:
        raise WriteRefused(
            f"{why} The approval was used on nothing: this needs filing "
            "again once a capture exists.",
            code="refused_shape_unverified",
            draft={"element": kind, "body": body},
            request_id=str(approval), digest=digest_)
    answer = client.send_approved("POST", _CREATE_PATH[kind],
                                  digest=digest_, body=body)
    return {"ok": True, "request_id": str(approval), "digest": digest_,
            "element": kind, "sent": body, "answer": answer.body,
            "status": answer.status}


def send_with_approval(client: "eln_api.Client", call: Callable[[], Any],
                       *, approval: str, digest_: str, person: str) -> Any:
    """Run ``call`` once, guarded by ``approval`` for ``digest_``.

    A narrower seam than :func:`create_draft`, for a write whose request is
    built elsewhere (an attachment upload of a run's export). The grant is
    consumed in its own transaction BEFORE ``call`` runs (never holding the
    state lock across the network), so a raising ``call`` does not leave a
    usable grant behind.
    """
    from . import store

    with store.state() as doc:
        why = consume(doc, approval, digest_=digest_, person=person, now=_now())
    if why:
        raise WriteRefused(why, code="refused_approval",
                           request_id=str(approval), digest=digest_)
    return call()


#: The route each step of a chunked attachment upload takes, read from the
#: exporter's own request sequence (``chemotion.build_import``) and listed
#: as writes in :data:`eln_routes.ELN_ROUTES`. Named, not guessed.
_ATTACH_CHUNK = "/api/v1/attachments/upload_chunk"
_ATTACH_COMPLETE = "/api/v1/attachments/upload_chunk_complete"
_ATTACH_LINK = "/api/v1/attachments"


def attach_digest(base_url: str, *, filename: str, content: bytes,
                  element_type: str, element_id: int) -> str:
    """SHA-256 over the whole upload this grant would authorise.

    Over the CONTENT, not over one chunk: the person is approving "this file
    goes onto this element", and a grant that only covered the first chunk
    would let the second half be anything.
    """
    blob = json.dumps(
        [eln_api.display_url(base_url), _ATTACH_CHUNK, _ATTACH_COMPLETE,
         _ATTACH_LINK, filename, len(content),
         hashlib.sha256(content).hexdigest(),
         str(element_type), int(element_id)],
        sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def describe_attachment(filename: str, content: bytes, *,
                        element_type: str, element_id: int) -> str:
    """What an attach would write, in one sentence a person can check."""
    return (f"attachment {filename!r} ({len(content)} bytes, sha256 "
            f"{hashlib.sha256(content).hexdigest()[:12]}) onto "
            f"{element_type} {element_id}")


def attach_file(client: "eln_api.Client", *, filename: str, content: bytes,
                element_type: str, element_id: int, approval: str = "",
                person: str = "", session: str = "", source: str = "") -> dict:
    """Attach one file to one element -- only against a person's approval.

    The same two-call shape as :func:`create_draft`, for the same reason:
    without ``approval`` it FILES the request and raises with everything a
    person needs to judge it; with one it sends the exporter's chunked
    sequence once, and the grant is consumed.

    The sequence is ``chemotion.build_import``'s, which is established from
    the API source: chunk(s) with a shared ``key`` and a ``counter``, then
    ``upload_chunk_complete`` with the md5 the server checks, then the
    ``attachments`` link that names the element. ``MAX_UPLOAD_CHUNK`` is
    that module's constant, so a payload over one chunk is split here the
    way the exporter splits it.
    """
    from . import chemotion as _exporter
    from . import store

    kind = str(element_type or "").strip()
    if not kind:
        raise WriteRefused(
            "attach needs the element type the file belongs to (e.g. "
            "'Sample', 'Reaction'), because the link request names it.",
            code="refused_shape")
    if not filename:
        raise WriteRefused("attach needs a filename.", code="refused_shape")
    data = bytes(content or b"")
    if not data:
        raise WriteRefused("attach needs content; an empty file is not a "
                           "lab record.", code="refused_shape")
    who = person or store.person()
    digest_ = attach_digest(client.base_url, filename=filename, content=data,
                            element_type=kind, element_id=element_id)

    why = _unverified("attachment.attach")
    if why:
        raise WriteRefused(
            f"{why} Nothing was filed and nothing was sent.",
            code="refused_shape_unverified",
            draft={"element": kind, "filename": filename,
                   "element_id": element_id, "bytes": len(data)})

    if not approval:
        rec = file_request(digest_=digest_, person=who, session=session,
                           element=kind,
                           body={"name": filename, "collection_id": element_id,
                                 "attachment": {
                                     "source": str(source or ""),
                                     "bytes": len(data),
                                     "sha256": hashlib.sha256(data).hexdigest(),
                                     "element_id": element_id}},
                           base_url=client.base_url)
        raise WriteRefused(
            f"needs a person's approval. It would write "
            f"{describe_attachment(filename, data, element_type=kind, element_id=element_id)}"
            f" to {eln_api.display_url(client.base_url)} "
            f"(request {rec['id']}, digest {digest_[:12]}). A person runs: "
            f"`delfin-agent eln approve {rec['id']}`, then this is repeated "
            f"with approval={rec['id']!r}. Nothing was sent.",
            code="needs_approval",
            draft={"element": kind, "filename": filename,
                   "element_id": element_id, "bytes": len(data)},
            request_id=rec["id"], digest=digest_)

    md5 = hashlib.md5(data).hexdigest()
    key = __import__("uuid").uuid4().hex

    def _send() -> dict:
        """The exporter's chunk -> complete -> link sequence, once."""
        counter = 0
        for start in range(0, len(data), _exporter.MAX_UPLOAD_CHUNK):
            chunk = data[start:start + _exporter.MAX_UPLOAD_CHUNK]
            client.send_approved(
                "POST", _ATTACH_CHUNK, digest=digest_,
                body={"key": key, "counter": str(counter),
                      "filename": filename, "chunk_sha256":
                          hashlib.sha256(chunk).hexdigest(),
                      "chunk_len": len(chunk)})
            counter += 1
        client.send_approved("POST", _ATTACH_COMPLETE, digest=digest_,
                             body={"key": key, "filename": filename,
                                   "checksum": md5})
        answer = client.send_approved(
            "POST", _ATTACH_LINK, digest=digest_,
            body={"element_type": kind, "attachment_ids": [key]})
        return {"status": answer.status, "answer": answer.body,
                "key": key, "chunks": counter}

    sent = send_with_approval(client, _send, approval=approval,
                              digest_=digest_, person=who)
    return {"ok": True, "request_id": str(approval), "digest": digest_,
            "element_type": kind, "element_id": element_id,
            "filename": filename, "bytes": len(data), **sent}
