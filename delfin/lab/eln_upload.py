"""A lab run uploaded to the ELN: one record, and never a second copy.

Input: a finished run (``runs/<run_id>/record.json``) and the ELN's address.
Output: that run's research plan, reaction and samples created on the server
-- after a person approved THAT sequence, and not again on a second call.

WHY THE EXPORTER DOES NOT SEND. It used to carry ``chemotion.upload()``: a
second request shape built beside ``build_import`` (it walked
``request_sequence`` with its own ``urllib`` calls) whose gate was a bare
``confirm=True`` flag, which an agent can pass as easily as a person. It had no
caller in the product and was removed with that transport
(``tests/test_one_eln_transport.py``). This module builds no shape of its own:
the model is
``record.to_chemotion`` -- the SAME model ``write_import`` writes to
``chemotion_import.zip`` -- and the requests are
``chemotion.request_sequence``'s. What it adds is the route: each request is
sent through :meth:`delfin.lab.eln_api.Client.send_approved`, which needs the
digest of a grant a person signed (:mod:`delfin.lab.eln_write`), so an upload
cannot happen in a conversation, from a tool argument, or under
``bypassPermissions``.

WHAT IS APPROVED IS WHAT IS SENT. The sequence is written down once
(``runs/<run_id>/eln_upload.json``, format ``delfin.lab.eln-upload/1``) and
the approval's digest is the SHA-256 of that stored sequence. The send reads
the stored sequence back and sends those bodies -- not a freshly built model.
That is not ceremony: ``build_import`` stamps its container tree with
``uuid4`` ids, so two builds of the same record are two different requests,
and a grant issued for the first would not authorise the second. It also means
a record that changed after the approval cannot ride it: the stored
``record_sha256`` is re-checked before sending.

ONCE. Every created element's id is written into the same document as it
arrives, keyed by its place in the sequence. Three consequences, each of them
the reason for a line here:

* a second upload of the same run REFUSES and names the ids it already has,
  instead of creating a second plan, reaction and sample set;
* an upload that failed halfway resumes where it stopped on the next grant
  (the ids it already has are skipped), so the server cannot be made to hold
  two of the same element by retrying;
* the ids live in their own document and NOT in ``record.json``: the record's
  own SHA-256 is quoted by ``provenance.record_sha256`` and by the bundle's
  manifest, so writing an id into it would silently invalidate the hash the
  export published.

WHAT IS NOT SENT, AND WHY IT IS NAMED. The chunked attachment upload and the
request that links its keys onto an element are the one family whose shape no
route in the source establishes -- ``eln_api.UNVERIFIED["attachment.attach"]``
says so. Those steps are dropped from the sequence and REPORTED, per step, with
that key and that text. Nothing is lost from the science: the plan's body is
the whole record (``build_import``'s own choice), and each analysis carries its
measurement's bytes inside the sample's container tree, so the data files ride
the sample create rather than the attachment route.
"""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
from typing import Any, Optional

from . import eln_api, eln_release, eln_write, store
from . import audit as _audit

#: The document this module writes, and the format it declares. A separate
#: file from ``record.json`` -- see the module docstring for why.
UPLOAD_FILE = "eln_upload.json"
FORMAT = "delfin.lab.eln-upload/1"
RECORD_FILE = "record.json"

#: The routes a run's upload creates elements on, and the shape name each one
#: answers to. Read from ``eln_routes.ELN_ROUTES`` (the gate that decides
#: whether a request may be sent at all) -- this map only says which of them
#: this module sends, and never widens what the gate allows.
#:
#: ``/api/v1/reactions`` USED TO BE HERE AND IS NOT, deliberately. What the
#: sequence sent for it was ``materials`` holding lists of sample-NAME
#: strings, and ``eln_api.UNVERIFIED["reaction.create"]`` says the attribute
#: set that route requires is not established -- ``eln_write.draft_body``
#: documents material objects (``[{"smiles": ...}]``), not names. Worse, the
#: reaction create went out BEFORE the samples it names existed, and a
#: reaction cannot be undeleted (``acts_as_paranoid``). A guessed body on an
#: irreversible server is not a step this module takes on a person's
#: approval: the step is now REFUSED by the shape name and text
#: ``eln_api.UNVERIFIED`` already gives it, until a capture establishes the
#: shape. Nothing in the science is lost -- the plan's body is the whole
#: record and each sample carries its own container tree.
ELEMENT_STEPS = {
    "/api/v1/research_plans": "research_plan.create",
    "/api/v1/samples": "sample.create",
}

#: A step this module KNOWS about and refuses by name. Separate from
#: :data:`ELEMENT_STEPS` so the refusal can quote the shape's own text in
#: :data:`delfin.lab.eln_api.UNVERIFIED` instead of reporting "unknown".
REFUSED_STEPS = {
    "/api/v1/reactions": "reaction.create",
}

#: For each element shape :data:`delfin.lab.eln_api.UNVERIFIED` still names,
#: the source that establishes the BODY this upload actually sends for it, and
#: what that body is. A shape this map does not answer is not sent at all.
#:
#: The client's note is quoted beside the entry because the two are about
#: different things and conflating them is how a guessed body passed for a
#: verified one: ``eln_api.UNVERIFIED`` describes what the CLIENT's draft path
#: refuses to send (a sample draft carries name + collection only; a reaction
#: draft a bare envelope), while the entries below name where the SERVER was
#: read to persist a fuller body. A shape whose fuller body no source
#: establishes stays out of this map and is refused by name.
WITHIN_ESTABLISHED = {
    "research_plan.create": (
        "the create carries only what the element entities establish: a "
        "name, a body and a collection_id. The fourth key this sequence used "
        "to send (``attachments``) was the guess :data:`UNVERIFIED` names, "
        "and it is gone -- the bytes reach the element through the analysis "
        "datasets inside the samples' containers, which the server persists"),
}


class UploadRefused(RuntimeError):
    """An upload that did not happen, or stopped, with the reason named."""

    def __init__(self, message: str, *, code: str = "", doc=None) -> None:
        super().__init__(message)
        self.code = code
        self.doc = doc or {}


# ---------------------------------------------------------------------------
# The two documents: the run's record, and the upload written beside it
# ---------------------------------------------------------------------------

def _run_dir(run_id: str) -> Path:
    """Where a run's files live. Does NOT create the run: an upload of a run
    that does not exist must say so, not make an empty folder for it."""
    from .workflow import run_path
    try:
        return run_path(run_id)
    except ValueError as exc:
        raise UploadRefused(str(exc), code="refused_bad_run_id") from None


def load_record(run_id: str) -> tuple[dict, str, Path]:
    """The run's record, its SHA-256 over the file's bytes, and its path.

    The hash is over the FILE, not over a re-serialisation: what a person
    approved is the artefact on disk, and a re-dump could differ in
    whitespace while the hash claimed the same bytes.
    """
    path = _run_dir(run_id) / RECORD_FILE
    if not path.exists():
        raise UploadRefused(
            f"no record for run {run_id!r} at {path}: a run writes one when it "
            "finishes (`delfin-agent lab run WF`). An upload sends a finished "
            "run's record -- a checkpoint is not one.",
            code="refused_no_record")
    raw = path.read_bytes()
    try:
        rec = json.loads(raw.decode("utf-8"))
    except (UnicodeDecodeError, ValueError) as exc:
        raise UploadRefused(
            f"the record at {path} is not readable JSON ({exc}); nothing was "
            "built and nothing was sent.", code="refused_bad_record") from None
    if not isinstance(rec, dict) or not rec.get("run_id"):
        raise UploadRefused(
            f"the record at {path} carries no run_id; an upload is of ONE run "
            "and its record says which.", code="refused_bad_record")
    return rec, hashlib.sha256(raw).hexdigest(), path


def stored(run_id: str) -> Optional[dict]:
    """This run's upload document, or None."""
    path = _run_dir(run_id) / UPLOAD_FILE
    if not path.exists():
        return None
    try:
        doc = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError):
        return None
    return doc if isinstance(doc, dict) else None


def _save(run_id: str, doc: dict) -> Path:
    path = _run_dir(run_id) / UPLOAD_FILE
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(doc, indent=1, sort_keys=True, default=str),
                   encoding="utf-8")
    tmp.replace(path)
    return path


def _ids(doc: dict) -> list[dict]:
    """The elements this run HAS on the server, in sequence order.

    An entry still marked ``sending`` is not one of them: whether the server
    holds it is exactly what nobody knows yet. Reporting it here would claim
    an id that was never received, and the resume check would then skip it.
    """
    out = []
    for req in doc.get("requests") or []:
        key = req.get("key")
        got = (doc.get("created") or {}).get(key)
        if got and got.get("state") != "sending":
            out.append({"key": key, "path": req.get("path"),
                        "id": got.get("id"), "name": req.get("name")})
    return out


def _describe_ids(ids: list[dict]) -> str:
    return ", ".join(
        f"{i['path'].rsplit('/', 1)[-1][:-1] if i['path'].endswith('s') else i['path']}"
        f" {i['id'] if i['id'] is not None else '(id not reported)'}"
        f" {i['name']!r}" for i in ids)


def _describe_unsent(doc: dict) -> str:
    """The steps this upload REFUSED, named -- or "" when there are none.

    A person checking what a run left on the server needs the whole picture
    in one sentence: the elements that are there, and the ones that are not
    and why. The reaction is the one that matters most, because it is refused
    (``eln_api.UNVERIFIED``) rather than absent by design.
    """
    out = []
    for step in doc.get("refused") or []:
        what = step.get("path", "").rsplit("/", 1)[-1]
        out.append(f"{what} ({step.get('shape')} NOT sent: "
                   f"{str(step.get('reason') or '').split(';')[0]})")
    return "; ".join(out)


# ---------------------------------------------------------------------------
# The sequence: one model, split into what is sent and what is refused
# ---------------------------------------------------------------------------

def build_sequence(rec: dict, collection_id: int = 1, server: str = "") -> dict:
    """The requests an upload of ``rec`` would send, and those it refuses.

    Returns ``{"digest", "requests", "refused", "model_format"}``. The digest
    is over the SENT sequence AND the server it is sent to: a person approves
    what will happen, where, and the skipped steps are reported in the refusal
    list of the same document.
    The model comes through ``record.to_chemotion`` -- the SAME named model
    ``write_import`` writes to ``chemotion_import.zip`` and the upload's
    docstring names; calling ``chemotion.build_import`` directly here left
    that wrapper without a product caller. The delegation is otherwise pure
    (the control test in tests/test_a_wire_x6.py pins sent+refused == the
    model's own requests), with one added gate: the sequence may only be
    built from a model that NAMES the import format, so a wrong model can
    never silently turn into a wrong sequence.
    """
    from . import chemotion, record

    model = record.to_chemotion(rec)             # ONE model, the file's too
    if not isinstance(model, dict):
        raise UploadRefused(
            "record.to_chemotion did not return a mapping for "
            f"{rec.get('run_id')!r} (got {type(model).__name__}); the "
            "upload refuses to send a sequence it cannot name.",
            code="refused_bad_model_type")
    if model.get("format") != chemotion.IMPORT_FORMAT:
        raise UploadRefused(
            "record.to_chemotion did not return the "
            f"'{chemotion.IMPORT_FORMAT}' import model for "
            f"{rec.get('run_id')!r} (got {model.get('format')!r}); the "
            "upload refuses to send a sequence of shapes it cannot name.",
            code="refused_wrong_model_format")
    seq = chemotion.request_sequence(model, collection_id)
    requests, refused = [], []
    for n, req in enumerate(seq, start=1):
        path = req.path
        shape = ELEMENT_STEPS.get(path)
        if shape is None:
            # A step this upload has no ESTABLISHED element body for: every
            # attachment route, and anything else outside ``ELEMENT_STEPS``. It
            # is reported by the name the client gives it and NOT sent. A shape
            # that IS an element step but carries no WITHIN_ESTABLISHED note is
            # caught by the suite, not sent silently: every SENT request has to
            # say which source establishes its body.
            key = REFUSED_STEPS.get(path) or (
                "attachment.attach" if "attachment" in path else "unknown")
            reason = eln_api.UNVERIFIED.get(key)
            refused.append({
                "step": n, "method": req.method, "path": path,
                "shape": key,
                "name": str(dict(req.data or {}).get("name") or ""),
                "reason": reason or (
                    "no route in eln_api.UNVERIFIED names this step, and no "
                    "shape in the source establishes it"),
            })
            continue
        body = dict(req.data or {})
        # The capture gate main's draft path uses (eln_write._unverified): a
        # shape eln_api.UNVERIFIED names is sent only when a probe capture
        # established it, and only with the top-level keys that capture SENT.
        # A note about where the server's source persists a fuller body is not
        # a capture -- it let sample.create go out with `container` and
        # `external_label`, keys no capture ever sent (review 2026-12-05).
        why = eln_write._unverified(shape, body=body)
        if why:
            refused.append({
                "step": n, "method": req.method, "path": path, "shape": shape,
                "name": str(body.get("name") or ""), "reason": why})
            continue
        requests.append({
            "step": n, "key": f"{len(requests) + 1} {req.method} {path}",
            "method": req.method, "path": path, "shape": shape,
            "name": str(body.get("name") or ""),
            "body": body,
            "within_established": WITHIN_ESTABLISHED.get(shape, ""),
        })
    return {
        "digest": sequence_digest(requests, server),
        "requests": requests,
        "refused": refused,
        "model_format": model.get("format"),
        "unverified": list(model.get("unverified") or []),
    }


def ledger_entry(request_id: str) -> Optional[dict]:
    """The approval record for ``request_id``, or None. Read-only."""
    from . import store
    return dict((store.snapshot().get("eln_writes") or {}).get(
        str(request_id or "")) or {}) or None


def plan(run_id: str, *, collection_id: int = 1, server: str = "") -> dict:
    """Build, or return, this run's upload document. Writes nothing to a server.

    Three cases, and the difference between them is what a person's grant is
    already bound to -- each one was a measured defect before it was a rule
    here:

    * a document that CREATED something (or is ``sent``) IS this run's place
      in the ELN, and it is returned unchanged. Asking for a DIFFERENT
      collection is refused, naming the ids it already has. Rebuilding the
      document for another collection used to clear ``created`` and the
      ``sent`` state, and the run was then uploaded a SECOND time -- research
      plan, samples and all -- while the approver was never told the run was
      already in the ELN. A dry run is model-callable and defaults to on, so
      the erasure needed no decision by anyone.
    * a document that created NOTHING can be rebuilt. Its record may have
      changed since it was planned, or it may have been written by a version
      of this module whose digest covered something else; the alternative was
      a refusal that told the person to "run the upload again" while every
      repeat refused identically. Nothing can be duplicated here: there is no
      created element to duplicate.
    * no document at all: build one.
    """
    doc = stored(run_id)
    if doc is not None:
        created = doc.get("created") or {}
        if created or doc.get("state") == "sent":
            if doc.get("collection_id") == collection_id:
                return doc                        # this run's place: return it
            raise UploadRefused(
                f"run {run_id!r} is already in the ELN at "
                f"{doc.get('server') or '(the configured server)'} (collection "
                f"{doc.get('collection_id')}): {_describe_ids(_ids(doc))}. "
                f"Uploading it into collection {collection_id} as well would "
                "create a SECOND copy of the same run, so nothing was built "
                "and nothing was sent. An upload is of one run into one "
                "collection; a run that is in the ELN already stays there.",
                code="refused_other_collection", doc=doc)

    rec, sha, _path = load_record(run_id)
    if doc is not None and doc.get("collection_id") == collection_id \
            and doc.get("server") == eln_api.display_url(server or "") \
            and doc.get("record_sha256") == sha \
            and doc.get("digest") == sequence_digest(doc.get("requests"),
                                                     doc.get("server") or ""):
        return doc                                # still this record's plan
    seq = build_sequence(rec, collection_id, eln_api.display_url(server))
    kept = None
    if doc is not None:
        # Anything already created stays: a re-plan must never claim the run
        # has nothing on the server. (``plan`` refuses that case above, so
        # this is the belt to that braces -- a document whose ``created`` was
        # non-empty cannot reach here.)
        kept = dict(doc.get("created") or {})
    doc = {
        "format": FORMAT,
        "run_id": rec.get("run_id"),
        "record_sha256": sha,
        "collection_id": int(collection_id),
        "server": eln_api.display_url(server),
        "digest": seq["digest"],
        "model_format": seq["model_format"],
        "requests": seq["requests"],
        "refused": seq["refused"],
        "unverified": seq["unverified"],
        "created": kept or {},
        "state": "planned",
        "request_id": "",
    }
    _save(run_id, doc)
    return doc


def sequence_digest(requests: list, server: str = "") -> str:
    """The digest of a sequence: the SERVER, and every step's verb, path, body.

    Computed from the STORED requests, never from a fresh build.
    ``build_import`` stamps each container with fresh ``uuid4`` ids, so a
    second build of the same record is a different sequence -- which is why
    the digest has to be taken over the document that was written down and
    the send has to use those bodies.

    The SERVER is part of it, the rule ``eln_write.digest_for`` already
    applied to drafts: a grant for one server never carries a write to
    another. Without it, a grant filed against server A authorised the same
    bodies to be sent to server B after ``DELFIN_ELN_URL`` changed, and the
    upload document still named A -- so the person's approval was silently
    for a different machine than the one that received the elements.
    """
    return eln_release.digest_of(_sequence_text(requests, server))


def _sequence_text(requests: list, server: str) -> str:
    return json.dumps([eln_api.display_url(server),
                       [[r.get("method"), r.get("path"), r.get("body")]
                        for r in requests or []]],
                      sort_keys=True, separators=(",", ":"), default=str)


def _with_check(doc: dict, run_id: str, client) -> dict:
    """The stored plan, after re-checking that it is still this record's.

    Three checks, and none re-derives the sequence (see
    :func:`sequence_digest`): the record's bytes are the ones the plan was
    made for; the body actually about to be sent is the body the digest was
    taken over; and the server about to receive it is the one the document
    and the grant name. An edit to the document changes the first two, a
    re-written record the first, a changed ``DELFIN_ELN_URL`` the third.
    Each is a refusal BEFORE any request is sent.
    """
    _rec, sha, _path = load_record(run_id)
    if doc.get("record_sha256") != sha:
        raise UploadRefused(
            f"the record of run {run_id!r} changed after this upload was "
            f"planned (record sha256 {sha[:12]}, the plan was made for "
            f"{str(doc.get('record_sha256'))[:12]}). Nothing was sent: an "
            "approval for the old sequence does not carry the new one. Run "
            "the upload again to plan the changed record.",
            code="refused_record_changed", doc=doc)
    now_server = eln_api.display_url(client.base_url) if client is not None \
        else str(doc.get("server") or "")
    if now_server != str(doc.get("server") or ""):
        raise UploadRefused(
            f"this upload was planned and approved for "
            f"{doc.get('server') or '(no server recorded)'}, but the client "
            f"about to send it is {now_server}. A grant for one server never "
            "carries a write to another: nothing was sent. An approval is given "
            "for a machine, not only for a body.",
            code="refused_server_changed", doc=doc)
    got = sequence_digest(doc.get("requests"), now_server)
    if got != doc.get("digest"):
        raise UploadRefused(
            f"the upload's own digest does not match its stored sequence "
            f"({got[:12]} vs {str(doc.get('digest'))[:12]}); the document was "
            "edited after it was written, so the approval would not cover "
            "what would be sent. Nothing was sent.",
            code="refused_doc_tampered", doc=doc)
    return doc


# ---------------------------------------------------------------------------
# The upload itself
# ---------------------------------------------------------------------------

def upload(run_id: str, *, collection_id: int = 1, approval: str = "",
           dry_run: bool = True, person: str = "", session: str = "",
           transport=None, client=None) -> dict:
    """Plan, file, or send one run's upload.

    Three calls, the same shape as :func:`delfin.lab.eln_write.create_draft`:
    ``dry_run`` (the default) builds the sequence and sends nothing;
    a call without ``approval`` FILES one request and refuses, naming the id
    and the person's command; a call with a granted ``approval`` sends the
    stored sequence once.

    A run this server already holds is refused before anything is built, with
    the ids it has. A run whose upload stopped halfway is continued from the
    elements it already has.
    """
    from . import eln_tools

    who = person or store.person()
    # The server is resolved BEFORE the plan, because the plan's digest covers
    # it: a sequence planned with no server and stamped afterwards would have
    # a digest over "" that no send to a real address can match.
    #
    # A DRY RUN resolves it too, from ``base_url()`` -- the address, which is
    # in the environment or the settings and is never a credential. Without it
    # the sequence a person reads named no server at all, and the plan written
    # by the dry run (the default, and the call a model makes) could never be
    # sent: the send found a digest over "" and refused.
    server_url = str((client.base_url if client is not None else "")
                     or eln_tools.base_url())
    if client is None and not dry_run:
        client = eln_tools._client(transport)
        server_url = str(client.base_url)

    # A grant that is about to be SPENT is bound to two things beyond its
    # body, and both are refused here -- BEFORE ``plan``, which re-plans a
    # document whose record changed. Re-planning first would replace the
    # digest the person signed and answer with "the ledger does not match",
    # a refusal about the wrong subject. Neither check re-derives a sequence.
    if approval and not dry_run:
        before = stored(run_id)
        entry = ledger_entry(approval)
        if entry is not None and str(entry.get("base_url") or "") != \
                eln_api.display_url(server_url):
            raise UploadRefused(
                f"approval {approval} was given for "
                f"{entry.get('base_url') or '(no server recorded)'}, but the "
                f"ELN this process reaches is "
                f"{eln_api.display_url(server_url)}. A grant for one server "
                "never carries a write to another: nothing was sent.",
                code="refused_server_changed", doc=before or {})
        if before is not None:
            _rec, sha, _path = load_record(run_id)
            if before.get("record_sha256") != sha:
                raise UploadRefused(
                    f"the record of run {run_id!r} changed after approval "
                    f"{approval} was filed for it (record sha256 {sha[:12]}, "
                    f"the plan was made for "
                    f"{str(before.get('record_sha256'))[:12]}). Nothing was "
                    "sent: the approval covers the sequence the person saw, "
                    "not this one. Run the upload again with no approval to "
                    "plan the changed record, then approve THAT request.",
                    code="refused_record_changed", doc=before)

    doc = plan(run_id, collection_id=collection_id, server=server_url)

    existing = _ids(doc)
    if existing and doc.get("state") == "sent":
        raise UploadRefused(
            f"run {run_id!r} is already in the ELN at "
            f"{doc.get('server') or '(the configured server)'}: "
            f"{_describe_ids(existing)}"
            + (f". NOT sent: {_describe_unsent(doc)}"
               if _describe_unsent(doc) else "")
            + ". Nothing was sent, so no duplicate was "
            "created. The record and its import bundle are unchanged; a "
            "changed run is a NEW run, not a second upload of this one.",
            code="refused_already_uploaded", doc=doc)

    if dry_run:
        # Two callers reach this and they spell the flag differently: the
        # command is `lab upload --send`, the tool argument is `dry_run: false`.
        # The note names the command and the argument it corresponds to rather
        # than a `--dry-run` flag neither of them has.
        return {"dry_run": True, "sent": 0, "run_id": run_id, "doc": doc,
                "note": ("nothing was sent and nothing was filed. Run "
                         "`delfin-agent lab upload RUN_ID --send` (or the tool "
                         "with dry_run=false) to file the approval this "
                         "sequence needs.")}

    if not approval:
        _with_check(doc, run_id, client)
        _refuse_unresolved(run_id, doc)
        request = eln_write.file_request(
            digest_=doc["digest"], person=who, session=session,
            element="run", body={"name": f"Automated run {run_id}",
                                 "collection_id": doc.get("collection_id")},
            base_url=client.base_url)
        doc["request_id"] = request.get("id") or ""
        _save(run_id, doc)
        raise UploadRefused(
            f"needs a person's approval. It would write {len(doc['requests'])} "
            f"element(s) for run {run_id!r} into collection "
            f"{doc.get('collection_id')} on "
            f"{eln_api.display_url(client.base_url)}: "
            + ", ".join(f"{r['path'].rsplit('/', 1)[-1]} {r['name']!r}"
                        for r in doc["requests"])
            + (f"; {len(doc['refused'])} attachment step(s) stay unsent (see "
               "the plan's refused list)"
               if doc["refused"] else "")
            + f" (request {request['id']}, digest {doc['digest'][:12]}). A "
            f"person runs: `delfin-agent eln approve {request['id']}`, then "
            "this is repeated with that id.",
            code="needs_approval", doc=doc)

    _with_check(doc, run_id, client)
    _refuse_unresolved(run_id, doc)
    sent = _send_all(client, doc, run_id, approval=approval, person=who)
    doc["state"] = "sent"
    _save(run_id, doc)
    return {"dry_run": False, "sent": sent["sent"], "run_id": run_id,
            "doc": doc, "skipped": len(doc["refused"]),
            "ids": _ids(doc)}


def settle(run_id: str, decision: str, *, by: str = "") -> dict:
    """A person's answer about a request whose fate was unknown.

    ``decision`` is an element id (the person found it on the server) or
    ``absent`` (it is not there, so it may be sent). Only the FIRST unresolved
    entry is settled per call, because the sequence is ordered: the next entry
    was never sent while an earlier one is in doubt.

    Refused inside an agent session. This is the same class of act as
    granting: it decides whether a write that may already exist is repeated,
    and no model may decide that about its own action.
    """
    from delfin.agent.approval_guard import inside_agent_session

    if inside_agent_session():
        raise UploadRefused(
            "whether an element reached the server is a question a person "
            "answers: this process was started by an agent session",
            code="refused_agent_session")
    doc = stored(run_id)
    if doc is None:
        raise UploadRefused(f"no upload of run {run_id!r} is planned here",
                            code="refused_no_upload")
    open_ = _unresolved(doc)
    if not open_:
        raise UploadRefused(
            f"run {run_id!r} has no request waiting for an answer; nothing to "
            "settle", code="refused_nothing_to_settle", doc=doc)
    entry, req = open_[0], None
    for r in doc.get("requests") or []:
        if r.get("key") == entry["key"]:
            req = r
            break
    value = str(decision or "").strip()
    if not value:
        raise UploadRefused(
            "settle needs the id the element has on the server, or the word "
            "'absent' when it is not there", code="refused_unsettled", doc=doc)
    when = store.now()
    who = by or store.person()
    if value.lower() == "absent":
        # Not there: the key goes, so the next send creates the element.
        doc["created"].pop(entry["key"], None)
        outcome = "absent"
    else:
        try:
            element_id = int(value)
        except ValueError:
            raise UploadRefused(
                f"{value!r} is neither an element id nor 'absent'; nothing was "
                "changed", code="refused_unsettled", doc=doc) from None
        doc["created"][entry["key"]] = {"state": "created", "id": element_id,
                                        "status": None, "settled_by": who,
                                        "settled": when}
        outcome = f"id {element_id}"
    _save(run_id, doc)
    _audit.record("lab_upload_settled", run_id=run_id, by=who,
                  element=str((req or {}).get("path") or ""),
                  name=str((req or {}).get("name") or ""), outcome=outcome)
    return {"ok": True, "run_id": run_id, "settled": entry["key"],
            "outcome": outcome, "still_open": len(_unresolved(doc)),
            "message": (f"{entry['key']} settled as {outcome} by {who}; "
                        + (f"{len(_unresolved(doc))} request(s) still need an "
                           "answer" if _unresolved(doc)
                           else "the upload can be run again"))}


def _element_id(path: str, answer) -> Optional[int]:
    """The id the server gave, from the shape its own entity wraps it in.

    ``None`` when the answer carries no id this module can name -- never a
    guess: the created key is still recorded, so the idempotence guard holds
    even when the server's answer is not one of the shapes the client models.
    """
    if not isinstance(answer, dict):
        return None
    singular = path.rstrip("/").rsplit("/", 1)[-1]
    singular = singular[:-3] + "y" if singular.endswith("ies") else \
        singular[:-1] if singular.endswith("s") else singular
    for candidate in (singular, "id"):
        got = answer.get(candidate)
        if isinstance(got, dict) and got.get("id") is not None:
            return got.get("id")
        if candidate == "id" and got is not None:
            return got
    return None


def _unresolved(doc: dict) -> list[dict]:
    """Entries a send left ``sending``: on the server, or lost on the way there.

    Written BEFORE each request goes out, so an entry in this state means the
    request may have reached the server and its answer did not come back. That
    is a question only a person looking at the server can answer: a retry
    would create the element a second time.
    """
    out = []
    for req in doc.get("requests") or []:
        got = (doc.get("created") or {}).get(req.get("key"))
        if isinstance(got, dict) and got.get("state") == "sending":
            out.append({"key": req.get("key"), "path": req.get("path"),
                        "name": req.get("name"),
                        "since": got.get("since")})
    return out


def _refuse_unresolved(run_id: str, doc: dict) -> None:
    """Refuse to go on while a request's fate is unknown, naming what to check.

    The state is not an error the module can clear: only a person looking at
    the server can say whether that element exists. Resuming past it would
    either duplicate it or skip an element that never landed, so the answer is
    "look, then say" -- with the element, the id to look for and the two
    commands that settle it.
    """
    open_ = _unresolved(doc)
    if not open_:
        return
    where = doc.get("server") or "(the configured server)"
    lines = [f"{o['path'].rsplit('/', 1)[-1]} {o['name']!r}" for o in open_]
    raise UploadRefused(
        f"the last upload of run {run_id!r} sent {len(open_)} request(s) to "
        f"{where} and never got an answer: {', '.join(lines)}. Whether the "
        "server created them is not known here, and sending them again would "
        "create a second copy if it did. Nothing was sent. A person checks "
        f"{where} for those elements, then records the answer with "
        f"`delfin-agent lab upload {run_id} --settle <id>|--settle absent` "
        "(one per element, in the order they were sent).",
        code="refused_unresolved", doc=doc)


def _send_all(client, doc: dict, run_id: str, *, approval: str,
              person: str) -> dict:
    """Send the stored sequence once, under one grant, skipping what landed.

    ``created[key]`` is written TWICE around every request, and the first
    write is the one that matters: ``{"state": "sending"}`` is persisted
    BEFORE the request goes out, and only the reply replaces it with the id.
    Storing the id only after the reply lost the difference between "the
    server has it" and "the server does not": a request that created its
    element and whose answer timed out was sent again on the next grant, and
    the server held two. An entry left ``sending`` is therefore a question for
    a person -- :func:`upload` refuses the resume and names the element.
    """
    done = {"sent": 0}

    def call(release: Any) -> dict:
        for req in doc["requests"]:
            if req["key"] in (doc.get("created") or {}):
                continue                    # a stopped upload continues here
            # Asked again at the send: a capture can be removed between the
            # plan, the approval and this request.
            why = eln_write._unverified(req.get("shape") or "",
                                        body=req.get("body") or {})
            if why:
                raise UploadRefused(
                    f"{why} Nothing further was sent for run {run_id!r}.",
                    code="refused_shape_unverified", doc=doc)
            doc.setdefault("created", {})[req["key"]] = {
                "state": "sending", "since": store.now()}
            _save(run_id, doc)              # BEFORE the request: see docstring
            try:
                answer = client.send_approved(req["method"], req["path"],
                                              digest=doc["digest"],
                                              release=release,
                                              body=req["body"])
            except Exception as exc:        # noqa: BLE001 - reported, not hidden
                # The request may or may not have reached the server. The
                # ``sending`` entry stays (that is what it is FOR), and the
                # failure is answered as a refusal a person can act on instead
                # of an exception out of the tool.
                done["sent"] = done.get("sent", 0)
                raise UploadRefused(
                    f"{req['method']} {req['path']} was sent to "
                    f"{doc.get('server') or '(the configured server)'} and the "
                    f"answer was lost ({type(exc).__name__}: {exc}). Whether "
                    "the server created it is not known here, so nothing "
                    "further was sent: sending it again would create a second "
                    "copy if it did. A person checks the server and records "
                    f"the answer with `delfin-agent lab upload {run_id} "
                    "--settle <id>|--settle absent`.",
                    code="refused_answer_lost", doc=doc) from None
            doc["created"][req["key"]] = {
                "state": "created",
                "id": _element_id(req["path"], answer.body),
                "status": answer.status,
                "answer_keys": sorted(answer.body) if isinstance(answer.body,
                                                                 dict) else [],
            }
            _save(run_id, doc)              # an id that landed is written down
            done["sent"] += 1
        return done

    eln_write.send_with_approval(client, call, approval=approval,
                                 text=_sequence_text(doc["requests"],
                                                     client.base_url),
                                 person=person)
    return done


def describe(doc: dict) -> list[str]:
    """The request sequence as lines a person reads before approving it."""
    lines = []
    for req in doc.get("requests") or []:
        lines.append(f"{req['step']:2d}. {req['method']} {req['path']} "
                     f"{req['name']!r} [{req['shape']}]")
        if req.get("within_established"):
            lines.append(f"    within what is established: "
                         f"{req['within_established']}")
    for req in doc.get("refused") or []:
        lines.append(f"{req['step']:2d}. {req['method']} {req['path']} "
                     f"REFUSED [{req['shape']}]: {req['reason']}")
    return lines
