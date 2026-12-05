"""A lab run uploaded to the ELN: one record, and never a second copy.

Input: a finished run (``runs/<run_id>/record.json``) and the ELN's address.
Output: that run's research plan, reaction and samples created on the server
-- after a person approved THAT sequence, and not again on a second call.

WHY THIS IS NOT ``chemotion.upload()``. That function is a second request
shape built beside ``build_import`` (it walks ``request_sequence`` itself) and
its gate is a bare ``confirm=True`` flag, which an agent can pass as easily as
a person. This module builds no shape of its own: the model is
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
from typing import Optional

from . import eln_api, eln_write, store

#: The document this module writes, and the format it declares. A separate
#: file from ``record.json`` -- see the module docstring for why.
UPLOAD_FILE = "eln_upload.json"
FORMAT = "delfin.lab.eln-upload/1"
RECORD_FILE = "record.json"

#: The routes a run's upload creates elements on, and the shape name each one
#: answers to. Read from ``eln_routes.ELN_ROUTES`` (the gate that decides
#: whether a request may be sent at all) -- this map only says which of them
#: this module sends, and never widens what the gate allows.
ELEMENT_STEPS = {
    "/api/v1/research_plans": "research_plan.create",
    "/api/v1/reactions": "reaction.create",
    "/api/v1/samples": "sample.create",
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
    "reaction.create": (
        "sent as a draft in the shape ``eln_write.draft_body`` sends for a "
        "reaction -- name, collection_id and ``materials``. reaction_api.rb "
        "hands ``params[:materials]`` to Usecases::Reactions::UpdateMaterials "
        "(eln_routes: @main 2026-11-24), which is why the material lists go in "
        "that key and no attribute list is invented beside them"),
    "sample.create": (
        "the container tree is the shape the server persists: sample_api.rb "
        "runs ``sample.container = update_datamodel(params[:container])`` and "
        "container.rb's ``create_analysis_with_dataset!`` builds analysis -> "
        "dataset -> files (chemotion.SOURCES['samples'], ['containers']). The "
        "client's note covers its own DRAFT path, which sends name + "
        "collection only and so never reaches this body"),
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
    return store.ensure_lab_dir() / "runs" / str(run_id)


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
    """The elements this run already has on the server, in sequence order."""
    out = []
    for req in doc.get("requests") or []:
        key = req.get("key")
        got = (doc.get("created") or {}).get(key)
        if got:
            out.append({"key": key, "path": req.get("path"),
                        "id": got.get("id"), "name": req.get("name")})
    return out


def _describe_ids(ids: list[dict]) -> str:
    return ", ".join(
        f"{i['path'].rsplit('/', 1)[-1][:-1] if i['path'].endswith('s') else i['path']}"
        f" {i['id'] if i['id'] is not None else '(id not reported)'}"
        f" {i['name']!r}" for i in ids)


# ---------------------------------------------------------------------------
# The sequence: one model, split into what is sent and what is refused
# ---------------------------------------------------------------------------

def build_sequence(rec: dict, collection_id: int = 1) -> dict:
    """The requests an upload of ``rec`` would send, and those it refuses.

    Returns ``{"digest", "requests", "refused", "model_format"}``. The digest
    is over the SENT sequence only: a person approves what will happen, and
    the skipped steps are reported in the refusal list of the same document.
    """
    from . import chemotion

    model = chemotion.build_import(rec)          # ONE model, the file's too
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
            key = ("attachment.attach" if "attachment" in path
                   else "unknown")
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
        requests.append({
            "step": n, "key": f"{len(requests) + 1} {req.method} {path}",
            "method": req.method, "path": path, "shape": shape,
            "name": str(body.get("name") or ""),
            "body": body,
            "within_established": WITHIN_ESTABLISHED.get(shape, ""),
        })
    return {
        "digest": sequence_digest(requests),
        "requests": requests,
        "refused": refused,
        "model_format": model.get("format"),
        "unverified": list(model.get("unverified") or []),
    }


def plan(run_id: str, *, collection_id: int = 1) -> dict:
    """Build (or return) this run's upload document. Writes nothing to a server."""
    doc = stored(run_id)
    if doc is not None and doc.get("collection_id") == collection_id:
        return doc
    rec, sha, _path = load_record(run_id)
    seq = build_sequence(rec, collection_id)
    doc = {
        "format": FORMAT,
        "run_id": rec.get("run_id"),
        "record_sha256": sha,
        "collection_id": int(collection_id),
        "server": "",
        "digest": seq["digest"],
        "model_format": seq["model_format"],
        "requests": seq["requests"],
        "refused": seq["refused"],
        "unverified": seq["unverified"],
        "created": {},
        "state": "planned",
        "request_id": "",
    }
    _save(run_id, doc)
    return doc


def sequence_digest(requests: list) -> str:
    """The digest of a sequence: verb, path and body of every step it sends.

    Computed from the STORED requests, never from a fresh build.
    ``build_import`` stamps each container with fresh ``uuid4`` ids, so a
    second build of the same record is a different sequence -- which is why
    the digest has to be taken over the document that was written down and
    the send has to use those bodies.
    """
    blob = json.dumps([[r.get("method"), r.get("path"), r.get("body")]
                       for r in requests or []],
                      sort_keys=True, separators=(",", ":"), default=str)
    return hashlib.sha256(blob.encode("utf-8")).hexdigest()


def _with_check(doc: dict, run_id: str) -> dict:
    """The stored plan, after re-checking that it is still this record's.

    Two checks, and neither re-derives the sequence (see
    :func:`sequence_digest`): the record's bytes are the ones the plan was
    made for, and the body actually about to be sent is the body the digest
    was taken over. An edit to the document changes the second; a re-written
    record changes the first. Both are refusals BEFORE any request is sent.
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
    got = sequence_digest(doc.get("requests"))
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
    doc = plan(run_id, collection_id=collection_id)

    existing = _ids(doc)
    if existing and doc.get("state") == "sent":
        raise UploadRefused(
            f"run {run_id!r} is already in the ELN at "
            f"{doc.get('server') or '(the configured server)'}: "
            f"{_describe_ids(existing)}. Nothing was sent, so no duplicate was "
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

    if client is None:
        client = eln_tools._client(transport)
    if not doc.get("server"):
        doc["server"] = eln_api.display_url(client.base_url)
        _save(run_id, doc)

    if not approval:
        rec_ = _with_check(doc, run_id)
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

    _with_check(doc, run_id)
    sent = _send_all(client, doc, run_id, approval=approval, person=who)
    doc["state"] = "sent"
    _save(run_id, doc)
    return {"dry_run": False, "sent": sent["sent"], "run_id": run_id,
            "doc": doc, "skipped": len(doc["refused"]),
            "ids": _ids(doc)}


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


def _send_all(client, doc: dict, run_id: str, *, approval: str,
              person: str) -> dict:
    """Send the stored sequence once, under one grant, skipping what landed."""
    done = {"sent": 0}

    def call() -> dict:
        for req in doc["requests"]:
            if req["key"] in (doc.get("created") or {}):
                continue                    # a stopped upload continues here
            answer = client.send_approved(req["method"], req["path"],
                                          digest=doc["digest"],
                                          body=req["body"])
            doc.setdefault("created", {})[req["key"]] = {
                "id": _element_id(req["path"], answer.body),
                "status": answer.status,
                "answer_keys": sorted(answer.body) if isinstance(answer.body,
                                                                 dict) else [],
            }
            _save(run_id, doc)              # an id that landed is written down
            done["sent"] += 1
        return done

    eln_write.send_with_approval(client, call, approval=approval,
                                 digest_=doc["digest"], person=person)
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
