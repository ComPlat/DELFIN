"""The last check before an approved ELN write leaves, and the copy it keeps.

Input: the id of a grant and the text its digest was taken over -- every
request and file of the plan a person read. Output: a :class:`Release`, which
:meth:`delfin.lab.eln_api.Client.send_approved` asks for each request.

WHY HERE. Every approved write passes that one method. Before, it checked
that ``digest`` had the form of a digest, and that a grant had been used was
up to each caller. Now the transport itself asks, whatever the caller did:

* the digest is the SHA-256 of the text, so the text is what was approved;
* the ledger holds a grant for it that this person signed, used just now;
* verb, path and body are one of the text's requests, and that one has not
  been sent under this grant before (kept in the ledger, so a second process
  cannot send it either); a file is one of the text's files, by its hash.

Two things are not known when the person approves: the key of an uploaded
file and the id of an entry an earlier request of the same grant creates.
The text carries a stand-in for each. A stand-in stands for one value, and an
id has to be one this release was answered with.

THE COPY. An ELN has no undo through its API, and an update replaces whole
fields. So :func:`keep` reads the element once more right before the write
and saves the server's answer in full. No copy, no write. The read also
closes most of the gap between building the request and sending it: a field
that differs from the read the request was built on refuses the write. What
is left is the time between this read and the write, for which the API has no
condition to send along; the copy and the read-back show such a change.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Optional

#: An id at or above this stands for an entry that is not created yet.
STAND_IN = 10 ** 15

#: Keys of an answer whose rows were there before the write.
_NOT_MADE = frozenset({"tag", "collections", "user_labels"})

#: Stands for the key of the file with this place in the plan.
KEY_MARK = "upload-key-%d"
_KEY = re.compile(r"upload-key-(\d+)")

#: How long after its grant was used a plan may still be sending, seconds.
RELEASE_S = 3600.0

_CHUNK = "/api/v1/attachments/upload_chunk"
_CHUNK_END = "/api/v1/attachments/upload_chunk_complete"

#: Routes that create something or move whole elements between collections:
#: there is no earlier state of one element to keep. The request itself is
#: kept, which names the elements and the collections.
_NO_BEFORE = frozenset({"/api/v1/collection_elements"})


def digest_of(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def _wire(value: Any) -> Any:
    return json.loads(json.dumps(value, default=str))


class Release:
    """One used grant and the requests it covers."""

    def __init__(self, approval: str, text: str) -> None:
        self.approval, self.digest = str(approval), digest_of(text)
        doc = json.loads(text)
        self.url, self.files = doc[0], []
        if isinstance(doc[1], list):                    # a run's upload
            self.steps = doc[1]
        elif isinstance(doc[2], str):                   # one draft
            self.steps = [doc[1:4]]
        else:                                           # eln_work.Plan
            self.steps, self.files = doc[2], doc[3]
        self._bound: dict = {}
        self._made: set = set()
        self._given: set = set()
        self._parts: dict = {}

    # -- asked by the transport -------------------------------------------

    def refuse(self, base_url: str, method: str, path: str, body: Any,
               form: Optional[dict], files: Any) -> str:
        """Why this request is not covered, or "". Marks a covered one sent."""
        from . import eln_api, store
        if eln_api.display_url(base_url) != self.url:
            return f"the approval is for {self.url}"
        if path in (_CHUNK, _CHUNK_END):
            with store.state() as doc:
                why = self._not_signed(doc)
            return why or self._file(path, body, form, files)
        if form or files:
            return "a file goes only to the upload routes"
        body = _wire(body)
        with store.state() as doc:
            why = self._not_signed(doc)
            if why:
                return why
            sent = doc["eln_writes"][self.approval].setdefault("sent", [])
            again = False
            for index, (verb, where, wanted) in enumerate(self.steps):
                bound = dict(self._bound)
                if verb != method or not self._path(where, path, bound):
                    continue
                if not (self._fits(wanted, body, bound)
                        or self._on_new(where, wanted, body, bound)):
                    continue
                if index in sent:
                    again = True
                    continue
                sent.append(index)
                self._bound = bound
                self.gave(body)
                return ""
        return ("this request was already sent under this approval" if again
                else "this request is not part of what was approved")

    def gave(self, body: Any) -> None:
        """Remember the ids a sent request named: entries that were there.

        A reaction names its starting materials and its collection by id;
        the answer repeats them. They were not made by this release, so a
        stand-in may never bind to one of them.
        """
        if isinstance(body, dict):
            for key, value in body.items():
                if (key == "id" or str(key).endswith("_id")) \
                        and type(value) is int and value < STAND_IN:
                    self._given.add(value)
                self.gave(value)
        elif isinstance(body, list):
            for value in body:
                self.gave(value)

    def answered(self, body: Any) -> None:
        """Remember the ids in the server's answer to a write, and in a later
        read of an entry the write made.

        Not an id the request itself named (:meth:`gave`), and nothing under
        an entry's tag, collections or labels: those are other tables' rows
        that were there before, and a stand-in bound to one would release a
        change of an entry nobody approved.
        """
        if isinstance(body, dict):
            got = body.get("id")
            if type(got) is int and got not in self._given:
                self._made.add(got)
            for key, value in body.items():
                if key not in _NOT_MADE:
                    self.answered(value)
        elif isinstance(body, list):
            for value in body:
                self.answered(value)

    def read(self, path: str, body: Any) -> None:
        last = path.rsplit("/", 1)[-1]
        if last.isdigit() and int(last) in self._made:
            self.answered(body)

    # -- the parts ---------------------------------------------------------

    def _not_signed(self, doc: dict) -> str:
        from delfin.agent import trust_store
        from . import eln_write, store
        rec = (doc.get("eln_writes") or {}).get(self.approval)
        if rec is None or rec.get("digest") != self.digest:
            return "no approval of this plan is in the ledger"
        if rec.get("status") != "consumed" or not (
                0 <= store.now() - float(rec.get("consumed") or 0)
                <= RELEASE_S):
            return "its approval was not used just now"
        who = store.person()
        if rec.get("person") != who or rec.get("approver") != who:
            return "its approval is another person's"
        if trust_store.check_mac(eln_write.PURPOSE, eln_write._payload(rec),
                                 rec.get("mac")) is not True:
            return "its approval carries no valid signature of a person"
        return ""

    def _file(self, path: str, body: Any, form: Optional[dict],
              files: Any) -> str:
        if path == _CHUNK:
            key = str((form or {}).get("key"))
            if key not in self._parts and len(self._parts) >= len(self.files):
                # One stream per approved file: a new key past that would
                # upload the approved bytes again, unrecorded.
                return "every approved file already has its upload"
            for _, name, data in files or ():
                part = self._parts.setdefault(
                    key, [name, 0, hashlib.sha256()])
                part[1] += len(data)
                part[2].update(data)
                if not any(n == name == part[0] and part[1] <= size
                           for n, size, _ in self.files):
                    return "this file is not part of what was approved"
            return ""
        key = str((body or {}).get("key"))
        name, size, whole = self._parts.get(key, ["", 0, hashlib.sha256()])
        for index, entry in enumerate(self.files):
            if (KEY_MARK % index not in self._bound
                    and [name, size, whole.hexdigest()] == list(entry)
                    and (body or {}).get("filename") == name):
                self._bound[KEY_MARK % index] = key
                return ""
        return "this file is not part of what was approved"

    def _path(self, wanted: str, path: str, bound: dict) -> bool:
        ours, theirs = wanted.split("/"), str(path).split("/")
        return len(ours) == len(theirs) and all(
            self._fits(int(a), int(b), bound)
            if a.isdigit() and int(a) >= STAND_IN and b.isdigit() else a == b
            for a, b in zip(ours, theirs))

    def _fits(self, wanted: Any, got: Any, bound: dict) -> bool:
        if isinstance(wanted, dict):
            return isinstance(got, dict) and wanted.keys() == got.keys() \
                and all(self._fits(v, got[k], bound)
                        for k, v in wanted.items())
        if isinstance(wanted, list):
            return isinstance(got, list) and len(wanted) == len(got) and all(
                self._fits(a, b, bound) for a, b in zip(wanted, got))
        if isinstance(wanted, str) and _KEY.fullmatch(wanted):
            return bound.get(wanted) == got
        if type(wanted) is int and wanted >= STAND_IN:
            if type(got) is not int or got not in self._made:
                return False
            return bound.setdefault(wanted, got) == got
        if isinstance(wanted, bool) or isinstance(got, bool):
            return wanted is got
        return wanted == got

    def _on_new(self, where: str, wanted: Any, got: Any, bound: dict) -> bool:
        """The two ways a request on an entry of this release may differ.

        It is built again once the entry exists, and then carries the labels
        the entry has. Its ``analyses`` container may be there or not, unlike
        what was expected of an entry that did not exist; both are containers
        of this release's own entry.
        """
        if not isinstance(wanted, dict) or not isinstance(got, dict):
            return False
        if any(p.isdigit() and int(p) >= STAND_IN for p in where.split("/")) \
                and "user_labels" not in wanted:
            return self._fits(wanted, {k: v for k, v in got.items()
                                       if k != "user_labels"}, bound)
        try:
            [ours], [theirs] = (one["container"]["children"]
                                for one in (wanted, got))
            if ours["container_type"] != "analyses" \
                    or not (ours["is_new"] is True or ours["id"] >= STAND_IN) \
                    or not (theirs["is_new"] is True
                            or theirs["id"] in self._made):
                return False
            same = {k: ours[k] for k in ("container_type", "children")}
            return self._fits(
                {"container": {**wanted["container"], "children": [same]}},
                {**got, "container": {**got["container"], "children": [
                    {k: theirs[k] for k in same}]}}, bound)
        except (KeyError, TypeError, ValueError):
            return False


# ---------------------------------------------------------------------------
# The copy of what was there
# ---------------------------------------------------------------------------

def folder() -> Path:
    """Where the copies are: ``eln_history`` in the lab directory, 0700."""
    from . import store
    out = store.ensure_lab_dir() / "eln_history"
    out.mkdir(mode=0o700, exist_ok=True)
    return out


def read_path(method: str, path: str, body: Any, reads: str = "") -> str:
    """The route that shows what ``method path`` is about to change, or ""."""
    if method == "POST" or path in _NO_BEFORE \
            or path.rsplit("/", 1)[0] in _NO_BEFORE:
        return ""
    if reads:
        return reads
    if path == "/api/v1/cell_lines":
        return f"{path}/{(body or {}).get('cell_line_sample_id')}"
    return path.replace("/wellplates/resize/", "/wellplates/")


def row_of(answer: Any) -> dict:
    """The element in an answer, which is wrapped for most types."""
    if not isinstance(answer, dict):
        return {}
    return next((v for v in answer.values()
                 if isinstance(v, dict) and "id" in v), answer)


#: A reaction's materials are lists of its own in an answer.
_MATERIALS = ("starting_materials", "reactants", "solvents",
              "purification_solvents", "products", "variations")


def changed_since(old: Any, now: Any, body: Any) -> list:
    """The fields of the write that are not as they were when it was built."""
    old, now = row_of(old), row_of(now)
    names = {"updated_at", "container", *(body or {})}
    if "materials" in names:
        names.update(_MATERIALS)
    return sorted(n for n in names if n in old and old[n] != now.get(n))


def keep(release: Release, *, server: str, method: str, path: str, body: Any,
         read: str, before: Any) -> Path:
    """Save the state before one write, then answer where. Raises OSError."""
    from . import store
    now = datetime.now(timezone.utc)
    text = json.dumps(before, sort_keys=True, ensure_ascii=False)
    raw = json.dumps({
        "saved": now.isoformat(), "approval": release.approval,
        "digest": release.digest, "person": store.person(), "server": server,
        "request": {"method": method, "path": path, "body": _wire(body)},
        "read": read, "before_sha256": digest_of(text), "before": before,
    }, indent=1, ensure_ascii=False, default=str).encode("utf-8")
    stamp = now.strftime("%Y%m%dT%H%M%S.%fZ")
    out = folder() / f"{stamp}-{release.approval}.json"
    fd = os.open(out, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(fd, "wb") as handle:
        handle.write(raw)
        handle.flush()
        os.fsync(handle.fileno())
    return out
