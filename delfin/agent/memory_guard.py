"""The memory boundary: scrub a text on the way IN, certify a removal on the way OUT.

Two mechanisms, both of which a memory store needs and neither of which it may
own privately.

**One scrub primitive.** A text DELFIN KEEPS is not a text it passes on. The
gate for text passed on (``output_guard.scrub_secrets``) promises to return its
INPUT when a pass fails, which is right for a tool result -- blanking one on a
transient keyring failure would cost the run its output -- and wrong for a
value written to a store for good, because "unchanged" then means both "no
secret here" and "the scan never finished". Measured on the base, with one
secret shape pass raising and the exact pass healthy:

    output_guard.scrub_secrets(text)              -> token still in the text
    output_guard.scrub_secrets_certified(text)    -> (WITHHELD, False)
    memory_store.save_memory(text)                -> token ON DISK, index returned

So the two gates disagreed and the weaker one was the one that kept text. This
module is the keeping gate, and every memory writer asks it: the flat store, the
typed store, a queued share and a swarm finding.

It does not re-implement the scan. It calls
``state_paths.without_secrets_in`` -- the certified primitive the user model,
the private lesson store and ``knowledge_store`` already use -- and reuses
``state_paths.SecretsUnscannable`` as its refusal, so ONE exception type reaches
every caller that catches a memory refusal. What it adds is the one thing those
callers cannot do for themselves: a refusal is RECORDED, because a write that
silently did not happen is a memory the person believes is stored.

**A removal nobody certified.** ``delete_typed_memory(scope="all")`` was
``project or user``: a name present in BOTH stores deleted the first copy and
returned a path while the user-wide copy stayed in every later prompt. Measured
on the base:

    delete(scope="all") reported a path : True
    the fact is STILL in the user store : 1

``forget_typed_memory`` deletes from every store the scope names, then SCANS for
what is left -- a surviving copy and a surviving ``MEMORY.md`` pointer both
count -- and says which of the two answers it has: certified by that scan, or
not certified and why. It never reports a removal it did not verify.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

from .state_paths import SecretsUnscannable

#: The refusal a memory writer raises when the scrub could not certify a value.
#: The SAME class ``user_model`` and ``knowledge_private`` raise: a caller that
#: catches a memory refusal catches every memory writer's, and there is one
#: vocabulary for it instead of one per module.
MemoryUnscannable = SecretsUnscannable

#: The scopes each spelling of ``scope`` searches, in the order the deletion
#: tries them. ``"all"`` is BOTH stores -- the name is in the block a later
#: session recalls, and the recall merges the two stores, so deleting from one
#: leaves a fact that is still read.
_SCOPES: dict[str, tuple[str, ...]] = {
    "all": ("project", "user"),
    "project": ("project",),
    "user": ("user",),
}


def scrub_for_keeping(text, *, store: "Path | str | None" = None) -> str:
    """``text`` scrubbed for a store, or :class:`MemoryUnscannable`.

    Input: the text about to be written and, for the event and the message, the
    store it is going to. Output: the scrubbed text, always a ``str``.

    Fails CLOSED in the only way that helps a KEPT value: it refuses. It does
    not substitute the placeholder, because a placeholder in place of the text
    is data LOSS that reads as a successful write -- measured in a real run on a
    host whose credential store could not be read, where the certified scrub
    withholds for ANY text and every fact of the user model became one marker
    while the caller was told the write had succeeded.

    A refusal records one ``memory_unscannable`` event naming the STORE and
    never the text: the text is what could not be scanned, so it may hold the
    credential, and the event reaches the containment panel and the attention
    inbox. Deduped per store, so a distill pass that tries twenty lines records
    one refusal rather than twenty.
    """
    try:
        from .state_paths import without_secrets_in

        return without_secrets_in(str(text or ""))
    except MemoryUnscannable:
        _note_refusal(store)
        raise
    except Exception as exc:  # noqa: BLE001 -- any redactor error refuses the write
        _note_refusal(store, type(exc).__name__)
        raise MemoryUnscannable(
            "not stored: the text could not be scanned for credentials "
            f"({type(exc).__name__}); nothing was written, and what the store "
            "already held is unchanged.") from exc


def _note_refusal(store, error: str = "") -> None:
    """Record one refusal, naming the store. Never raises.

    Best-effort like every other containment record: the refusal itself has
    already happened and its own bookkeeping may not become the failure a
    caller sees.
    """
    try:
        from . import security_events

        where = Path(str(store)).name if store else "memory"
        detail = (f"the text could not be scanned for credentials "
                  f"({where}{', ' + error if error else ''}); "
                  "nothing was written")
        security_events.record_once(("memory_unscannable", where),
                                    "memory_unscannable", "memory_store",
                                    detail)
    except Exception:  # noqa: BLE001 -- the refusal is the outcome; the record is its channel
        pass


def memory_matches_name(rec: dict, target: str) -> bool:
    """Whether one store record answers to ``target`` (a name, slug or file).

    ONE rule, used by the deletion that finds the file and by the scan that
    certifies it is gone: two copies of the matching would drift, and a scan
    that matches more loosely than the delete reports leftovers forever while
    one that matches more tightly certifies a removal it never looked for.
    """
    target = str(target or "").strip().lower()
    if not target:
        return False
    return (rec["file"].lower() == target
            or rec["file"].lower() == target + ".md"
            or rec["name"].lower() == target
            or rec["name"].lower() == target.removesuffix(".md"))


def match_record(records: Iterable[dict], target: str) -> "dict | None":
    """The first record answering to ``target``, or None.

    ONE matching rule and one loop, used by the deletion that finds the file and
    by the scan that certifies it is gone: two copies drift into a removal that
    can never be certified, or one certified without having looked.
    """
    for rec in records:
        if memory_matches_name(rec, target):
            return rec
    return None


@dataclass(frozen=True)
class ForgetResult:
    """What a removal did, and how it knows.

    ``scanned`` says the verification scan RAN. ``certified`` says it ran AND
    found nothing left. They are separate because the interesting failure is a
    removal that happened and could not be checked: the file is gone, a pointer
    or a second copy may not be, and the caller must be able to tell that apart
    from a verified removal instead of reading one word for both.

    ``removed`` holds what was actually deleted, so a caller can name it. A
    result with an empty ``removed`` is a miss, not a removal.
    """

    name: str
    removed: tuple[Path, ...] = ()
    scanned: bool = False
    certified: bool = False
    note: str = ""

    def describe(self) -> str:
        """One line for a terminal or a tool result.

        A certified removal names its evidence; an uncertified one says so in
        words the user can act on, because "deleted" beside a fact that is still
        recalled is the defect this module exists for.
        """
        if not self.removed:
            return (f"no memory named {self.name!r} — /memories lists them")
        paths = ", ".join(str(p) for p in self.removed)
        if self.certified:
            return (f"deleted {self.name} → {paths} "
                    "(removal certified: a scan found no copy left)")
        return (f"deleted {self.name} → {paths} — NOT CERTIFIED: "
                f"{self.note or 'the removal was not verified'}")

    def tool_answer(self) -> dict:
        """The ``forget`` tool's answer for a removal (``removed`` non-empty).

        ``status`` stays ``"deleted"`` so a caller that read only that key
        keeps working; ``certified`` and, when false, ``not_certified_because``
        say whether a scan verified it, so the model is never told "deleted"
        for a copy that is still recalled without being told it was not
        checked.
        """
        out = {"status": "deleted", "name": self.name,
               "certified": self.certified, "result": self.describe()}
        if not self.certified:
            out["not_certified_because"] = (
                self.note or "the removal was not verified")
        return out


def delete_in_every_store(delete_one, repo_root, name_or_file) -> "Path | None":
    """``delete_one`` for every store the removal must reach; the first path gone.

    ``delete_one`` is ``memory_store.delete_typed_memory``, which stays the
    FILE-removal primitive so it has one owner; this owns only the traversal.
    The ``or`` it replaces asked the project store, took the first answer and
    stopped -- measured on the base, a name present in BOTH stores lost the
    project copy while the user-wide copy stayed in every later prompt.
    """
    found = [delete_one(repo_root, name_or_file, scope=one)
             for one in _SCOPES["all"]]
    return next((p for p in found if p is not None), None)


def forget_typed_memory(repo_root, name_or_file, scope: str = "all"
                        ) -> ForgetResult:
    """Delete a typed memory from every store ``scope`` names, and certify it.

    Input: the workspace, the name / slug / filename, and the scope --
    ``"all"`` (both stores, the default the entry points use), ``"project"`` or
    ``"user"``. Output: :class:`ForgetResult`.

    The deletion reuses ``memory_store.delete_typed_memory`` per store rather
    than re-implementing it: that function owns the file removal and the index
    rewrite, and a second copy would be a second set of rules about what a
    store's index line looks like.

    The scan afterwards lists the same stores again and reads their
    ``MEMORY.md``. It is what makes ``certified`` mean something: it is the only
    evidence that the name is gone from what a later session recalls. When it
    cannot run -- the store will not list, the index will not read -- the result
    says not certified and names the reason, and nothing is claimed.
    """
    from . import memory_store

    name = str(name_or_file or "").strip()
    scopes = _SCOPES.get(str(scope or "all").strip().lower(), ("project",))
    if not name:
        return ForgetResult(name=name, note="no name given")
    removed: list[Path] = []
    trouble = ""
    for one in scopes:
        try:
            path = memory_store.delete_typed_memory(repo_root, name, scope=one)
        except Exception as exc:  # noqa: BLE001 -- a store that will not list is reported, not raised
            trouble = f"the {one} store could not be searched ({type(exc).__name__})"
            break
        if path is not None:
            removed.append(path)
    if not removed:
        return ForgetResult(name=name, note=trouble or "no match in the stores searched")
    scanned, note = _scan_for_leftovers(repo_root, name, scopes, removed)
    return ForgetResult(name=name, removed=tuple(removed), scanned=scanned,
                        certified=scanned and not note, note=note)


def _scan_for_leftovers(repo_root, name: str, scopes: Iterable[str],
                        removed: Sequence[Path]) -> tuple[bool, str]:
    """``(the scan ran, what is still there or why it could not be checked)``."""
    from . import memory_store

    try:
        for one in scopes:
            for rec in memory_store.list_typed_memories(repo_root, scope=one):
                if memory_matches_name(rec, name):
                    return True, f"another copy is still listed ({rec['path']})"
            index = memory_store._memory_dir_for_scope(repo_root, one) / "MEMORY.md"
            if not index.exists():
                continue
            try:
                text = index.read_text(encoding="utf-8")
            except OSError as exc:
                return False, (f"the {one} store's index could not be read "
                               f"({type(exc).__name__})")
            for path in removed:
                if f"({path.name})" in text:
                    return True, f"a MEMORY.md pointer still names {path.name}"
        return True, ""
    except Exception as exc:  # noqa: BLE001 -- a scan that did not run certifies nothing
        return False, f"the verification scan did not run ({type(exc).__name__})"
