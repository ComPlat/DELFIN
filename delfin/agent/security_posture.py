"""Which protection layers are active on THIS host, in THIS mode, and what an
unattended start requires of them.

Input: the same functions the product decides with -- never a second probe:

* filesystem cage   ``isolation_posture.isolation_status`` (which reads the
                    ``--isolate``/``--no-isolate`` setting and the host's
                    bubblewrap / Landlock / Seatbelt probes);
* network           ``api_client.child_network_enforcement`` (the probes
                    ``_bash_isolation_argv`` picks its wrapper from);
* MCP isolation     ``mcp_isolation.builtin_isolation_enabled``;
* credentials       ``credentials.keyring_status`` and
                    ``process_guard.is_protected``;
* approvals         the session's mode and who could answer
                    (``boundaries.default_asker``);
* audit log         ``audit_log._default_log_path`` + ``audit_log.verify``.

Output: one ``Layer`` per protection (``active`` / ``degraded`` /
``unavailable``, with the reason), ``format_posture`` for a person,
``posture_report`` for ``--json``, and ``start_refusal`` -- the one check the
unattended entry points call before their first turn.

Semantics. Until this module existed the effective protection was documented
(docs/SECURITY_MODEL.md) and probed per subsystem, but nothing stated it in
one place, and an unattended start could run with a weaker layer than the
person believed: ``apply_at_start`` lowers a ``bypassPermissions`` start to
``default`` without a layer and the run continues, which is right for a
person who typed the command and wrong for a swarm member, a scheduled fire
or the SSH door -- nobody typed those, and nobody reads the banner.

So two layers are REQUIRED by a start that has nobody at it:

* ``audit_log`` -- always. An unattended run whose actions cannot be
  recorded afterwards is a run nobody can review; the log is the only
  evidence that survives the process.
* ``filesystem cage`` -- when the start asks for ``bypassPermissions``
  (``all_free``) AND the machine started it (swarm member, the remote door,
  a schedule). Bypass asks nothing per command, so where no layer holds a
  command the only thing left is a reading of its text, and nobody is
  watching. Reaching it from a terminal takes two flags typed together and
  stays as it was (``isolation_posture.apply_at_start``): the person
  decided, and that path already records what it did.

The other four are reported, not required, each for a stated reason
(``_NOT_REQUIRED``): MCP containment is opt-in by design, the credential
store has a documented 0600-file fallback, the network layer holds the egress
proxy rather than nothing, and the approval layer is exactly what an
unattended run replaces.

A person may accept a missing required layer in the settings
(``agent.security_posture.allow_missing``: a list of layer keys). Every start
that runs under such an exception writes it to the audit log and records a
blocked ``posture_exception`` event, so the exception is visible afterwards
-- an exception nobody can find is the silent downgrade this replaces.

Rejected: a refusal computed from the environment alone. The mode, the
isolation setting and the required set belong to the session, and a check
that guessed them would refuse runs the product would have run.
Rejected: refusing an attended start. A person at a terminal is told, which
is what ``apply_at_start`` already does; a refusal there would stop work
somebody is watching.
Cost: the isolation, network and keyring probes, each cached per process
(the keyring one behind its own timeout); one settings read; the audit
chain is read only when the log is small (``_CHAIN_SCAN_LIMIT``).
"""

from __future__ import annotations

import hashlib
import hmac
import json
import os
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

#: The layers this report knows, in the order it prints them.
LAYERS: tuple[tuple[str, str], ...] = (
    ("filesystem_cage", "filesystem cage"),
    ("network", "command network"),
    ("mcp_isolation", "MCP process isolation"),
    ("credentials", "credential isolation"),
    ("approvals", "approval enforcement"),
    ("audit_log", "audit log"),
)

ACTIVE = "active"
DEGRADED = "degraded"
UNAVAILABLE = "unavailable"
#: The audit chain holds positive evidence that a record was changed, cut
#: or inserted. Not ``degraded`` ("holds with an accepted gap") and not
#: ``unavailable`` ("could not be checked"): this one WAS checked, and the
#: check found the evidence broken. It counts as ``missing``, so an
#: unattended start -- the case whose only durable evidence that log is --
#: is refused, and a person's accepted exception is what lets it run.
TAMPERED = "tampered"

#: Chain-problem kinds that prove a record was changed. ``checkpoint`` is
#: not one: it says NOWHERE TRUSTWORTHY WAS FOUND TO START READING FROM,
#: which is the bounded check's own limit, not a finding about the bytes --
#: refusing it would refuse every start on a large checkpointless log.
#: ``unkeyed`` is not one either: a record without a signature after the
#: signed chain started is what an agent-session write leaves (no key in
#: there, by design) -- measured 2026-12-12: a log of two keyed records,
#: one agent-session record, one keyed, verifies to ``unkeyed`` alone, and
#: refusing it would brick every unattended start that ever ran a turn.
#:
#: This set names the kinds a reader can point at as an edit; it is NOT the
#: set that refuses. ``_chain_layer`` refuses every kind that is not one of
#: the two benign ones above, so a kind added to ``audit_log._scan`` after
#: this code was written refuses too instead of passing unread (see there).
#:
#: ``anchor`` is in here with two meanings, because the store reports both
#: through one kind: the log does not end where the anchor says (a cut or a
#: rewrite), or the anchor itself could not be read. The second is "the
#: check could not run", not "a record changed" -- but an unattended start
#: whose tamper check could not run is not one that may proceed either, so
#: both refuse and the detail line quotes which of the two it was. A torn
#: tail from a crash is also in here on purpose: the evidence is broken
#: either way, and refusing costs a restart where accepting loses a run.
_TAMPER_KINDS = frozenset({
    "chain", "mac", "unparseable", "unchained", "link", "head", "anchor",
    "head_at_write", "unreadable", "rotated_empty",
})

#: The one chain-problem kind that is NOT evidence of a change: the
#: signature-free record an agent-session write leaves behind (the account
#: key is unreachable inside a session, by design). A report whose
#: problems are all of this kind says "some record was never signed", not
#: "a record was changed": DEGRADED, never TAMPERED, never a refusal.
_BENIGN_UNKEYED = frozenset({"unkeyed"})

#: The settings key that carries a person's accepted exceptions.
SETTING = "security_posture"

#: A required layer whose absence a person may accept in the settings.
#: ``approvals`` is not here: an unattended run does not ask, so there is
#: nothing to accept. Neither are the reported-only layers.
_MAY_BE_EXCUSED = ("filesystem_cage", "audit_log")

#: Why a layer is reported but not required of an unattended start. Every
#: one of them is a decision, not an omission: a required set wide enough to
#: include them would refuse every unattended run on a default install.
_NOT_REQUIRED = {
    "network": ("holds the egress proxy for a command's own sockets, not "
                "nothing; a host without it still has the domain rules"),
    "mcp_isolation": ("opt-in by design (agent.mcp_isolation); turning it on "
                      "for every host would contain servers nobody meant to "
                      "contain"),
    "credentials": ("the store falls back to a 0600 file with a stated "
                    "reason; the key never reaches a command either way"),
    "approvals": ("an unattended run is the case where nobody is asked; the "
                  "mode's own rules are what is left"),
}

#: Read the audit chain only up to this many bytes: a posture check must not
#: parse a week of records on every unattended start.
_CHAIN_SCAN_LIMIT = 4_000_000

#: At most this many chain problems are listed; the total is always printed.
_PROBLEMS_SHOWN = 2

#: Pause before the one retry of a verify whose lock was busy. The reader's
#: own wait is ``audit_snapshot.READ_LOCK_TIMEOUT_S``; this only separates
#: the two attempts.
_BUSY_RETRY_S = 0.2


@dataclass(frozen=True)
class Layer:
    """One protection: its state here, why, and whether this start needs it.

    ``state`` is ``active`` (holds), ``degraded`` (partly, or holds with an
    accepted gap), ``unavailable`` (does not hold) or ``tampered`` (was
    checked and shows evidence a record changed -- counts as missing).
    ``required`` and ``required_because`` are about THIS start: a layer can
    be unavailable and not required, and then the start goes ahead.
    """

    key: str
    label: str
    state: str
    detail: str
    required: bool = False
    required_because: str = ""

    @property
    def missing(self) -> bool:
        return self.state in (UNAVAILABLE, TAMPERED)

    def line(self) -> str:
        """One line, as ``security posture`` prints it."""
        mark = {"active": "active", "degraded": "DEGRADED",
                "unavailable": "UNAVAILABLE",
                "tampered": "TAMPERED"}.get(self.state, self.state)
        need = "  [required here]" if self.required and self.missing else ""
        return f"{self.label:<22} {mark:<12} {self.detail}{need}"


# ---------------------------------------------------------------------------
# The six probes, each the product's own
# ---------------------------------------------------------------------------

def _filesystem_cage(perms) -> Layer:
    from . import isolation_posture as IP
    status = IP.isolation_status(perms)
    if status.isolated:
        return Layer("filesystem_cage", "filesystem cage", ACTIVE,
                     f"{status.layer} holds each command a shell starts")
    if status.refuses:
        return Layer("filesystem_cage", "filesystem cage", DEGRADED,
                     "no layer here, and confinement is promised, so every "
                     f"shell command is refused ({status.reason})")
    return Layer("filesystem_cage", "filesystem cage", UNAVAILABLE,
                 f"nothing holds a shell command ({status.reason})")


def _network() -> Layer:
    try:
        from .api_client import child_network_enforcement
        state = child_network_enforcement()
    except Exception as exc:                     # noqa: BLE001
        return Layer("network", "command network", UNAVAILABLE,
                     f"not verified: {type(exc).__name__}: {exc}")
    layer = str(state.get("layer") or "")
    notice = str(state.get("notice") or "")
    if state.get("enforced") and not state.get("partial"):
        return Layer("network", "command network", ACTIVE,
                     f"{layer}: {notice}" if layer else notice)
    if state.get("enforced"):
        return Layer("network", "command network", DEGRADED,
                     f"{layer} holds part of it: {notice}")
    return Layer("network", "command network", UNAVAILABLE,
                 notice or f"layer is {layer or 'none'}")


def _mcp_isolation() -> Layer:
    try:
        from . import mcp_isolation
        on = mcp_isolation.builtin_isolation_enabled()
    except Exception as exc:                     # noqa: BLE001
        return Layer("mcp_isolation", "MCP process isolation", UNAVAILABLE,
                     f"not verified: {type(exc).__name__}: {exc}")
    if on:
        return Layer("mcp_isolation", "MCP process isolation", ACTIVE,
                     'agent.mcp_isolation = "builtin": a server runs in its '
                     "own namespace")
    return Layer("mcp_isolation", "MCP process isolation", UNAVAILABLE,
                 'agent.mcp_isolation = "off" (the shipped default): a server '
                 "runs as an ordinary process")


def _credentials() -> Layer:
    try:
        from .credentials import keyring_status
        kr = keyring_status()
    except Exception as exc:                     # noqa: BLE001
        kr = {"usable": False, "backend": "",
              "reason": f"{type(exc).__name__}: {exc}"}
    guard = ("whether this process is protected from its own commands was "
             "not checked")
    try:
        from . import process_guard
        if process_guard.is_protected():
            guard = "this process is not dumpable"
        else:
            guard = "this process is readable by its own commands"
    except Exception:                            # noqa: BLE001
        # Fail closed in what it reports: the previous wording ("could not
        # be read") read as "not verified", and a reader then took the
        # credential line as fully checked. Claim nothing instead.
        guard = ("whether this process is protected from its own commands "
                 "could not be checked")
    if kr.get("usable"):
        return Layer("credentials", "credential isolation", ACTIVE,
                     f"{kr.get('backend') or 'a keyring backend'}; {guard}")
    return Layer("credentials", "credential isolation", DEGRADED,
                 f"{kr.get('reason') or 'no keyring'}; the store is a 0600 "
                 f"file; {guard}")


def _approvals(perms) -> Layer:
    mode = str(getattr(perms, "mode", "") or "")
    try:
        from .boundaries import default_asker
        asker = default_asker(bool(getattr(perms, "supervised", False)))
    except Exception:                            # noqa: BLE001
        asker = "unknown"
    who = {"terminal": "the person at this terminal",
           "approvals": "whoever answers the approvals directory",
           "nobody": "nobody"}.get(asker, asker)
    if not mode:
        return Layer("approvals", "approval enforcement", DEGRADED,
                     "no session mode is in force; nothing states what would "
                     "be asked")
    if mode == "bypassPermissions":
        return Layer("approvals", "approval enforcement", DEGRADED,
                     f"mode {mode} asks nothing per command; the deny list "
                     "and the allow list still hold, nobody is asked")
    return Layer("approvals", "approval enforcement", ACTIVE,
                 f"mode {mode}: a command off the allow list is asked "
                 f"({who}); with nobody to ask it is refused")


def _audit_log() -> Layer:
    try:
        from . import audit_log
        path = Path(audit_log._default_log_path())
    except Exception as exc:                     # noqa: BLE001
        return Layer("audit_log", "audit log", UNAVAILABLE,
                     f"not verified: {type(exc).__name__}: {exc}")
    where = _tilde(path)
    writable, why = _writable(path)
    if not writable:
        return Layer("audit_log", "audit log", UNAVAILABLE,
                     f"{where} cannot be written: {why}")
    try:
        size = path.stat().st_size if path.exists() else 0
    except OSError:
        size = 0
    if size > _CHAIN_SCAN_LIMIT:
        # F9: a chain that was NOT read cannot report "active". It is not
        # UNAVAILABLE either: the log is there and writable, and a week of
        # records passes the cap on a busy host (38 MB measured 2026-12-08),
        # so UNAVAILABLE refused every scheduled start. Degraded says what
        # is true -- written, not verified -- in the doctor, the settings
        # tab and `delfin-agent security posture`; a start is not refused.
        #
        # A log this size is exactly what the writer's checkpoints are for
        # (audit_log.CHECKPOINT_BYTES): the chain is verified from the last
        # signed one to the end, which is bounded by construction, and the
        # layer reports what that did and did not cover. The cap below is
        # then only the answer for a log whose checkpoint is missing or not
        # trusted -- and audit_log.verify says which, in a problem, so this
        # branch is reached only for a log it could not start from.
        bounded = _bounded_report(path)
        if bounded is not None:
            return _chain_layer(where, _with_rotated(path, bounded, bounded=True),
                                bounded=True)
        # ``verify(bounded=True)`` itself could not run (it never raises, so
        # this is the import or the interpreter): fall through to the full
        # read, whose own failure is reported below.
    try:
        report = _verify(path, bounded=False)
    except Exception as exc:                     # noqa: BLE001
        # F9: an exception from verify() left the chain unread, and
        # reporting "active" here let an unattended start run with its
        # only required evidence unread. Unavailable: missing_required
        # sees it, the unattended start is refused, an attended one
        # warns with the reason.
        return Layer("audit_log", "audit log", UNAVAILABLE,
                     f"{where} is writable; the chain could not be read "
                     f"({type(exc).__name__}: {exc}) -- UNVERIFIED, "
                     "`delfin-agent audit verify`")
    return _chain_layer(where, _with_rotated(path, report, bounded=False),
                        bounded=False)


def _bounded_report(path: Path) -> Optional[dict]:
    """``audit_log.verify(bounded=True)``, or None when it could not run.

    One place decides that a start reads the chain the bounded way: the
    probe below and nothing else. Never raises -- a verifier that raised
    here would be reported by ``posture`` as an unread chain, which is the
    same answer, but the reason would be lost.
    """
    try:
        return _verify(path, bounded=True)
    except Exception:                            # noqa: BLE001
        # None (not {}) so the caller falls through to the full verify and
        # whatever it says, rather than reading this as "verified, no
        # problems" -- the full verify's own failure is UNAVAILABLE.
        # best-effort: a start is refused there, so this cannot let one through.
        return None


def _with_rotated(path: Path, report: dict, *, bounded: bool) -> dict:
    """``report`` merged with the rotated/sealed log the active chain
    continues, and with every empty ``audit-*.log`` beside it.

    The weekly rotation in ``audit_log._rotate_if_needed`` decides from the
    FIRST record's ``ts``, so a process that edited the chain can move the
    edited bytes into ``audit-YYYY-Www.log`` with one more ordinary append.
    That was measured on the unlanded `wave/w-tamper-refuses/zz-fix` arm
    (cfb104a89): the posture said `active` on the fresh one-record log while
    ``audit_log.verify_all`` still named the tampered file one directory
    entry away. A start therefore reads the log the active chain continues
    too.

    Which file that is comes from the chain, not from a name: the active
    log's first record carries ``prev``, the hash of the last line of the
    log it continues, and every file beside it that ends on that line is
    read (``_continued_logs``). Picking the last ``audit-*.log`` by name let
    a later seal of the same week sort out of reach, and let any file with a
    later name stand in for the edited one. A byte copy of the original ends
    on the same line, which is why every match is read, not the first.

    No writer leaves an empty ``audit-*.log`` (a rotation moves a log that
    holds records), so an empty one is a finding (``rotated_empty``).

    Small rotated files are read IN FULL even on the bounded path: a start
    that can afford the active log's bounded check can afford a small
    neighbour, and certifying only its tail would be fail-open. A large one
    is read bounded and says so (a "checkpoint" problem, which degrades but
    does not refuse).

    A sealed log (``audit rotate``) whose findings the person accepted is
    downgraded by ``_seal_acceptance`` -- never erased: the seal names the
    SHA-256 of the bytes it sealed, so a single byte changed afterwards
    reinstates the tamper verdict.

    Never turns a readable report into an unreadable one: an unverified
    rotated file becomes a problem whose kind the allow-list does not know,
    so it lands in the "cannot read, so cannot be called clean" branch and
    refuses. Returns a copy -- the caller's dict is not mutated.
    """
    culprit = str(path)
    found: list[tuple[Path, dict]] = []
    empties: list[Path] = []
    try:
        empties = _empty_rotated_logs(path)
        for rotated in _continued_logs(path):
            culprit = str(rotated)
            found.append((rotated, _rotated_report(rotated, path,
                                                   bounded=bounded)))
    except Exception as exc:                     # noqa: BLE001
        # FAIL CLOSED: bytes this layer could not read are bytes a start
        # would run on; an unread rotated file refuses rather than passing
        # as clean on the strength of the active file alone. The problem is
        # filed against the rotated file when its name was learned, else
        # against the active one, and the exception text says which.
        merged = dict(report)
        merged["problems"] = [{
            "line": 0, "kind": "rotated_unread",
            "detail": f"{type(exc).__name__}: {exc}", "file": culprit}] + [
            dict(p, file=str(path)) for p in (report.get("problems") or [])]
        merged["where_of"] = {str(path): "", culprit: "(rotated) "}
        return merged
    if not found and not empties:
        return report
    merged = dict(report)
    merged["problems"] = [
        {"line": 0, "kind": "rotated_empty", "file": str(p),
         "detail": f"{p.name} is empty: no writer leaves an empty rotated "
                   "log, so it was put there"} for p in empties]
    merged["where_of"] = {str(path): "",
                          **{str(p): f"{p.name} " for p in empties}}
    accepted = ""
    for rotated, other in found:
        merged["problems"] += [dict(p, file=str(rotated))
                               for p in (other.get("problems") or [])]
        merged["records"] = (int(merged.get("records") or 0)
                             + int(other.get("records") or 0))
        merged["where_of"][str(rotated)] = f"{rotated.name} "
        accepted = accepted or str(other.get("accepted") or "")
    merged["problems"] += [dict(p, file=str(path))
                           for p in (report.get("problems") or [])]
    if accepted:
        merged["accepted"] = accepted
    return merged


def _continued_logs(path: Path) -> list[Path]:
    """Every ``audit-*.log`` beside ``path`` whose last line is the one the
    active chain's first record continues (its ``prev``).

    Empty when the active log is absent or empty, or its first record
    starts a chain (``prev`` is the genesis value). A first record that
    cannot be parsed yields nothing here: ``verify`` of the active log
    already reports it.
    """
    from . import audit_log
    try:
        fd = os.open(str(path), os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0))
    except FileNotFoundError:
        return []
    try:
        head = os.pread(fd, 64 * 1024, 0)
    finally:
        os.close(fd)
    try:
        first = json.loads(head.split(b"\n", 1)[0].decode("utf-8"))
    except ValueError:
        return []
    prev = str(first.get("prev") or "") if isinstance(first, dict) else ""
    if not prev or prev == audit_log.GENESIS:
        return []
    return [p for p in sorted(path.parent.glob("audit-*.log"))
            if not p.is_symlink() and audit_log._ends_on(p, prev)]


def _empty_rotated_logs(path: Path) -> list[Path]:
    """The ``audit-*.log`` files beside ``path`` that hold no byte."""
    return [p for p in sorted(path.parent.glob("audit-*.log"))
            if not p.is_symlink() and p.stat().st_size == 0]


def _rotated_report(rotated: Path, active: Path, *, bounded: bool) -> dict:
    """``verify`` of one rotated log, its findings downgraded only by a
    recorded act of a person (a seal, a restart) that still covers it."""
    from . import audit_log
    big = False
    try:
        big = rotated.stat().st_size > _CHAIN_SCAN_LIMIT
    except OSError:
        big = True          # unreadable size: do not give it the cheap path
    other = audit_log.verify(rotated, bounded=bool(bounded and big))
    if not other.get("problems"):
        return other
    accepted, note = _seal_acceptance(rotated, other)
    if accepted:
        return dict(other, problems=[], records=other.get("records"),
                    accepted=note)
    accepted, note = _restart_acceptance(rotated, other, active)
    if accepted:
        # A restart is the recorded act that re-holds the layer: the chain
        # starts from the signed restart record and this closed log is
        # byte-identical to what it closed. Main's contract is ACTIVE with
        # the restarted note (who, when, why) -- not the seal's "accepted
        # gap" (DEGRADED), which is rotate's state.
        return dict(other, problems=[], records=other.get("records"))
    if note:
        return dict(other, problems=[
            dict(p, detail=f"{p.get('detail')}; {note}")
            for p in (other.get("problems") or [])])
    return other


def _seal_acceptance(rotated: Path, report: dict) -> tuple[bool, str]:
    """(accepted, note) for the findings in ``rotated``.

    ``audit rotate`` leaves a signed seal record as the LAST line of the file
    it seals. The acceptance is honoured -- ``accepted=True`` -- only when
    every one of these holds:

    1. the last record really is a ``sealed`` seal record;
    2. the account key is available here, and the seal line's MAC verifies
       against the re-serialized record -- without the key a reader cannot
       tell a person's seal from an attacker's, so it must not honour one
       (fail closed: keyless starts then still refuse and must use the
       settings exception instead);
    3. the byte offset where the seal line begins is exactly the
       ``prefix_bytes`` the seal recorded, and the SHA-256 of everything
       before it matches ``sha256_prefix`` -- so the covered evidence is
       byte-identical to what the person accepted;
    4. every finding kind is one a person could have accepted (a chain
       finding, an unsigned record, a missing checkpoint), not a kind this
       version has never seen.

    Together with 2 and 3 the seal line's MAC pins the last line and the
    digest pins all bytes before it, so ``1..4`` pin every byte of the file:
    a single edit after sealing -- including an edit of the seal itself --
    breaks 2 or 3, ``accepted`` is False, and the findings stand as
    TAMPERED. Acceptance therefore never erases evidence; it records it.
    A non-empty ``note`` with ``accepted=False`` explains why the seal was
    rejected and is shown beside the findings.
    """
    try:
        from . import audit_log
        from .audit_cmd import seal_cover
        last = audit_log.read_last_n(1, log_path=rotated)
        seal = dict(last[-1]) if last else None
        if (not isinstance(seal, dict) or seal.get("tool") != "audit_rotate"
                or seal.get("decision") != "sealed"):
            return False, ""
        from .audit_ownership import reader_key
        key = reader_key(audit_log._PURPOSE)   # a reader creates no key
        tag = str(seal.pop("mac", "") or "")
        if key is None or not tag:
            return False, ""
        body = json.dumps(seal, ensure_ascii=False)
        if not hmac.compare_digest(
                hmac.new(key, body.encode("utf-8"),
                         hashlib.sha256).hexdigest(), tag):
            return False, ("the seal's signature does not verify -- the seal "
                           "line itself was changed")
        offset, digest = seal_cover(rotated)
        if (offset != int(seal.get("prefix_bytes") or -1)
                or not hmac.compare_digest(
                    digest, str(seal.get("sha256_prefix") or ""))):
            return False, ("the sealed bytes no longer hash to the value in "
                           "the signed seal -- the file changed after sealing")
        kinds = {str(p.get("kind")) for p in (report.get("problems") or [])}
        if not kinds <= (_TAMPER_KINDS | _BENIGN_UNKEYED | {"checkpoint"}):
            return False, ("the sealed log carries a finding kind this version "
                           "does not know, so it cannot be called accepted")
        n = len(report.get("problems") or [])
        return True, (f"{rotated.name}: {n} finding(s) accepted by the person "
                      f"when sealed ({str(seal.get('reason') or '')[:80]}) -- "
                      "the bytes still hash to the value in the signed seal")
    except Exception:                              # noqa: BLE001
        # Best-effort only in the sense that it cannot clear the findings:
        # any failure leaves them standing and the layer tampered.
        return False, ""


def _restart_acceptance(rotated: Path, report: dict, active: Path) -> tuple[bool, str]:
    """(accepted, note) for the findings in ``rotated`` after a restart.

    ``audit restart`` is the other recorded act a person has: it closes the
    broken log and states every closed log's path, size, last-line hash and
    verify verdict in a signed ``audit_chain_restarted`` record (the
    ``closed`` entries). Main's contract is that after a restart the audit
    layer holds; the rotated read here re-reads the closed log and would
    otherwise reinstall its findings forever.

    The acceptance is honoured -- ``accepted=True`` -- only when all of
    these hold:

    1. the ACTIVE log's last record is a restart record, and ``verify`` has
       already checked its ``mac`` (the account key verified it there, so
       no attacker without the key could have written it);
    2. the rotated log is one the record closed: its path appears in the
       record's ``closed`` entries, with ``size`` and ``last`` matching the
       file NOW on disk (its byte length and last line hash);
    3. the record states the closed log's problems -- they are not erased,
       they are the acceptance: the person saw them and explained them in
       the ``--reason``.

    The bytes are pinned by 2: a closed log edited after the restart no
    longer matches ``size``/``last``, ``accepted`` is False, and the
    findings stand as TAMPERED. A non-empty ``note`` with ``accepted=False``
    says why the restart does not cover this rotated file.
    """
    try:
        from . import audit_log
        from .audit_restart import KIND
        # The restart record is the FIRST record of the fresh chain
        # (audit_restart writes it through ``_append_locked`` into the empty
        # log), and appends keep coming after it -- so the last record is
        # usually an ordinary one. The chain holds from the recorded act
        # only while it still STARTS there: read the first record.
        records = audit_log.read_last_n(1 << 16, log_path=active)
        rec = records[0] if records else None
        if (not isinstance(rec, dict) or rec.get("tool") != KIND
                or rec.get("decision") != "restart"):
            return False, ""
        closed = rec.get("closed") if isinstance(rec.get("closed"), list) else []
        entry = next((c for c in closed
                      if isinstance(c, dict)
                      and os.path.realpath(str(c.get("path") or "")) ==
                      os.path.realpath(rotated)), None)
        if entry is None:
            return False, ("the restart record does not name this rotated "
                           "log, so its findings are not covered")
        try:
            size_now = rotated.stat().st_size
        except OSError:
            return False, ""
        last_now = audit_log._line_hash(
            audit_log._last_line_before(rotated, size_now)[0]
            if size_now else b"")
        if (entry.get("size") != size_now
                or str(entry.get("last") or "") != last_now):
            return False, ("the closed log changed after the restart -- its "
                           "size or last line no longer matches the signed "
                           "record")
        n = len(report.get("problems") or [])
        return True, (f"{rotated.name}: {n} finding(s) stated in the restart "
                      f"record ({str(rec.get('reason') or '')[:80]}) -- the "
                      "closed log is byte-identical to what it closed")
    except Exception:                              # noqa: BLE001
        # Fail closed: anything unreadable leaves the findings standing.
        return False, ""


def _verify(path: Path, *, bounded: bool) -> dict:
    """``audit_log.verify``, retried ONCE when the log's lock was busy.

    Busy means another process held the lock past the reader's deadline, so
    nothing was read: one retry lets an append in flight finish. A second
    busy stays busy, and ``_chain_layer`` refuses it with its own reason.
    """
    from . import audit_log
    kw = {"bounded": True} if bounded else {}
    report = audit_log.verify(path, **kw)
    if report.get("busy"):
        time.sleep(_BUSY_RETRY_S)
        report = audit_log.verify(path, **kw)
    return report


def _chain_layer(where: str, report: dict, *, bounded: bool) -> Layer:
    """The audit layer for a verify report, in the words the report supports.

    A bounded report never yields ACTIVE-on-the-whole-chain: it says how far
    back the check reached and leaves the rest to the sentence, so nobody
    reads "chain intact" over bytes that were not read.

    The report may cover a rotated/sealed file as well as the active one
    (see ``_with_rotated``): a finding in either refuses, and every line
    quoted is prefixed with the file it came from, so "line 4" is never
    ambiguous about which file it is line 4 of.
    """
    problems = list(report.get("problems") or [])
    records = int(report.get("records") or 0)
    since = int(report.get("verified_from") or 0)
    where_of = report.get("where_of") or {}
    accepted = str(report.get("accepted") or "")
    if accepted and not problems:
        return Layer("audit_log", "audit log", DEGRADED,
                     f"{where} is writable, chain intact ({records} record(s)); "
                     f"{accepted}")
    if report.get("busy"):
        # UNAVAILABLE, not TAMPERED: the lock was held on both attempts, so
        # nothing was read and nothing was found. Still refused: an
        # unattended start does not run on a chain nobody could check.
        return Layer("audit_log", "audit log", UNAVAILABLE,
                     f"{where} is writable; the chain is BUSY, not verified "
                     "-- its lock was held by another process on both "
                     "attempts. This is not evidence of an edit; "
                     "`delfin-agent audit verify` reads it again")
    if problems:
        shown = "; ".join(
            f"{where_of.get(p.get('file'), '')}"
            f"line {p.get('line')}: {p.get('kind')}"
            for p in problems[:_PROBLEMS_SHOWN])
        more = (f" and {len(problems) - _PROBLEMS_SHOWN} more"
                if len(problems) > _PROBLEMS_SHOWN else "")
        if all(p.get("kind") == "checkpoint" for p in problems):
            # Not a fault in the chain: the bounded check had nowhere
            # trustworthy to start, so nothing was read. Saying "an edited
            # line" here would accuse a log of a change nobody looked for.
            # A big log without a trustworthy checkpoint is the person's
            # to close: `audit restart` moves it aside (sealed, verified,
            # its findings stated) and starts a fresh chain a bounded
            # start CAN read -- the one route that fixes the size, not
            # just re-reads it (2026-12-19 log).
            return Layer("audit_log", "audit log", DEGRADED,
                         f"{where} is writable; the chain is UNVERIFIED in "
                         f"bounded time -- {problems[0].get('detail')}{more}"
                         "\n`delfin-agent audit verify` reads it all; "
                         "`delfin-agent audit restart --reason TEXT` closes "
                         "the log and starts a chain a bounded start can "
                         "read (an intact one needs --force)")
        if all(p.get("kind") in _BENIGN_UNKEYED for p in problems):
            # A record without a signature after the signed chain started
            # is what an agent-session write leaves: inside a session the
            # account key is unreachable by design. Nothing here shows a
            # record changed; refusing would end every unattended start on
            # a host whose log ever carried one (measured 2026-12-12).
            return Layer("audit_log", "audit log", DEGRADED,
                         f"{len(problems)} unsigned record(s) in {records} "
                         f"at {where} ({shown}{more}) -- written by a process "
                         "without the account key (an agent session); the "
                         "chain itself lines up")
        # Everything else refuses: this is an ALLOW-LIST of the two kinds
        # above, not a deny-list of known edits. A kind that is not one of
        # them -- including a kind this version has never seen, from a
        # verifier that is newer than this code -- is not a chain anybody
        # here has read and cleared, so an unattended start does not run on
        # it. Rejected: treating an unknown kind as DEGRADED "until it is
        # understood" -- that is fail-open, and the one thing a tamper check
        # may not do is answer "probably clean" about bytes it cannot name.
        # The person's way through is the same as for a proven edit
        # (``agent.security_posture.allow_missing``), and it is recorded.
        known = [p for p in problems if p.get("kind") in _TAMPER_KINDS]
        if known:
            return Layer("audit_log", "audit log", TAMPERED,
                         f"{len(problems)} problem(s) in {records} record(s) "
                         f"at {where} ({shown}{more}) -- an edited, removed "
                         "or inserted line\n`delfin-agent audit verify`")
        return Layer("audit_log", "audit log", TAMPERED,
                     f"{len(problems)} problem(s) in {records} record(s) at "
                     f"{where} ({shown}{more}) -- a finding this version "
                     "cannot read, so it cannot be called clean\n"
                     "`delfin-agent audit verify` names them")
    if bounded and since:
        return Layer("audit_log", "audit log", DEGRADED,
                     f"{where} is writable, verified since the checkpoint at "
                     f"byte {since} ({records} record(s) after it); the bytes "
                     "before it are covered by the checkpoint's signature, "
                     "not re-read -- `delfin-agent audit verify` checks all")
    # A chain a person restarted holds, and says so: who, when and why
    # (audit_restart's note), not a bare "intact" over a known break.
    restarted = next((str(n).split(": ", 1)[-1].split("; closes")[0]
                      for n in report.get("notes") or []
                      if "audit chain restarted" in str(n)), "")
    return Layer("audit_log", "audit log", ACTIVE,
                 f"{where} is writable, chain intact ({records} record(s))"
                 + (f"; {restarted}" if restarted else ""))


def _writable(path: Path) -> tuple[bool, str]:
    """Can this path be written? A path whose directory does not exist is
    writable when its nearest existing ancestor is (the writer creates it).

    Read-only on purpose: probing by creating the file would make a report
    change the thing it reports on.
    """
    probe = path.parent
    while True:
        if probe.exists():
            break
        if probe.parent == probe:
            return False, "no existing ancestor directory"
        probe = probe.parent
    if not probe.is_dir():
        return False, f"{_tilde(probe)} is not a directory"
    if not os.access(probe, os.W_OK):
        return False, f"{_tilde(probe)} is not writable by this account"
    return True, ""


def _tilde(path: Path) -> str:
    """``~/x`` for a path under the home directory, else the path itself.

    A report is a thing people paste; an account name in it names an account.
    """
    try:
        return "~/" + str(Path(path).relative_to(Path.home()))
    except Exception:                            # noqa: BLE001
        return str(path)


# ---------------------------------------------------------------------------
# The report
# ---------------------------------------------------------------------------

def posture(perms=None, *, unattended: bool = False,
            source: str = "", asked_mode: str = "") -> list[Layer]:
    """Every layer's state here, in ``LAYERS`` order, with what this start
    requires marked. Never raises.

    ``perms`` is the session's permission object (its mode and whether a
    person could answer); ``unattended`` and ``source`` decide which layers
    are required -- see :func:`_required`.

    ``asked_mode`` is the mode the start ASKED FOR, when it differs from
    ``perms.mode``. It matters because ``isolation_posture.apply_at_start``
    lowers a ``bypassPermissions`` start without a layer to ``default``
    before this check runs: judged by ``perms.mode`` alone the bypass the
    caller asked for is invisible, and the run would be allowed at a weaker
    mode than the one that was refused -- the silent downgrade this module
    exists to stop.
    """
    built = [_filesystem_cage(perms), _network(), _mcp_isolation(),
             _credentials(), _approvals(perms), _audit_log()]
    needs = _required(unattended=unattended, source=source, perms=perms,
                      asked_mode=asked_mode)
    order = {key: i for i, (key, _label) in enumerate(LAYERS)}
    out = []
    for layer in built:
        why = needs.get(layer.key, "")
        out.append(Layer(layer.key, layer.label, layer.state, layer.detail,
                         required=bool(why), required_because=why))
    out.sort(key=lambda l: order.get(l.key, len(order)))
    return out


def _required(*, unattended: bool, source: str, perms,
              asked_mode: str = "") -> dict[str, str]:
    """Which layers THIS start needs, and the one-line reason each."""
    if not unattended:
        return {}
    mode = asked_mode or str(getattr(perms, "mode", "") or "")
    needs = {"audit_log": ("an unattended run leaves no transcript of its "
                           "own, so the log is the only evidence it can be "
                           "reviewed from")}
    if mode == "bypassPermissions" and source not in ("", "person"):
        needs["filesystem_cage"] = (
            f"{source} started this run without a person at it, in "
            "bypassPermissions, which asks nothing per command: without a "
            "layer only a reading of the command's text holds it")
    return needs


def missing_required(layers: Iterable[Layer]) -> list[Layer]:
    """The required layers that do not hold, in report order."""
    return [l for l in layers if l.required and l.missing]


def format_posture(layers: list[Layer], *, header: str = "") -> str:
    """The report as a person reads it: one line per layer, then what an
    unattended start would do with them."""
    lines = []
    if header:
        lines.append(header)
    width = max((len(l.label) for l in layers), default=0)
    for layer in layers:
        mark = {ACTIVE: "active", DEGRADED: "DEGRADED",
                UNAVAILABLE: "UNAVAILABLE",
                TAMPERED: "TAMPERED"}.get(layer.state, layer.state)
        lines.append(f"{layer.label:<{width}}  {mark:<12} {layer.detail}")
    missing = missing_required(layers)
    lines.append("")
    if missing:
        lines.append("an unattended start is REFUSED here: "
                     + ", ".join(l.label for l in missing))
    else:
        lines.append("an unattended start is not refused by any layer here")
    return "\n".join(lines)


def posture_report(perms=None, *, unattended: bool = False,
                   source: str = "", asked_mode: str = "") -> dict:
    """``--json``: the same rows, as data."""
    layers = posture(perms, unattended=unattended, source=source,
                     asked_mode=asked_mode)
    return {
        "unattended": bool(unattended),
        "source": source,
        "mode": str(getattr(perms, "mode", "") or ""),
        "asked_mode": asked_mode or str(getattr(perms, "mode", "") or ""),
        "layers": [{"key": l.key, "layer": l.label, "state": l.state,
                    "detail": l.detail, "required": l.required,
                    "required_because": l.required_because}
                   for l in layers],
        "missing_required": [l.key for l in missing_required(layers)],
    }


# ---------------------------------------------------------------------------
# What an unattended entry point calls
# ---------------------------------------------------------------------------

def source_of_this_process() -> str:
    """Who started this process, as far as the environment says.

    ``swarm member`` and ``the remote door`` are the two that start an agent
    process without a person at it -- ``swarm/wave.py:_launch`` sets
    ``DELFIN_SWARM_RUN``, ``remote_gate.start_task`` sets
    ``DELFIN_REMOTE_CLIENT``. Anything else is ``person``.
    """
    if (os.environ.get("DELFIN_SWARM_RUN") or "").strip():
        return "swarm member"
    if (os.environ.get("DELFIN_REMOTE_CLIENT") or "").strip():
        return "the remote door"
    return "person"


def unattended_here(*, force: bool = False) -> bool:
    """Whether a start from this process has nobody at it, by the rule the
    entry points apply: ``--unattended``, or no terminal on stdin, or a
    process something other than a person started (a swarm member, the door).

    The same test ``cmd_run`` makes for its ceilings, so a report cannot say
    an unattended start is fine while the start itself would be refused.
    """
    if force:
        return True
    if source_of_this_process() != "person":
        return True
    try:
        import sys
        return not sys.stdin.isatty()
    except Exception:                            # noqa: BLE001
        # best-effort: this only widens which starts are called unattended,
        # and more unattended checks (start_refusal, the posture probes) can
        # only refuse more; a write/command decision is never answered here.
        return True


def exceptions_in_settings(settings: Optional[dict] = None) -> list[str]:
    """The layer keys the person accepted running without. Never raises.

    Unknown keys are dropped here and named by ``start_refusal`` in its
    record: a key that names no layer excuses nothing.
    """
    try:
        if settings is None:
            from delfin.user_settings import load_settings
            settings = load_settings() or {}
        block = ((settings.get("agent") or {}).get(SETTING) or {})
        raw = block.get("allow_missing") or []
        if isinstance(raw, str):
            raw = [raw]
        known = {key for key, _l in LAYERS}
        return [str(k).strip() for k in raw
                if str(k).strip() in known]
    except Exception:                            # noqa: BLE001
        return []


def start_refusal(*, perms=None, unattended: bool, source: str,
                  settings: Optional[dict] = None,
                  asked_mode: str = "", log: bool = True) -> str:
    """The refusal text for this start, or "" when it may go ahead.

    Reads the same detectors ``security posture`` prints. When a required
    layer does not hold the start is refused, naming that layer and the way
    out; when the person accepted it in the settings the start goes ahead and
    the exception is written to the audit log and recorded as a blocked
    ``posture_exception`` -- once per start, not once per command.

    ``asked_mode`` carries the mode the caller asked for where something
    already changed ``perms.mode`` (``apply_at_start`` lowering bypass to
    ``default``); without it the refusal would be judged against the lowered
    mode and never fire.
    """
    if not unattended:
        return ""
    try:
        layers = posture(perms, unattended=True, source=source,
                         asked_mode=asked_mode)
    except Exception as exc:                     # noqa: BLE001
        # Fail closed: an unattended start whose posture could not be read
        # is not a start whose posture holds.
        return (f"{source}: refused, the security posture could not be "
                f"verified ({type(exc).__name__}); run `delfin-agent security "
                f"posture` to see why")
    missing = missing_required(layers)
    if not missing:
        return ""
    excused = set(exceptions_in_settings(settings))
    blocking = [l for l in missing if l.key not in excused]
    if not blocking:
        _record_exception(missing, source, log=log)
        return ""
    return _refusal_text(blocking, source, excused)


def cage_demand_refusal(*, who: str, perms=None,
                        settings: Optional[dict] = None,
                        unattended: bool = True) -> str:
    """The refusal for a start that PROMISED the cage, or "" when it holds.

    ``start_refusal`` answers what an unattended start *needs*; this answers
    what a start *asked for*. They are different questions: a run may need
    nothing beyond the audit log and still promise ``--isolate``, or be a
    ``bypassPermissions`` task at the door whose whole meaning is that the
    cage is what holds it. Without this, such a start was told the cage was
    missing and then ran anyway, weaker than it said.

    Only ``filesystem_cage`` is demanded -- that is the promise being made.
    The person's exception (``agent.security_posture.allow_missing``) is the
    same one ``start_refusal`` reads, so there is one way to accept a gap and
    one place it is recorded.
    """
    try:
        layers = posture(perms, unattended=unattended, source=who)
    except Exception as exc:                     # noqa: BLE001
        # Fail closed: the cage this start promised could not be confirmed.
        return (f"{who}: refused, the filesystem cage it asks for could not "
                f"be verified ({type(exc).__name__}); run `delfin-agent "
                f"security posture` to see why")
    cage = next((l for l in layers if l.key == "filesystem_cage"), None)
    if cage is None or not cage.missing:
        return ""
    excused = set(exceptions_in_settings(settings))
    if cage.key in excused:
        _record_exception([cage], who, log=True)
        return ""
    demanded = Layer(cage.key, cage.label, cage.state, cage.detail,
                     required=True,
                     required_because=f"{who} promised confinement: without "
                     "a layer the commands it runs are held by nothing")
    return _refusal_text([demanded], who, excused)


def _refusal_text(blocking: list[Layer], source: str,
                  excused: set[str]) -> str:
    head = ("REFUSED: this %s was started with nobody at it, and "
            % ("run" if source in ("", "person") else source)
            + ("the layer it needs does not hold here: "
               if len(blocking) == 1 else
               "the layers it needs do not hold here: "))
    lines = [head.rstrip()]
    for layer in blocking:
        lines.append(f"  {layer.label}: {layer.detail}")
        lines.append(f"    why this run needs it: {layer.required_because}")
    lines.append("  nothing was run and no turn was made.")
    excused_here = [k for k in sorted(excused) if k in _MAY_BE_EXCUSED]
    if excused_here:
        # A person who accepted one layer is told the OTHER one is what
        # stopped the run: otherwise the refusal reads as if it ignored the
        # exception they wrote.
        lines.append("  your settings accept " + ", ".join(excused_here)
                     + "; " + ", ".join(l.key for l in blocking)
                     + " is not among them.")
    lines.append(
        "  To fix it: " + "; ".join(
            _fix_for(l) for l in blocking) + ".")
    lines.append(
        "  Or accept it for this account in the settings "
        f'(agent.{SETTING}.allow_missing, a list of layer keys: '
        + ", ".join(f'"{l.key}"' for l in blocking)
        + "). Every start that then runs without it is written to the audit "
          "log and recorded as a posture_exception.")
    return "\n".join(line for line in lines if line)


_FIXES = {
    "audit_log": ("make the directory holding the audit log writable, or "
                  "move the home directory"),
    "filesystem_cage": ("install bubblewrap, run on a kernel with Landlock "
                        "(Linux 5.13+), or start the run in acceptEdits or "
                        "default instead of bypassPermissions"),
}


def _fix_for(layer: Layer) -> str:
    if layer.key == "audit_log" and layer.state == TAMPERED:
        return ("run `delfin-agent audit verify` to see the line it names; "
                "if you can explain the change, seal it with "
                "`delfin-agent audit rotate --accept-damaged --reason ...` "
                "(the sealed file is kept read-only and still checked; a "
                "byte changed after sealing reinstates this refusal), or "
                f"accept the gap for this account in the settings "
                f"(agent.{SETTING}.allow_missing). Either way: do not edit "
                "it back, and note that rotating no longer hides a finding "
                "-- the file beside the active log is read too; a known "
                "break after a hand edit is restarted with `delfin-agent "
                "audit restart --reason \"<why>\" [--continues <the log "
                "moved away>]`")
    return _FIXES.get(layer.key, "see `delfin-agent security posture`")


def attended_audit_warning() -> str:
    """One line for the interactive banner when the audit chain was edited,
    "" when it was not.

    ``start_refusal`` protects unattended starts. An attended start runs
    (the person is at the keyboard and can act), but it must not run in
    silence over evidence that was edited: without this line the banner
    said "chain intact" for a log a headless start would have refused,
    and the only person who could have investigated saw nothing.

    Only TAMPERED warns. UNAVAILABLE (an unwritable log, an unreadable
    chain) is reported by `delfin-agent security posture`, the doctor and
    the settings tab, and warning on it would make every start on a
    read-only-home host noisy for no new information.

    Never raises: the banner is not a gate, and a warning builder that
    crashed a start would trade a warning for an outage.
    """
    try:
        layer = _audit_log()
    except Exception:  # best-effort: the banner must not fail the start -- start_refusal reads the layer itself and refuses on its own, so this line only widens what the person sees
        return ""
    if layer.state != TAMPERED:
        return ""
    first = (layer.detail.splitlines() or [""])[0]
    if len(first) > 160:
        first = first[:157] + "..."
    return (f"audit log ⚠ TAMPERED -- {first}. An unattended start would "
            "be REFUSED here; run `delfin-agent audit verify`")


def _record_exception(missing: list[Layer], source: str, *, log: bool) -> None:
    """One line in the audit log and one blocked event per excused start."""
    detail = ("; ".join(f"{l.key} accepted missing ({l.detail})"
                        for l in missing))
    try:
        from . import security_events
        security_events.record("posture_exception", source,
                               detail[:300], blocked=True)
    except Exception:                            # noqa: BLE001
        pass
    if not log:
        return
    try:
        from . import audit_log
        audit_log.append({"tool": "security_posture",
                          "decision": "exception",
                          "layers": [l.key for l in missing],
                          "source": source,
                          "detail": detail[:400]})
    except Exception:                            # noqa: BLE001
        pass


__all__ = [
    "LAYERS", "ACTIVE", "DEGRADED", "UNAVAILABLE", "TAMPERED", "SETTING",
    "Layer",
    "posture", "posture_report", "format_posture", "missing_required",
    "start_refusal", "source_of_this_process", "exceptions_in_settings",
    "attended_audit_warning",
]
