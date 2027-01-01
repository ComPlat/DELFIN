"""A debrief becomes a queued wave of findings, deduplicated (package wff).

The Pi runs its own DELFIN sessions and writes debriefs of what those
sessions ran into. This module turns one or more debriefs into the wave spec a
person can approve, and refuses to re-queue anything already asked for:

  `group`          findings are grouped by SIGNATURE across files, so the same
                   refusal met in two modules is one package with two
                   sightings, not two packages;
  `named_before`   a signature already named in an open PR body, in a queued or
                   started wave spec, or in ``ops/queue/findings_seen.json`` is
                   dropped -- the debrief is a stream, not a set, so the same
                   finding arrives again every night;
  `spec`           the spec is built in the shape the existing ones have
                   (``ops/queue/*-spec.json``: base, stages, arms, integrator,
                   lander, reviewer, fixer, packages), one package per group,
                   at most ``MAX_PACKAGES`` of them: a wave larger than that
                   cannot be reviewed, and the rest wait for the next one.

Nothing here starts or merges anything. ``--queue`` STAGES the wave
(:func:`stage`): the composed ``tasks.json`` and a ``staged.json`` marker in
the run directory, the shape ``rework.stage_from_record`` writes, so the run
starts only on ``delfin-agent swarm wave approve <name>`` at a terminal
(``swarm/approval.py``). It never writes ``ops/queue/queue.json``, whose
starter would start an entry with an empty ``when`` on its own. The wave then
lands through the same draft-PR and person's-merge gate as every other wave
(``swarm/land.py``).

PRIVACY. A debrief never carries what the person wrote, file contents, tool
output, a URL's query string, a token, a private host name or an account name.
It carries counts, tool names, refusal codes, the gate that spoke, public host
names of web targets, and short excerpts of DELFIN's own refusal texts -- which
DELFIN wrote. Every string that reaches a spec passes :func:`redacted`, and a
debrief that carries a credential-shaped string is REFUSED rather than cleaned
(``_scan``): a redacted key still tells the next reader where a key was.
"""
from __future__ import annotations

import hashlib
import json
import re
import secrets
from pathlib import Path
from typing import Any, Iterable

from ..state_file import write_json_atomic
from . import approval, compose, rework, wave


def _debrief_mod():
    """``delfin.agent.debrief``, imported on use: the canonical redaction
    recipe (``redact_evidence``) and control-character strip live there, and
    this module imports them rather than keeping a second, weaker copy. The
    import is per call so ``swarm/findings`` stays importable on a tree where
    the debrief verb is absent (the base), and so the two modules never form
    an import cycle at module load."""
    from .. import debrief
    return debrief

#: At most this many packages per wave. A wave larger than this cannot be
#: reviewed by one integrator and one lander, and the measured practice is
#: that the rest wait for the next wave rather than arriving unreviewed.
MAX_PACKAGES = 4

#: The keys a finding carries. ``kind`` and ``suggestion`` are what a package
#: needs (a title and the expected behaviour); ``tool``, ``code`` and
#: ``excerpt`` are the measured evidence. ``file`` and ``count`` are optional
#: sightings, not identity: a finding seen in nine files is one signature.
_FINDING_TEXT = ("kind", "suggestion")
_FINDING_OPTIONAL = ("tool", "code", "excerpt", "file", "gate")

#: Where the queue lives, relative to the repository root. The same relative
#: paths the operator's own waves use, so a person reading the directory finds
#: a from-findings wave next to the hand-written ones.
QUEUE_DIR = ("ops", "queue")
QUEUE_FILE = "queue.json"
SEEN_FILE = "findings_seen.json"

#: How much of an excerpt signs a finding. Long enough to tell two refusals of
#: one tool apart, short enough that a shell command in a refusal is the same
#: signature with and without its trailing details.
_SIG_EXCERPT = 80

#: What a signature is written as wherever a person or another wave reads it:
#: the token ``sig:<16 hex>``. A spec body, a PR body and the seen file all
#: carry it, and that is what ``named_before`` greps for.
_SIG_TOKEN = re.compile(r"sig:[0-9a-f]{16}")


class DebriefError(wave.WaveError):
    """A debrief, a queue entry or a spec that cannot be used, in prose."""


# -- the signature ------------------------------------------------------------

def _normalise(text: str, *, digits: bool = False) -> str:
    """One line of text reduced to what makes two sightings the same finding.

    Lowercased and whitespace-collapsed. ``digits`` also replaces every digit
    with ``#``, and it is asked for by the EXCERPT only: a refusal that names a
    count, a port or a line number is the same refusal with a different number
    in it, and signing the number would make every debrief its own package.

    It is NOT asked for by kind, tool or code. Measured while writing this
    module: normalising digits there grouped ``refusal number 0`` with
    ``refusal number 4`` and ``code_0`` with ``code_4`` into one package, so a
    wave of five distinct findings arrived as one. An error code's number IS its
    identity -- ``error 500`` and ``error 404`` are two findings.

    Deliberately not a fuzzy match: two findings group when their reduced text
    is equal, so a person can predict what groups without running it.
    """
    s = " ".join(str(text or "").split()).lower()
    return re.sub(r"\d", "#", s) if digits else s


def signature(finding: dict) -> str:
    """The stable signature of one finding, as ``sig:<16 hex>``.

    Kind, tool, refusal code and the normalised start of the excerpt. ``file``
    is NOT part of it -- that is what makes one signature group across files --
    and neither is the count, which changes with every debrief.

    A finding the DEBRIEF produced carries a signature of its own
    (``debrief.signature``: kind, gate, tool, normalised target), and that one
    is used when present. The two recipes read different keys -- the debrief
    writes ``tools`` (a list) and ``evidence``, never ``tool`` or ``excerpt``
    -- so recomputing from the parts collapsed findings the debrief had kept
    apart and dropped every one of their evidence fields. A signature the
    producer already stated is the identity; this module only formats it.
    """
    kind = _normalise(finding.get("kind"))
    if not kind:
        raise DebriefError(
            "a finding carries no kind: the kind is its title in the package "
            "and half of its signature, and this module invents neither")
    stated = str(finding.get("signature") or "").strip()
    if stated:
        digest = hashlib.sha256(("stated\x1f" + stated).encode("utf-8")).hexdigest()
        return f"sig:{digest[:16]}"
    parts = [kind, _normalise(finding.get("tool")), _normalise(finding.get("code")),
             _normalise(str(finding.get("excerpt") or "")[:_SIG_EXCERPT],
                        digits=True)]
    digest = hashlib.sha256("\x1f".join(parts).encode("utf-8")).hexdigest()
    return f"sig:{digest[:16]}"


# -- privacy ------------------------------------------------------------------


def redacted(text: Any) -> str:
    """One string from a debrief, safe to put in a spec.

    Delegates to the canonical recipe (``debrief.redact_evidence``) rather
    than keeping a second copy: the same credential scrubber
    (``output_guard.scrub_secrets_certified``), the same home-path and email
    replacement, the same URL query/fragment strip and the same control-
    character strip run on every string that reaches a package body, so a
    string redacted here cannot carry what a string redacted there carries.
    A credential shape is REFUSED by :func:`_scan` before this runs, so this
    pass is about the parts of a legitimate excerpt that must not travel.
    """
    if text is None:
        return ""
    return _debrief_mod().redact_evidence(text)


def _scan(where: str, text: str) -> None:
    """Refuse a debrief carrying a credential-shaped string. Fails closed.

    ``output_guard.scrub_secrets_certified`` is the one scrubber this
    repository has, and it answers whether it could COMPLETE. A scan that could
    not run, timed out inside a pass, or found a credential all end here the
    same way: the debrief is refused and nothing is queued from it. Rejected:
    queueing the SCRUBBED text, because a debrief is written by a session on
    another host and this end cannot tell an excerpt a model wrote from content
    it copied, so a key in one is evidence the pipeline is leaking, not noise
    to tidy.
    """
    try:
        from ..output_guard import scrub_secrets_certified
        cleaned, certified = scrub_secrets_certified(text)
    except Exception as exc:
        raise DebriefError(
            f"{where} could not be scanned for credentials "
            f"({type(exc).__name__}: {exc}); nothing is queued from a debrief "
            "this end could not read") from exc
    if not certified:
        raise DebriefError(
            f"{where} could not be scanned to the end for credentials; nothing "
            "is queued from it (a scan that did not finish is not a clean one)")
    if cleaned != text:
        raise DebriefError(
            f"{where} carries a credential-shaped string. A debrief carries "
            "counts, tool names and refusal codes, never a key; remove it "
            "before the debrief leaves the machine that wrote it")


# -- reading a debrief --------------------------------------------------------

def _from_debrief(f: dict) -> dict:
    """One debrief row in the shape the rest of this module reads.

    ``debrief.build_findings`` writes ``tools`` (a list), ``evidence``,
    ``target`` and ``gate``; every reader below was written against a
    hand-written row (``tool``, ``code``, ``excerpt``) and so saw none of
    them: each group lost its tool, its refusal codes and DELFIN's own words,
    which are the three lines ``_evidence`` puts in a package brief.

    The canonical spelling wins when a row carries both, so a hand-written row
    that already has ``tool`` is untouched. Only absent keys are filled, so a
    person's own row and the debrief's row end in the same shape.
    """
    row = dict(f)
    if not str(row.get("tool") or "").strip():
        tools = row.get("tools")
        if isinstance(tools, (list, tuple)) and tools:
            row["tool"] = str(tools[0] or "")
        elif isinstance(tools, str):
            row["tool"] = tools
    if not str(row.get("excerpt") or "").strip():
        # The debrief's `evidence` is DELFIN's measured sentence about the
        # finding -- the same thing an excerpt quotes.
        row["excerpt"] = str(row.get("evidence") or "")
    return row


def _findings_of(where: str, body: Any) -> list[dict]:
    if isinstance(body, dict):
        got = body.get("findings")
    else:
        got = body
    if not isinstance(got, list) or not got:
        raise DebriefError(f"{where} holds no findings: a wave from an empty "
                           "debrief would work on nothing")
    out: list[dict] = []
    for f in got:
        if not isinstance(f, dict):
            raise DebriefError(f"a finding in {where} is not an object")
        missing = [k for k in _FINDING_TEXT if not str(f.get(k) or "").strip()]
        if missing:
            raise DebriefError(
                f"a finding in {where} is missing {', '.join(missing)}: the "
                "kind names the package and the suggestion is the behaviour "
                "the package is asked to produce")
        for key in ("count", "line"):
            if f.get(key) is not None and not isinstance(f.get(key), int):
                raise DebriefError(f"a finding's {key} in {where} is an integer")
        out.append(_from_debrief(f))
    return out


def load(path: str | Path) -> list[dict]:
    """The findings of one debrief file, scanned and with its path attached.

    Input: the debrief's path. Output: its findings, each carrying
    ``_debrief`` (the file's name, not its path: the path is where a person put
    it, and a spec names the file). Refuses a file that cannot be read, is not
    JSON, holds no findings, or carries a credential-shaped string.
    """
    p = Path(path)
    try:
        text = p.read_text(encoding="utf-8")
    except OSError as exc:
        raise DebriefError(f"cannot read the debrief {p}: {exc}") from exc
    _scan(f"the debrief {p.name}", text)
    try:
        body = json.loads(text)
    except ValueError as exc:
        raise DebriefError(f"the debrief {p.name} is not JSON: {exc}") from exc
    findings = _findings_of(f"the debrief {p.name}", body)
    for f in findings:
        f["_debrief"] = p.name
        f["_signature"] = signature(f)
    return findings


def sightings(findings: Iterable[dict]) -> dict[str, dict]:
    """Group findings by signature: one group per signature, in first-seen order.

    A group carries the number of sightings (each ``(debrief, file)`` pair
    counted once, so a finding listed twice in one file is one sighting), the
    summing ``count``, every refusal code and gate the sightings named, the
    files they were seen in, and the first suggestion -- the finding's own
    words, not this module's.
    """
    groups: dict[str, dict] = {}
    for f in findings:
        sig = f.get("_signature") or signature(f)
        g = groups.setdefault(sig, {
            "signature": sig, "kind": str(f.get("kind") or ""),
            "tool": str(f.get("tool") or ""), "codes": [], "gates": [],
            "files": [], "targets": [], "excerpts": [],
            "suggestion": str(f.get("suggestion") or ""),
            "count": 0, "sightings": 0, "_seen": set(),
        })
        seen = (f.get("_debrief") or "", str(f.get("file") or ""))
        if seen not in g["_seen"]:
            g["_seen"].add(seen)
            g["sightings"] += 1
        g["count"] += int(f.get("count") or 1)
        for key, into in (("code", "codes"), ("gate", "gates"), ("file", "files"),
                          ("target", "targets")):
            value = str(f.get(key) or "").strip()
            if value and value not in g[into]:
                g[into].append(value)
        excerpt = redacted(f.get("excerpt"))
        if excerpt and excerpt not in g["excerpts"]:
            g["excerpts"].append(excerpt[:300])
        if not g["suggestion"]:
            g["suggestion"] = str(f.get("suggestion") or "")
        if not g["tool"]:
            g["tool"] = str(f.get("tool") or "")
    for g in groups.values():
        g.pop("_seen", None)
    return groups


# -- what has already been asked for -----------------------------------------

def _queue_paths(repo: Path) -> tuple[Path, Path, Path]:
    d = repo.joinpath(*QUEUE_DIR)
    return d, d / QUEUE_FILE, d / SEEN_FILE


def _read_json(path: Path, what: str) -> Any:
    """A JSON file that must be readable, or a named refusal. Fail closed: a
    queue this end cannot read is not an empty queue."""
    if not path.exists():
        return None
    try:
        return json.loads(path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise DebriefError(
            f"cannot read {what} at {path}: {exc}. A queue or a seen file that "
            "cannot be read is not an empty one: fixing it is a person's step, "
            "and guessing would re-queue what it already holds") from exc


def seen_signatures(repo: str | Path = ".") -> set[str]:
    """The signatures ``ops/queue/findings_seen.json`` records."""
    _, _, seen_path = _queue_paths(Path(repo))
    body = _read_json(seen_path, "the findings seen file")
    if body is None:
        return set()
    got = body.get("signatures") if isinstance(body, dict) else body
    if not isinstance(got, list):
        raise DebriefError(
            f"the findings seen file at {seen_path} holds no list of "
            "signatures; it is this module's own record and this module will "
            "not read it as something else")
    return {str(s) for s in got}


def queued_signatures(repo: str | Path = ".") -> set[str]:
    """The signatures named by every queued or started wave spec.

    A spec's packages carry their signature in the package id and in the body
    (``sig:...``), and the entry names the spec's ``name``. The entry itself
    holds only the name, when, why, owner, spec file name and state
    (``queue_entry``), so the signature has to be read from the SPEC the entry
    points at -- grepping the entry alone matched nothing and left this
    backstop reporting an empty set while a wave sat queued.

    A spec file that is present but unreadable REFUSES (``_read_json``): a
    dedupe that cannot see what is queued re-queues every signature, which is
    the defect this function exists to prevent. An entry whose spec file is
    gone is skipped -- the file is what holds the signature, and a deleted spec
    cannot have a queued package waiting in it.
    """
    d, queue_path, _ = _queue_paths(Path(repo))
    body = _read_json(queue_path, "the wave queue")
    out: set[str] = set()
    if body is None:
        return out
    entries = body.get("entries") if isinstance(body, dict) else body
    if not isinstance(entries, list):
        raise DebriefError(f"the wave queue at {queue_path} holds no list of "
                           "entries and this module will not read it as one")
    for entry in entries:
        if not isinstance(entry, dict):
            continue
        # The signature can also stand in the entry itself (a queue written by
        # a version of this module that put it there, or by a person), so both
        # are read -- the entry first, then the spec it names.
        out.update(_SIG_TOKEN.findall(json.dumps(entry)))
        spec_name = str(entry.get("spec") or "").strip()
        if not spec_name:
            continue
        spec_body = _read_json(d / Path(spec_name).name, "a queued wave spec")
        if spec_body is None:
            continue
        out.update(_SIG_TOKEN.findall(json.dumps(spec_body)))
        for sig in (spec_body.get("findings") or []) if isinstance(
                spec_body, dict) else []:
            if _SIG_TOKEN.fullmatch(str(sig or "")):
                out.add(str(sig))
    return out


def pr_bodies(repo: str | Path = ".", *, gh: str | None = None) -> str:
    """Every open pull request's body, as one text. FAILS CLOSED.

    ``gh pr list --state open --json number,body``. Without ``gh``, without a
    login, or on a non-zero exit this raises: a dedupe that silently sees no
    pull requests re-queues every signature every night, which is the defect
    this function exists to prevent. ``DeliveryRule``: a check that cannot run
    must refuse and say why.
    """
    import shutil
    import subprocess

    exe = gh or shutil.which("gh")
    if not exe:
        raise DebriefError(
            "gh is not on PATH, so the open pull requests cannot be read and "
            "the signatures already asked for in one cannot be recognised. "
            "Nothing is queued: a dedupe that could not run is not a clean "
            "one. Install gh and log in, or pass the signatures already named "
            "in ops/queue/findings_seen.json instead.")
    argv = [exe, "pr", "list", "--state", "open", "--limit", "200",
            "--json", "number,body"]
    try:
        r = subprocess.run(argv, cwd=str(repo), capture_output=True, text=True,
                           timeout=30)
    except (OSError, subprocess.SubprocessError) as exc:
        raise DebriefError(f"gh pr list could not be run ({exc}); nothing is "
                           "queued from a dedupe that did not run") from exc
    if r.returncode != 0:
        raise DebriefError(
            "gh pr list failed ("
            + " ".join((r.stderr or r.stdout or "").split())[:300]
            + "); nothing is queued, because the open pull requests -- where "
            "an already-asked-for signature is named -- could not be read")
    try:
        rows = json.loads(r.stdout or "[]")
    except ValueError as exc:
        raise DebriefError(f"gh pr list answered something that is not JSON "
                           f"({exc}); nothing is queued") from exc
    if not isinstance(rows, list):
        raise DebriefError("gh pr list answered no list of pull requests; "
                           "nothing is queued")
    return "\n".join(str((row or {}).get("body") or "") for row in rows
                     if isinstance(row, dict))


def named_before(groups: dict[str, dict], *, repo: str | Path = ".",
                 bodies: str | None = None,
                 already: set[str] | None = None) -> dict[str, dict]:
    """Split ``groups`` into the ones still to do and the ones already named.

    Input: the groups from :func:`sightings`, the repository (for the queue,
    the seen file and the pull request bodies) and, for a caller that already
    read them, ``bodies`` and ``already``. Output:
    ``{"todo": {sig: group}, "named": {sig: why}}`` -- one reason per dropped
    signature, naming WHERE it was already asked for, because "dropped" without
    that is indistinguishable from "lost".
    """
    repo = Path(repo)
    text = pr_bodies(repo) if bodies is None else bodies
    named_in_text = set(_SIG_TOKEN.findall(text))
    known = set(already) if already is not None else set()
    staged = staged_signatures()
    known |= (seen_signatures(repo) | queued_signatures(repo) | staged
              | named_in_text)
    todo: dict[str, dict] = {}
    named: dict[str, str] = {}
    for sig, g in groups.items():
        if sig in known:
            where = []
            if sig in named_in_text:
                where.append("an open pull request's body")
            if sig in seen_signatures(repo):
                where.append(SEEN_FILE)
            if sig in queued_signatures(repo):
                where.append("a queued wave spec")
            if sig in staged:
                where.append("a staged wave")
            named[sig] = "already named in " + (", ".join(dict.fromkeys(where))
                                                or "a signature a caller passed")
            continue
        todo[sig] = g
    return {"todo": todo, "named": named}


# -- the spec -----------------------------------------------------------------

#: The stages a from-findings wave runs. The same five every hand wave runs,
#: so the spec needs no explanation a person has not read already.
STAGES = ("arms", "integrate", "land", "review", "fix")


def _package_id(index: int, g: dict) -> str:
    """``fd-<n>-<kind>``: a task id (letters, digits, ``.``, ``_``, ``-``) that
    says which finding it is about, so the queue is readable."""
    kind = re.sub(r"[^a-z0-9]+", "-", str(g.get("kind") or "").lower()).strip("-")
    return f"fd-{index}-{kind or 'finding'}"[:64]


def _evidence(g: dict) -> str:
    """The measured part of a package brief: counts and codes, redacted."""
    where = f" (in {len(g['files'])} file(s))" if g["files"] else ""
    lines = [f"- sightings: {g['sightings']}{where}",
             f"- occurrences: {g['count']}"]
    if g["tool"]:
        lines.append(f"- tool: {redacted(g['tool'])}")
    if g["codes"]:
        lines.append("- refusal code(s): " + ", ".join(redacted(c) for c in g["codes"]))
    if g["gates"]:
        lines.append("- the gate that spoke: " + ", ".join(redacted(x) for x in g["gates"]))
    if g["files"]:
        lines.append("- seen in: " + ", ".join(redacted(f) for f in g["files"][:8]))
    if g.get("targets"):
        lines.append("- target(s): " + ", ".join(redacted(t) for t in g["targets"][:4]))
    for excerpt in g["excerpts"][:3]:
        lines.append(f"- DELFIN's own words: \"{redacted(excerpt)}\"")
    return "\n".join(lines)


#: The first paragraph of a from-findings package brief. Its own text, not
#: ``rework.BRIEF_PREAMBLE``: that one starts "REWORK of draft PR #..." and
#: tells the member to keep a PR's scope, and a finding has no PR yet.
FINDING_PREAMBLE = (
    "FINDING from a session debrief: no pull request exists for it yet "
    "(branch {branch} = your base). {target} Fix the behaviour the finding "
    "names, with a test RED on the base for the stated reason and GREEN "
    "after; tests machine-independent; keep to this one finding.")


def _target_line(g: dict) -> str:
    """Where the finding was met, redacted -- or that it names no target, so
    the member knows the tool and the evidence are all that was measured."""
    targets = [redacted(t) for t in g.get("targets") or [] if redacted(t)]
    if targets:
        return "It was met on: " + ", ".join(targets[:4]) + "."
    return ("The finding names no target: the tool and the evidence below are "
            "all that was measured.")


def package(index: int, g: dict, *, base: str) -> dict:
    """One package: the repository's rules, the evidence, the expected behaviour."""
    land_ref = "{run}/zz-land"
    rules = compose._rules_text(compose.COMMIT_RULES + compose.BUILD_RULES,
                               land_ref=land_ref, base=base)
    body = "\n".join([
        FINDING_PREAMBLE.format(branch=base, target=_target_line(g)),
        "",
        f"FINDING {g['signature']} of kind {redacted(g['kind'])}.",
        "",
        "What was measured:",
        _evidence(g),
        "",
        "Expected behaviour (from the finding's own suggestion):",
        redacted(g["suggestion"]),
        "",
        "RED on base, GREEN after: add the test that would have caught this and "
        "run it on the base (it must fail, for the reason it names) and on your "
        "branch (it must pass). A test green on the base measured nothing.",
        "",
        rules,
    ])
    return {"id": _package_id(index, g),
            "title": f"{redacted(g['kind'])}: {_evidence_title(g)}",
            "body": body}


def _evidence_title(g: dict) -> str:
    """The title's second half: what makes this finding one, in a few words."""
    if g["codes"]:
        return redacted(g["codes"][0])
    if g["tool"]:
        return redacted(g["tool"])
    return f"{g['count']} occurrence(s)"


def spec(todo: dict[str, dict], *, name: str, roster: dict | None = None,
         base: str = "origin/main", repository: str = "",
         debriefs: Iterable[str] = ()) -> dict:
    """The wave spec for the groups still to do, in the existing spec's shape.

    ``roster`` is the operator's (``agent.swarm.rework_roster``) when None: the
    models a wave runs on are a person's statement, and this module has none of
    its own (``rework.roster_or_refuse``).
    """
    try:
        role = rework.roster_or_refuse(roster)
    except rework.RecordError as exc:
        # The roster is a person's statement and this module builds none of its
        # own, so an unset one is answered rather than raised as a traceback.
        # ``RecordError`` is a ``WaveError`` like ``DebriefError`` but not a
        # subclass of it, so the CLI's own handler -- which answers every
        # ``DebriefError`` as one JSON refusal -- would have let it escape.
        raise DebriefError(
            f"{exc} A from-findings wave runs on the same roster as a rework "
            "wave; set agent.swarm.rework_roster before queueing it.") from exc
    ordered = sorted(todo.values(), key=lambda g: (-g["sightings"], -g["count"],
                                                   g["signature"]))
    kept, waiting = ordered[:MAX_PACKAGES], ordered[MAX_PACKAGES:]
    packages = [package(i, g, base=base) for i, g in enumerate(kept, 1)]
    named = list(debriefs)
    return {
        "name": name,
        "base": base,
        "repository": repository,
        "stages": list(STAGES),
        "arms": role["arms"],
        "integrator": role["integrator"],
        "lander": role["lander"],
        "reviewer": role["reviewer"],
        "fixer": role["fixer"],
        "packages": packages,
        "findings": [g["signature"] for g in kept],
        "waiting": [{"signature": g["signature"], "kind": redacted(g["kind"]),
                     "sightings": g["sightings"]} for g in waiting],
        "debriefs": [redacted(d) for d in named],
        "why": (f"{len(kept)} signature(s) from {len(named)} debrief(s); "
                f"{len(waiting)} wait for the next wave (at most {MAX_PACKAGES} "
                "packages per wave)"),
        "owner": "swarm",
    }


# -- staging ------------------------------------------------------------------

def _run_name(name: str) -> str:
    """The run name, refused unless it is one.

    ``stage`` joins it into the waves root, so an unvalidated ``--name``
    writes wherever it points: measured (when it named a queue spec file)
    ``--name ../../escaped`` created ``ops/escaped-spec.json`` and
    ``--name /tmp/x`` created ``/tmp/x-spec.json``. ``wave.run_dir`` already
    refuses a run name that is not letters, digits, ``.``, ``_`` and ``-``
    (``wave._ID``) -- the same check, reused rather than copied, so a queued
    run cannot be named something the wave itself would refuse to start.

    An empty name is not this function's business: the caller derives one.
    """
    got = str(name or "").strip()
    if got and not wave._ID.match(got):
        raise DebriefError(
            f"a run name is letters, digits, '.', '_' and '-' and at most 64 "
            f"characters (got {name!r}): it names a run directory under the "
            "waves root, so a path here would write outside it")
    # ``rework-<pr>`` is the tick's run for that PR (its staging overwrites
    # the directory), and ``swarm wave approve <digits>`` names that run, so
    # a findings wave under either name would be approved as the other.
    if got and (rework.staged_run_name(got) != got
                or re.fullmatch(r"rework-[0-9]+", got)):
        raise DebriefError(
            f"the run name {got!r} belongs to a PR's rework wave "
            "(`swarm wave approve <pr>` names rework-<pr>); choose another")
    return got


def stage(repo: str | Path, the_spec: dict, *, name: str) -> dict:
    """Compose the wave and STAGE it for a person's approval; start nothing.

    The same path a rework wave takes (``rework.stage_from_record``): the
    composed ``tasks.json`` and a ``staged.json`` marker are written into the
    run directory under the waves root, and the run starts only when a person
    runs ``delfin-agent swarm wave approve <name>`` at a terminal
    (``swarm/approval.py``), the approval bound to that task file by sha256 and
    re-checked at every member launch. No entry is written to the operator's
    ``ops/queue/queue.json``: its starter starts every ``queued`` swarm entry
    whose ``when`` holds, and an empty ``when`` always holds.

    The run directory must not exist yet: a second staging of one name would
    replace a task file a person may already have read. The seen file is
    written LAST, so a crash before it re-stages (visible) rather than losing a
    finding (invisible).
    """
    repo = Path(repo)
    _, _, seen_path = _queue_paths(repo)
    # BEFORE any path is joined: an unchecked name writes outside the root.
    name = _run_name(name)
    try:
        d = wave.run_dir(name)
    except wave.WaveError as exc:
        raise DebriefError(str(exc)) from exc
    if d.exists():
        raise DebriefError(
            f"a run named {name!r} already exists under the waves root; staging "
            "it again would replace a wave a person may already have read. "
            "Choose another --name")
    try:
        tasks = compose.compose(
            name, the_spec["packages"], arms=the_spec["arms"],
            integrator=the_spec["integrator"], lander=the_spec["lander"],
            reviewer=the_spec["reviewer"], fixer=the_spec["fixer"],
            base=the_spec["base"], stages=STAGES)
    except wave.WaveError as exc:
        raise DebriefError(f"the wave cannot be composed: {exc}") from exc
    # An approval left from an earlier run of this name is not this wave's
    # (the rule of rework.stage_from_record): removed before anything is
    # staged, and the fresh staged_id keeps any copy of it from digesting
    # this marker.
    try:
        approval.discard_stale(name)
    except approval.ApprovalError as exc:
        raise DebriefError(str(exc)) from exc
    d.mkdir(parents=True)
    wave._write_task_list(d, tasks)
    write_json_atomic(d / "staged.json",
                      {"origin": "findings", "findings": the_spec["findings"],
                       "repo": str(repo.resolve()), "tasks": len(tasks),
                       "priority": rework.REWORK_PRIORITY,
                       "staged_id": secrets.token_hex(8)},
                      mode=0o644, ensure_ascii=True)
    try:
        wave.record(name, "findings_staged", "", tasks=len(tasks),
                    findings=the_spec["findings"],
                    next_step=f"`delfin-agent swarm wave approve {name}`")
    except OSError:
        pass
    seen = _read_json(seen_path, "the findings seen file")
    got = (seen.get("signatures") if isinstance(seen, dict) else seen) or []
    if not isinstance(got, list):
        raise DebriefError(f"the findings seen file at {seen_path} holds no "
                           "list of signatures")
    merged = list(dict.fromkeys([str(s) for s in got]
                                + list(the_spec.get("findings") or [])))
    seen_path.parent.mkdir(parents=True, exist_ok=True)
    write_json_atomic(seen_path, {"signatures": merged}, mode=0o600,
                      indent=1, newline=True)
    return {"staged": True, "started": False, "name": name,
            "tasks": len(tasks), "signatures": len(the_spec["findings"]),
            "awaiting": ("a person's approval: delfin-agent swarm wave "
                         f"approve {name}")}


def staged_signatures() -> set[str]:
    """The signatures of every from-findings wave staged under the waves root.

    The dedupe backstop for a lost seen file: a staged marker names the
    signatures it was composed from. An unreadable marker REFUSES -- a dedupe
    that cannot see what is staged re-stages it.
    """
    out: set[str] = set()
    try:
        markers = sorted(wave.root().glob("*/staged.json"))
    except (OSError, wave.WaveError):
        return out
    for marker in markers:
        body = _read_json(marker, "a staged wave marker")
        if isinstance(body, dict) and body.get("origin") == "findings":
            out.update(str(s) for s in body.get("findings") or []
                       if _SIG_TOKEN.fullmatch(str(s or "")))
    return out


# -- the verb -----------------------------------------------------------------

def from_findings(paths: list[str], *, name: str = "", queue: bool = False,
                  repo: str | Path = ".", roster: dict | None = None,
                  base: str = "origin/main", bodies: str | None = None) -> dict:
    """Read the debriefs, drop what is already asked for, and answer the spec.

    The one function the CLI calls. With ``queue`` it also STAGES the wave
    for a person's approval and records the seen signatures, and answers
    :func:`stage`'s record instead of the bare spec.
    """
    if not paths:
        raise DebriefError("name at least one debrief file")
    findings: list[dict] = []
    for path in paths:
        findings.extend(load(path))
    groups = sightings(findings)
    split = named_before(groups, repo=repo, bodies=bodies)
    run = (name or "from-findings-" + hashlib.sha256(
        "\x1f".join(sorted(split["todo"])).encode()).hexdigest()[:8])
    the_spec = spec(split["todo"], name=run, roster=roster, base=base,
                    repository=str(Path(repo).resolve()),
                    debriefs=[Path(p).name for p in paths])
    the_spec["dropped"] = split["named"]
    if not queue:
        return {"spec": the_spec, "dry_run": True,
                "queued": False, "groups": len(groups),
                "dropped": len(split["named"])}
    if not the_spec.get("findings"):
        where = "; ".join(f"{sig} {why}" for sig, why in
                          list(split["named"].items())[:4])
        raise DebriefError(
            "every signature in these debriefs is already named in an open "
            "pull request, a queued spec, a staged wave or the seen file: "
            f"there is nothing left to queue ({where})")
    out = stage(repo, the_spec, name=run)
    out["dropped"] = len(split["named"])
    return out
