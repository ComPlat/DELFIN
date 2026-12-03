"""Share an accepted skill as a local JSON bundle; import one as a proposal.

Input of ``export_bundle``: the name of an accepted skill (a live
``~/.delfin/skills/<name>/SKILL.md``) and a target folder. Output: one file
``<name>.skill.json`` carrying ``{name, text, version, author, sha256}``,
where ``sha256`` covers the canonical payload. No network and no bulk path:
every export names one skill.

Input of ``import_bundle``: the path of such a file. Output: a proposal in
``~/.delfin/skills/_proposals`` with source "shared", or status "blocked"
with the reasons and nothing stored. An import is never active: it becomes
a skill only through a human ``skill_proposals.accept``, and its provenance
entry (evidence kind "shared") never verifies, so local evidence has to be
attached first.

The sha256 proves integrity (the file was not changed after export), not
origin: anyone can write a bundle with a matching hash. The author is a
label the bundle carries, recorded as such.

Both directions run the same scrub on every field and block, naming the
field and line, rather than rewrite: ``skill_safety.check`` (commands and
secrets) plus a scan for what names a machine (an absolute or ``~/`` path,
``user@host``, a job id next to a scheduler word) and for control
characters. The name must be one ``discover_skills`` would load.

Paths are resolved per call from ``Path.home()``, so a redirected HOME
redirects the skills tree and the proposal store.
"""
from __future__ import annotations

import hashlib
import json
import os
import re
import stat
import unicodedata
from pathlib import Path

__all__ = ["export_bundle", "import_bundle", "publish_package"]

#: An import reads at most this many bytes; larger bundles are refused.
DEFAULT_MAX_BUNDLE_BYTES = 1_048_576  # 1 MiB
_MAX_BUNDLE_BYTES = DEFAULT_MAX_BUNDLE_BYTES


def _check_name(name: str, action: str) -> str:
    """The name, or ValueError when no skill could carry it.

    The rule is ``skills._SKILL_NAME_RE``, the one discover_skills applies:
    a proposal under any other name is accepted into a folder that is
    never loaded, and a name with a zero-width character reads as the
    user's own skill in the review panel. It also excludes path
    separators, a leading dot or underscore, NUL and over-long names.
    """
    from .skills import _SKILL_NAME_RE
    # fullmatch: "$" in the pattern also matches before a final newline
    if not isinstance(name, str) or not _SKILL_NAME_RE.fullmatch(name):
        raise ValueError(
            f"invalid skill name for {action}: {str(name)[:80]!r} (a letter, "
            "then up to 63 letters, digits, '-' or '_')")
    return name


def _skills_root() -> Path:
    """The live skills tree, resolved per call (HOME may be redirected)."""
    return Path.home() / ".delfin" / "skills"


# --------------------------------------------------------------------------
# bundle building / verification
# --------------------------------------------------------------------------

def _payload(name: str, text: str, version: str, author: str) -> dict:
    """The canonical payload the sha256 covers. Export and import MUST use
    identical serialisation so a round-trip verifies byte-for-byte."""
    return {"name": name, "text": text, "version": version, "author": author}


def _sha_of(payload: dict) -> str:
    return hashlib.sha256(
        json.dumps(payload, sort_keys=True, ensure_ascii=False).encode()
    ).hexdigest()


def _bundle_blob(payload: dict, sha: str) -> str:
    return json.dumps({"sha256": sha, **payload}, ensure_ascii=False)


# --------------------------------------------------------------------------
# the export scrub
# --------------------------------------------------------------------------

#: The machine-private shapes a shared skill text must not carry. These are
#: NOT covered by skill_safety.check (which guards commands + secrets while
#: a bare path, a user@host or a bare long-number job id are not commands).
#: A path is a token that BEGINS with "/" or "~/" (start of line or after
#: whitespace, a quote, a bracket, "=" or ":"), never a "/" inside a word.
#: That keeps "B3LYP/def2-TZVP", "and/or" and "kcal/mol" (method strings,
#: chemistry) exportable while "/home/alice/x" and "~/calc" (machine paths)
#: still block.
_ABS_PATH_RE = re.compile(
    r"(?<![A-Za-z0-9_.~-])(?:~/|/)[A-Za-z0-9_@.~/-]*")
_USERHOST_RE = re.compile(r"(?<![A-Za-z0-9_.-])[A-Za-z0-9_.-]+@[A-Za-z0-9.-]+")
#: A job id is only that when it sits next to a scheduler word; a bare
#: 6+ digit number in a chemistry skill (e.g. a mass or a year) must not
#: block the export.
_JOB_ID_RE = re.compile(
    r"(?i)(?:job|slurm|sbatch|squeue|jobid)\W{0,3}(\d{3,})")


def _machine_ref_snippets(text: str) -> list[tuple[int, str, str]]:
    """One ``(line_no, snippet, kind)`` per machine-private shape in text."""
    hits: list[tuple[int, str, str]] = []
    for i, line in enumerate(text.splitlines(), start=1):
        for pattern, kind in ((_ABS_PATH_RE, "absolute path"),
                              (_USERHOST_RE, "user@host"),
                              (_JOB_ID_RE, "job id")):
            m = pattern.search(line)
            if m:
                hits.append((i, m.group(0).strip()[:80], kind))
    return hits


def _control_char_findings(text: str, field: str) -> list[str]:
    """One finding per line that carries a control character other than
    tab and newline.

    ESC (terminal escape sequences, e.g. ``ESC[8m`` conceals what follows),
    a bare CR and backspace make a terminal hide or overwrite part of the
    line, so the reviewer would accept text they did not see. Format
    characters (zero-width, bidi) are already folded by skill_safety's
    prose rules; this covers category Cc, which nothing else does. A
    skill read from disk never carries CR here: ``read_text`` turns CRLF
    into LF. Rejected: stripping the characters -- the hash covers the
    original, and nothing is rewritten silently.
    """
    out: list[str] = []
    for i, line in enumerate(text.split("\n"), start=1):
        bad = sorted({f"U+{ord(ch):04X}" for ch in line
                      if ch != "\t" and unicodedata.category(ch) == "Cc"})
        if bad:
            out.append(f"control character {', '.join(bad)} on line {i} "
                       f"of field {field!r}: a terminal would hide or "
                       "overwrite part of what the reviewer reads")
    return out


def _export_scrub(text: str, field: str = "text") -> str:
    """Return a blocking reason naming the offending line, or "" when clean.

    Reuses ``skill_safety.check`` (commands + secrets DELFIN already scans)
    and adds the targeted machine-reference scan (absolute path / user@host
    / job id). ``field`` is the bundle field being scanned, so a hit names
    where the machine identity sits. Nothing is rewritten.
    """
    reasons: list[str] = list(_control_char_findings(text, field))
    try:
        from . import skill_safety
        for finding in skill_safety.check(text):
            reasons.append(f"{field}: skill_safety: {finding}")
    except Exception as exc:
        # the reused scan must never pass what it could not read
        reasons.append(f"{field}: skill_safety unavailable: {exc!r}")
    for line_no, snippet, kind in _machine_ref_snippets(text):
        reasons.append(
            f"{kind} on line {line_no} of field {field!r}: "
            f"{snippet!r} must not leave this machine in a shared skill")
    return "; ".join(reasons)


def _scrub_leaving(payload: dict) -> str:
    """Block reason for every bundle field that leaves: text, version, author.

    The export's promise is that no machine identity -- an absolute path, a
    user/host name, a job id or a secret -- leaves in the shared bundle. The
    bundle carries name, text, version and author; ``name`` is validated at
    the door (no slash, no leading dot) and the rest are each scrubbed here,
    field-labelled, so a hit names the field and the line.
    """
    reasons: list[str] = []
    for field in ("text", "version", "author"):
        value = str(payload.get(field) or "")
        if not value:
            continue
        r = _export_scrub(value, field=field)
        if r:
            reasons.append(r)
    return "; ".join(reasons)


# --------------------------------------------------------------------------
# public API
# --------------------------------------------------------------------------

def export_bundle(name: str, target_dir: str | os.PathLike, *,
                  author: str = "") -> str:
    """Export one ACCEPTED skill into ``target_dir`` as a JSON bundle.

    Only an accepted skill (a live ``~/.delfin/skills/<name>/SKILL.md``)
    may be exported, and only by an explicit call -- there is no bulk path.
    The scrub runs BEFORE anything is written; a machine-private shape or a
    skill_safety finding BLOCKS the export and names the line.

    Returns exactly the skill text that leaves this machine.
    """
    name = _check_name((name or "").strip(), "export")
    skill_dir = _skills_root() / name
    text_path = skill_dir / "SKILL.md"
    if not text_path.is_file():
        raise ValueError(
            f"skill {name!r} is not an accepted skill: no live "
            f"~/.delfin/skills/{name}/SKILL.md")
    text = text_path.read_text(encoding="utf-8")

    version = ""
    meta_path = skill_dir / "proposal.json"
    if meta_path.is_file():
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            version = str(meta.get("base_version") or "")
        except (OSError, ValueError, TypeError):
            version = ""

    payload = _payload(name, text, version, (author or "").strip())
    # scrub EVERY field that leaves (text, version, author), not just text:
    # an author label "alice@srv" or a version "/home/x/base" is also machine
    # identity and must not reach the shared bundle.
    reason = _scrub_leaving(payload)
    if reason:
        raise ValueError(f"export of {name!r} blocked: {reason}")

    sha = _sha_of(payload)
    out = Path(target_dir)
    out.mkdir(parents=True, exist_ok=True)
    json_path = out / f"{name}.skill.json"
    # Never follow a planted symlink. The final path must not be a
    # symlink, and the temp is created with O_EXCL|O_NOFOLLOW (0600) so an
    # attacker cannot point it somewhere else and os.replace land outside.
    try:
        if os.path.islink(json_path):
            raise ValueError(
                f"refusing to overwrite a symlink at the export target: "
                f"{json_path}")
        # append .tmp to the full filename (with_suffix on a name with
        # embedded dots, e.g. <name>.skill.json, would shift the real dot
        # beyond the planted temp name).
        tmp = json_path.with_name(json_path.name + ".tmp")
        flags = (os.O_WRONLY | os.O_CREAT | os.O_EXCL
                 | getattr(os, "O_NOFOLLOW", 0))
        fd = os.open(str(tmp), flags, 0o600)
        try:
            st = os.fstat(fd)
            if not stat.S_ISREG(st.st_mode):
                raise ValueError(
                    f"refusing to write a non-regular export temp: {tmp}")
            with os.fdopen(fd, "w", encoding="utf-8") as fh:
                fh.write(_bundle_blob(payload, sha))
            fd = -1
        finally:
            if fd >= 0:
                os.close(fd)
        os.replace(tmp, json_path)
    except (FileExistsError, IsADirectoryError):
        raise ValueError(
            f"refusing to export: a file/dir named "
            f"{json_path.name}.tmp or the final "
            f"bundle already exists")
    return text


def import_bundle(path: str | os.PathLike, *, source: str = "shared") -> dict:
    """Read a shared skill bundle, verify and scrub it, store it as a proposal.

    * bounded read: one ``O_NOFOLLOW | O_NONBLOCK`` open, ``fstat`` on the
      descriptor, regular file only, at most ``_MAX_BUNDLE_BYTES``;
    * the sha256 must match the payload, else ValueError and nothing is
      stored; the name must be a loadable skill name, else ValueError;
    * a scrub finding returns status "blocked" with the reasons and stores
      nothing;
    * otherwise ``skill_proposals.propose(source=...)`` stores it, pending
      (or blocked by propose's own safety scan), under a free name and
      without ``base_version``, so it never patches a local skill.

    Returns ``{"status", "source", "name", "version", "author", ...}``.
    """
    # Decide on the OPEN descriptor, not on the path -- what was a file a
    # moment ago can be swapped for a FIFO or a symlink by the time it is
    # opened. Open once O_RDONLY|O_NOFOLLOW|O_NONBLOCK, fstat the descriptor,
    # check a bounded regular file, read at most cap+1 bytes from that fd.
    flags = (os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
             | getattr(os, "O_NONBLOCK", 0) | getattr(os, "O_CLOEXEC", 0))
    try:
        fd = os.open(path, flags)
    except OSError as exc:
        raise ValueError(f"cannot open bundle {path}: {exc}") from exc
    try:
        st = os.fstat(fd)
        if not stat.S_ISREG(st.st_mode):
            raise ValueError(f"not a regular file: {path}")
        if st.st_size > _MAX_BUNDLE_BYTES:
            raise ValueError(
                f"bundle too large: {st.st_size} bytes "
                f"(cap {_MAX_BUNDLE_BYTES})")
        blob = os.read(fd, _MAX_BUNDLE_BYTES + 1)
    finally:
        os.close(fd)
    if len(blob) > _MAX_BUNDLE_BYTES:
        raise ValueError(
            f"bundle too large (read cap {_MAX_BUNDLE_BYTES} bytes): {path}")
    try:
        text_data = blob.decode("utf-8")
        data = json.loads(text_data)
    except (OSError, ValueError) as exc:
        raise ValueError(f"invalid bundle JSON: {exc}") from exc
    if not isinstance(data, dict):
        raise ValueError("invalid bundle: not a JSON object")

    name = str(data.get("name") or "")
    text = str(data.get("text") or "")
    version = str(data.get("version") or "")
    author = str(data.get("author") or "")
    stored_sha = str(data.get("sha256") or "")
    payload = _payload(name, text, version, author)
    if not stored_sha or _sha_of(payload) != stored_sha:
        raise ValueError(
            f"bundle hash mismatch: {path!r} was tampered with or truncated; "
            "nothing is proposed")
    _check_name(name, "import")

    # The SAME machine-reference scan also runs on import.
    # A bundle hand-made to carry /home/<user>/ (or a user@host / job id) is
    # "blocked" here, naming the line, and never reaches a proposal. This is
    # separate from propose's own command+secret scan below, which stores
    # git-push / curl text as a "blocked" proposal. Both are never-active.
    net_reason = _scrub_leaving(payload)
    if net_reason:
        return {"status": "blocked", "source": source, "name": name,
                "version": version, "author": author,
                "reason": net_reason}

    # An import arrives as a proposal with one provenance entry: kind
    # "shared", ref the bundle sha256, detail naming the author label and
    # that nothing was verified here. evidence.verify_evidence never counts
    # kind "shared", so accept() refuses until local evidence verifies.
    # Rejected: kind "recipe" -- it verifies in any workspace that has a
    # verify recipe, whatever its ref, so a bundle would pass with no check.
    from . import skill_proposals
    from .skill_proposals import Evidence
    provenance = Evidence(
        kind="shared",
        ref=stored_sha,
        detail=f"imported bundle, author label {author!r}, "
               "not verified on this machine",
    )
    proposal = skill_proposals.propose(
        name,
        text,
        evidence=[provenance],
        source=source,
        # No base_version: with one, propose() treats the proposal as a PATCH
        # of the live skill of the same name, and accepting it would replace
        # this user's own skill. An import is always a new proposal under a
        # free name; the exporter's version stays in the returned record.
    )
    return {"status": proposal.status,
            "source": proposal.source,
            "name": proposal.name,
            "text": text,
            "version": version,
            "author": author,
            "reason": "; ".join(proposal.findings) if proposal.findings
            else None}


# --------------------------------------------------------------------------
# publishing to the shared skills pack (a PR-ready package)
# --------------------------------------------------------------------------

#: What a published package declares it writes. ``none`` runs read-only;
#: ``eln-write`` goes through Chemotion, whose exact-request approval is
#: unchanged by publishing (the declaration is provenance for the human
#: reviewer, never a permission). An unknown word is refused: a package
#: that cannot say what it writes must not look trusted.
_KNOWN_WRITES = ("none", "files", "calc", "eln-write")

#: The licence every published package carries, matching the REUSE bulk
#: annotation over the whole repository.
_PACKAGE_SPDX = "LGPL-3.0-or-later"
_PACKAGE_COPYRIGHT = "DELFIN contributors (see the git history)"


def _personal_data_reason(text: str, field: str) -> str:
    """Block reason from the repository's personal-data rules, or "".

    These are the rules ``tests/test_no_personal_data_is_committed.py``
    enforces over the tracked tree. They used to live only there, so a
    skill naming a site node or a colleague passed the export scrub (no
    path shape) and failed days later, in review. A package bound for the
    public repo has to pass them at the border instead.
    """
    from . import personal_data
    hits = personal_data.findings(text)
    if not hits:
        return ""
    parts = "; ".join(f"{rule}: {snippet[:60]!r}" for rule, snippet in
                      sorted(set(hits))[:5])
    return (f"field {field!r} carries personal or site data "
            f"({parts}) — the repository's public-data rules refuse it")


def _writes_declaration(text: str) -> str:
    """The skill's ``writes:`` front-matter value, or "none".

    A skill without the field declares nothing, which means read-only;
    a value outside ``_KNOWN_WRITES`` raises — silence about what an
    automation writes is exactly what a reviewer cannot audit.
    """
    from .skills import _parse_frontmatter
    meta, _ = _parse_frontmatter(text)
    declared = (meta.get("writes") or "none").strip()
    if declared not in _KNOWN_WRITES:
        raise ValueError(
            f"writes: {declared!r} is not one of {', '.join(_KNOWN_WRITES)}"
            " — a shared automation must declare what it writes")
    return declared


def _ensure_frontmatter(text: str, name: str, writes: str) -> str:
    """The skill text with name, description and writes guaranteed in the
    front matter; the body is never changed.

    ``_load_one`` takes the name from the front matter (folder-style:
    the parent dir), the description from front matter or first heading;
    the loader accepts both, but the review panel and the skill pointer
    list work off the front matter, so a published package always
    carries the three fields explicitly.
    """
    from .skills import _first_heading, _parse_frontmatter
    meta, body = _parse_frontmatter(text)
    description = (meta.get("description") or "").strip()
    if not description:
        # The loader derives the description from the first heading when
        # the front matter has none; the published package carries it
        # explicitly so the review panel and the generated load test see
        # the same text the loader would compute.
        description = _first_heading(body)
    lines = ["---", f"name: {name}"]
    if description:
        lines.append(f"description: {description}")
    lines.append(f"writes: {writes}")
    if meta.get("domains"):
        lines.append(f"domains: {meta['domains']}")
    lines.append("---")
    return "\n".join(lines) + "\n" + body


def _generated_load_test(name: str) -> str:
    """The test file that ships inside the package.

    It drives the real loader: ``skills._load_one`` on the package's own
    SKILL.md (reached relative to the test file, at its final place in
    the repo), and ``discover_skills`` finding the name once the pack
    holds it. Red before the package files are placed, green after: the
    reviewer sees the automation actually load, not just exist.
    """
    slug = name.replace("-", "_")
    return f'''"""The shared automation "{name}" loads through the real skill loader."""
from pathlib import Path

from delfin.agent import skills

_PACK = (Path(__file__).resolve().parents[1]
         / "delfin" / "agent" / "pack" / "skills" / "{name}" / "SKILL.md")


def test_the_package_skill_file_loads():
    sk = skills._load_one(_PACK)
    assert sk is not None, f"loader rejected {{_PACK}}"
    assert sk.name == "{name}"
    assert sk.description, "a shared skill needs a description"


def test_the_loader_lists_the_shared_automation():
    names = {{s.name for s in skills.discover_skills()}}
    assert "{name}" in names, "the pack does not load the published skill"
'''


def publish_package(name: str, target_dir: str | os.PathLike, *,
                    author: str = "") -> dict:
    """Turn one ACCEPTED personal skill into a PR-ready repo package.

    Input: the name of a live ``~/.delfin/skills/<name>/SKILL.md`` and a
    target folder (a checkout of the DELFIN repo, or a staging folder).
    Output, all under ``target_dir``: ``skills/<name>/SKILL.md`` (the
    automation, front matter ensured, ``writes:`` declaration),
    ``tests/test_shared_skill_<slug>_loads.py`` (drives the real loader),
    ``PACKAGE.json`` (SPDX licence, sha256 of the skill text, author
    label, writes declaration). Nothing is merged, pushed, or installed:
    the files go to a human PR like any other contribution.

    Gates, ALL before anything is written, each naming field and line:
    the export scrub (machine paths, user@host, job ids, control chars,
    skill_safety commands and secrets), the repository's personal-data
    rules (site nodes, site IPs, institutional mails, non-stand-in
    homes, colleague names), and the writes declaration. A package that
    trips any gate leaves the target folder exactly as it found it.
    """
    name = _check_name((name or "").strip(), "publish")
    skill_dir = _skills_root() / name
    text_path = skill_dir / "SKILL.md"
    if not text_path.is_file():
        raise ValueError(
            f"skill {name!r} is not an accepted skill: no live "
            f"~/.delfin/skills/{name}/SKILL.md")
    text = text_path.read_text(encoding="utf-8")

    # The writes declaration is parsed before the scrub so a malformed
    # one refuses without echoing skill text into the error.
    writes = _writes_declaration(text)

    version = ""
    meta_path = skill_dir / "proposal.json"
    if meta_path.is_file():
        try:
            meta = json.loads(meta_path.read_text(encoding="utf-8"))
            version = str(meta.get("base_version") or "")
        except (OSError, ValueError, TypeError):
            version = ""

    payload = _payload(name, text, version, (author or "").strip())
    # Everything export refuses, publish refuses too -- it is a stricter
    # superset, never a looser border.
    reason = _scrub_leaving(payload)
    if not reason:
        for field in ("text", "author"):
            reason = _personal_data_reason(str(payload.get(field) or ""),
                                           field)
            if reason:
                break
    if reason:
        raise ValueError(f"publish of {name!r} blocked: {reason}")

    ensured = _ensure_frontmatter(text, name, writes)
    # The rebuilt front matter must pass the same gates as the body it
    # came from (it only shrinks toward the meta, but the description
    # line is assembled, so it is scanned, not trusted).
    reason = (_export_scrub(ensured, field="packaged text")
              or _personal_data_reason(ensured, "packaged text"))
    if reason:
        raise ValueError(f"publish of {name!r} blocked: {reason}")

    out = Path(target_dir)
    skill_out = out / "skills" / name / "SKILL.md"
    test_out = out / "tests" / (
        "test_shared_skill_" + name.replace("-", "_") + "_loads.py")
    manifest_out = out / "PACKAGE.json"
    for p in (skill_out, test_out, manifest_out):
        if p.exists() or p.is_symlink():
            raise ValueError(
                f"publish refuses to overwrite an existing file: {p}")

    manifest = {
        "name": name,
        "sha256": _sha_of(_payload(name, ensured, version,
                                   (author or "").strip())),
        "version": version,
        "author": (author or "").strip(),
        "writes": writes,
        "spdx_license": _PACKAGE_SPDX,
        "copyright": _PACKAGE_COPYRIGHT,
        "note": ("PR-ready package. Never auto-merged: the files go "
                 "through the same review path as any change."
                 + (" ELN writes keep their exact-request approval."
                    if writes == "eln-write" else "")),
    }
    for p, body in ((skill_out, ensured), (test_out, _generated_load_test(name)),
                    (manifest_out, json.dumps(manifest, indent=2,
                                              ensure_ascii=False) + "\n")):
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_text(body, encoding="utf-8")
    return {"status": "ok", "name": name, "writes": writes,
            "files": [str(skill_out), str(test_out), str(manifest_out)]}
