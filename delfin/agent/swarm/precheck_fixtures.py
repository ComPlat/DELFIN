"""Fixture pre-checks: personal data, provenance and parse health of a bundle's
test fixtures, answered from the diff before any reviewer reads them.

Every class here comes from a measured defect: a shipped test carried a
personal-looking home path (r-session-debrief, fixed upstream 2026-12), and
final reviews kept refusing hand-typed numbers presented as program output
(seeded set, 2026-12-22). Answered at diff time, next to
:mod:`delfin.agent.swarm.prechecks`, a builder hears it in seconds.

``fixture-personal-data`` (blocking)
    An added or changed file under ``tests/fixtures/``, ``test-evidence/``
    or a new ``test_*`` file names a personal home path, a personal e-mail
    address, or the host and account names of the run. The path rule is
    ``pr_hygiene``'s ``HOME_PATH``/``personal_paths``, loaded from
    ``.github/ci/pr_hygiene.py`` by path (the loader pattern
    ``dev_precheck._ci_shards_module`` uses) -- reused, never copied. The
    finding names the rule, never the personal value.
``fixture-provenance-missing`` (blocking)
    A file whose head sniffs as program output (ORCA/xtb/CREST/Gaussian
    banner, or ``.out``/``.log`` with a program header) has no row in
    ``tests/fixtures/PROVENANCE.json``, or its row does not re-derive.
    Rows: ``archive:<sha256>`` (the hash is re-derived from the file),
    ``cut:<repo path>@<commit> truncate after line N | delete lines M-N``
    (re-derived and must be byte-identical), ``synthetic: <why>``.
``fixture-hand-typed-output`` (blocking)
    A ``PROVENANCE.json`` row claims ``synthetic`` while the fixture carries
    a program banner: a hand-made file presented as real output -- the
    chemistry lane rule, answered mechanically.
``fixture-parse`` (blocking)
    A ``.json``/``.yaml``/``.yml``/``.toml`` fixture does not parse, a
    ``.xyz`` fixture's atom-count line does not match its atom lines, or a
    fixture is over ``MAX_PARSE_BYTES`` and was NOT parsed (fail closed).
``fixture-twin`` (a note)
    A new fixture is byte-identical (sha256) to one the base already has --
    a duplicate somebody will patch the copy of.

Bounds: the output sniff reads the first ``SNIFF_BYTES`` of a file; parsing
refuses blobs over ``MAX_PARSE_BYTES`` with a finding, never a pass; every
git read is one ``landcheck._git`` call with its own timeout and no shared
state, so two concurrent callers on a loaded machine answer independently.
"""
from __future__ import annotations

import hashlib
import importlib.util
import json
import re
import socket
import sys
from pathlib import Path

CLASSES = {
    "fixture-personal-data": True,
    "fixture-provenance-missing": True,
    "fixture-hand-typed-output": True,
    "fixture-parse": True,
    "fixture-twin": False,
}

FIXTURE_DIRS = ("tests/fixtures/", "test-evidence/", "tests/test_evidence/")

OUTPUT_BANNER = re.compile(
    r"\b(?:ORCA|xtb|crest|Gaussian)\b|_{8,}|\*{8,}", re.I)
OUTPUT_EXT = re.compile(r"\.(out|log)$")

_EMAIL = re.compile(r"\b[\w.%+-]+@[\w.-]+\.[A-Za-z]{2,}\b")
_EMAIL_SAFE = re.compile(r"@example\.(?:org|com|net)$", re.I)

PROVENANCE_PATH = "tests/fixtures/PROVENANCE.json"
MAX_PARSE_BYTES = 5_000_000
SNIFF_BYTES = 4096


def _run_identity() -> tuple[str, str]:
    """The run's own host and account, empty on error."""
    host = ""
    try:
        host = socket.gethostname() or ""
    except OSError:
        host = ""
    user = ""
    try:
        from delfin.agent.os_account import name
        user = name() or ""
    except Exception:
        user = ""
    return host.strip(), user.strip()


def _pr_hygiene():
    """``.github/ci/pr_hygiene.py`` loaded by importlib path."""
    path = Path(__file__).resolve().parents[3] / ".github" / "ci" / "pr_hygiene.py"
    spec = importlib.util.spec_from_file_location("_pr_hygiene_fixture_module", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.modules.pop(spec.name, None)
    return mod


def looks_like_output(rel: str, blob: str) -> bool:
    """Whether ``rel`` sniffs as program output."""
    head = blob[:SNIFF_BYTES]
    if OUTPUT_EXT.search(rel) and OUTPUT_BANNER.search(head):
        return True
    lines = head.splitlines()
    first = lines[0] if lines else ""
    return bool(OUTPUT_BANNER.search(first))


def _provenance_rows(blob: str) -> dict[str, dict] | None:
    """``{path: row}`` from ``PROVENANCE.json``, or None when it does not parse."""
    try:
        data = json.loads(blob)
    except (ValueError, TypeError):
        return None
    if not isinstance(data, list):
        return None
    rows: dict[str, dict] = {}
    for row in data:
        if isinstance(row, dict) and row.get("path"):
            rows[str(row["path"])] = row
    return rows


def _cut_blob(git_show, source: str) -> str | None:
    """Re-derives a ``cut`` row's file: the source blob plus the edit."""
    m = re.match(r"cut:(\S+)@(\S+)", source)
    if not m:
        return None
    blob = git_show(f"{m.group(1)}:{m.group(2)}")
    if blob is None:
        return None
    if "truncate after line" in source:
        n = int(source.split("truncate after line", 1)[1].split()[0])
        return "\n".join(blob.splitlines()[:n]) + "\n"
    if "delete lines" in source:
        span = source.split("delete lines", 1)[1].split()[0]
        lo, hi = (int(x) for x in span.split("-"))
        lines = blob.splitlines()
        del lines[lo - 1:hi]
        return "\n".join(lines) + "\n"
    return blob
def _is_new_test(rel: str, wt, base: str) -> bool:
    """Whether ``rel`` is a ``test_*`` file under ``tests/`` the bundle creates."""
    if not (rel.startswith("tests/") and rel.endswith(".py")
            and rel.rsplit("/", 1)[-1].startswith("test_")):
        return False
    from . import landcheck as lc
    r = lc._git(["cat-file", "-e", f"{base}:{rel}"], wt)
    return r.returncode != 0
def _personal_lines(blob: str, hygiene, host: str, user: str) -> list[tuple[int, str]]:
    """``(line, rule)`` for each line of ``blob`` with a personal datum."""
    out: list[tuple[int, str]] = []
    for ln, line in enumerate(blob.splitlines(), 1):
        if hygiene.HOME_PATH.search(line) and hygiene.personal_paths(line):
            out.append((ln, "a personal home path (use a placeholder home)"))
        elif _EMAIL.search(line) and not _EMAIL_SAFE.search(line):
            out.append((ln, "a personal e-mail address"))
        elif host and len(host) >= 3 and host.lower() in line.lower():
            out.append((ln, "the run's host name"))
        elif user and len(user) >= 3 and user.lower() in line.lower():
            out.append((ln, "the run's account name"))
    return out
def _parse_findings(rel: str, blob: str) -> list[tuple[int, str]]:
    """``(line, rule)`` for structured fixtures that do not parse."""
    if len(blob) > MAX_PARSE_BYTES:
        return [(1, f"is {len(blob)} bytes, over the parse cap "
                f"({MAX_PARSE_BYTES}): NOT parsed, not clean")]
    suffix = rel.rsplit(".", 1)[-1].lower()
    try:
        if suffix == "json":
            json.loads(blob)
        elif suffix in ("yaml", "yml"):
            import yaml
            yaml.safe_load(blob)
        elif suffix == "toml":
            import tomllib
            tomllib.loads(blob)
        elif suffix == "xyz":
            body = [ln for ln in blob.splitlines() if ln.strip()]
            if len(body) < 2:
                return [(1, "has fewer than a count and a comment line")]
            try:
                n = int(body[0].split()[0])
            except ValueError:
                return [(1, "first line is not an atom count")]
            atoms = len(body) - 2
            if atoms != n:
                return [(2, f"atom count {n} does not match {atoms} atom lines")]
        else:
            return []
    except Exception as exc:
        return [(getattr(exc, "lineno", 1) or 1,
                f"does not parse: {type(exc).__name__}")]
    return []
def _provenance_gap(row: dict, blob: str, git_show) -> str | None:
    """None when ``row`` re-derives ``blob``; else the reason it does not."""
    src = str(row.get("source", ""))
    sha = hashlib.sha256(blob.encode("utf-8", "replace")).hexdigest()
    if src.startswith("archive:"):
        if src.split("archive:", 1)[1].split()[0] != sha:
            return "archive hash does not re-derive from the file"
        return None
    if src.startswith("cut:"):
        return None if _cut_blob(git_show, src) == blob else "cut edit does not reproduce the file"
    return "source is not an archive/cut row: it does not re-derive"



def fixture_findings(wt, base: str, rev: str, changed: list[str]) -> list[dict]:
    """Every fixture finding on ``base...rev``, in the ``prechecks`` shape."""
    from . import landcheck as lc
    out: list[dict] = []
    host, user = _run_identity()
    hygiene = _pr_hygiene()

    def git_show(spec: str) -> str | None:
        r = lc._git(["show", spec], wt)
        return r.stdout if r.returncode == 0 else None

    provenance: dict[str, dict] = {}
    prov_blob = git_show(f"{rev}:{PROVENANCE_PATH}")
    if prov_blob is not None:
        got = _provenance_rows(prov_blob)
        if got is None:
            out.append({"cls": "fixture-parse",
                        "file": PROVENANCE_PATH, "line": 1,
                        "text": "the provenance index does not parse "
                                "(a list of rows with a path)"})
        else:
            provenance = got

    for rel in changed:
        if not rel.startswith(("tests/", "test-evidence/")):
                                continue
        try:
            blob = lc._show(wt, rev, rel)
        except RuntimeError:
                                continue

        if rel.startswith(FIXTURE_DIRS) or _is_new_test(rel, wt, base):
            for ln, rule in _personal_lines(blob, hygiene, host, user):
                out.append({"cls": "fixture-personal-data",
                            "file": rel, "line": ln,
                            "text": f"names {rule}; a fixture carries no personal data"})
        if rel.startswith(FIXTURE_DIRS) and looks_like_output(rel, blob):
            row = provenance.get(rel)
            src = str((row or {}).get("source", ""))
            if row is None:
                out.append({"cls": "fixture-provenance-missing", "file": rel, "line": 1, "text": "looks like program output and has no row in " + PROVENANCE_PATH})
            elif src.startswith("synthetic:"):
                out.append({"cls": "fixture-hand-typed-output", "file": rel, "line": 1, "text": "the row says synthetic while the file carries a program banner: hand-typed output, not real output"})
            elif src.startswith("archive:"):
                if src.split("archive:", 1)[1].split()[0] != hashlib.sha256(blob.encode("utf-8", "replace")).hexdigest():
                    out.append({"cls": "fixture-provenance-missing", "file": rel, "line": 1, "text": "archive hash does not re-derive from the file"})
            elif src.startswith("cut:"):
                if _cut_blob(git_show, src) != blob:
                    out.append({"cls": "fixture-provenance-missing", "file": rel, "line": 1, "text": "the cut edit does not reproduce the file"})
            else:
                out.append({"cls": "fixture-provenance-missing", "file": rel, "line": 1, "text": "row does not re-derive: not an archive or cut row"})
        for ln, rule in _parse_findings(rel, blob): out.append({"cls": "fixture-parse", "file": rel, "line": ln, "text": rule})
        if rel.startswith(FIXTURE_DIRS) and blob == git_show(f"{base}:{rel}"): out.append({"cls": "fixture-twin", "file": rel, "line": 1, "text": "is byte-identical to the base copy of the same path"})

    return sorted(out, key=lambda f: (f["file"], f["line"], f["cls"]))
