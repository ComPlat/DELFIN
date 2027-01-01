#!/usr/bin/env python3
# secret-guard: allow  (this file defines the forbidden patterns; it is self-exempt)
"""Secret guard — generic-secret scan for the tracked tree, fail-closed.

Single source of truth for the forbidden generic-secret patterns,
consumed by two layers (the license_guard pattern, docs/LICENSE_GUARD.md):

  * tests/test_no_secrets_are_committed.py  -> pytest / CI over the whole tree
  * CLI (this file)                         -> manual audit and pre-commit hook
      python scripts/secret_guard.py --staged   # scan staged changes (hook)
      python scripts/secret_guard.py            # scan the whole tracked tree
      python scripts/secret_guard.py --tree DIR # scan a directory without git
                                                # (red/green proofs in tests)

What it covers (complementing the existing guards: personal data, account
names, CCDC/CSD licence material, MLIP tokens, home paths in commit
messages): private-key material, API-key shapes, credential assignments in
config-like files, tracked key-file names, high-entropy token literals, and
private-network addresses in the developer-facing directories.

About the KIT Toolbox key: DELFIN reads KIT_TOOLBOX_API_KEY as an opaque
string (delfin/agent/credentials.py stores it as a JSON value; delfin/
doctor.py sends it as a "Bearer {key}" header). It has NO fixed prefix, so
no shape rule can catch a bare literal — it is covered by two structural
rules instead: the credential-assignment rule in config-like files
(the name contains API_KEY) and the Bearer rule when it travels in text.

Allow-list: only an inline marker with a reason on the offending line,
``# secret-guard: allow (synthetic)`` — reason mandatory, used sparingly —
plus the guard's own files (this script and its test, which quote the
patterns). A rule never exempts a whole directory.

Exit code 0 = clean, 1 = findings, 2 = usage error or git could not answer
(not a work tree — fail closed, point at --tree).
"""
from __future__ import annotations

import argparse
import math
import os
import re
import subprocess
import sys
import unicodedata
from pathlib import Path

ALLOW_COMMENT = "secret-guard: allow"
# The documented marker requires a (reason); a bare marker is itself a
# finding, so a secret cannot be hidden behind a thoughtless copy-paste.
ALLOW_RE = re.compile(r"secret-guard:\s*allow\s*\(\s*([^)]+?)\s*\)")


def _has_valid_marker(line: str) -> bool:
    return bool(ALLOW_RE.search(line))


def _has_bare_marker(line: str) -> bool:
    return ALLOW_COMMENT in line and not ALLOW_RE.search(line)

# The guard's own files quote the forbidden patterns; nothing else is exempt.
SELF_EXEMPT = frozenset({
    "scripts/secret_guard.py",
    "tests/test_no_secrets_are_committed.py",
})

# config-like files where a KEY = literal assignment is a credential, and
# shell scripts where an exported one is.
CONFIG_SUFFIXES = frozenset({
    ".env", ".ini", ".cfg", ".toml", ".yaml", ".yml", ".json", ".sh", ".bash",
})
# binary extensions scanned by content for key headers only (fast literal
# search, no text regexes — the rest of a binary cannot match them anyway).
BINARY_SUFFIXES = frozenset({
    ".png", ".jpg", ".jpeg", ".gif", ".pdf", ".gbw", ".ico", ".woff",
    ".woff2", ".zip", ".gz", ".xlsx", ".docx", ".so", ".p12", ".pfx",
})

# Developer-facing files where a private-network address is a site detail,
# not test data (tests use RFC 5737 stand-ins: 192.0.2.x, 198.51.100.x,
# 203.0.113.x, which never match).
_PRIVATE_NET_SCOPE = re.compile(
    r"^(?:scripts/|docs/|tools/|README[^/]*$|readme[^/]*$)")

# Placeholders that make an assignment harmless (docs, templates, tests).
_PLACEHOLDER = re.compile(
    r"^\s*(?:$|<[^>]*>|\$\{[^}]*\}|\$[A-Za-z_][A-Za-z0-9_]*$|"
    r"\[redacted[^\]]*\]$|(?:change[-_]?me|placeholder|dummy|example|"
    r"sample|synthetic|redacted|your[-_][a-z0-9_-]*|xxx+|fix[-_]?me|"
    r"none|null|true|false|nil|secret-guard-test[0-9a-z-]*)\s*)$",
    re.IGNORECASE)

# ---------------------------------------------------------------------------
# The rule table
# ---------------------------------------------------------------------------
# Each rule: (name, scope, literal fast-path or None, pattern or None, note).
# scope: "all" | "config" | "private-net" | "non-test"
# Binary files are scanned by the literal fast-path only.


# The ratings reviewer mark is secrets.token_hex(12) -- 24 lowercase hex
# characters (delfin/review_team.py `_token`), a public name mark rather
# than a credential. Only that exact length is skipped, in the ':' form
# only, so a longer lowercase hex value under a credential key is reported.
_REVIEWER_MARK = re.compile(r"^[0-9a-f]{24}$")
# A shell default expansion (`${SLURM_JOB_ID:-0}`) is resolved from the
# environment at run time: it is not a literal credential. Measured on the
# tree: the only such assignment is export DELFIN_RUN_TOKEN="slurm_${...}".
_SHELL_DEFAULT = re.compile(r"\$\{[A-Za-z_][A-Za-z0-9_]*:-[^}]*\}")


def _not_a_literal(value: str, *, colon: bool = False) -> bool:
    """True when a matched value is not a literal credential at all."""
    if _PLACEHOLDER.match(value):
        return True
    if _SHELL_DEFAULT.search(value):
        return True
    return colon and bool(_REVIEWER_MARK.match(value))


def _assignment_rule() -> tuple[str, re.Pattern]:
    names = (r"(?:password|passwd|pwd|secret|token|api[_-]?key|apikey|"
             r"auth|access[_-]?key|private[_-]?key)")
    key = r"(?:[A-Za-z0-9_.-]*[A-Za-z0-9])?"
    value = r"['\"]?(?P<value>[^\s'\"]{8,})['\"]?"
    # env-style names (KIT_TOOLBOX_API_KEY, OPENAI_API_KEY, MY_DB_PASSWORD)
    # carry an arbitrary identifier before the keyword, not 1-3 characters.
    eq_key = rf"(?:[A-Za-z0-9_]*\s*)?{names}{key}"
    # JSON/YAML `key: value` (SECRET_GUARD.md lists .json/.yaml/.yml): the
    # keyword must be a whole name segment so `authoritative_source:` is not
    # read as `auth`, and the key may be quoted.
    colon_key = rf"['\"]?(?:[A-Za-z0-9]+[_.-])*{names}['\"]?"
    return ("credential_assignment", re.compile(
        rf"^\s*(?:export\s+|set\s+)?"
        rf"(?:{colon_key}\s*(?P<colon>:)|{eq_key}\s*=)\s*{value}",
        re.IGNORECASE))


_ASSIGN_RE_NAME, _ASSIGN_RE = _assignment_rule()

RULES: list[tuple[str, str, str | None, re.Pattern | None, str]] = [
    # name, scope, literal, pattern, what it guards
    ("private_key", "all", "PRIVATE KEY-----",
     re.compile(r"-----BEGIN [A-Z ]*PRIVATE KEY-----"),
     "PEM private-key block header"),
    ("private_key", "all", "OPENSSH PRIVATE KEY-----",
     re.compile(r"-----BEGIN OPENSSH PRIVATE KEY-----"),
     "OpenSSH private-key block"),
    ("private_key", "all", "PuTTY-User-Key-File",
     re.compile(r"PuTTY-User-Key-File-\d"),
     "PuTTY .ppk private-key header"),
    ("jwt", "all", "eyJ",
     re.compile(r"\beyJ[A-Za-z0-9_-]{10,}\.[A-Za-z0-9_-]{10,}\.[A-Za-z0-9_-]*"),
     "three-part JWT"),
    ("api_key_shape", "all", None, re.compile(
        r"\b(?:"
        r"sk-(?:proj-|ant-)?[A-Za-z0-9_-]{20,}"      # OpenAI / Anthropic
        r"|xox[bpars]-[A-Za-z0-9-]{10,}"             # Slack
        r"|AKIA[0-9A-Z]{16}"                         # AWS access key id
        r"|gh[posu]_[A-Za-z0-9]{36,}"                # GitHub token
        r"|github_pat_[A-Za-z0-9_]{20,}"
        r"|hf_[A-Za-z0-9]{30,}"                      # Hugging Face
        r"|glpat-[A-Za-z0-9_-]{20,}"                 # GitLab PAT
        r")\b"),
     "recognised provider API-key shape"),
    ("bearer_token", "all", "Bearer ", re.compile(
        r"\bBearer\s+[A-Za-z0-9+/_=-]{24,}\b"),
     "long base64 bearer credential"),
    ("credential_assignment", "config", None, _ASSIGN_RE,
     "password/secret/token/API-key assigned a literal in a config-like "
     "file (.env, *.ini, *.cfg, *.toml, *.yaml, *.json, *.sh)"),
]

# Rules scoped to the developer-facing directories (site detail, not data).
_PRIVATE_NET_RE = re.compile(
    r"\b(?:10\.\d{1,3}\.\d{1,3}\.\d{1,3}"
    r"|172\.(?:1[6-9]|2\d|3[01])\.\d{1,3}\.\d{1,3}"
    r"|192\.168\.\d{1,3}\.\d{1,3}"
    r"|100\.(?:6[4-9]|[7-9]\d|1[01]\d|12[0-7])\.\d{1,3}\.\d{1,3})\b")

# Tracked file names that are key material or credential stores by name.
_SECRET_PATH_RE = re.compile(
    r"(?:^|/)(?:\.env(?:[._]\w+)?|id_rsa(?:\.\w+)?|id_ed25519(?:\.\w+)?"
    r"|credentials[^/]*\.json)$|(?:^|/)[^/]*\.p(?:em|12|fx)$")

# ---------------------------------------------------------------------------
# High-entropy rule (documented heuristic)
# ---------------------------------------------------------------------------
# A tracked non-test file that carries a run of >= 20 chars over the
# base62 alphabet, Shannon entropy >= 3.8 bits/char over its own
# characters, MIXED CASE and >= 15% digits, is most likely a
# machine-generated credential. The two structural guards keep the
# heuristic honest, checked against this tree:
#   * an all-lowercase or all-uppercase run is prose, an identifier or a
#     hex integrity hash (pip --hash=sha256:... in .github/ci/*requirements*.txt)
#   * a run with < 15% digits is a camelCase identifier
#     ("calcPreselect3dViewerByScope", "AssignStereochemistryFrom3D") or
#     an English word run ("delfinPatchAllKnown3DmolViewers")
# Thresholds chosen so ordinary identifiers stay below either bound.
_ENTROPY_MIN = 3.8
_ENTROPY_LEN = 20
_ENTROPY_TOKEN_RE = re.compile(r"[A-Za-z0-9]{20,}")


def _entropy(text: str) -> float:
    counts: dict[str, int] = {}
    for ch in text:
        counts[ch] = counts.get(ch, 0) + 1
    n = len(text)
    return -sum((c / n) * math.log2(c / n) for c in counts.values())


def _looks_like_credential_token(token: str) -> bool:
    if _entropy(token) < _ENTROPY_MIN:
        return False
    upper = sum(1 for c in token if c.isupper())
    lower = sum(1 for c in token if c.islower())
    digits = sum(1 for c in token if c.isdigit())
    if not (upper >= 2 and lower >= 2 and
            digits >= max(3, round(0.15 * len(token)))):
        return False
    # An enumeration (an alphabet, a character-set constant) is one long
    # ascending chain; a real credential almost never has more than a
    # couple of sequential character pairs. Measured: 59 pairs in the
    # base62 alphabet constant, 1 in random strings.
    seq = sum(1 for a, b in zip(token, token[1:]) if ord(b) == ord(a) + 1)
    return seq <= 2


# ---------------------------------------------------------------------------


def _is_config(relpath: str) -> bool:
    base = os.path.basename(relpath)
    if base == ".env" or base.startswith(".env.") or base.startswith(".env_"):
        return True
    # the LAST suffix decides: deploy.prod.yaml is a yaml config, not a
    # file whose extension is "prod.yaml".
    ext = os.path.splitext(base)[1].lower()
    if ext in CONFIG_SUFFIXES:
        return True
    # SECRET_GUARD.md promises a `configs/` directory counts as config-like
    # even when the file has no config suffix (configs/app).
    return "configs" in relpath.split("/")[:-1]


def _in_private_net_scope(relpath: str) -> bool:
    return bool(_PRIVATE_NET_SCOPE.match(relpath))


def _is_test(relpath: str) -> bool:
    parts = relpath.split("/")
    return ("tests" in parts[:-1]
            or os.path.basename(relpath).startswith("test_")
            or "fixtures" in parts[:-1])


def scan_line(relpath: str, lineno: int, line: str) -> list[tuple[str, str]]:
    """One text line -> [(rule, matched-literal)]. A valid allow marker
    (with a non-empty reason) silences the line; a bare marker is itself
    reported, so a secret cannot hide behind an empty allow."""
    if _has_valid_marker(line):
        return []
    if _has_bare_marker(line):
        return [("bad_marker", "secret-guard: allow without a reason")]
    out: list[tuple[str, str]] = []
    for name, scope, literal, pattern, _what in RULES:
        if scope == "config" and not _is_config(relpath):
            continue
        if scope == "private-net" and not _in_private_net_scope(relpath):
            continue
        if scope == "non-test" and _is_test(relpath):
            continue
        if literal and literal not in line:
            continue
        if pattern is None:
            continue
        m = pattern.search(line)
        if m is None:
            continue
        if name == "credential_assignment" and _not_a_literal(
                m.group("value"), colon=bool(m.group("colon"))):
            continue
        out.append((name, m.group(0)[:40]))
    return out


def scan_text(relpath: str, text: str) -> list[tuple[int, str, str]]:
    """A tracked text file -> [(lineno, rule, sample)]. Also the entry
    the pytest test drives per rule."""
    findings: list[tuple[int, str, str]] = []
    for lineno, line in enumerate(text.splitlines(), start=1):
        for name, sample in scan_line(relpath, lineno, line):
            findings.append((lineno, name, sample))
    if not _is_test(relpath):
        for lineno, line in enumerate(text.splitlines(), start=1):
            if _has_valid_marker(line):
                continue
            if _has_bare_marker(line):
                findings.append((lineno, "bad_marker",
                                 "secret-guard: allow without a reason"))
                continue
            # integrity hashes (sha256:, sha384:, sha512: prefixes) are
            # content fingerprints, not credentials: pip --hash=... in
            # requirements files, SRI attributes in pinned_cdn.py, and
            # lockfiles list them by design.
            if re.search(r"\bsha\d{3}[:-]", line) or "lockfileVersion" in text[:200]:
                continue
            if re.search(r"\b\d{1,3}(?:\.\d{1,3}){3}/\d{1,2}\b", line):
                # CIDR notation in scripts is a network definition
                # (firewall rules, nftables sets), not a site address.
                continue
            for m in _ENTROPY_TOKEN_RE.finditer(line):
                tok = m.group(0)
                if _looks_like_credential_token(tok):
                    findings.append((lineno, "high_entropy", tok[:40]))
    if _in_private_net_scope(relpath):
        for lineno, line in enumerate(text.splitlines(), start=1):
            if _has_valid_marker(line):
                continue
            if _has_bare_marker(line):
                findings.append((lineno, "bad_marker",
                                 "secret-guard: allow without a reason"))
                continue
            # CIDR notation (a/b) is a network definition (firewall rules,
            # nftables sets), not a site address.
            line_wo_cidr = re.sub(r"\b\d{1,3}(?:\.\d{1,3}){3}/\d{1,2}\b", "", line)
            m = _PRIVATE_NET_RE.search(line_wo_cidr)
            if m:
                findings.append((lineno, "private_net", m.group(0)))
    return findings


def check_path(relpath: str) -> list[tuple[int, str, str]]:
    """Tracked file NAMES that are key/credential material by convention."""
    if relpath in SELF_EXEMPT:
        return []
    if _SECRET_PATH_RE.search(relpath):
        return [(0, "secret_path", relpath)]
    return []


KEY_HEADER_LITERALS = (
    "PRIVATE KEY-----", "PuTTY-User-Key-File",
    "OPENSSH PRIVATE KEY-----",
)


def scan_binary(relpath: str, blob: bytes) -> list[tuple[int, str, str]]:
    """Binary files: search the raw content for key headers only."""
    for literal in KEY_HEADER_LITERALS:
        if literal.encode() in blob:
            return [(0, "private_key", literal)]
    return []


# ---------------------------------------------------------------------------
# Git and tree access
# ---------------------------------------------------------------------------


class GitError(RuntimeError):
    """git could not answer (not a work tree, timeout, missing command)."""


def _git(*args: str) -> str:
    """Run git and fail closed: an empty stdout from a failed git must never
    be read as 'nothing tracked'."""
    try:
        done = subprocess.run(["git", *args], capture_output=True, text=True,
                              timeout=120)
    except (OSError, subprocess.SubprocessError) as exc:
        raise GitError(f"git {' '.join(args)}: {exc}") from exc
    if done.returncode != 0:
        why = (done.stderr or "").strip().splitlines()
        raise GitError(f"git {' '.join(args)} failed"
                       + (f": {why[-1]}" if why else ""))
    return done.stdout


def tracked_files() -> list[str]:
    return [p for p in _git("ls-files").splitlines() if p]


def staged_files() -> list[str]:
    # R and C are destinations too: a `git mv note.txt data.gbw` is recorded
    # as R100 and was left out of --diff-filter=ACM, so neither the destination
    # path nor the renamed content was scanned (the shape license_guard.py:450
    # already uses). -z keeps paths a terminal cannot forge with \n in a name.
    out = _git("diff", "--cached", "--name-only", "-z", "--diff-filter=ACMRC",
               "-C")
    return [p for p in out.split("\0") if p]


def staged_blob(relpath: str) -> bytes:
    """The staged content as raw bytes: a binary (PNG, PDF, gzip) must not
    crash the pre-commit hook with a UnicodeDecodeError."""
    try:
        done = subprocess.run(["git", "show", f":{relpath}"], capture_output=True,
                              timeout=120)
    except (OSError, subprocess.SubprocessError) as exc:
        raise GitError(f"git show :{relpath}: {exc}") from exc
    if done.returncode != 0:
        # Fail closed like _git: empty bytes from a failed show would scan clean.
        why = (done.stderr or b"").decode(errors="replace").strip().splitlines()
        raise GitError(f"git show :{relpath} failed" + (f": {why[-1]}" if why else ""))
    return done.stdout


def _has_binary_suffix(relpath: str) -> bool:
    return relpath.rsplit(".", 1)[-1].lower() in {
        s.lstrip(".") for s in BINARY_SUFFIXES}


def _readable_text(relpath: str) -> str:
    if _has_binary_suffix(relpath):
        return ""
    try:
        return Path(relpath).read_text(encoding="utf-8", errors="ignore")
    except OSError:
        return ""


def findings_for(relpath: str, text: str) -> list[tuple[int, str, str]]:
    if relpath in SELF_EXEMPT:
        return []
    out = check_path(relpath)
    if out and out[0][1] == "secret_path":
        # name-convention files: scan content too, but the path finding is
        # the headline; still report both.
        pass
    if text:
        out.extend(scan_text(relpath, text))
    return out


def run_tree(root: Path) -> list[str]:
    violations: list[str] = []
    old_cwd = Path.cwd()
    # Resolve BEFORE the chdir: a relative root would otherwise re-resolve
    # against the changed cwd and the walk would visit nothing (vacuous
    # "clean" for a tree that holds findings).
    root = root.resolve()
    os.chdir(root)
    try:
        for path in sorted(root.rglob("*")):
            if not path.is_file() or ".git" in path.parts:
                continue
            rel = path.relative_to(root).as_posix()
            if _has_binary_suffix(rel):
                findings = check_path(rel)
                try:
                    findings.extend(scan_binary(rel, path.read_bytes()))
                except OSError:
                    pass
            else:
                findings = findings_for(rel, _readable_text(rel))
            violations.extend(_fmt(rel, findings))
    finally:
        os.chdir(old_cwd)
    return violations


def _strip_controls(sample: str) -> str:
    """C0/C1 control characters out of a printed sample, tab kept: a scanned
    line ending in ESC/OSC/CR must not reach the terminal (ESC [3D moves the
    cursor, OSC 52 reads the clipboard, a bare CR forges the line)."""
    return "".join(c for c in sample
                   if c == "\t" or unicodedata.category(c) != "Cc")


def _fmt(rel: str, findings: list[tuple[int, str, str]]) -> list[str]:
    # The path too: ``-z`` hands git's names over unquoted, so a staged file
    # named with an ESC sequence would otherwise reach the terminal here.
    return [f"{_strip_controls(rel)}:{lineno}: rule {name}: "
            f"{_strip_controls(sample)}"
            for lineno, name, sample in findings]


def run_all() -> list[str]:
    violations: list[str] = []
    for rel in tracked_files():
        if rel in SELF_EXEMPT:
            continue
        findings = check_path(rel)
        if _has_binary_suffix(rel):
            try:
                findings.extend(scan_binary(rel, Path(rel).read_bytes()))
            except OSError:
                pass
        else:
            findings.extend(scan_text(rel, _readable_text(rel)))
        violations.extend(_fmt(rel, findings))
    return violations


def run_staged() -> list[str]:
    violations: list[str] = []
    for rel in staged_files():
        if rel in SELF_EXEMPT:
            continue
        blob = staged_blob(rel)
        findings = check_path(rel)
        if _has_binary_suffix(rel):
            findings.extend(scan_binary(rel, blob))
        else:
            findings.extend(scan_text(rel, blob.decode("utf-8", errors="replace")))
        violations.extend(_fmt(rel, findings))
    return violations


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description="Generic secret guard (fail-closed).")
    ap.add_argument("--staged", action="store_true",
                    help="scan staged changes (pre-commit hook)")
    ap.add_argument("--tree", type=Path, metavar="DIR",
                    help="scan a directory tree without git (tests, audits)")
    args = ap.parse_args(argv)
    try:
        if args.tree:
            violations = run_tree(args.tree)
        elif args.staged:
            violations = run_staged()
        else:
            violations = run_all()
    except GitError as exc:
        print(f"🚫 SECRET GUARD: cannot scan ({exc}).")
        print("   Not inside a git work tree — run `git ls-files` there, or")
        print("   scan a directory without git: python scripts/secret_guard.py"
              " --tree DIR")
        return 2
    if violations:
        print("🚫 SECRET GUARD: possible secret(s) — BLOCKED")
        for v in violations:
            print(f"   {v}")
        print()
        print("A tracked file must not carry a credential. Use a stand-in,")
        print("keep the real value in the credential store, or — only for a")
        print(f"synthetic pattern — mark the line: '# {ALLOW_COMMENT} (reason)'.")
        return 1
    print("✅ SECRET GUARD: clean (no generic secrets).")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
