#!/usr/bin/env python3
# license-guard: allow  (this file defines the forbidden patterns; it is self-exempt)
"""CCDC/CSD License Guard — mechanical, fail-closed enforcement.

Purpose
-------
Make it *structurally impossible* to ship CCDC/CSD-derived material in this
public repository. This is the single source of truth for the forbidden
patterns, consumed by three independent layers (defense in depth):

  * tests/test_license_guard.py   -> pytest / CI scans the whole tracked tree
  * .git/hooks/pre-commit         -> blocks CCDC paths + imports at commit time
  * CLI (this file)               -> manual audit

Policy (see LICENSE_GUARD.md)
-----------------------------
CCDC / CSD data is licensed and may be used ONLY INTERNALLY (validation,
calibration, metrics) and lives outside this repo (agent_workspace/). The
shipped, public artifact must be CCDC-FREE:

  * no CCDC/CSD data files committed (*.mol2, *.npz, ccdc_*fragment_index*, ...)
  * no shipped code importing the `ccdc` / `csd` runtime API
  * no shipped code importing CCDC-derived modules (grip*, mogul*)
  * no shipped code loading CCDC fragment libraries (grip_lib*, mogul_bounds, .npz)

ALLOWED open sources stay shippable: COD (cod_ideals, cod_*), Pyykkö/Cordero
covalent radii, VSEPR angles, ideal coordination polyhedra. These never match
the patterns below.

Escape hatch: a deliberate, documented reference may carry an inline
``# license-guard: allow`` comment on the same line. Use sparingly.

Usage
-----
  python scripts/license_guard.py --package       # scan all git-tracked .py
  python scripts/license_guard.py --staged        # scan staged changes (hook)
  python scripts/license_guard.py PATH [PATH...]   # scan specific files

Exit code 0 = clean, 1 = violation(s) found, 2 = usage error.
"""
from __future__ import annotations

import argparse
import ast
import os
import re
import subprocess
import sys
from pathlib import Path

# ---------------------------------------------------------------------------
# Forbidden patterns (SINGLE SOURCE OF TRUTH)
# ---------------------------------------------------------------------------

# import roots that pull in the licensed CCDC/CSD runtime API
FORBIDDEN_IMPORT_ROOTS = {"ccdc", "csd"}

# any imported module whose dotted path has a component containing these
# substrings is a CCDC-derived module (grip = CCDC-fragment refinement,
# mogul = CCDC Mogul statistics).
FORBIDDEN_IMPORT_SUBSTR = ("grip", "mogul")

# CCDC data-file / library references inside a string literal.  Deliberately
# specific so the open COD assets (cod_ideals, cod_fragment_index) never match.
FORBIDDEN_CONTENT_RE = re.compile(
    r"(grip_lib|mogul_bounds|ccdc[_\-]?fragment|ccdc_ref|ccdc_validation|\.npz\b)",
    re.IGNORECASE,
)

# ---------------------------------------------------------------------------
# Licensed QM program output (LC1): signatures of DATA produced by licensed
# QM codes that may not ship in this public LGPL repo.
#   ORCA EULA 2025 section 3: DATA may be shared only for ACADEMIC PURPOSES
#   (c), to databases only non-commercially with an EULA notice (d), software
#   using DATA must be under the EULA (e), ML on DATA only academic (g).
#   See LICENSE_GUARD.md. Deliberately line-oriented: one signature per line
#   so the scan stays cheap over a whole tracked tree.
# ---------------------------------------------------------------------------

# The one documented exception: a synthetic fixture declares itself on its
# FIRST line with this marker.
QM_SYNTHETIC_MARKER = "# SYNTHETIC test fixture written for DELFIN -- not ORCA output"

QM_OUTPUT_SIGNATURES = (
    r"^\s*\* O\s+R\s+C\s+A\s+\*$",                    # ORCA banner
    r"ORCA\s+TERMINATED\s+NORMALLY",                   # normal-termination block
    r"^\s*ORCA\s+terminated\s+normally",               # lowercase variant
    # ORCA version line, any major version (5.x, 6.x, 7.x, ...). The
    # number is read as orca_knowledge/versions.py BANNER_RE reads it (to
    # fold in once that is on main); "- RELEASE" keeps prose out.
    r"Program\s+Version\s+\d+\.\d+\.\d+\s+-\s+RELEASE",
    r"^\s*\* Host name:",                              # ORCA run header
    r"^\s*\* Working dir\.:",                          # ORCA run header
    r"^\|\s*\d+>",                                     # ORCA INPUT FILE echo block
    r"THERMOCHEMISTRY\s+AT\s+\d+\.\d+K",               # ORCA thermochem block
)

QM_OUTPUT_RE = re.compile(
    "(" + "|".join(QM_OUTPUT_SIGNATURES) + ")",
    re.IGNORECASE,
)

# One compiled pattern per signature, so the DISTINCT kinds in a file can be
# counted. Real licensed output carries several of them -- the banner, the
# version line, the host line, the input echo. A parser carries ONE, inside
# quotes, because it is looking for the marker rather than holding it:
#
#     return '****ORCA TERMINATED NORMALLY****' in text
#
# That line is DELFIN's own code. Flagging it taught two files into a
# whole-file exemption (SELF_EXEMPT), which is strictly worse: an exemption
# admits a real paste as well. So the rule is a THRESHOLD, not an exemption.
QM_SIGNATURE_RES = tuple(re.compile(s, re.IGNORECASE)
                         for s in QM_OUTPUT_SIGNATURES)

#: Extensions that exist to HOLD engine output. In one of these, a single
#: signature is the thing itself: nobody writes a parser into a .out file.
#: One hit refuses, whatever its spelling -- which is what the adversarial
#: probes require (tests/test_lc1_adversarial_guard.py): re-wrapped
#: whitespace, lowercase prose and truncated continuations are the same DATA
#: when they sit in an output file.
QM_OUTPUT_SUFFIXES: frozenset = frozenset({
    ".out", ".log", ".dat", ".engrad", ".hess", ".gbw", ".cube", ".nbo",
    ".property.txt", ".densities", ".interp", ".smd", ".bibtex",
})

#: Everywhere else -- source, notebooks, docs, fixtures, corpora -- a file
#: needs this many DISTINCT signatures before it is refused. One is a parser
#: looking for the marker or a sentence mentioning it:
#:
#:     return '****ORCA TERMINATED NORMALLY****' in text
#:
#: Single hits there are still REPORTED, demoted to an advisory and never
#: silenced, because a signature nobody sees is a signature nobody acts on.
#:
#: This is the distinction the repository was missing, and both halves of it
#: were already asserted in opposite directions: the adversarial probes
#: demand that prose be caught, and two files sat in SELF_EXEMPT precisely
#: because their prose WAS caught. Neither side was wrong about its own
#: case; the rule just could not tell an output file from a source file.
QM_DISTINCT_REQUIRED = 2


def _is_output_file(relpath: str) -> bool:
    """Whether *relpath* is a file whose purpose is to hold engine output."""
    low = str(relpath).lower()
    return any(low.endswith(suf) for suf in QM_OUTPUT_SUFFIXES)

# committed-file PATH patterns that must never enter the public repo.
FORBIDDEN_PATH_RE = re.compile(
    r"("
    r"\.mol2$|\.npz$|"
    r"grip_lib|mogul_bounds|"
    r"ccdc|CCDC_all|ccdc_ref_xyz|ccdc_exploit/|ccdc_validation\.py|"
    r"fragment_index_v|"
    r"fragment_index.*\.(json|sqlite|db)$|"
    r"paper_data/|"
    # LC2: a share-alike reference database, vendored. QUESTDB -- the
    # obvious source of reference excitation energies (GitHub
    # pfloos/QUESTDB, Zenodo 10.5281/zenodo.15671385) -- is
    # CC-BY-SA-4.0, and this repository is LGPL-3.0: committing the data
    # would put share-alike obligations on everything distributed with
    # it, which is the conflict LICENSE_GUARD.md's principle forbids.
    #
    # A PATH rule and deliberately not a content rule: the comparator
    # that uses such a set CITES it, and a citation is not a copy. The
    # reference set is an argument to delfin.agent.reference_oracle, so
    # it never needs to be in the tree at all.
    r"questdb|quest[-_]db|quest_db_|"
    r"delfin/weddell/detectors/_[A-Za-z0-9_]+\.(tsv|json)$|"
    r"delfin/weddell/.*\.csd\.(tsv|json|py|txt)$|"
    r"delfin/weddell/calibration/(csd|local|private)/|"
    r"delfin/weddell/.*_csd_(prior|bands|floor|landscape|tables?)|"
    # A crystal-tables folder (docs/crystal_tables.md) holds CSD-derived
    # tables of a licence holder: never in the repository, wherever it lands
    # (crystal_tables/, my_crystal_tables/, crystal_tables_v2/, .delfin/).
    r"(^|/)([A-Za-z0-9_.-]*_)?crystal_tables(_[A-Za-z0-9_.-]*)?/|(^|/)\.delfin/|"
    r"\.(gbw|hess|engrad)$"          # ORCA binary/vector artifacts (EULA DATA)
    r")",
    re.IGNORECASE,
)


# ORCA-generated GOAT ensembles must never be added to DELFIN. Matched by the
# file names GOAT itself writes -- a broader "goat|orca in the path" rule
# would also hit DELFIN's own knowledge cards (delfin/orca_knowledge/**.json).
# Other ORCA output is caught by its content (output signature), not its name.
ORCA_GENERATED_PATH_RE = re.compile(
    r"\.(?:finalensemble|globalminimum)(?:\.\d+)?\.xyz$",
    re.IGNORECASE,
)

# ---------------------------------------------------------------------------
# Weddell calibration tables: provenance by CONTENT.  Every generated table
# carries ``# source: <corpus>`` (TSV / Python) or a top-level ``"source"``
# key (JSON).  A marker that names the CSD is refused, and so is a table in
# the shipped calibration folder WITHOUT a marker (fail closed: a CSD prior
# copied in under the shipped name has no marker and would otherwise be
# indistinguishable).  Legacy headers of the private CSD tables are refused
# as well (``clean_v2``, ``CCDC-derived`` and their German spelling).
# ---------------------------------------------------------------------------
CALIBRATION_DIR = "delfin/weddell/calibration/"
CALIBRATION_DATA_RE = re.compile(r"^delfin/weddell/.*\.(tsv|json|csv)$|^delfin/weddell/.*/_[A-Za-z0-9_]+\.py$")
CALIBRATION_MARKER_RE = re.compile(
    r"""^\s*(#\s*source\s*:\s*(?P<src_c>.*)|\{?\s*"source"\s*:\s*"(?P<src_j>[^"]*)")""", re.IGNORECASE)
CSD_SOURCE_RE = re.compile(r"\b(CSD|CCDC|Cambridge Structural Database)\b", re.IGNORECASE)
LEGACY_CSD_HEADER_RE = re.compile(
    r"(clean_v2|clean[- ]ccdc|ccdc[- ]?(derived|abgeleitet|calibrated)|abgeleitet aus|from (the )?CSD\b)",
    re.IGNORECASE,
)
MARKER_SCAN_LINES = 60

# Files that are explicitly NOT tables although they sit under the calibration
# folder (documentation, checksums, the COD id lists).  A CSD refcode list is not shipped at all (the Weddell
# public audit flags one as refcode_list; the CSD corpus is rebuilt with export_csd_corpus.py, checked by sha256).
CALIBRATION_NON_TABLE_RE = re.compile(
    r"^delfin/weddell/calibration/(README\.md|CHECKSUMS(\.tsv)?|__init__\.py|cod/.*)$"
)
# The shipped tables of the crystal-tables package (the COD ranking table) are
# read the same way: a provenance marker is required (fail closed) and it must
# not name the CSD.
CRYSTAL_TABLES_DATA_RE = re.compile(r"^delfin/crystaltables/data/.*\.(tsv|json|csv|py)$")

ALLOW_COMMENT = "license-guard: allow"

# files that legitimately contain the forbidden tokens (as patterns/docs) and
# are therefore exempt from the content scan.
SELF_EXEMPT = {
    "scripts/license_guard.py",
    "tests/test_license_guard.py",
    "LICENSE_GUARD.md",
    # the LC1 licence inventory: a policy document that quotes the
    # signatures it classifies — data, not QM output.
    "tests/fixtures/lc1_synthetic/INVENTORY.md",
    # documentation that QUOTES the signature strings (how DELFIN reads
    # termination, what to search for) — no program output is embedded,
    # the phrase is the name of a state, not the output itself.
    "docs/PPKA_VALIDATION.md",
    "docs/RETRY_LOGIC.md",
    "docs/methodology.md",
    # installation walkthrough quoting the version banner of the local
    # Two files used to be exempted here because a single QM signature in
    # prose or in a parser tripped the old per-line rule. They are scanned
    # again: QM_DISTINCT_REQUIRED decides, and a whole-file exemption would
    # admit a genuine output block alongside the false positive it was
    # written for.
}


# ---------------------------------------------------------------------------
# Core scanning
# ---------------------------------------------------------------------------

def _line_allows(lines: list[str], lineno: int) -> bool:
    if 1 <= lineno <= len(lines):
        return ALLOW_COMMENT in lines[lineno - 1]
    return False


def scan_path_text(relpath: str, text: str,
                   advisories: list[tuple[int, str]] | None = None,
                   ) -> list[tuple[int, str]]:
    """Scan ONE file of any type for licensed QM-program output.

    Returns [(lineno, message)]. Binary bytes are skipped silently (no
    printable signature can be relied on there — the path rule covers
    the known binary artifacts, .gbw/.hess/.engrad).

    Exception: a file whose FIRST line carries QM_SYNTHETIC_MARKER
    declares itself a hand-written synthetic fixture and is exempt as a
    whole (such a fixture legitimately contains ORCA-format lines).
    """
    findings: list[tuple[int, str]] = []
    lines = text.splitlines()
    if lines and lines[0].strip() == QM_SYNTHETIC_MARKER:
        return findings

    # Collect every hit, and which signature produced it.
    hits: list[tuple[int, str, int]] = []       # (lineno, matched text, kind)
    for i, ln in enumerate(lines, 1):
        if _line_allows(lines, i):
            continue
        for kind, rx in enumerate(QM_SIGNATURE_RES):
            m = rx.search(ln)
            if m:
                hits.append((i, m.group(0), kind))
                break

    kinds = {kind for _, _, kind in hits}
    required = 1 if _is_output_file(relpath) else QM_DISTINCT_REQUIRED
    if len(kinds) >= required:
        for lineno, matched, _ in hits:
            findings.append((
                lineno,
                f"looks like licensed QM program output ('{matched}'; "
                + (f"an output file by its name"
                   if required == 1 else
                   f"{len(kinds)} distinct signatures in this file") + ")"))
    elif hits and advisories is not None:
        lineno, matched, _ = hits[0]
        advisories.append((
            lineno,
            f"one QM-output signature ('{matched}'), {len(hits)} "
            f"occurrence(s) -- a parser or prose rather than an output "
            f"block. Not refused; check it if you did not write it."))
    return findings


def scan_py_source(relpath: str, text: str) -> list[tuple[int, str]]:
    """Return [(lineno, message)] violations for one Python source string."""
    if relpath in SELF_EXEMPT:
        return []
    findings: list[tuple[int, str]] = []
    lines = text.splitlines()

    try:
        tree = ast.parse(text, filename=relpath)
    except SyntaxError:
        tree = None

    if tree is not None:
        for node in ast.walk(tree):
            mods: list[str] = []
            if isinstance(node, ast.Import):
                mods = [a.name for a in node.names]
            elif isinstance(node, ast.ImportFrom) and node.module:
                mods = [node.module]
            lineno = getattr(node, "lineno", 0)
            for m in mods:
                comps = m.split(".")
                if comps[0].lower() in FORBIDDEN_IMPORT_ROOTS and not _line_allows(lines, lineno):
                    findings.append((lineno, f"imports CCDC/CSD runtime API: '{m}'"))
                elif any(sub in c.lower() for c in comps for sub in FORBIDDEN_IMPORT_SUBSTR) \
                        and not _line_allows(lines, lineno):
                    findings.append((lineno, f"imports CCDC-derived module: '{m}'"))

            if isinstance(node, ast.Constant) and isinstance(node.value, str):
                hit = FORBIDDEN_CONTENT_RE.search(node.value)
                lineno = getattr(node, "lineno", 0)
                if hit and not _line_allows(lines, lineno):
                    findings.append((lineno, f"references CCDC data ('{hit.group(0)}') in a string literal"))
    else:
        # unparseable: regex fallback so nothing slips through silently
        for i, ln in enumerate(lines, 1):
            if ALLOW_COMMENT in ln:
                continue
            hit = FORBIDDEN_CONTENT_RE.search(ln)
            if hit:
                findings.append((i, f"references CCDC data ('{hit.group(0)}') (unparseable file, regex match)"))
    return findings


def check_path(relpath: str) -> str | None:
    """Return a message if the committed PATH itself is forbidden, else None."""
    if relpath in SELF_EXEMPT:
        return None
    if ORCA_GENERATED_PATH_RE.search(relpath):
        return f"forbidden ORCA-generated GOAT path: '{relpath}'"
    if FORBIDDEN_PATH_RE.search(relpath):
        return f"forbidden CCDC/CSD file path: '{relpath}'"
    return None


def is_calibration_table(relpath: str) -> bool:
    """A Weddell data table (or a shipped crystal table) whose provenance marker the guard reads."""
    rel = relpath.replace(os.sep, "/")
    if CRYSTAL_TABLES_DATA_RE.match(rel):
        return True
    if not rel.startswith("delfin/weddell/"):
        return False
    if CALIBRATION_NON_TABLE_RE.match(rel):
        return False
    return bool(CALIBRATION_DATA_RE.match(rel))


def read_marker(text: str) -> str | None:
    """The ``source`` provenance of a table (first MARKER_SCAN_LINES lines), or None."""
    for ln in text.splitlines()[:MARKER_SCAN_LINES]:
        m = CALIBRATION_MARKER_RE.match(ln)
        if m:
            return (m.group("src_c") or m.group("src_j") or "").strip().strip(",")
    return None


def check_calibration_table(relpath: str, text: str) -> str | None:
    """Return a message if a Weddell data table is CSD-derived (by its provenance
    marker or a legacy CSD header) or sits in the shipped calibration folder
    without any provenance marker; else None."""
    if not is_calibration_table(relpath):
        return None
    src = read_marker(text)
    if src is not None and CSD_SOURCE_RE.search(src):
        return f"calibration table derived from the CSD (marker 'source: {src}'): '{relpath}'"
    in_shipped = relpath.startswith(CALIBRATION_DIR) or bool(CRYSTAL_TABLES_DATA_RE.match(relpath))
    if in_shipped or not relpath.endswith(".py"):
        head = "\n".join(text.splitlines()[:MARKER_SCAN_LINES])
        hit = LEGACY_CSD_HEADER_RE.search(head)
        if hit:
            return f"calibration table with a CSD-derived header ('{hit.group(0)}'): '{relpath}'"
    if in_shipped and src is None:
        return f"calibration table without a provenance marker (fail closed): '{relpath}'"
    return None


# ---------------------------------------------------------------------------
# Git helpers
# ---------------------------------------------------------------------------

class GitUnavailable(RuntimeError):
    """git could not answer: the guard refuses instead of reading an empty tree.

    ``subprocess.run(...).stdout`` ignored ``git``'s exit status, so a tree
    without a ``.git`` (a deployed tarball, ``git archive``) or a machine
    without ``git`` produced an empty file list that read as "clean".
    """


def _git(*args: str) -> str:
    try:
        proc = subprocess.run(["git", *args], capture_output=True, text=True,
                              errors="replace")
    except OSError as exc:
        raise GitUnavailable(f"git could not be run: {exc}") from exc
    if proc.returncode != 0:
        said = " ".join((proc.stderr or "").split())[:200]
        raise GitUnavailable(
            f"git {' '.join(args)} exited {proc.returncode}"
            + (f": {said}" if said else ""))
    return proc.stdout


def tracked_py_files() -> list[str]:
    out = _git("ls-files", "*.py")
    return [p for p in out.splitlines() if p]


def tracked_text_files() -> list[str]:
    """All git-tracked files EXCEPT the self-exempt ones.

    Non-.py files are scanned too: ORCA/licensed-program output reaches
    the repo as .out, .hess, .gbw, .dat, .property.json — extensions the
    old .py-only scan never saw (LC1).
    """
    out = _git("ls-files")
    return [p for p in out.splitlines() if p and p not in SELF_EXEMPT]


def staged_files() -> list[str]:
    # R and C are destinations too: a `git mv note.txt data.gbw` is recorded
    # as R100 and was left out of --diff-filter=ACM, so neither its path nor
    # its content was scanned. -C detects copies as C (the destination is the
    # one name --name-only prints for both R and C).
    out = _git("diff", "--cached", "--name-only", "-z", "--diff-filter=ACMRC",
               "-C")
    return [p for p in out.split("\0") if p]


def staged_blob(relpath: str) -> str:
    return _git("show", f":{relpath}")


# ---------------------------------------------------------------------------
# Modes
# ---------------------------------------------------------------------------

def _report(violations: list[str],
            advisories: list[str] | None = None) -> int:
    if violations:
        print("🚫 LICENSE GUARD: CCDC/CSD violation(s) — BLOCKED")
        for v in violations:
            print(f"   {v}")
        print()
        print("CCDC/CSD material is INTERNAL only (agent_workspace/), never shipped.")
        print("Ship open sources (COD, Pyykkö/Cordero radii, VSEPR) instead.")
        print("Deliberate exception: add '# license-guard: allow' on that line.")
        _print_advisories(advisories)
        return 1
    print("✅ LICENSE GUARD: clean (no CCDC/CSD material).")
    _print_advisories(advisories)
    return 0


def _print_advisories(advisories: list[str] | None) -> None:
    """Single-signature hits. Reported and not refused.

    A file with one QM signature is a parser or prose, so refusing it
    would be the false positive that drove two files into a whole-file
    exemption. Printing it keeps the information: a signature nobody
    sees is a signature nobody acts on.
    """
    if not advisories:
        return
    print()
    print(f"ℹ️  {len(advisories)} single-signature file(s), NOT refused:")
    for a in advisories:
        print(f"   {a}")


def _scan_one(rel: str, text: str,
              advisories: list[tuple[int, str]]) -> list[tuple[int, str]]:
    """Both scans over one file, whatever its extension.

    A .py file used to get scan_py_source alone, which checks imports and
    CCDC strings and NOT the QM-output signatures -- so a pasted ORCA
    output block in a .py file was never seen. Running both is safe only
    because scan_path_text now needs QM_DISTINCT_REQUIRED distinct
    signatures: a parser that merely looks for the marker is an advisory,
    not a refusal.
    """
    if rel.endswith(".py"):
        # NOT scanned for QM output, and the attempt to do so was
        # measured and withdrawn. A source file holds these markers as
        # VOCABULARY: a parser knows the banner and the termination line
        # because it looks for them, a benchmark generator writes a
        # synthetic output block, and orca_recovery.py knows the error
        # signatures by name. Running the output scan over .py files
        # flagged 142 tracked files, among them api.py, orca_read.py,
        # the dashboard and most of the test suite.
        #
        # Signature counting cannot separate a pasted output block from
        # a parser, because both legitimately carry several. A .py file
        # that holds real engine output is therefore NOT caught by this
        # family -- stated here rather than left to be discovered, and
        # the path rules still refuse the binary artifacts (.gbw/.hess/
        # .engrad) whatever they are called.
        return scan_py_source(rel, text)
    return list(scan_path_text(rel, text, advisories))


def run_package() -> int:
    violations: list[str] = []
    advisories: list[str] = []
    advisory_hits: list[tuple[int, str]] = []
    for rel in tracked_text_files():
        if rel in SELF_EXEMPT:
            continue
        path_msg = check_path(rel)
        if path_msg:
            violations.append(path_msg)
            continue  # don't also content-scan a file that's already path-forbidden
        try:
            text = Path(rel).read_text(encoding="utf-8", errors="replace")
        except OSError as exc:
            # A tracked file the audit cannot read is not a clean file: it was
            # never scanned. Refuse and say which file and why (fail closed).
            violations.append(f"{rel}: cannot be read, so it was not "
                              f"scanned ({type(exc).__name__}: {exc})")
            continue
        findings = _scan_one(rel, text, advisory_hits)
        for lineno, msg in findings:
            violations.append(f"{rel}:{lineno}: {msg}")
        for lineno, msg in advisory_hits[len(advisories):]:
            advisories.append(f"{rel}:{lineno}: {msg}")
        cal_msg = check_calibration_table(rel, text)
        if cal_msg:
            violations.append(cal_msg)
    return _report(violations, advisories)


def run_staged() -> int:
    violations: list[str] = []
    advisories: list[str] = []
    advisory_hits: list[tuple[int, str]] = []
    for rel in staged_files():
        path_msg = check_path(rel)
        if path_msg:
            violations.append(path_msg)
            continue  # don't also content-scan a file that's already path-forbidden
        if rel not in SELF_EXEMPT:
            try:
                text = staged_blob(rel)
            except Exception as exc:
                # A staged entry whose content git cannot show (a gitlink, a
                # failed blob read) was not scanned: refuse rather than scan
                # an empty string for it.
                violations.append(f"{rel}: staged content cannot be read, so "
                                  f"it was not scanned ({type(exc).__name__}: {exc})")
                continue
            for lineno, msg in _scan_one(rel, text, advisory_hits):
                violations.append(f"{rel}:{lineno}: {msg}")
            for lineno, msg in advisory_hits[len(advisories):]:
                advisories.append(f"{rel}:{lineno}: {msg}")
            cal_msg = check_calibration_table(rel, text)
            if cal_msg:
                violations.append(cal_msg)
    return _report(violations, advisories)


def run_paths(paths: list[str]) -> int:
    violations: list[str] = []
    advisories: list[str] = []
    advisory_hits: list[tuple[int, str]] = []
    for p in paths:
        rel = os.path.relpath(p)
        path_msg = check_path(rel)
        if path_msg:
            violations.append(path_msg)
        if rel not in SELF_EXEMPT and Path(p).is_file():
            text = Path(p).read_text(encoding="utf-8", errors="replace")
            findings = _scan_one(rel, text, advisory_hits)
        else:
            findings = []
            text = None
        for lineno, msg in findings:
            violations.append(f"{rel}:{lineno}: {msg}")
        for lineno, msg in advisory_hits[len(advisories):]:
            advisories.append(f"{rel}:{lineno}: {msg}")
        cal_msg = check_calibration_table(rel, text) if text is not None else None
        if cal_msg:
            violations.append(cal_msg)
    return _report(violations, advisories)


def main(argv: list[str]) -> int:
    ap = argparse.ArgumentParser(description="CCDC/CSD license guard (fail-closed).")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--package", action="store_true", help="scan all git-tracked .py files")
    g.add_argument("--staged", action="store_true", help="scan staged changes (pre-commit)")
    ap.add_argument("paths", nargs="*", help="explicit files to scan")
    ns = ap.parse_args(argv)

    try:
        if ns.staged:
            return run_staged()
        if ns.package or not ns.paths:
            return run_package()
        return run_paths(ns.paths)
    except GitUnavailable as exc:
        # Fail closed: a guard that cannot list the files has not checked them.
        print("🚫 LICENSE GUARD: git could not be read, so nothing was checked "
              "— BLOCKED")
        print(f"   {exc}")
        print("Run the guard inside a git checkout (or pass explicit paths); "
              "an empty listing is not clean.")
        return 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
