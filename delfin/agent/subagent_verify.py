"""Delegate-report verification: a report's claims against its own trace.

Extracted from ``subagents`` as one module, unchanged: delegation, presets
and report verification were three jobs sharing a file, and only this one
is pure -- dict in, dict out, no I/O, no model call, and no exception ever
leaving these functions.

The claim classes the parent never needed for itself are the ones new here
(test-result claims and completion claims); the scanners for code
locations, path citations, physical quantities and functional assertions
stay in ``verify_guard`` and are reused rather than copied.

This module imports nothing from ``subagents`` -- the dependency runs the
other way, ``subagents`` imports these names. That direction is what keeps
the split free of an import-time cycle (``tests/fixtures/
import_time_cycles.txt``). ``verify_guard`` and ``api_client`` are still
imported inside the functions that need them, exactly as before: at module
level either would be a cycle.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from . import german as _de

#: The severities a finding may carry, most severe first. The ORDER is the
#: ranking the report is emitted in, so a review's first line is the one to
#: read first. A severity outside this set is not silently downgraded: it is
#: kept at the end, because a reviewer that wrote "blocker" found something
#: and dropping the finding would lose it; only the ranking suffers.
REVIEW_SEVERITIES: tuple[str, ...] = ("critical", "major", "minor")
#: Written into the parent's tool result whenever a finding was withheld, so
#: the parent cannot read the list as the complete answer. Same rule as
#: ``_verification_notice``: the parent is a model, so a count that lives only
#: in a field is a count it may skip.
_REFUSED_HEADLINE = (
    "[review-findings] {n} finding(s) withheld: they could not be verified "
    "against the workspace and are not reported. Ask the reviewer to check "
    "them again if they matter."
)


def _review_lines(path) -> list[str] | None:
    """The lines of ``path``, or None when it cannot be read as a file."""
    try:
        return Path(path).read_text(encoding="utf-8",
                                    errors="replace").splitlines()
    except (OSError, ValueError):
        return None


def _inside_workspace(root, candidate: Path) -> bool:
    """Whether ``candidate`` really lies under ``root``.

    ``resolve()`` rather than a string prefix, so ``../`` segments and a
    symlink pointing out of the tree are both caught. A finding that cites a
    file outside the workspace is not a review of this change.
    """
    try:
        base = Path(root).resolve()
        target = candidate.resolve()
        return target == base or base in target.parents
    except (OSError, ValueError):
        return False


def verify_review_findings(payload, *, repo_root=None) -> dict:
    """Keep the findings a reviewer verified; withhold and count the rest.

    ``payload`` is the delegate's structured review (``{"findings": [...]}``)
    or a payload carrying it. ``repo_root`` is the workspace the delegate ran
    in — the only tree its citations are checked against.

    A finding is REPORTED only when all of these hold:

      * it names a ``file`` that exists under ``repo_root`` and a ``line``
        that is a real line in it (1 <= line <= the file's length). This is
        the ``file:line`` a reviewer has to be able to be wrong about — a
        citation nobody checks is decoration;
      * it carries a non-empty ``failure_scenario`` — WHAT breaks, not a
        restatement of the rule. "Should validate input" is not a scenario;
      * it states ``verified: true``. A reviewer that did not check a finding
        may of course report that it suspects one, but this contract's job is
        to hand the parent findings it can act on, so the suspicion is counted
        instead of listed.

    Survivors are sorted most-severe first (see ``REVIEW_SEVERITIES``) and a
    finding whose severity is outside that set sorts last rather than being
    dropped. ``dropped`` carries one entry per withheld finding with the
    reason, so the count is never silent and the reviewer can be asked again.

    Never raises. A payload with no findings yields an empty, VALID review
    (``status: "no_findings"``) — distinct from ``"unreadable"``, which is
    what a contract that could not be read at all reports; the two must not
    look alike, because one says "the reviewer looked and found nothing" and
    the other says "nobody knows".
    """
    out: dict = {"status": "unreadable", "findings": [], "dropped": [],
                 "counts": {"kept": 0, "dropped": 0, "by_severity": {}}}
    try:
        raw = payload
        if isinstance(payload, dict):
            raw = payload.get("review") if isinstance(
                payload.get("review"), dict) else payload
        if isinstance(raw, dict):
            items = raw.get("findings")
        elif isinstance(raw, list):
            items = raw
        else:
            items = None
        if not isinstance(items, list):
            return out

        kept: list[dict] = []
        dropped: list[dict] = []
        root = Path(repo_root) if repo_root else None

        for index, item in enumerate(items):
            if not isinstance(item, dict):
                dropped.append({"index": index, "reason": "not an object",
                                "finding": item})
                continue
            declared = item.get("file")
            file_ref = str(declared or "").strip()
            line = item.get("line")
            scenario = str(item.get("failure_scenario") or "").strip()

            if not file_ref:
                dropped.append({"index": index, "reason": "no file",
                                "finding": item})
                continue
            if root is None:
                dropped.append({"index": index,
                                "reason": "no workspace to check it against",
                                "finding": item})
                continue
            candidate = (root / file_ref) if not Path(
                file_ref).is_absolute() else Path(file_ref)
            if not _inside_workspace(root, candidate):
                dropped.append({"index": index,
                                "reason": f"{file_ref} is outside the "
                                          "workspace",
                                "finding": item})
                continue
            lines = _review_lines(candidate)
            if lines is None:
                dropped.append({"index": index,
                                "reason": f"{file_ref} does not exist",
                                "finding": item})
                continue
            if not isinstance(line, int) or isinstance(line, bool):
                dropped.append({"index": index,
                                "reason": f"line is not a number ({line!r})",
                                "finding": item})
                continue
            if not (1 <= line <= len(lines)):
                dropped.append({"index": index,
                                "reason": f"{file_ref}:{line} is past the end "
                                          f"of the file ({len(lines)} lines)",
                                "finding": item})
                continue
            if not scenario:
                dropped.append({"index": index,
                                "reason": "no failure scenario",
                                "finding": item})
                continue
            if item.get("verified") is not True:
                dropped.append({"index": index,
                                "reason": "the reviewer did not verify it",
                                "finding": item})
                continue
            kept.append({
                "severity": str(item.get("severity") or "").strip().lower(),
                "file": file_ref,
                "line": line,
                # The cited line's own text, so the parent can see what the
                # reviewer was pointing at without opening the file. Read
                # from the file just checked, never from the finding.
                "source_line": lines[line - 1].strip()[:200],
                "what": str(item.get("what") or "").strip(),
                "failure_scenario": scenario,
                "verification": "verified",
            })

        def _rank(finding: dict) -> tuple[int, str]:
            sev = finding.get("severity", "")
            try:
                return (REVIEW_SEVERITIES.index(sev), "")
            except ValueError:
                return (len(REVIEW_SEVERITIES), sev)

        kept.sort(key=_rank)
        out["findings"] = kept
        out["dropped"] = dropped
        by_sev: dict[str, int] = {}
        for finding in kept:
            by_sev[finding["severity"]] = by_sev.get(
                finding["severity"], 0) + 1
        out["counts"] = {"kept": len(kept), "dropped": len(dropped),
                         "by_severity": by_sev}
        out["status"] = "ok" if kept else (
            "no_findings" if not items else "all_withheld")
        if dropped:
            out["notice"] = _REFUSED_HEADLINE.format(n=len(dropped))
        return out
    except Exception:
        # Degraded, and SAID so: "unreadable" never reads as "nothing found".
        out["status"] = "unreadable"
        return out


def attach_review_findings(payload, *, repo_root=None):
    """Put a verified, ranked finding list on a review delegate's payload.

    Only a REVIEW delegate is touched: a payload whose ``subagent_type`` is
    not in ``REVIEW_PRESETS`` is returned unchanged, so an explore or a build
    report acquires no second shape. Idempotent on ``review``. Never raises —
    a contract that cannot be applied must not cost the parent the report.
    """
    if not isinstance(payload, dict):
        return payload
    if "review" in payload:
        return payload
    if str(payload.get("subagent_type") or "") not in REVIEW_PRESETS:
        return payload
    try:
        source = payload.get("structured_output")
        if not isinstance(source, dict):
            return payload
        root = repo_root or payload.get("workspace") or None
        review = verify_review_findings(source, repo_root=root)
        out: dict = {}
        notice = str(review.get("notice") or "")
        if notice:
            out["review_notice"] = notice
        out.update(payload)
        out["review"] = review
        return out
    except Exception:
        return payload


#: The presets whose answer IS a finding list, so the contract above applies.
#: Named rather than inferred from a schema: a preset may return a structured
#: answer that is not a review (the security-reviewer's verdict is one), and
#: applying the finding contract to it would withhold its whole answer.
REVIEW_PRESETS: frozenset[str] = frozenset({"code-reviewer"})
# ---------------------------------------------------------------------------
# Delegate-report verification — claims vs. the delegate's own trace
# ---------------------------------------------------------------------------
#
# Everything below is pure: dict in, dict out, no I/O, no model call, and no
# exception ever leaves these functions. The claim scanners for code
# locations, path citations, physical quantities and functional assertions
# live in ``verify_guard`` (the parent already runs them over its OWN
# answers) and are REUSED here — only the two claim classes the parent never
# needed for itself are new: test-result claims and completion claims.
#
# Evidence is whatever the delegate's own run recorded: the tools it called,
# the inputs it passed them, the commands it executed, and — when available —
# what those calls returned. See the module docstring for the limits.

_VERIFY_MAX_TEXT = 20_000        # report chars scanned (bounded work)
_VERIFY_MAX_PER_KIND = 4         # flags taken from any single scanner
_VERIFY_MAX_UNSUPPORTED = 8
_VERIFY_MAX_SUPPORTED = 6
_VERIFY_MAX_NOTICE_ITEMS = 4     # unsupported claims named in the notice line
_VERIFY_CLAIM_CHARS = 120
_VERIFY_MAX_OUTPUT_CHARS = 20_000
_VERIFY_MAX_CALLS = 200

_VERIFY_LIMITS_NOTE = (
    "consistency check only: it compares the report against this run's own "
    "tool trace, never against reality — a false conclusion drawn from real "
    "tool calls is not detectable here"
)

# Tools whose call means the delegate MUTATED something.
#
# One-directional against api_client._WRITE_TOOL_NAMES: the two sets differ
# on purpose -- that one is what the role denylists ENFORCE, this one is
# what verification CLASSIFIES, and merging them would label a foreign
# backend's spellings as this executor's writes. But nothing the denylists
# enforce may fall out of this one, or the delegate is stopped from doing a
# thing that then counts as nothing when it does it.
#
# make_plot was exactly that: enforced as a write, invisible here, so a
# delegate's plot write scored less in its verification evidence than its
# file write. Measured on main, it was the only name in that gap, and
# tests/test_the_tool_name_judges_agree.py now holds the direction.
_WRITE_TOOL_NAMES = frozenset({
    "write_file", "edit_file", "multi_edit", "apply_patch", "notebook_edit",
    "write", "edit", "patch", "create_file", "undo_changes", "make_plot",
})
# Tools whose call means the delegate LOOKED AT the file it names. Mirrors
# the parent's own observation set; a tool outside it (bash above all) names
# its files only inside a command string, where naming and reading are
# indistinguishable.
_READ_TOOL_NAMES = frozenset({
    "read_file", "grep_file", "list_files", "notebook_read", "view_image",
    "read_document", "read", "read_section",
})
# Tools whose call means the delegate RAN tests (name-based; command-based
# detection reuses verify_guard's test-command pattern).
_TEST_TOOL_NAMES = frozenset({"run_tests", "pytest"})

# Tool-input keys that carry a file target.
_PATH_INPUT_KEYS = (
    "path", "file_path", "filepath", "file", "paths", "files",
    "notebook_path", "target", "directory", "dir",
)

# Loose path-ish token used to harvest file names out of command strings and
# git --stat output. Deliberately generous: over-collecting only makes the
# cross-check more lenient (fewer false alarms), never stricter.
_PATH_TOKEN_RE = re.compile(
    r"(?:[\w\-.]+/)+[\w\-.]+|\b[\w\-]+\.[A-Za-z][A-Za-z0-9]{0,5}\b")

# Shell shapes that write something (heredocs, redirects, in-place edits).
_BASH_WRITE_RE = re.compile(
    r"(?:>>?\s*[\w./\-]|\btee\b|\bsed\s+-i\b|\bpatch\s+-p\d|\bgit\s+apply\b|"
    r"\bgit\s+(?:commit|checkout|restore|revert)\b|\bmv\b|\bcp\b|\btouch\b|"
    r"\bmkdir\b|\brm\b|\bcat\s+>|\btruncate\b)")

# A redirect whose target is a discard sink changes nothing. The write
# pattern above matches any redirect, so `pytest -q > /dev/null` -- a
# command whose entire purpose is to throw the output away -- registered as
# file-writing evidence and backed a claim of having changed something.
_EPHEMERAL_SINK_RE = re.compile(r">>?\s*/dev/(?:null|stdout|stderr)\b")


def _writes_anything(cmd: str) -> bool:
    """Whether a shell command is write evidence at all.

    Only the redirect is discounted, and only when every redirect in the
    command goes to a discard sink: `echo a > /dev/null; echo b > real.txt`
    still writes."""
    if not _BASH_WRITE_RE.search(cmd or ""):
        return False
    stripped = _EPHEMERAL_SINK_RE.sub(" ", cmd or "")
    return bool(_BASH_WRITE_RE.search(stripped))


# Test output that contradicts a success claim. Anchored on the counted
# forms a runner prints, so "0 failed" and prose containing the word are
# not mistaken for a failing run.
_TEST_FAILURE_RE = re.compile(
    r"(?:^|[\s,=])(?!0\s)(\d+)\s+(?:failed|failures?|errors?)\b"
    r"|^FAILED\b|\bFAILED\s+\S+::"
    r"|(?:^|[\s,=])(?!0\s)(\d+)\s+error\b",
    re.IGNORECASE | re.MULTILINE)


def _output_shows_failures(output: str) -> bool:
    """Whether recorded test output contradicts a claim that all passed."""
    return bool(_TEST_FAILURE_RE.search(output or ""))


def _readable_output(out) -> str:
    """The part of a recorded tool result that is the run's own output.

    The shell tool returns a JSON envelope (command, cwd, exit_code,
    elapsed_s, stdout, stderr). Judging a test claim against the envelope
    let the COMMAND STRING stand in for the output it discarded:
    ``pytest -q > /dev/null`` leaves a result that mentions pytest, shows
    no failures, and can even supply a claimed count out of ``elapsed_s``.
    The quoting hid real failures too — ``"stdout": "3 failed, ...`` puts
    a quote where the failure pattern expects a separator.

    Anything that is not such an envelope is returned unchanged.
    """
    text = out if isinstance(out, str) else str(out)
    stripped = text.strip()
    if not (stripped.startswith("{") and '"stdout"' in stripped):
        return text
    try:
        data = json.loads(stripped)
    except (json.JSONDecodeError, ValueError):
        return text          # truncated envelope: the raw text is all there is
    if not isinstance(data, dict) or "stdout" not in data:
        return text
    return "\n".join(
        str(data.get(key) or "") for key in ("stdout", "stderr")
        if str(data.get(key) or "").strip()
    )


# A read that returned an error, or nothing, is not an observation. Paths
# are taken from a call's INPUT, so a refused or empty read still put the
# file in the observed set -- grounding the delegate's own citations and,
# because delegate evidence is merged upward, telling the PARENT it had
# seen a file nobody read.
_FAILED_READ_MARKERS = (
    "(file not found)", "(empty file)", "(no matches)", "(binary file)",
    "file not found", "no such file", "permission denied",
)


def _output_saw_content(output) -> bool:
    """Whether a call's recorded output shows it actually read something.

    ``None`` means no output was recorded — the payload trace carries
    inputs without outputs — and returns True. Missing bookkeeping is never
    treated as evidence of fabrication; concluding failure from an absent
    record would discard every path on that whole path."""
    if output is None:
        return True
    text = output if isinstance(output, str) else str(output)
    low = text.strip().lower()
    if not low:
        return False
    if low.startswith("{") and '"error"' in low:
        return False
    return not any(low.startswith(m) or low == m
                   for m in _FAILED_READ_MARKERS)

# --- new claim classes ------------------------------------------------------
#
# Test-result claims: a report asserting the suite is fine. Every pattern
# needs an explicit success predicate, so "run the tests" or "2 failed" never
# match. Bilingual because reports are written in the user's language.
_TEST_CLAIM_PATTERNS: tuple[tuple[str, "re.Pattern[str]"], ...] = (
    ("suite", re.compile(
        r"(?i)\b(?:all\s+|alle\s+)?(?:\d+\s+)?(?:unit[\s-]?)?tests?\b"
        r"[^\n]{0,32}?\b(?:pass(?:ed|es|ing)?|green|gr(?:ü|ue)n|"
        r"erfolgreich|bestanden|durchgelaufen)\b")),
    ("suite", re.compile(
        r"(?i)\b(?:test[\s-]?suite|testsuite|test\s+run)\b[^\n]{0,32}?"
        r"\b(?:pass(?:ed|es|ing)?|green|gr(?:ü|ue)n|clean|erfolgreich|"
        r"sauber)\b")),
    ("count", re.compile(r"(?i)\b(\d{1,5})\s+(?:tests?\s+)?"
                         r"(?:passed|bestanden)\b")),
    ("nofail", re.compile(
        r"(?i)\b(?:no|zero)\s+(?:test\s+)?(?:failures|failing\s+tests)\b|"
        r"\bkeine\s+(?:test)?(?:fehlschl(?:ä|ae)ge|fehler)\b")),
    ("runner", re.compile(
        r"(?i)\bpytest\b[^\n]{0,32}?\b(?:pass(?:ed|es|ing)?|green|"
        r"gr(?:ü|ue)n|clean|erfolgreich|durch)\b")),
)

# Completion claims, by family. The families differ in what evidence would
# back them, so they are judged by different rules (see _judge_completion).
_COMPLETION_FAMILIES: tuple[tuple[str, "re.Pattern[str]"], ...] = (
    # The ordinary way a delegate says it changed a file — in either
    # language. Measured on the shipped pattern, none of "geschrieben",
    # "erstellt", "eingetragen", "übertragen", "angelegt", "ergänzt",
    # "gespeichert" produced a claim; only "aktualisiert" did. The same
    # gap ran the other way: the list carried "rewrote" and not "wrote",
    # and no "saved" at all, so "I wrote the file" was no claim either.
    # The vocabulary is shared with the write-verb matchers.
    ("mutation", re.compile(
        r"(?i)\b(?:implemented|fixed|patched|refactored|migrated|"
        r"wired(?:\s+up)?|added|created|removed|deleted|renamed|updated|"
        r"rewrote|" + "|".join(_de.ENGLISH_WRITE_PARTICIPLES) + r"|"
        r"implementiert|umgesetzt|behoben|gefixt|"
        r"hinzugef(?:ü|ue)gt|entfernt|umbenannt|aktualisiert|eingebaut|"
        + "|".join(_de.GERMAN_WRITE_PARTICIPLES) + r")\b")),
    ("verification", re.compile(
        r"(?i)\b(?:verified|validated|confirmed|double[\s-]?checked|"
        r"cross[\s-]?checked|bit[\s-]?identical|identical|unchanged|"
        r"verifiziert|validiert|best(?:ä|ae)tigt|(?:ü|ue)berpr(?:ü|ue)ft|"
        r"gepr(?:ü|ue)ft|unver(?:ä|ae)ndert|identisch)\b|"
        r"\bno\s+(?:functional\s+)?(?:changes?|differences?)\b|"
        r"\bkeine\s+(?:funktionalen\s+)?"
        r"(?:(?:ä|ae)nderungen|unterschiede)\b")),
    ("generic", re.compile(
        r"(?i)\b(?:done|completed?|finished|all\s+set|erledigt|fertig|"
        r"abgeschlossen)\b")),
)

# First-person marker: a mutation verb only counts as the delegate's own
# completion claim when the delegate says IT did the thing (or writes it as a
# bare report bullet). "an enum was added to the parameter" is a FINDING
# about the code, not a claim that this run changed anything.
_FIRST_PERSON_RE = re.compile(r"(?i)\b(?:i|we|ich|wir)\b")
_BULLET_PREFIX = "-*•>#0123456789.)( \t"


@dataclass(frozen=True)
class ReportClaim:
    """One claim found in a delegate's report."""

    kind: str            # "test_result" | "completion"
    text: str            # normalized claim excerpt
    subject: str = ""    # count for test claims, "" otherwise
    family: str = ""     # completion family: mutation|verification|generic


def _vg():
    """The shared claim scanners, or None when unavailable.

    Import failures degrade the check to the two local claim classes rather
    than breaking a delegation.
    """
    try:
        from . import verify_guard as _vgmod
        return _vgmod
    except Exception:
        return None


def _scrubbed(text: str) -> str:
    """Blank non-claim regions (code fences, quotes) keeping offsets."""
    vg = _vg()
    if vg is not None:
        try:
            return vg._scrub_keep_offsets(text)
        except Exception:
            pass
    return text


def _hedged(scrubbed: str, start: int, end: int) -> bool:
    """True when the claim's line discloses uncertainty (never a target)."""
    vg = _vg()
    if vg is None:
        return False
    try:
        return bool(vg._is_hedged(scrubbed, start, end))
    except Exception:
        return False


def _sentence_of(scrubbed: str, start: int, end: int) -> str:
    """The sentence containing a match (falls back to its line)."""
    vg = _vg()
    if vg is not None:
        try:
            lo, hi = vg._sentence_span(scrubbed, start, end)
            return scrubbed[lo:hi]
        except Exception:
            pass
    lo = scrubbed.rfind("\n", 0, start) + 1
    hi = scrubbed.find("\n", end)
    return scrubbed[lo:hi if hi != -1 else len(scrubbed)]


def _line_of(scrubbed: str, start: int) -> tuple[str, int]:
    """``(line, offset_of_start_within_line)``."""
    lo = scrubbed.rfind("\n", 0, start) + 1
    hi = scrubbed.find("\n", start)
    return scrubbed[lo:hi if hi != -1 else len(scrubbed)], start - lo


def _is_agentive(line: str, verb_offset: int) -> bool:
    """True when the delegate presents the verb as its OWN action."""
    if _FIRST_PERSON_RE.search(line):
        return True
    return line[:verb_offset].strip(_BULLET_PREFIX).strip() == ""


def _norm_tool_name(name) -> str:
    """Bare tool name (``mcp__ns__bash`` -> ``bash``), lower-cased."""
    try:
        return str(name or "").strip().split("__")[-1].strip().lower()
    except Exception:
        return ""


def _tool_args(raw) -> dict:
    """Decode a tool input (dict or JSON string) to a dict; {} on anything else."""
    if isinstance(raw, dict):
        return raw
    if isinstance(raw, str) and raw.strip().startswith("{"):
        try:
            obj = json.loads(raw)
            return obj if isinstance(obj, dict) else {}
        except (json.JSONDecodeError, ValueError):
            return {}
    return {}


def _paths_in_grep_hits(output: Any) -> list[str]:
    """Files a repo-wide grep demonstrably SHOWED the delegate.

    Shares the parent's extractor rather than a second copy of the same
    regex: two implementations of one rule drift, and a grounding rule
    that means different things on the two sides is exactly the defect
    this closes. Imported inside the function — ``api_client`` imports
    this module, so a top-level import would be a cycle.

    An error result is already rejected by ``_output_saw_content`` before
    this is reached, so there is no second check for it here: a mutation
    test showed the one I first wrote could be deleted without a single
    assertion noticing, which is the definition of a guard that guards
    nothing. Two copies of one rule drift apart; the caller owns it.

    A non-string output does have to be handled — the trace carries dicts
    — and answers nothing.
    """
    text = output if isinstance(output, str) else ""
    if not text:
        return []
    try:
        from .api_client import _paths_in_grep_output
    except Exception:
        return []
    return sorted(_paths_in_grep_output(text))


def _declared_paths(args: dict) -> list[str]:
    """File paths a tool call NAMED in a recognised path argument.

    The narrow half of ``_paths_from_call``: a path here was handed to the
    tool as its target, so the tool acted on that file. Nothing is inferred
    from prose or from a command string.
    """
    out: list[str] = []
    for key in _PATH_INPUT_KEYS:
        val = args.get(key)
        if isinstance(val, str) and val.strip():
            out.append(val.strip())
        elif isinstance(val, (list, tuple)):
            out.extend(str(v).strip() for v in val
                       if isinstance(v, str) and v.strip())
    edits = args.get("edits")
    if isinstance(edits, (list, tuple)):
        for e in edits:
            if not isinstance(e, dict):
                continue
            for key in ("path", "file_path", "file"):
                val = e.get(key)
                if isinstance(val, str) and val.strip():
                    out.append(val.strip())
    return out[:60]


def _paths_from_call(args: dict, raw) -> list[str]:
    """File paths a tool call plausibly touched: the declared ones plus
    path-shaped tokens in the raw input (a bash command names its files
    too).

    Deliberately generous, and therefore usable in ONE direction only: a
    bigger set can suppress a false alarm about the delegate's own report,
    it can never ground a citation. ``echo "checked engine.py"`` names a
    file it did not open, so grounding reads ``_declared_paths`` instead.
    """
    out: list[str] = _declared_paths(args)
    text = raw if isinstance(raw, str) else ""
    if not text and args:
        text = " ".join(str(v) for v in args.values() if isinstance(v, str))
    for m in _PATH_TOKEN_RE.finditer(str(text)[:2000]):
        tok = m.group(0).strip(".,;:()[]\"'")
        if len(tok) > 3:
            out.append(tok)
    return out[:60]


def collect_report_evidence(payload, *, tool_calls=None) -> dict:
    """Reduce a sub-agent's recorded trace to the facts a report can be
    checked against.

    Evidence source order: an explicitly passed ``tool_calls`` list (the full
    in-process trace, including what each call returned), else the payload's
    own ``tool_calls`` entry. ``trace_available`` is False only when NO trace
    was recorded at all — missing bookkeeping is never treated as evidence of
    fabrication, so nothing is flagged in that case.

    Two path sets, because they are read in opposite directions:

    ``files``      — generous (command strings scraped for path-shaped
                     tokens, inputs of calls whose output was never
                     recorded). Only ever SUPPRESSES a flag about this
                     delegate's own report, so over-collecting is safe.
    ``files_read`` — a read or write tool, pointed at that path, that
                     returned something. This is the set published to the
                     parent as ``files_touched``, and the parent's honesty
                     guard is disarmed for every path in it, so a path a
                     delegate merely TYPED must never appear here.

    Returns ``{"trace_available", "calls", "tools", "files", "files_read",
    "commands", "test_runs", "writes", "write_paths", "test_output",
    "test_output_recorded"}``. Never raises.
    """
    ev: dict = {
        "trace_available": False,
        "calls": 0,
        "tools": [],
        "files": [],
        "files_read": [],
        "commands": [],
        "test_runs": [],
        "writes": [],
        "write_paths": [],
        "test_output": "",
        "test_output_recorded": False,
    }
    try:
        calls = tool_calls
        if calls is not None:
            ev["trace_available"] = True
        elif isinstance(payload, dict) and "tool_calls" in payload:
            ev["trace_available"] = True
            calls = payload.get("tool_calls")
        if not isinstance(calls, (list, tuple)):
            calls = []
        vg = _vg()
        test_cmd_re = getattr(vg, "_TEST_CMD_RE", None) if vg else None
        outs: list[str] = []
        for call in list(calls)[:_VERIFY_MAX_CALLS]:
            if not isinstance(call, dict):
                continue
            ev["calls"] += 1
            name = _norm_tool_name(call.get("name"))
            if name:
                ev["tools"].append(name)
            raw_in = call.get("input")
            args = _tool_args(raw_in)
            out_raw = call.get("output")
            if _output_saw_content(out_raw):
                for p in _paths_from_call(args, raw_in):
                    if p not in ev["files"]:
                        ev["files"].append(p)
                # Grounding needs the call to have RETURNED something: an
                # input without a recorded result is what a wall-clock cut
                # leaves behind, and counting it made a truncated run
                # ground more than a clean one, where a refused read is
                # dropped.
                if (out_raw is not None
                        and (name in _READ_TOOL_NAMES
                             or name in _WRITE_TOOL_NAMES)):
                    declared = _declared_paths(args)
                    for p in declared:
                        if p not in ev["files_read"]:
                            ev["files_read"].append(p)
                    # A repo-wide grep declares no path at all — its hits
                    # are in the OUTPUT, and the delegate read them there.
                    # The parent's own harvest has had this branch since
                    # grep was given the same treatment as the code-nav
                    # tools; the child's never got it, so a delegate sent
                    # out precisely to FIND something grounded the parent
                    # with nothing. Measured over 99 recorded delegate
                    # sessions: 107 grep_file calls, 22 of them with no
                    # path (21%), spread over 14 sessions. Every one of
                    # those made a relayed finding read as unsourced, so
                    # delegating cost a caveat that doing the work
                    # yourself did not.
                    #
                    # From the RESULT, never from the arguments: a path
                    # the delegate merely typed still grounds nothing,
                    # which is the rule #105 exists for.
                    if not declared and _norm_tool_name(name) == "grep_file":
                        for p in _paths_in_grep_hits(out_raw):
                            if p not in ev["files_read"]:
                                ev["files_read"].append(p)
            cmd = ""
            if vg is not None:
                try:
                    cmd = vg.extract_exec_command(call.get("name"), raw_in)
                except Exception:
                    cmd = ""
            if cmd:
                ev["commands"].append(cmd)
            ran_tests = name in _TEST_TOOL_NAMES or bool(
                cmd and test_cmd_re is not None and test_cmd_re.search(cmd))
            if ran_tests:
                ev["test_runs"].append(cmd or name)
                if out_raw is not None:
                    # Recorded, even when it is blank: an empty result is a
                    # fact about the run ("the output went to /dev/null"),
                    # unlike a trace that carries no results at all.
                    ev["test_output_recorded"] = True
                    outs.append(_readable_output(out_raw))
            if name in _WRITE_TOOL_NAMES or (cmd and _writes_anything(cmd)):
                ev["writes"].append(cmd or name)
                # Which files the write plausibly hit, so a mutation claim
                # can be paired with the path it names. Generous on purpose
                # (this direction only makes the pairing easier to
                # satisfy): a `sed -i` names its target in the command.
                for p in (_declared_paths(args) if name in _WRITE_TOOL_NAMES
                          else _paths_from_call(args, raw_in)):
                    if p not in ev["write_paths"]:
                        ev["write_paths"].append(p)
        # An isolated worktree reports WHAT it changed; those paths are write
        # evidence even though the edits happened inside the child.
        if isinstance(payload, dict):
            wt = payload.get("worktree")
            if isinstance(wt, dict):
                stat = str(wt.get("diff_summary") or "")[:4000]
                for m in _PATH_TOKEN_RE.finditer(stat):
                    tok = m.group(0).strip(".,;:()[]\"'|")
                    if len(tok) <= 3:
                        continue
                    # git --stat is the framework's own record of what the
                    # child changed, not the child's account of it.
                    for key in ("files", "files_read", "write_paths"):
                        if tok not in ev[key]:
                            ev[key].append(tok)
                    if tok not in ev["writes"]:
                        ev["writes"].append(tok)
        ev["test_output"] = "\n".join(outs)[:_VERIFY_MAX_OUTPUT_CHARS]
    except Exception:
        return ev
    return ev


def scan_report_test_claims(
    text: str, *, max_flags: int = _VERIFY_MAX_PER_KIND,
) -> list[ReportClaim]:
    """Find test-result claims ("all tests pass", "alle Tests grün", "60
    passed"). Hedged claims are skipped. Deterministic, de-duplicated,
    capped. Never raises."""
    claims: list[ReportClaim] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        scrubbed = _scrubbed(text[:_VERIFY_MAX_TEXT])
        found: list[tuple[int, str, str]] = []
        for shape, rx in _TEST_CLAIM_PATTERNS:
            for m in rx.finditer(scrubbed):
                if _hedged(scrubbed, m.start(), m.end()):
                    continue
                subject = ""
                if shape == "count":
                    try:
                        subject = str(m.group(1) or "")
                    except IndexError:
                        subject = ""
                found.append((m.start(), " ".join(m.group(0).split()), subject))
        found.sort(key=lambda t: t[0])
        seen: set[str] = set()
        for _pos, claim, subject in found:
            key = claim.lower()
            if key in seen:
                continue
            seen.add(key)
            claims.append(ReportClaim(kind="test_result",
                                      text=claim[:_VERIFY_CLAIM_CHARS],
                                      subject=subject))
            if len(claims) >= max_flags:
                break
    except Exception:
        return claims
    return claims


def scan_report_completion_claims(
    text: str, *, max_flags: int = _VERIFY_MAX_PER_KIND,
) -> list[ReportClaim]:
    """Find completion claims and tag their family.

    ``mutation``     — the delegate says it changed something ("implemented",
                       "fixed"); only counted in a first-person or bare-bullet
                       frame, so a finding about existing code is not mistaken
                       for a claim of authorship.
    ``verification`` — the delegate says it checked something or that
                       something is unchanged/identical.
    ``generic``      — "done", "erledigt", "finished".

    Hedged, negated, conditional and user-attributed sentences are skipped
    (reusing the shared claim filters). Never raises.
    """
    claims: list[ReportClaim] = []
    try:
        if not text or not text.strip() or max_flags <= 0:
            return []
        vg = _vg()
        scrubbed = _scrubbed(text[:_VERIFY_MAX_TEXT])
        found: list[tuple[int, str, str]] = []
        for family, rx in _COMPLETION_FAMILIES:
            for m in rx.finditer(scrubbed):
                if _hedged(scrubbed, m.start(), m.end()):
                    continue
                sentence = _sentence_of(scrubbed, m.start(), m.end())
                if not sentence.strip():
                    continue
                if vg is not None:
                    try:
                        if (vg._FUNC_DISCLOSURE_RE.search(sentence)
                                or vg._FUNC_NEGATION_RE.search(sentence)
                                or vg._FUNC_CONDITIONAL_RE.search(sentence)
                                or vg._FUNC_USER_SOURCE_RE.search(sentence)):
                            continue
                    except Exception:
                        pass
                if family == "mutation":
                    line, off = _line_of(scrubbed, m.start())
                    if not _is_agentive(line, off):
                        continue
                found.append((m.start(),
                              " ".join(sentence.split())[:_VERIFY_CLAIM_CHARS],
                              family))
        found.sort(key=lambda t: t[0])
        seen: set[str] = set()
        for _pos, claim, family in found:
            key = f"{family}:{claim.lower()}"
            if key in seen:
                continue
            seen.add(key)
            claims.append(ReportClaim(kind="completion", text=claim,
                                      family=family))
            if len(claims) >= max_flags:
                break
    except Exception:
        return claims
    return claims


def _report_text(payload) -> str:
    """The delegate's prose, wherever the payload carries it.

    ``result`` is the field the parent reads from a finished ``subagent``
    call; ``final_text`` is the equivalent in a collected background result.
    """
    if isinstance(payload, str):
        return payload
    if not isinstance(payload, dict):
        return ""
    for key in ("result", "final_text"):
        val = payload.get(key)
        if isinstance(val, str) and val.strip():
            return val
    return ""


def _unwritten_citation(claim: str, write_paths) -> str:
    """The file a mutation claim names when the run wrote none of them.

    ``ev["writes"]`` is a flat list of write-ish calls, so ANY write backed
    ANY mutation claim: ``mkdir -p /tmp/scratch`` corroborated "I
    implemented the fix in engine.py". Pairing the claim with the file it
    names closes that. A claim naming no file is unaffected, and one named
    file actually written is enough (a sentence may cite the test it fixed
    as well as the source it changed).

    Returns "" when there is nothing to flag. Never raises: a failure here
    means no extra flag, not a wrong one.
    """
    vg = _vg()
    if vg is None:
        return ""
    try:
        written = frozenset(str(p) for p in (write_paths or ()))
        cited: list[str] = []
        for path, _line in vg._iter_path_citations(claim):
            if vg._is_observed(path, written):
                return ""
            cited.append(path)
        return cited[0] if cited else ""
    except Exception:
        return ""


def _did_work(ev: dict) -> bool:
    """True when the trace contains a call that acted on the workspace.

    The pairing a generic "done" needs. ``ev["calls"] > 0`` was the whole
    test, so a run whose single tool call was ``task_update``,
    ``bash_status`` or a question to the user corroborated "erledigt" —
    any tool call at all counted as having finished the work. What can
    back a completion claim is a write, a command that ran, or a read
    that returned something; ``files_read`` rather than ``files`` on
    purpose, because the generous set includes paths merely typed into a
    command line.
    """
    return bool(ev.get("writes") or ev.get("commands")
                or ev.get("files_read") or ev.get("test_runs"))


def _inspected(ev: dict) -> bool:
    """True when the run looked at anything at all (read/grep/search/exec)."""
    if ev.get("files") or ev.get("commands"):
        return True
    vg = _vg()
    if vg is None:
        return bool(ev.get("tools"))
    try:
        return bool(vg._used_evidence_tool(frozenset(ev.get("tools") or ())))
    except Exception:
        return bool(ev.get("tools"))


def _verification_notice(verdict: dict) -> str:
    """One explicit line for the parent, naming what to re-check.

    Kept short and put at the FRONT of the tool result: the parent is a
    language model, so the verdict has to be in the text it reads, not only
    in a field it may skip.
    """
    status = verdict.get("status", "")
    prefix = ""
    if verdict.get("run_incomplete"):
        prefix = ("[subagent-verify] this run did not finish cleanly "
                  f"({verdict.get('run_incomplete')}) — the report describes "
                  "an incomplete run. ")
    if status == "no_report":
        return prefix.strip()
    if status == "no_trace":
        return (prefix + "[subagent-verify] no tool trace was recorded for "
                "this sub-agent, so none of its claims could be cross-checked "
                "— verify anything you rely on.")
    unsupported = verdict.get("unsupported") or []
    checked = int(verdict.get("claims_checked") or 0)
    if not unsupported:
        if not checked:
            # Silence read as approval. Saying nothing after a check that
            # ruled on nothing left the parent to assume the report had been
            # cleared, which is the opposite of what happened.
            return (prefix + "[subagent-verify] this report contains nothing "
                    "that can be cross-checked against the sub-agent's trace "
                    "— no claim was ruled on either way.")
        return (prefix + f"[subagent-verify] {checked} claim(s) cross-checked "
                f"against this sub-agent's own tool trace "
                f"({verdict.get('evidence', {}).get('tool_calls', 0)} tool "
                f"call(s)); all are backed by its own evidence. Limit: "
                f"{_VERIFY_LIMITS_NOTE}.")
    # Claims that fail for the SAME reason are listed together — the parent
    # needs the claims named and one instruction per reason, not the same
    # sentence repeated.
    groups: list[list] = []
    for u in unsupported:
        why = str(u.get("why", ""))
        recheck = str(u.get("recheck", ""))
        for g in groups:
            if g[0] == why and g[1] == recheck:
                g[2].append(str(u.get("claim", "")))
                break
        else:
            groups.append([why, recheck, [str(u.get("claim", ""))]])
    items = []
    shown = 0
    for i, (why, recheck, claims) in enumerate(
            groups[:_VERIFY_MAX_NOTICE_ITEMS], start=1):
        named = claims[:_VERIFY_MAX_NOTICE_ITEMS]
        shown += len(named)
        quoted = ", ".join(f'"{c}"' for c in named)
        if len(claims) > len(named):
            quoted += f" (+{len(claims) - len(named)} more)"
        items.append(f"({i}) {quoted} — {why}; re-check: {recheck}")
    more = ""
    if shown < len(unsupported):
        more = (f" (+{len(unsupported) - shown} further unsupported claim(s) "
                "in the 'verification' field)")
    return (prefix + f"[subagent-verify] {len(unsupported)} of {checked} "
            "claim(s) in this report are NOT backed by this sub-agent's own "
            "tool trace — do not pass them on unverified: "
            + " ".join(items) + more + ".")


def verify_subagent_report(payload, *, tool_calls=None, repo_root=None) -> dict:
    """Cross-check a delegate's report against the delegate's own evidence.

    ``payload`` is a sub-agent result payload (or the bare report text).
    ``tool_calls`` overrides the payload's trace with the full in-process one
    (tool outputs included). ``repo_root`` lets path citations be checked for
    existence as well as for having been opened.

    Claim classes and the rule each is judged by:

      test_result  — no test-running tool call in the trace -> unsupported;
                     recorded output reporting failures -> unsupported; a
                     test run whose recorded output is empty -> unsupported
                     (a discarded output is no evidence, not a pass); a
                     claimed count absent from the recorded test output ->
                     unsupported.
      file_reference / location / quantity / functional — delegated to the
                     shared scanners in ``verify_guard``, evaluated against
                     the files THIS sub-agent opened and the commands it ran.
      completion   — zero tool calls -> unsupported; a mutation claim with no
                     write in the trace, or naming only files this run never
                     wrote -> unsupported; a verification claim with nothing
                     read, grepped or executed -> unsupported; a generic
                     "done" with no write, no command and no read that
                     returned anything -> unsupported.

    Returns a compact, JSON-serializable verdict::

        {"status", "claims_checked", "supported", "unsupported",
         "evidence", "limits", "notice", "run_incomplete"?}

    Never raises: any internal failure degrades to
    ``{"status": "unavailable", ...}`` — the check must never cost the parent
    a delegate's work.
    """
    verdict: dict = {
        "status": "unavailable",
        "claims_checked": 0,
        "supported": [],
        "unsupported": [],
        "evidence": {},
        "limits": _VERIFY_LIMITS_NOTE,
        "notice": "",
    }
    try:
        # One cap for every scanner. The local ones already stopped at
        # _VERIFY_MAX_TEXT while the shared ones got the whole report, and
        # one of those is quadratic in the length of a single LINE: a report
        # arriving as one long unbroken line (a pasted blob, a minified
        # dump) took 7s at 20 kB and 47s at 50 kB, on the parent's turn.
        # Ordinary multi-line text of the same size costs 16ms.
        text = _report_text(payload)[:_VERIFY_MAX_TEXT]
        if isinstance(payload, dict):
            err = str(payload.get("error") or "").strip()
            if err:
                verdict["run_incomplete"] = err[:120]
            elif payload.get("truncated"):
                verdict["run_incomplete"] = "run was truncated (budget)"
        ev = collect_report_evidence(payload, tool_calls=tool_calls)
        verdict["evidence"] = {
            "tool_calls": ev["calls"],
            "tools": sorted(set(ev["tools"]))[:12],
            # The parent merges this into its own evidence ledger, so it
            # carries only what a read or write tool actually returned --
            # never a path scraped out of a command the delegate typed.
            "files_touched": ev["files_read"][:8],
            "test_runs": len(ev["test_runs"]),
            "writes": len(ev["writes"]),
        }
        if not text.strip():
            verdict["status"] = "no_report"
            verdict["notice"] = _verification_notice(verdict)
            return verdict
        if not ev["trace_available"]:
            verdict["status"] = "no_trace"
            verdict["notice"] = _verification_notice(verdict)
            return verdict

        verdict["status"] = "checked"
        supported: list[dict] = []
        unsupported: list[dict] = []

        def _add(ok: bool, kind: str, claim: str,
                 why: str = "", recheck: str = "") -> None:
            entry = {"kind": kind, "claim": str(claim)[:_VERIFY_CLAIM_CHARS]}
            if ok:
                if len(supported) < _VERIFY_MAX_SUPPORTED:
                    supported.append(entry)
                return
            entry["why"] = why
            entry["recheck"] = recheck
            if len(unsupported) < _VERIFY_MAX_UNSUPPORTED:
                unsupported.append(entry)

        # --- test-result claims -----------------------------------------
        for claim in scan_report_test_claims(text):
            if not ev["test_runs"]:
                _add(False, "test_result", claim.text,
                     "no test-running tool call in this sub-agent's trace",
                     "run the tests yourself before relying on this")
                continue
            if _output_shows_failures(ev["test_output"]):
                # The trace was consulted only for a claimed NUMBER, so a
                # delegate that ran the suite, saw failures and reported
                # success came back supported -- the check endorsing the
                # exact claim it exists to catch.
                _add(False, "test_result", claim.text,
                     "the test output recorded in this run reports failures",
                     "read the actual test output yourself")
                continue
            if ev["test_output_recorded"] and not ev["test_output"].strip():
                # A run that discarded its output is not a passing run; it
                # is no run anyone can check. Every rule below reads the
                # output, so an empty one used to fall through to
                # "supported" -- `pytest -q > /dev/null` certified as green.
                _add(False, "test_result", claim.text,
                     "the test run in this sub-agent's trace recorded no "
                     "output, so nothing in the run says how it ended",
                     "run the tests yourself and read the output")
                continue
            if (claim.subject and ev["test_output"]
                    and not re.search(rf"\b{re.escape(claim.subject)}\b",
                                      ev["test_output"])):
                _add(False, "test_result", claim.text,
                     "the test output recorded in this run does not contain "
                     f"the number {claim.subject}",
                     "read the actual test output yourself")
                continue
            _add(True, "test_result", claim.text)

        # --- completion claims ------------------------------------------
        for claim in scan_report_completion_claims(text):
            unwritten = (_unwritten_citation(claim.text, ev["write_paths"])
                         if claim.family == "mutation" else "")
            if ev["calls"] == 0:
                _add(False, "completion", claim.text,
                     "this sub-agent made no tool calls at all, so nothing in "
                     "the run backs this",
                     "treat the report as unverified and inspect the "
                     "workspace yourself")
            elif claim.family == "mutation" and not ev["writes"]:
                _add(False, "completion", claim.text,
                     "no file-writing tool call in this sub-agent's trace",
                     "diff the files before accepting the change")
            elif unwritten:
                _add(False, "completion", claim.text,
                     f"nothing in this sub-agent's trace wrote {unwritten}; a "
                     "write somewhere else does not make this change happen",
                     f"diff {unwritten} before accepting the change")
            elif claim.family == "verification" and not _inspected(ev):
                _add(False, "completion", claim.text,
                     "nothing was read, grepped or executed in this "
                     "sub-agent's trace",
                     "repeat the comparison yourself")
            elif claim.family == "generic" and not _did_work(ev):
                _add(False, "completion", claim.text,
                     "no tool call in this sub-agent's trace wrote, ran or "
                     "read anything, so nothing in the run shows work being "
                     "finished",
                     "check what was actually done before accepting this")
            else:
                _add(True, "completion", claim.text)

        # --- shared scanners (verify_guard) ------------------------------
        vg = _vg()
        observed = frozenset(str(p) for p in ev["files"])
        flagged_paths: set[str] = set()
        if vg is not None:
            try:
                for f in vg.scan_for_ungrounded_code_claims(
                        text, repo_root=repo_root, observed_files=observed,
                        max_flags=_VERIFY_MAX_PER_KIND):
                    ref = f"{f.path}:{f.line}" if f.line else f.path
                    flagged_paths.add(f.path.lower())
                    why = "this sub-agent never read or wrote that file"
                    if f.kind == "nonexistent":
                        why += " and it does not resolve as a file"
                    _add(False, "file_reference", ref, why,
                         f"open {f.path} yourself")
            except Exception:
                pass
            try:
                seen_ok: set[str] = set()
                for path, _line in vg._iter_path_citations(text):
                    key = path.lower()
                    if key in seen_ok or key in flagged_paths:
                        continue
                    seen_ok.add(key)
                    if vg._is_observed(path, observed):
                        _add(True, "file_reference", path)
            except Exception:
                pass
            try:
                for f in vg.scan_for_ungrounded_location_claims(
                        text, observed_files=observed, ledger_available=True,
                        max_flags=_VERIFY_MAX_PER_KIND):
                    if f.path and f.path.lower() in flagged_paths:
                        continue    # already reported as a file reference
                    _add(False, "location", f.claim,
                         "no read or grep of that location in this "
                         "sub-agent's trace",
                         "open the cited location yourself")
            except Exception:
                pass
            try:
                for f in vg.scan_for_unsourced_quantities(
                        text, observed_files=observed,
                        evidence_tools_used=frozenset(ev["tools"]),
                        max_flags=_VERIFY_MAX_PER_KIND):
                    _add(False, "quantity", f.quantity,
                         "no calculation output or lookup in this "
                         "sub-agent's trace",
                         "check where the number came from")
            except Exception:
                pass
            try:
                for f in vg.scan_for_unexercised_functional_claims(
                        text, exec_commands=list(ev["commands"]),
                        exec_ledger_available=True,
                        tools_used=frozenset(ev["tools"]),
                        max_flags=_VERIFY_MAX_PER_KIND):
                    why = ("this sub-agent never executed "
                           + (f"'{f.subject}'" if f.subject else "anything"))
                    if f.kind == "interactive":
                        why = ("interactive/browser behaviour was never "
                               "exercised in this sub-agent's run")
                    _add(False, "functional", f.claim, why,
                         "run it yourself before relying on this")
            except Exception:
                pass

        verdict["supported"] = supported
        verdict["unsupported"] = unsupported
        verdict["claims_checked"] = len(supported) + len(unsupported)
        if not verdict["claims_checked"]:
            # "checked" was assigned before any claim was evaluated. Leaving
            # it here would tell the parent the delegate's work was checked
            # and found sound, when in fact the report contained nothing this
            # check can rule on. That is the one thing a verifier must never
            # say: it would manufacture the confidence it exists to withhold.
            verdict["status"] = "no_claims"
        verdict["notice"] = _verification_notice(verdict)
        return verdict
    except Exception:
        # Degraded but well-formed: the parent still gets its delegate's work.
        #
        # The status has to be reset. By the time a scanner can raise, it is
        # already "checked", and returning that with zero claims and a blank
        # notice made a crash in the verifier indistinguishable from a clean
        # bill of health -- silently, because the notice is the only part the
        # parent reads and this path used to delete it.
        verdict["status"] = "unavailable"
        verdict["supported"] = []
        verdict["unsupported"] = []
        verdict["claims_checked"] = 0
        verdict["notice"] = (
            "[subagent-verify] the cross-check could not be completed, so "
            "none of this sub-agent's claims were checked — treat the report "
            "as unverified.")
        return verdict
