"""Claim scanning and evidence predicates for a delegate's report.

Extracted from ``delfin.agent.subagents``, on the same pattern that module
already uses for ``structured_output``: the code lives here, and the parent
re-imports it so every old import path keeps working.

Everything here is pure: dict in, dict out, no I/O, no model call, and no
exception ever leaves these functions.

The claim scanners for code locations, path citations, physical quantities and
functional assertions live in ``verify_guard`` (the parent already runs them
over its OWN answers) and are REUSED here -- only the two claim classes the
parent never needed for itself are defined in this module: test-result claims
and completion claims.

Evidence is whatever the delegate's own run recorded: the tools it called, the
inputs it passed them, the commands it executed, and -- when available -- what
those calls returned.

This module imports nothing from ``delfin.agent.api_client``. The one
extractor it shares with the parent (``_paths_in_grep_output``) is reached
from ``subagents._paths_in_grep_hits``, which stays in the parent, so the
dependency runs parent -> this module and never back.
"""

from __future__ import annotations

import json
import re
from dataclasses import dataclass

from . import german as _de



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
# No trailing comma on the last element, on purpose: these tuples are read
# element-wise, and a magic trailing comma turns a dropped last element into
# `"directory", ,` -- invalid Python -- whenever one is deleted mechanically.
_PATH_INPUT_KEYS = (
    "path", "file_path", "filepath", "file", "paths", "files",
    "notebook_path", "target", "directory", "dir"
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
    "file not found", "no such file", "permission denied"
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
