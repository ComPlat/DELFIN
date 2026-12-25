"""Delegate-report verification: a report's claims against its own trace.

Extracted from ``subagents`` as one module, unchanged: delegation, presets
and report verification were three jobs sharing a file, and only this one
is pure -- dict in, dict out, no I/O, no model call, and no exception ever
leaving these functions.

The claim classes the parent never needed for itself are the ones new here
(test-result claims and completion claims); the scanners for code
locations, path citations, physical quantities and functional assertions
stay in ``verify_guard`` and are reused rather than copied.

At import time this module imports nothing from ``subagents`` -- the
dependency runs the other way, ``subagents`` imports these names. That
direction is what keeps the split free of an import-time cycle
(``tests/fixtures/import_time_cycles.txt``). The one reference back is made
at CALL time inside ``verify_subagent_report``: it reads the evidence
collector and the two claim scanners off ``subagents``, so a patch on the old
public path still reaches the verifier. ``verify_guard`` and ``api_client``
are still imported inside the functions that need them, exactly as before:
at module level either would be a cycle.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Any

from . import german as _de

# The pure claim scanners, their shared predicates and their constants are
# ONE implementation, held in ``subagent_evidence`` (the parent re-imports
# them under their old names). They were copied here; the copy made a patch
# on the parent's re-exported name reach a different object than the code
# that runs — the seam main's split tests pin. Importing them keeps one
# definition, keeps ``subagent_evidence`` the leaf, and keeps every old
# import path handing back the same object.
from .subagent_evidence import (  # noqa: F401  re-exported
    _BASH_WRITE_RE,
    _BULLET_PREFIX,
    _EPHEMERAL_SINK_RE,
    _FAILED_READ_MARKERS,
    _FIRST_PERSON_RE,
    _PATH_INPUT_KEYS,
    _PATH_TOKEN_RE,
    _READ_TOOL_NAMES,
    _TEST_CLAIM_PATTERNS,
    _TEST_FAILURE_RE,
    _TEST_TOOL_NAMES,
    _VERIFY_CLAIM_CHARS,
    _VERIFY_LIMITS_NOTE,
    _VERIFY_MAX_CALLS,
    _VERIFY_MAX_NOTICE_ITEMS,
    _VERIFY_MAX_OUTPUT_CHARS,
    _VERIFY_MAX_PER_KIND,
    _VERIFY_MAX_SUPPORTED,
    _VERIFY_MAX_TEXT,
    _VERIFY_MAX_UNSUPPORTED,
    _WRITE_TOOL_NAMES,
    ReportClaim,
    _did_work,
    _declared_paths,
    _hedged,
    _inspected,
    _is_agentive,
    _line_of,
    _norm_tool_name,
    _output_saw_content,
    _output_shows_failures,
    _paths_from_call,
    _readable_output,
    _report_text,
    _scrubbed,
    _sentence_of,
    _tool_args,
    _unwritten_citation,
    _verification_notice,
    _vg,
    _writes_anything,
    scan_report_completion_claims,
    scan_report_test_claims,
    _COMPLETION_FAMILIES,
)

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
    file outside the workspace is not a review of this change. The check
    itself lives in :func:`delfin.common.paths.is_within` (one mechanism,
    one place); imported here in the function because a module-level name
    would enter this module's pinned ``dir()`` re-export surface.
    """
    from delfin.common.paths import is_within
    return is_within(candidate, root)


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
        # Patch seam, resolved at CALL time through ``subagents`` -- the old
        # public path. SA re-exports the three scanners as the same objects
        # SV holds, and main's split tests pin THAT seam: a patch on
        # ``subagents.X`` must reach the moved verifier. Lazy import --
        # ``subagents`` imports this module, so a module-level import back
        # would be the cycle ``import_time_cycles.txt`` refuses.
        from delfin.agent import subagents as _sa
        ev = _sa.collect_report_evidence(payload, tool_calls=tool_calls)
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
        for claim in _sa.scan_report_test_claims(text):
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
        for claim in _sa.scan_report_completion_claims(text):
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
