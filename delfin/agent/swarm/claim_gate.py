"""The ONE check for what a ``scratch/PR.md`` claims that nothing shows.

Measured 2026-12-14: 14 of 20 refused land-tests named a PR.md claim the
evidence did not show ("PR.md claims a UI behaviour ...", "claims N passed
..."). The land-test is the most expensive step in a wave -- a full base and
head run, up to 47 minutes under load -- and it was the first place that
looked at those sentences. This module is the single implementation of the
claim check, reached from two places:

* :func:`delfin.agent.swarm.landcheck.run` -- the land-test duty. KEPT, as
  the last line of defence (defence in depth, not redundancy: the two
  records differ -- the duty measures, the stage reads);
* :func:`delfin.agent.swarm.final_guard.final_guard` -- the end of the
  integrate stage, via :func:`integrator_end`. An integrator whose PR.md
  claims what ``scratch/`` does not show is told while it can still fix it,
  and the lander never receives such a PR.md.

"one implementation, imported, not copied": ``unsupported_claims`` and
``ui_findings`` here are the definitions; ``landcheck`` re-exports the SAME
function objects for its existing callers and tests. A test that monkeypatches
:func:`claim_findings` therefore sees both callers use it
(test_the_claim_check_is_one_function_serving_two_callers.py).

Failure discipline: a check that cannot run refuses. An unreadable report, a
git diff that fails, a base that does not resolve -- each becomes a finding
("could not be read/judged: ... -- NOT measured, not clean"), never an empty
answer.
"""
from __future__ import annotations

import re
from pathlib import Path

#: Path prefixes the safety frame lives in. A spec that claims one as a UI
#: change owes a test that drives a page, not one that builds an object.
UI_PATHS = ("delfin/dashboard/", "delfin/voila_assets/", "tui/",
            "scripts/page_check.py")

#: The words a report uses when it claims what a PERSON sees or does. Taken
#: from this repository's own page tests, which say "measured in the real
#: page", name "the agent tab"/"the sidebar"/"the button", and check what
#: "the terminal" shows. Matched as whole words, so "day" is not "page".
UI_WORDS = ("page", "pages", "browser", "tab", "tabs", "sidebar", "button",
            "menu", "widget", "dashboard", "click", "clicks", "screen",
            "terminal", "panel", "dialog", "window")

#: How a test drives a page or a TUI rather than calling the code behind it:
#: the repository's own driver, a browser automation library, or the terminal
#: session's own channel. A test that imports a dashboard module and builds a
#: widget matches none of these, which is exactly the gap: the object exists,
#: and nothing paints it.
PAGE_DRIVERS = (r"page_check", r"\bplaywright\b", r"\bselenium\b",
                r"\bchromium\b", r"\badbrowser\b", r"pyppeteer",
                r"\bpty\b", r"\bpexpect\b", r"tmux", r"\bxdotool\b")

#: The verbs and numbers a PR body claims a measurement with. Each needs the
#: duty's own record behind it, or it is a claim nobody measured.
#:
#: "N passed" and "N failed" are counts. The rest are the VERBS a body claims a
#: run with, and each is checked against the part of the record that could back
#: it: "real run" against the run's recorded real-run rows, "measured"/"ran it"
#: against whether the duty ran a selection at all. "verified"/"confirmed" are
#: NOT here: no part of this record can back or refute them, and a verb that is
#: matched but never checked is a check that only ever reads one way.
_CLAIM_PASSED = re.compile(r"\b(\d[\d,]*)\s*(?:tests?\s*)?passed\b", re.IGNORECASE)
_CLAIM_FAILED = re.compile(r"\b(\d[\d,]*)\s*(?:tests?\s*)?(?:failed|failures?)\b",
                           re.IGNORECASE)
_CLAIM_REAL_RUN = re.compile(r"\breal[- ]run\b", re.IGNORECASE)
_CLAIM_MEASURED = re.compile(r"\b(measured|ran it)\b", re.IGNORECASE)

#: A count in a TABLE: the header of a table, not a claim. ``| 12 passed |`` in
#: a row of a measurement table is a number the table's own caption explains,
#: and matching the header ``| N passed | total |`` flagged the column name.
_TABLE_HEADER = re.compile(r"^\s*\|")

_NEGATION = re.compile(r"\b(?:not|no|never|neither|nor|cannot|without)\b",
                       re.IGNORECASE)

#: Integrators are the one member whose whole product is a branch plus a report:
#: ``compose`` names them ``<pkg>-int`` and ``stages._is_integrator`` reads that
#: suffix. The rule lives here, once, because the end-of-stage gate needs it
#: without importing the (protected, size-capped) stage module.
_INTEGRATOR_SUFFIX = "-int"

#: One ``<tab>-se ``(kind, name, why)`` row for ``wave.HOLD_MARKERS``-shaped use.
CLAIMS_HOLD = "claims_unsupported"

#: The one wording a claim finding gets, wherever it is shown. Kept here so the
#: integrator-end note and the land-test's blocking finding cannot drift apart:
#: a member told one sentence at integrator time must meet the same sentence at
#: land-test time.
_CLAIM_LINE = "scratch/PR.md:{line} claims {claim!r} -- {why}"


def is_integrator(tid: str) -> bool:
    """Whether ``tid`` is an integrator (the same suffix ``stages`` reads)."""
    return str(tid).endswith(_INTEGRATOR_SUFFIX)


def claim_line(f: dict) -> str:
    """Render one claim finding with the single product wording."""
    return _CLAIM_LINE.format(line=f.get("line"), claim=f.get("claim"),
                              why=f.get("why"))


def negated(line: str, at: int) -> bool:
    """Whether the verb at ``at`` is denied earlier in its own clause.

    ``"the sample has not had a real run"`` claims the opposite of a real run,
    and a check that reads it as the claim refuses the honest sentence. A
    negation inside the same clause (since the last sentence stop, comma, or
    table cell) with at most three words between it and the verb is what
    English uses; anything further back belongs to another clause.
    """
    head = line[:at]
    cut = max(head.rfind(c) for c in ".;|,")
    clause = head[cut + 1:]
    # The words between the LAST negation and the verb, not the clause's
    # length: "the sample has not had a real run" has six words before the
    # verb and two after the "not", and it is the two that decide. Matched in
    # any case -- "NOT measured" and "No run" deny as much as "not".
    hits = list(_NEGATION.finditer(clause))
    return bool(hits) and len(clause[hits[-1].end():].split()) <= 3


def ui_claims(text: str) -> list[str]:
    """The UI behaviours a ``scratch/PR.md`` claims, one phrase each.

    Input: the text of PR.md. Output: the sentences that say what a PERSON
    SEES or DOES on a dashboard page or in the terminal UI -- the words this
    repository's own page tests use for that claim. A sentence with no such
    word is not a UI claim and is not returned.

    Why a text rule and not a diff rule: whether a change reaches a page is
    measured by DRIVING the page, and only the branch's own report says what
    it claims about one. A lander answered "SHOULD LAND: YES" for a bundle
    whose central functions were missing while every test it ran passed on
    the Python side alone (2026-12-07); the claim was in the report and no
    test drove it.
    """
    out: list[str] = []
    for sentence in re.split(r"(?<=[.!?])\s+|\n{1,}", text or ""):
        s = sentence.strip(" \t*-#>|")
        if len(s) < 12:
            continue
        if any(re.search(rf"(?<!\w){re.escape(w)}(?!\w)", s, re.I) for w in UI_WORDS):
            out.append(s)
    return out


def drives_a_page(text: str) -> bool:
    """Whether the source of a test file drives a page or a TUI, not just code."""
    return any(re.search(p, text or "", re.I) for p in PAGE_DRIVERS)


def is_ui_path(path: str) -> bool:
    """Whether *path* (repository-relative) is read by a person on a screen.

    The Python modules of the dashboard are UI paths as much as its static
    assets: this dashboard builds its pages in Python, so a change to a
    panel's module is a change to what a person sees.
    """
    return any(path == p or path.startswith(p) for p in UI_PATHS)


def _read_pr(wt) -> tuple[str, bool]:
    """``(text, present)`` for scratch/PR.md; ``("", False)`` when absent."""
    from . import member_files
    try:
        return member_files.read_text(wt, "scratch/PR.md", limit=1 << 20), True
    except OSError:
        return "", False


def _count_and_verb_claims(text: str, record: dict) -> list[dict]:
    """The count/verb claims the record does not support (classes 4a/4b)."""
    ran = int(record.get("tests_run") or 0)
    measured = bool(record.get("tests")) and not record.get("truncated") \
        and not record.get("not_measured")
    realrun = bool(record.get("realrun_rows"))
    unreadable = str(record.get("not_measured") or "")
    out: list[dict] = []
    for i, line in enumerate(text.splitlines(), 1):
        if _TABLE_HEADER.match(line):
            continue                    # a table row, not a claim sentence
        for m in _CLAIM_PASSED.finditer(line):
            n = int(m.group(1).replace(",", ""))
            why = (f"the record could not be read ({unreadable[:120]})"
                   if unreadable else
                   "no test run in the record" if not measured
                   else f"the record measured {ran} cases")
            if unreadable or not measured or n > ran:
                out.append({"line": i, "claim": m.group(0), "kind": "count",
                            "why": why})
        for m in _CLAIM_FAILED.finditer(line):
            n = int(m.group(1).replace(",", ""))
            if unreadable or not measured:
                out.append({"line": i, "claim": m.group(0), "kind": "count",
                            "why": (f"the record could not be read ({unreadable[:120]})"
                                    if unreadable else "no test run in the record")})
            elif n == 0 and len(record.get("own") or []):
                out.append({"line": i, "claim": m.group(0), "kind": "count",
                            "why": f"the record carries {len(record['own'])} own failure(s)"})
        for m in _CLAIM_REAL_RUN.finditer(line):
            if not realrun and not unreadable and not negated(line, m.start()):
                out.append({"line": i, "claim": m.group(0), "kind": "verb",
                            "why": "the record holds no real-run row"})
        for m in _CLAIM_MEASURED.finditer(line):
            if (not measured or unreadable) and not negated(line, m.start()):
                out.append({"line": i, "claim": m.group(0), "kind": "verb",
                            "why": (f"the record could not be read ({unreadable[:120]})"
                                    if unreadable else "the record holds no test run")})
    return out


def _ui_claims_unproven(wt, base: str, rev: str) -> tuple[list[str], str]:
    """The UI claims nothing in the bundle drives (class 4c).

    Returns ``(lines, why)``, ``why`` non-empty meaning the question could not
    be answered -- in which case ``lines`` is empty and the caller reports the
    failed measurement, never a clean answer.

    Order matters and is pinned by
    test_the_self_check_names_a_ui_claim_no_test_drives: the changed-path gate
    runs BEFORE the report is read, so a bundle that changes no UI path owes no
    report and cannot be failed for lacking one, while a bundle that changes a
    UI path and ships no report is "not measured", never "clean".
    """
    from . import landcheck, member_files
    try:
        changed = landcheck.changed_paths(wt, base, rev)
    except RuntimeError as exc:
        return [], f"the bundle's changed paths cannot be read ({exc})"
    ui_paths = [p for p in changed if is_ui_path(p)]
    if not ui_paths:
        return [], ""
    try:
        text = member_files.read_text(wt, "scratch/PR.md", limit=1 << 20)
    except OSError as exc:
        return [], f"scratch/PR.md cannot be read ({exc})"
    claims = ui_claims(text)
    if not claims:
        return [], ""
    for path in (p for p in changed
                 if p.startswith("tests/") and p.endswith(".py")):
        try:
            if drives_a_page(member_files.read_text(wt, path, limit=1 << 22)):
                return [], ""
        except OSError as exc:
            return [], f"{path} cannot be read ({exc})"
    return [f"PR.md claims a UI behaviour and no test drives it: "
            f"{claim!r} -- the bundle changes {', '.join(ui_paths[:3])}"
            for claim in claims], ""


def claim_findings(wt, record: dict | None = None, *, base: str = "HEAD",
                   rev: str = "HEAD",
                   kinds: tuple = ("count", "verb", "ui")) -> dict:
    """The ONE claim check: every sentence PR.md claims that nothing shows.

    Input: the member's worktree, a measurement *record* (see below), the base
    to diff against, and which claim classes to run. Output:

    ``{"claims": [{line, claim, kind, why}...], "ui": [str...],
       "ui_error": str, "error": str}``

    The *record* is whatever backs a number or a verb, in the shape the land
    duty already produces: ``tests`` (the selection it ran), ``tests_run``,
    ``own`` (its own failures), ``truncated``, ``not_measured``,
    ``realrun_rows``. :func:`record_from_duty` adapts a duty result;
    :func:`record_from_scratch` builds one for a member the duty has not run
    for. The two adapters produce the same keys, so the check cannot behave
    differently for the two callers -- that is the point of the module.

    Fail-closed: a record that could not be read (``not_measured`` set), a git
    diff that refuses, or an unreadable test file each produce a finding or an
    error string, never an empty answer that reads as clean.
    """
    out: dict = {"claims": [], "ui": [], "ui_error": "", "error": ""}
    rec = record or {}
    try:
        # UI class first, in the land duty's own order, so the "owed a report?"
        # gate stays the changed-path test and not the file's presence.
        if "ui" in kinds:
            out["ui"], out["ui_error"] = _ui_claims_unproven(wt, base, rev)
        if "count" in kinds or "verb" in kinds:
            text, present = _read_pr(wt)
            # A missing report claims nothing: the deliverable hold owns a
            # member that wrote no report at all, not the claim check.
            if present:
                out["claims"] = _count_and_verb_claims(text, rec)
    except Exception as exc:  # any cause is "not measured", never "clean"
        out["error"] = f"{type(exc).__name__}: {str(exc)[:200]}"
    return out


def record_from_duty(result: dict) -> dict:
    """Adapt a land-duty result into the record :func:`claim_findings` reads.

    Identity in shape: the duty result IS a record. Kept as a named adapter so
    the two callers are visibly symmetric.
    """
    return result


def record_from_scratch(wt, run: str = "", tid: str = "") -> dict:
    """The record for a member the land duty has NOT yet run for.

    At the end of the integrate stage nobody has run the duty. The honest,
    cheap substitute has two parts:

    * the JUnit reports the member's own runs left under ``scratch/`` (any
      ``*.xml`` one level down), read with the product's hardened reader
      ``landcheck.cases`` -- ``O_NOFOLLOW``, regular files only, and a
      ``tests`` count that must agree with the cases listed;
    * the real-run rows the harness recorded OUTSIDE the member's cage in the
      run's event log (``land._realrun_rows``), which back the "real run"
      verb and are not member-writable.

    Trust boundary, stated plainly: ``scratch/`` is member-writable, so this
    record is an EARLY-FEEDBACK record, not a verdict. The land-test
    re-measures everything with its own runs and remains the authority --
    that is why its own claim check is kept. What this record may never do is
    fail open: a report that exists but cannot be parsed, or a real-run log
    that cannot be read, sets ``not_measured`` and every count/verb claim is
    refused with the reason.
    """
    from . import landcheck, member_files
    record: dict = {"tests": [], "tests_run": 0, "own": [], "realrun_rows": 0,
                    "truncated": False, "not_measured": "", "reports": []}
    reports = member_files.list_files(wt, "scratch", "*.xml")
    for rel in reports:
        try:
            got = landcheck.cases(Path(rel) if Path(rel).is_absolute()
                                  else Path(wt) / rel)
        except (RuntimeError, OSError, ValueError) as exc:
            record["not_measured"] = f"{rel}: {exc}"
            record["reports"] = reports
            return record
        record["reports"].append(rel)
        record["tests"].extend(got)
        record["own"].extend(n for n, s in got.items() if s == "fail")
    record["tests_run"] = len(record["tests"])
    if run and tid:
        try:
            from . import land
            record["realrun_rows"] = len(land._realrun_rows(run, tid))
        except Exception as exc:  # the log is the record; unreadable is not "none"
            record["not_measured"] = f"the run's event log: {type(exc).__name__}: {exc}"
            record["realrun_rows"] = 0
    return record


def unsupported_claims(wt, result: dict) -> list[dict]:
    """Class 4a/4b: a number or verb in ``scratch/PR.md`` the record lacks.

    Kept as the public name the land duty and its tests use. Delegates to
    :func:`claim_findings` -- the one implementation -- through the module
    global so a monkeypatched :func:`claim_findings` is observed here AND at
    the integrator end.
    """
    return claim_findings(wt, record_from_duty(result),
                          kinds=("count", "verb"))["claims"]


def ui_findings(wt, base: str, *, rev: str = "HEAD") -> tuple[list[str], str]:
    """Class 4c: the UI claims this bundle's PR.md makes and no test drives.

    Kept as the public name the land duty and its tests use; delegates to
    :func:`claim_findings` as above.
    """
    got = claim_findings(wt, None, base=base, rev=rev, kinds=("ui",))
    return got["ui"], got["ui_error"] or got["error"]


#: The note an integrator is resumed with. It names what to do, not only what
#: is wrong, because a check that cannot be acted on is a check that is waived.
_INTEGRATOR_NOTE = """
The end-of-integration check found {n} claim(s) in scratch/PR.md that nothing
in your worktree shows. Fix each one BEFORE you end: either make the record
that backs it, or stop claiming what you did not run.

{findings}

How to back a count or "measured" claim: run the selection again and leave the
report in your scratch/, e.g.
    pytest -q <selection> --junitxml=scratch/<name>.xml
then quote the number that report shows. How to back a "real run" claim: ask
for the real run (scratch/realrun.json) and quote its rows. How to back a UI
claim: ship a test that drives the page or terminal (page_check/playwright/
pexpect), not one that only imports the module.

Table rows (lines starting with "|") are not claims. If a finding is wrong,
say why in scratch/PR.md -- but the land stage runs this same check again on
its own measurement, and its verdict is the one that counts.
"""


def integrator_end(run: str, tid: str, wt) -> dict | None:
    """The claim gate at the END of the integrate stage.

    Input: the run, the integrator's id, its worktree. Output: a stage row
    when the member may not be marked final (a resume it was given, or the
    hold it ended on), or None when it may close.

    Policy, the same one-resume-then-hold shape as the dirty and
    integrator-empty paths:

    * first ending with unsupported claims: resume ONCE with the findings and
      how to back them (marker ``<tid>.claims_resumed``);
    * a later ending that still carries them: hold (marker
      ``<tid>.claims_unsupported``, event ``claims_held``) for a person;
    * any ending at which the claims are supported: final, and the hold
      marker is cleared -- the decision is re-derived from PR.md on every
      pass, so a member that fixes its report is never stuck.

    The base is the harness's (``task['base']``), validated by
    ``landcheck.check_base`` because it reaches a git argv: a member cannot
    name a base that makes its own diff empty.
    """
    from . import landcheck, wave
    d = wave.run_dir(run)
    # A member that wrote no report claims nothing: the deliverable hold owns
    # it. (The UI class still fail-closes on a UI-changing bundle with no
    # report -- but that is the land duty's judgement, made on its own
    # measurement, not this early read's.)
    if not _read_pr(wt)[1]:
        return None
    base = ""
    try:
        a = wave.load_state(run)["agents"].get(tid) or {}
        base = str((a.get("task") or {}).get("base") or "origin/main")
        base = landcheck.check_base(base)
    except (wave.WaveError, KeyError, TypeError, ValueError) as exc:
        base = ""
        why = f"the run's base is not usable: {exc}"
    record = record_from_scratch(wt, run, tid)
    got = claim_findings(wt, record, base=base) if base else \
        {"claims": [], "ui": [], "ui_error": "", "error": why}
    lines = [claim_line(f) for f in got["claims"]]
    lines.extend(got["ui"])
    if got["ui_error"]:
        lines.append(f"the UI claim could not be judged: {got['ui_error']} "
                     f"-- NOT measured, not 'no claim to check'")
    if got["error"]:
        lines.append(f"the claim check could not run: {got['error']} "
                     f"-- NOT measured, not 'no claim to check'")
    if not lines:
        if (d / f"{tid}.{CLAIMS_HOLD}").exists():
            (d / f"{tid}.{CLAIMS_HOLD}").unlink(missing_ok=True)
            wave.record(run, "claims_cleared", tid)
        return None
    note = _INTEGRATOR_NOTE.format(n=len(lines), findings="\n".join(lines))
    if not (d / f"{tid}.claims_resumed").exists():
        (d / f"{tid}.claims_resumed").write_text(note)
        wave.record(run, "claims_resume", tid, findings=len(lines),
                    claims=[claim_line(f) for f in got["claims"]][:20],
                    ui=got["ui"][:10])
        try:
            from . import stages
            got_resume = wave.resume(run, tid, note, wait_max_s=stages._stage_wait_s())
        except wave.WaitTimeout:
            # Without the resume the note never reached the member; undo the
            # marker so the next pass asks again instead of holding on the
            # strength of an ask nobody made (the stage's own rule, S5).
            (d / f"{tid}.claims_resumed").unlink(missing_ok=True)
            raise
        if isinstance(got_resume, dict) and not got_resume.get("resumed"):
            # Queued for room: the drain launches it and would clear the
            # marker at launch; undoing it here would re-queue every tick, so
            # it stays and the queue's single-entry rule holds.
            return {"id": tid, "did": "claim resume queued",
                    "why": str(got_resume.get("why") or "")}
        return {"id": tid, "did": "resumed: PR.md claims nothing shows",
                "why": f"{len(lines)} unsupported claim(s)"}
    (d / f"{tid}.{CLAIMS_HOLD}").write_text("\n".join(lines) + "\n")
    if not (d / f"{tid}.{CLAIMS_HOLD}.recorded").exists():
        (d / f"{tid}.{CLAIMS_HOLD}.recorded").write_text("1\n")
        wave.record(run, "claims_held", tid, findings=len(lines),
                    why="PR.md claims what nothing shows after one resume")
    return {"id": tid, "did": f"held as {CLAIMS_HOLD}",
            "why": f"{len(lines)} unsupported PR.md claim(s) after its one resume"}
