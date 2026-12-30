"""What a lander's ``scratch/PR.md`` SAYS: the reasons and the waivers.

The land stage reads a member's pull-request text two ways, both readings of
the same untrusted document: a test that is green on the base may be released
by a line that names it and says why (:func:`not_red_reasons`), and a waivable
finding may be dropped by a line that names it and says why (:func:`waived`).
The third reading, whether a number or a verb in the body is backed by what
the duty measured, is :func:`delfin.agent.swarm.claim_gate.unsupported_claims`.

They lived in :mod:`delfin.agent.swarm.landcheck`, which runs the measurement
itself and sits at its size ceiling. ``waived`` and its helpers moved here
unchanged; ``not_red_reasons`` also accepts the suffix spellings a report
table writes (see its docstring). ``landcheck`` imports the names its callers
use back, so every caller spells them as before.

Both readings share the property that decides their failure direction: a
reason can only fill a reason column and a waiver only drop a finding that
promises one, so neither can turn a measurement into a pass.
"""

from __future__ import annotations

import re


def not_red_reasons(worktree, nodes) -> dict[str, str]:
    """The one-line reasons the lander wrote in ``scratch/PR.md``, by test id.

    Item 2 allows a test that is green on the base only with a stated reason
    (a pin of existing behaviour, say). The reason is read from the lander's
    own pull-request text, through ``swarm.member_files`` -- the same walk every
    other harness read of a member's worktree takes -- and it must NAME the
    test: a blanket sentence about all new tests explains nothing about any
    one of them.

    A line qualifies when it NAMES the node -- in full, or by a suffix git and
    pytest both accept as that test -- and, after the name, a separator and at
    least four characters of text. Nothing here judges whether the reason is a
    good one; it records that the lander said something specific, and puts it
    in front of the person reading the report.

    WHY A SUFFIX, not only the full id: a lander's report is a table, and a
    table cell writes the test it is about the way pytest prints it --
    ``…::test_x`` when the file is the section's subject, or
    ``file.py::Class::test_x`` without the ``tests/`` the table header already
    names. Measured 2026-12-10 on the nine held waves: 12 of the 55 not-red
    findings (w253: 8, w255: 4) carried a reason in exactly those forms and the
    exact ``line.find(node)`` missed every one of them.
    """
    from . import member_files
    try:
        text = member_files.read_text(worktree, "scratch/PR.md", limit=1 << 20)
    except OSError:
        return {}
    # ONE spelling table for the read, built here and not inside the scan: the
    # scan runs for every node on every line of a report of up to 1 MiB, and
    # recomputing every node's spellings there was quadratic in the report's
    # size (measured 2026-12-11: 53.5 s on an 8,000-line report, against 0.02 s
    # for the base's single ``find``; the stage reads a record several times a
    # tick, so this is seconds-to-minutes of a step's 300 s budget).
    index = _spelling_index(nodes)
    got: dict[str, str] = {}
    for node in nodes:
        for line in text.splitlines():
            at, end = _names_the_node(line, node, index)
            if at < 0 or _quotes_the_finding(line, at, end):
                continue
            # The full id keeps the base's reading (any words after it); a
            # SUFFIX spelling -- the table-cell forms this reader added -- must
            # be followed by a separator (see :data:`_REASON_SEP`).
            said = _reason_after(line[end:], strict=line[at:end] != node)
            if said:
                got[node] = said
                break
    return got


def _reason_after(tail: str, *, strict: bool = False) -> str:
    """The reason a line carries after a name, or "" when it carries none.

    A reason is WORDS. The tail is not one when it holds fewer than four
    alphanumeric characters, and it is trimmed of the punctuation a report wraps
    a cell in (``| `name` |  |`` carries a bare name and no reason). Counting the
    tail's raw length let that table row pass as a reason on the nine held waves
    the moment the name itself started matching -- the reason column would have
    been filled with ``|  |``.

    ``strict``: the tail must START with a separator (:data:`_REASON_SEP`).
    """
    if strict:
        sep = _REASON_SEP.match(tail)
        if not sep:
            return ""
        tail = tail[sep.end():]
    said = tail.lstrip(" \t:—-–,;`|*")
    if sum(1 for ch in said if ch.isalnum()) < 4:
        return ""
    return " ".join(said.split())[:200]


#: What must stand between a SUFFIX spelling of a test and its reason: the
#: closing ``` ` ``` or ``**`` a report wraps a name in, then a separator --
#: ``:``, a dash, a table bar, ``=>``/``->``, or a sentence period. Without one
#: the words after a bare name are the rest of the sentence it sits in. The
#: suffix spellings are new with the re-read, and measured on the real
#: ``zz-land`` records re-read after their measurement (2026-12-30) they
#: released findings on "pinned by test_x and the", "`test_x` (SKIPPED on
#: base) -- not addressed." and "`file.py::test_x` are **not red on the".
_REASON_SEP = re.compile(r"[ \t`*]*(?:[:|—–]|-+>?|=>|\.(?=\s))")


#: The words :func:`delfin.agent.swarm.landcheck.blocking_findings` writes
#: around a not-red test. The re-read reads ``scratch/PR.md`` AFTER the stage
#: showed the lander its findings, and a lander pastes them back: a line that
#: is the stage's own sentence is a quote of the finding, never a reason for it.
#: Pinned against ``blocking_findings`` by the reader's tests.
_FINDING_BEFORE = "not red on the base:"
_FINDING_AFTER = ("(it is SKIPPED there", "(it could not run there",
                  "(the mutation proof does not stand in")


def _quotes_the_finding(line: str, at: int, end: int) -> bool:
    """Whether ``line`` writes the stage's not-red finding around the name."""
    before = line[:at].rstrip(" \t`*").lower()
    after = line[end:].lstrip(" \t`*")
    return (before.endswith(_FINDING_BEFORE)
            or any(after.startswith(t) for t in _FINDING_AFTER))


#: Where a report may start writing a test's name: the node's own start, just
#: after a path separator, and at (or just after) a pytest ``::``.
#:
#: NOT ``.``, ``_`` or ``-``: those sit INSIDE an identifier, so a spelling
#: that began at one was a word tail rather than a name. ``_number`` -- the
#: tail of ``test_a_pins_a_number`` -- was a spelling of that test, and a
#: report line about a fixture helper of that name filled the test's REASON
#: column and released a finding nobody had answered (measured; see
#: :func:`_names_the_node`, which read it).
_NAME_SEPARATORS = ("/", "::")


def _spellings(node: str) -> list[str]:
    """The suffixes of ``node`` a report may write it as, longest first.

    Every suffix beginning at the node's own start, right after a path
    separator (``test_new.py::test_y``), or at/after a pytest ``::``
    (``…::TestX::test_y``, ``::test_y``), plus the node without its
    parametrization (``test_x[cmd8]`` is reported as ``test_x``). A suffix
    whose last ``::`` segment is shorter than four characters is no spelling
    at all: it is a fragment, and a fragment matches every line.
    """
    base = node.split("[", 1)[0]
    starts = {0}
    for i, ch in enumerate(base):
        for sep in _NAME_SEPARATORS:
            if not base.startswith(sep, i):
                continue
            if sep == "/":
                starts.add(i + 1)              # drop the directory part
            else:
                starts.add(i)                  # "...::test_y", colons kept
                starts.add(i + len(sep))       # "test_y", colons dropped
    out: list[str] = []
    for start in sorted(starts):
        spelled = base[start:]
        if len(spelled.split("::")[-1]) < 4:
            continue
        if spelled not in out:
            out.append(spelled)
    return out


def _spelling_index(nodes) -> dict[str, tuple]:
    """``{node: (compiled spellings, names more than one node answers to)}``.

    Built ONCE per read (:func:`not_red_reasons`), so the scan below costs one
    pass over the line per spelling instead of recomputing every node's
    spellings for every node it looks for.

    Each spelling is compiled to a zero-width ``(?=…)`` pattern: the scan needs
    every START position of the name on the line, and the regex engine
    enumerates them at C speed. The alternative -- a hand-written offset loop --
    is where the 300 s spin this module was hardened against came from: a loop
    whose guard the body also moves can be flipped into never ending. A regex
    cannot: it runs out of line because it ran out of line.
    """
    spells = {node: _spellings(node) for node in nodes}
    seen: dict[str, int] = {}
    for got in spells.values():
        for spelled in got:
            seen[spelled] = seen.get(spelled, 0) + 1
    shared = frozenset(s for s, n in seen.items() if n > 1)
    return {node: ([(s, re.compile("(?=" + re.escape(s) + ")"))
                    for s in got if s not in shared], shared)
            for node, got in spells.items()}


def _names_the_node(line: str, node: str, index) -> tuple[int, int]:
    """Label 1: where ``line`` names ``node`` and where the name ends, or (-1, -1).

    The full node id counts first, then the longest suffix of it the line
    carries as a WHOLE name (never the tail of a longer identifier). A suffix
    that names two nodes qualifies NEITHER: a line that cannot be told apart
    between two tests explains neither, and which one it lands on must not
    depend on the order the nodes happen to arrive in.

    ``index`` is :func:`_spelling_index` for the whole run, or the plain list of
    nodes it would be built from. A suffix must not be the tail of ANOTHER
    test's name -- another directory, file or class (see
    :func:`_names_another_test`) -- nor of another parametrization of it
    (:func:`_past_own_parameters`).
    """
    if not isinstance(index, dict):
        index = _spelling_index(index)
    at = line.find(node)
    if at >= 0 and _is_a_whole_name(line, at, at + len(node)):
        return at, at + len(node)
    patterns = index.get(node) or ((), ())
    for spelled, rx in patterns[0]:
        for m in rx.finditer(line):
            start = m.start()
            if not _is_a_whole_name(line, start, start + len(spelled)):
                continue
            if _names_another_test(line, start, spelled, node):
                continue                # another directory/file/class's test
            end = _past_own_parameters(line, start + len(spelled), node)
            if end < 0:
                continue                # another parametrization of it
            return start, end
    return -1, -1


#: The characters that end the chain a name is written in: a space, a
#: backtick, a table bar, a bracket or a quote. What stands between one of them
#: and a matched spelling is the rest of the name the report wrote.
_CHAIN_END = " \t`|*()<>\"',;"


def _names_another_test(line: str, start: int, spelled: str, node: str) -> bool:
    """Whether the spelling at ``start`` was cut out of ANOTHER test's name.

    A suffix spelling (``test_new.py::test_y``, ``::test_y``, ``test_y``) is
    what a table cell writes. But the same suffix ends many names: a line
    naming ``tests/other/test_new.py::test_y``, ``test_new.py::TestB::test_y``
    or ``tests/other_file.py::test_y`` would otherwise fill the reason column
    of ``tests/sub/test_new.py::TestA::test_y`` -- a blocking finding released
    by a sentence about somebody else's test (measured 2026-12-11 for another
    file; 2026-12-30 for another directory and another class). So the WHOLE
    chain the line writes (back to a space, a backtick or a bar) must itself
    be a suffix of the node, or end in the node after a path separator
    (``./tests/…``, ``repo/tests/…``). A leading ``…`` or ``...`` is the
    report's own elision and is not part of the name.
    """
    i = start
    while i > 0 and line[i - 1] not in _CHAIN_END:
        i -= 1
    prefix = line[i:start]
    for elided in ("…", "..."):
        if prefix.startswith(elided):
            prefix = prefix[len(elided):]
            break
    written = prefix + spelled
    base = node.split("[", 1)[0]
    if base.endswith(written):
        return False
    return not (written.endswith(base) and written[-len(base) - 1] == "/")


def _past_own_parameters(line: str, end: int, node: str) -> int:
    """Where the name ends once the node's own ``[…]`` is read, or -1.

    A spelling is matched without the parametrization (``test_x[cmd8]`` is
    reported as ``test_x``), but a line that goes on to write ``[…]`` names a
    parametrization, and a different one (``test_x[b]`` for ``test_x[a]``) is
    another test case.
    """
    if not line.startswith("[", end):
        return end
    own = node[len(node.split("[", 1)[0]):]
    return end + len(own) if own and line.startswith(own, end) else -1


def _is_a_whole_name(line: str, at: int, end: int) -> bool:
    """Whether ``line[at:end]`` is a whole identifier there, not part of one."""
    before = line[at - 1] if at else ""
    after = line[end] if end < len(line) else ""
    if before and (before.isalnum() or before in "._-]"):
        return False
    if after == ".":
        # A sentence period after the name is punctuation, not the name: the
        # ordinary prose reason "- tests/…::test_x. It is a pin of existing
        # behaviour." is one, and reading it as unanswered held the lander for
        # a sentence it had written. ``test_foo.py`` stays refused: there the
        # character after the dot is a letter.
        nxt = line[end + 1] if end + 1 < len(line) else ""
        return not nxt or nxt.isspace()
    return not (after.isalnum() or after in "._-]")


def waived(result: dict, worktree) -> None:
    """Drop the findings a person WAIVED in ``scratch/PR.md``, with their reason.

    A finding is waived by a line that NAMES it and gives a reason after it --
    the same shape :func:`not_red_reasons` reads for a test that is green on the
    base, because it is the same act: a person decides something the gate cannot
    measure, and says which one and why.

    The name is the finding's own anchor: ``delfin/agent/sandbox.py:118`` for a
    handler, the node id for a test, the shipped path for an evidence file. A
    line naming it needs at least four characters of reason after the anchor;
    a bare mention waives nothing. Nothing judges the reason -- it is recorded
    in ``result["waived"]`` so the report shows what was waived and by what
    sentence, and the person reading it can argue with that sentence.

    This exists because ``blocking_findings`` used to PROMISE it ("a person may
    waive it with a reason line in scratch/PR.md") when no code read such a
    line: a promise a gate cannot keep is how a lander learns the gate's
    sentences are decoration. Implemented here, or not promised at all.

    ONLY the findings that make that promise can be waived: a shipped evidence
    file and an added test that calls nothing changed (:func:`_waivable`). Every
    other finding -- a failure only the merged tree has, a surviving security
    mutant, shipped test-run configuration, a removed invariant suite, a class
    NOT MEASURED -- stays, whatever PR.md says: the stage reads an empty
    ``findings`` as clean, so a waiver that reached them let the bundle's own
    prose clear them. And the anchor must be the finding's own, EXACTLY:
    ``tests/test_x.py:5`` does not waive the finding at line 50.

    ``ok`` is the caller's to set from what is left; this only moves lines.
    """
    offered = _waivable(result)
    if not offered:
        return
    from . import member_files
    try:
        text = member_files.read_text(worktree, "scratch/PR.md", limit=1 << 20)
    except OSError:
        return
    # What each finding itself writes after its anchor: a PR.md line that
    # goes on with those words is the finding pasted back, not a waiver.
    quoted: dict[str, list[str]] = {}
    for finding, anchor in offered.items():
        own = finding[finding.find(anchor) + len(anchor):].strip(" \t`")[:24]
        quoted.setdefault(anchor, []).append(own)
    wavers: dict[str, str] = {}
    for line in text.splitlines():
        for anchor in _finding_anchors(line):
            tail = line[line.find(anchor) + len(anchor):]
            if any(own and tail.strip(" \t`").startswith(own)
                   for own in quoted.get(anchor, ())):
                continue
            said = _reason_after(tail)
            if said:
                wavers.setdefault(anchor, said)
    if not wavers:
        return
    kept: list[str] = []
    for line in result.get("findings") or []:
        hit = offered.get(line, "")
        if hit and hit in wavers:
            result.setdefault("waived", []).append(
                {"finding": line, "anchor": hit, "reason": wavers[hit]})
            continue
        kept.append(line)
    result["findings"] = kept


def _waivable(result: dict) -> dict[str, str]:
    """``{finding line: its anchor}`` for the findings a waiver may clear.

    Composed by the same functions ``blocking_findings`` writes them with, so
    the line a waiver matches is the line the lander was shown.
    """
    got = {_evidence_finding(f): f["file"]
           for f in result.get("evidence_files") or []}
    got.update({_untouched_finding(f): f"{f['file']}:{f['line']}"
                for f in result.get("untouched_tests") or []})
    return got


def _evidence_finding(f: dict) -> str:
    return (f"the bundle ships its own evidence ({f['file']}): "
            + (f"read by {f['detail']}" if f.get("detail")
               else "a result-shaped file the bundle writes, not the harness")
            + "; a person may waive it with a reason line in scratch/PR.md")


def _untouched_finding(f: dict) -> str:
    return (f"{f['file']}:{f['line']} is an added test that calls into "
            f"none of the changed product modules ({f['detail']}), so it "
            f"measures code that is not in review; a person may waive it "
            f"with a reason line in scratch/PR.md")


#: The shapes a finding's anchor takes: ``path:line`` (a handler, a text rule,
#: a machine read), a pytest node id, a shipped path. Deliberately narrow -- an
#: anchor that matches everything would waive everything.
_ANCHOR = re.compile(r"\b[\w./-]+\.(?:py|json|md|txt|ya?ml)(?::\d+)?"
                     r"(?:::[A-Za-z_][\w.]*)?")


def _finding_anchors(line: str) -> list[str]:
    """Every anchor spelling a ``scratch/PR.md`` line could waive, in order."""
    seen: list[str] = []
    for m in _ANCHOR.finditer(line):
        hit = m.group(0)
        if hit not in seen:
            seen.append(hit)
    return seen

