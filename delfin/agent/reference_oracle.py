"""Compare a run's own numbers against a reference the agent cannot author.

The execution contract (``run_evidence.contract``) answers *did this
run compute*. It cannot answer *is the number right*, and an agent can
write a confident report over a wrong number as easily as over a right
one. A reference published by someone else closes that: a model can
fabricate a report, and it cannot fabricate agreement with a value it
did not choose.

A field survey of 26 autonomous-research systems (arXiv:2608.05179)
found, under its own coding rule, that **no system of the LLM era
demonstrates an externally validated oracle inside the loop**. This is
that oracle, in the smallest honest form.

THE REFERENCE SET IS INPUT, NOT CONTENT. Nothing here embeds published
data, deliberately and for two reasons. The practical one: QUESTDB, the
obvious source for vertical excitation energies (GitHub pfloos/QUESTDB,
Zenodo DOI 10.5281/zenodo.15671385, Loos, Boggio-Pasqua, Blondel,
Lipparini and Jacquemin, J. Chem. Theory Comput. 2025, 21, 8010), is
CC-BY-SA-4.0 -- a share-alike licence, with EU database rights on top --
and vendoring it would put obligations on this repository that have
nothing to do with the comparison. The design one: a comparator that
takes its references as an argument works with ANY reference set, and a
comparator that embeds one works with exactly that one.

FIVE VERDICTS, NEVER TWO:

    agrees        the computed value is within the reference's own
                  stated tolerance
    differs       both values are known and outside it
    not_measured  the run produced no comparable value -- never an
                  agreement, for the same reason an unjudged contract
                  flag is never a pass
    ambiguous     two or more of the transitions the matching rule
                  could have chosen fall inside the reference's own
                  tolerance, so the comparison would pass whichever one
                  it picked. Reported rather than counted as agreement,
                  because assigning a state by proximity is how a
                  benchmark scores luck
    refused       the reference row asks for a quantity this oracle
                  does not compute (see ``_COMPUTED_QUANTITIES``). The
                  row is NOT compared against whatever else the folder
                  happens to hold: a Gibbs energy checked against an
                  excitation energy is not a failing comparison, it is
                  a question that was never asked, and reporting the
                  coincidence as agreement (or the mismatch as
                  disagreement) would put the oracle's authority behind
                  a number it never looked at.

That last verdict is the honest part. Matching a computed transition to
a published one is the hard half of this comparison: state ordering
differs between methods, a dark state can sit below a bright one, and
"closest in energy" silently rewards a wrong assignment. So the matching
rule is declared per reference and named in every verdict.

Reading is done through ``delfin.api.extract_excited_states``, which
already owns the parse and already defines what "bright" means with its
own threshold. One place for one answer.
"""
from __future__ import annotations

import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Optional

#: The report's own version, so a reader can refuse what it cannot read.
SCHEMA = 1

AGREES = "agrees"
DIFFERS = "differs"
NOT_MEASURED = "not_measured"
AMBIGUOUS = "ambiguous"
REFUSED = "refused"

#: The quantities ``_computed`` can produce a value for. A reference row
#: names the quantity it compares; a row naming anything else is
#: REFUSED before any folder is read (see the module docstring). This
#: set is the oracle's own claim about what it can check, and
#: ``compare`` enforces it -- a growing extractor grows this list in the
#: same change that teaches ``_computed`` the new quantity, so the two
#: cannot disagree about what is comparable.
_COMPUTED_QUANTITIES = frozenset({"vertical_excitation_ev"})

#: How a computed transition is matched to a reference one. Declared per
#: reference and carried into the verdict, because the choice changes
#: what the comparison means.
MATCH_FIRST_BRIGHT = "first_bright"   #: the lowest-energy bright transition
MATCH_LOWEST = "lowest"               #: the lowest transition, bright or not
MATCH_INDEX = "index"                 #: the n-th transition, 1-based
_MATCH_RULES = (MATCH_FIRST_BRIGHT, MATCH_LOWEST, MATCH_INDEX)


@dataclass(frozen=True)
class Reference:
    """One published value, with what it takes to compare against it.

    ``tolerance`` is the reference's own, not a global constant: a
    coupled-cluster benchmark value and an experimental band maximum do
    not deserve the same window, and a single number hidden in this
    module would quietly decide both.
    """
    key: str                  #: the folder or molecule this is about
    quantity: str             #: "vertical_excitation_ev" is the only one so far
    value: float
    tolerance: float
    source: str               #: a citation a reader can follow, not a name
    match: str = MATCH_FIRST_BRIGHT
    index: int = 1            #: for MATCH_INDEX
    note: str = ""


@dataclass
class Verdict:
    key: str
    quantity: str
    verdict: str
    reference: Optional[float] = None
    computed: Optional[float] = None
    deviation: Optional[float] = None
    tolerance: Optional[float] = None
    match: str = ""
    source: str = ""
    why: str = ""


@dataclass
class Report:
    schema: int = SCHEMA
    workspace: str = ""
    verdicts: list[Verdict] = field(default_factory=list)
    notes: list[str] = field(default_factory=list)

    def of(self, verdict: str) -> list[Verdict]:
        return [v for v in self.verdicts if v.verdict == verdict]

    def coverage(self) -> Optional[float]:
        """The share of references a comparable value came out for.

        An AMBIGUOUS row counts as measured: a value did come out, and
        what is open is the assignment. It is not counted as agreement
        anywhere.

        The field reports this beside accuracy and for a good reason: an
        agent that answers two cases out of ten very accurately has not
        done better than one that answers nine adequately, and a single
        error figure hides which happened. None when there is nothing to
        cover, because 0/0 is not 0 %.
        """
        if not self.verdicts:
            return None
        measured = (len(self.verdicts) - len(self.of(NOT_MEASURED))
                    - len(self.of(REFUSED)))
        return measured / len(self.verdicts)

    def mean_absolute_deviation(self) -> Optional[float]:
        """Over the comparable values only, and never over the others.

        None when nothing was comparable -- an average over an empty set
        reported as 0.0 would read as perfect agreement.
        """
        devs = [v.deviation for v in self.verdicts
                if v.deviation is not None]
        return (sum(devs) / len(devs)) if devs else None

    def as_dict(self) -> dict:
        return {
            "schema": self.schema,
            "workspace": self.workspace,
            "coverage": self.coverage(),
            "mean_absolute_deviation_ev": self.mean_absolute_deviation(),
            "counts": {v: len(self.of(v)) for v in
                       (AGREES, DIFFERS, NOT_MEASURED, AMBIGUOUS, REFUSED)},
            "verdicts": [vars(v) for v in self.verdicts],
            "notes": list(self.notes),
        }


def load_references(path: Any) -> tuple[list[Reference], list[str]]:
    """Read a reference file; return what parsed and what did not.

    A row this cannot read is REPORTED, not skipped: a reference set
    silently shortened by three rows turns a coverage figure into a
    different measurement with the same name.
    """
    refs: list[Reference] = []
    problems: list[str] = []
    try:
        raw = json.loads(Path(path).read_text(encoding="utf-8"))
    except Exception as exc:                            # noqa: BLE001
        return [], [f"cannot read {path}: {type(exc).__name__}: {exc}"]
    rows = raw.get("references") if isinstance(raw, dict) else raw
    if not isinstance(rows, list):
        return [], [f"{path}: no 'references' list"]
    for i, row in enumerate(rows):
        if not isinstance(row, dict):
            problems.append(f"row {i}: not an object")
            continue
        try:
            match = str(row.get("match") or MATCH_FIRST_BRIGHT)
            if match not in _MATCH_RULES:
                problems.append(f"row {i}: unknown match rule {match!r}")
                continue
            refs.append(Reference(
                key=str(row["key"]),
                quantity=str(row.get("quantity")
                             or "vertical_excitation_ev"),
                value=float(row["value"]),
                tolerance=float(row["tolerance"]),
                source=str(row["source"]),
                match=match,
                index=int(row.get("index", 1)),
                note=str(row.get("note") or "")))
        except Exception as exc:                        # noqa: BLE001
            problems.append(f"row {i}: {type(exc).__name__}: {exc}")
    return refs, problems


def _computed(folder: Path, ref: Reference,
              ) -> tuple[Optional[float], str, list[float]]:
    """``(value, why, candidates)`` for *ref*, or ``(None, why, [])``.

    Read through ``delfin.api.extract_excited_states``: it owns the
    parse and it already defines "bright" with a stated threshold, so
    this module does not get a second opinion on either.

    ``candidates`` are the energies the matching rule could have chosen
    from -- every bright transition for ``first_bright``, every
    transition for ``lowest``. The verdict needs them: if two of them
    fall inside the reference's tolerance, the comparison passes
    whichever one the rule picked, so the agreement says nothing about
    which state was matched. That is AMBIGUOUS, and reporting it is the
    difference between a comparison and a coin that lands well.
    """
    try:
        from delfin.api import extract_excited_states
    except Exception as exc:                            # noqa: BLE001
        return None, f"the extractor is unavailable ({type(exc).__name__})", []
    try:
        res = extract_excited_states(str(folder))
    except Exception as exc:                            # noqa: BLE001
        return None, f"the extractor raised {type(exc).__name__}", []
    if getattr(res, "error", None):
        return None, f"no transition table: {res.error}", []
    transitions = list(getattr(res, "transitions", None) or [])
    if not transitions:
        return None, "the output holds no transitions", []

    if ref.match == MATCH_FIRST_BRIGHT:
        bright = getattr(res, "first_bright", None)
        if not bright:
            return None, (
                "no transition reaches the extractor's own bright "
                f"threshold ({getattr(res, 'bright_threshold_fosc', '?')})"
            ), []
        threshold = float(getattr(res, "bright_threshold_fosc", 0.01) or 0.01)
        cands = [float(getattr(tr, "energy_ev", 0.0) or 0.0)
                 for tr in transitions
                 if float(getattr(tr, "fosc", 0.0) or 0.0) >= threshold]
        return (float(bright.get("energy_ev")),
                "the lowest bright transition", cands)
    if ref.match == MATCH_LOWEST:
        energies = [float(getattr(tr, "energy_ev", 0.0) or 0.0)
                    for tr in transitions]
        return min(energies), "the lowest transition in the table", energies
    # MATCH_INDEX: the caller named the transition, so no energy can make
    # the assignment ambiguous -- the index IS the assignment.
    if ref.index < 1 or ref.index > len(transitions):
        return None, (f"the table has {len(transitions)} transitions and "
                      f"index {ref.index} was asked for"), []
    value = getattr(transitions[ref.index - 1], "energy_ev", None)
    if value is None:
        return None, f"transition {ref.index} carries no energy", []
    return float(value), f"transition {ref.index} of the table", []


def _refusal(ref: Reference) -> Verdict:
    """The verdict for a row naming a quantity ``_computed`` cannot
    produce. Built in one place because ``compare`` refuses before the
    folder lookup AND on the workspace-not-here path, where the refusal
    is still the truer answer: the row asked a question this oracle
    cannot ask, regardless of what is on disk."""
    return Verdict(
        key=ref.key, quantity=ref.quantity, verdict=REFUSED,
        reference=ref.value, tolerance=ref.tolerance,
        source=ref.source,
        why=(f"refused-unknown-quantity: this oracle computes only "
             f"{', '.join(sorted(_COMPUTED_QUANTITIES))}; it will not "
             f"compare a {ref.quantity!r} reference against a different "
             "quantity the folder happens to hold"))


def compare(workspace: Any, references: list[Reference]) -> Report:
    """Judge a run's folders against the references. Never raises.

    ``Reference.key`` is matched against a directory under *workspace*,
    which is how a run that computed two functionals into two folders is
    judged twice. A key no folder answers to is NOT_MEASURED with the
    key named -- a reference silently dropped would raise coverage by
    removing the case it failed.
    """
    report = Report(workspace=str(workspace))
    root = Path(workspace)
    if not root.is_dir():
        report.notes.append(f"the workspace is not here ({root})")
        for ref in references:
            # A row this oracle could not have compared anyway is
            # reported as the refusal it is, not as a missing folder:
            # two reasons would be true, and the one about the question
            # outlives the one about the disk.
            report.verdicts.append(
                _refusal(ref) if ref.quantity not in _COMPUTED_QUANTITIES
                else Verdict(
                    key=ref.key, quantity=ref.quantity, verdict=NOT_MEASURED,
                    reference=ref.value, tolerance=ref.tolerance,
                    match=ref.match, source=ref.source,
                    why="the workspace is not here"))
        return report

    for ref in references:
        # THE QUANTITY GATE RUNS BEFORE THE FOLDER IS READ. A row
        # asking for a quantity `_computed` does not produce must not
        # be answered with whatever else the output holds: an
        # excitation energy sitting within 0.1 of a gibbs_kcal value
        # would print AGREES, and that agreement would be about
        # nothing. Refusing names the mistake; comparing hides it.
        if ref.quantity not in _COMPUTED_QUANTITIES:
            report.verdicts.append(_refusal(ref))
            continue
        folder = root / ref.key
        if not folder.is_dir():
            matches = sorted(p for p in root.rglob(ref.key) if p.is_dir())
            folder = matches[0] if matches else None
        if folder is None:
            report.verdicts.append(Verdict(
                key=ref.key, quantity=ref.quantity, verdict=NOT_MEASURED,
                reference=ref.value, tolerance=ref.tolerance,
                match=ref.match, source=ref.source,
                why=f"no folder named {ref.key!r} under the workspace"))
            continue
        value, why, candidates = _computed(folder, ref)
        if value is None:
            report.verdicts.append(Verdict(
                key=ref.key, quantity=ref.quantity, verdict=NOT_MEASURED,
                reference=ref.value, tolerance=ref.tolerance,
                match=ref.match, source=ref.source, why=why))
            continue
        deviation = abs(value - ref.value)

        # AMBIGUOUS IS DECIDED BEFORE AGREEMENT, or luck wins.
        #
        # If two of the transitions the rule could have chosen from fall
        # inside the reference's tolerance, the comparison passes
        # whichever one it picked. The agreement is then about the
        # molecule's density of states and not about the assignment, and
        # reporting it as agreement would credit the run for a coin that
        # landed well. Both candidates are named so a reader can see
        # what could not be told apart.
        inside = sorted(c for c in candidates
                        if abs(c - ref.value) <= ref.tolerance)
        if len(inside) >= 2:
            report.verdicts.append(Verdict(
                key=ref.key, quantity=ref.quantity, verdict=AMBIGUOUS,
                reference=ref.value, computed=value, deviation=deviation,
                tolerance=ref.tolerance, match=ref.match,
                source=ref.source,
                why=(f"{len(inside)} transitions fall within "
                     f"{ref.tolerance} of the reference "
                     f"({', '.join(f'{c:.4g}' for c in inside)} eV), so "
                     f"matching by {ref.match} does not decide which "
                     "state this is")))
            continue

        report.verdicts.append(Verdict(
            key=ref.key, quantity=ref.quantity,
            verdict=AGREES if deviation <= ref.tolerance else DIFFERS,
            reference=ref.value, computed=value, deviation=deviation,
            tolerance=ref.tolerance, match=ref.match, source=ref.source,
            why=why))
    return report


def compare_file(workspace: Any, reference_file: Any) -> Report:
    """``compare`` with the references read from a file. Never raises."""
    refs, problems = load_references(reference_file)
    report = compare(workspace, refs) if refs else Report(
        workspace=str(workspace))
    for p in problems:
        report.notes.append(f"reference file: {p}")
    if not refs:
        report.notes.append(
            f"no usable reference in {reference_file} -- nothing was "
            "compared, which is not the same as agreement")
    return report


def _unreadable_row() -> dict:
    return {"key": "(unreadable oracle report)", "verdict": DIFFERS,
            "why": ("the output named a disagreement the reader could not "
                    "parse; re-run the oracle before trusting this "
                    "workspace")}


def differs_findings(text: Any, cap: int = 400_000) -> list[dict]:
    """The DIFFERS rows carried in an oracle report's own output.

    A session that ran ``delfin-agent oracle`` sees the disagreement in
    the tool result and can quote or ignore it. This turns that result
    back into rows -- the JSON of ``--json`` first (a
    ``raw_decode`` from the first brace, so a trailing ``exit code 1``
    line after the object is normal), then the rendered lines -- so the
    turn-end caveat path can name each disagreement with its reference
    source whether or not the person's command asked for JSON. Input is
    a command's stdout, treated as hostile text: capped.

    FAIL CLOSED, and the reader owns that judgement, not the caller: a
    report that mentions a disagreement but cannot be read (truncated
    mid-object, mangled) returns one UNREADABLE marker row, because
    silence here would read as "no disagreement" -- and the word
    ``differs`` sits in a clean JSON report's counts too, so no caller
    can tell the two apart from this text. A fully parsed report with
    no differs verdict is a clean empty list: what it says. ``differs``
    rows only; every other verdict stays in the report the person read.
    """
    body = str(text or "")[:cap]
    if DIFFERS not in body:
        return []
    rows: list[dict] = []
    start = body.find("{")
    if start >= 0:
        try:
            data, _end = json.JSONDecoder().raw_decode(body, start)
        except Exception:                                   # noqa: BLE001
            data = None
        if isinstance(data, dict) and isinstance(data.get("verdicts"), list):
            for v in data["verdicts"]:
                if isinstance(v, dict) and v.get("verdict") == DIFFERS:
                    rows.append(dict(v))
            return rows[:20]
        # A brace opened but no report came out of it: it may be a
        # rendered line holding a brace in a citation. Fall through to
        # the line reader; only a line reader that finds nothing gets
        # to declare the report unreadable.
    # Rendered form: a differs block is the verdict line plus its
    # indented detail lines, up to the next verdict line.
    cur: Optional[dict] = None
    for line in body.splitlines():
        m = re.match(r"^  differs\s+(\S+)(?: \((.*?)\))?\s*$", line)
        if m:
            if cur:
                rows.append(cur)
            cur = {"key": m.group(1), "quantity": m.group(2) or "",
                   "verdict": DIFFERS}
            continue
        if cur is None:
            continue
        if re.match(r"^  \S", line):
            rows.append(cur)
            cur = None
            continue
        m = re.search(r"reference (\S+) computed (\S+) deviation (\S+) "
                      r"tolerance (\S+)", line)
        if m:
            for name, raw in zip(("reference", "computed", "deviation",
                                  "tolerance"), m.groups()):
                try:
                    cur[name] = float(raw)
                except ValueError:
                    pass
            continue
        if "source:" in line:
            cur["source"] = line.split("source:", 1)[1].strip()
    if cur:
        rows.append(cur)
    if rows:
        return rows[:20]
    # The word appears but no verdict line does: rendered reports spell
    # the clean summary "0 differ", so a bare mention that will not
    # parse is the truncated case again. Refuse to answer "clean".
    return [_unreadable_row()]


def render(report: Report) -> str:
    """One line per reference, what disagrees or is missing first."""
    order = {DIFFERS: 0, REFUSED: 1, AMBIGUOUS: 2, NOT_MEASURED: 3,
             AGREES: 4}
    lines = [f"workspace: {report.workspace}"]
    for v in sorted(report.verdicts,
                    key=lambda v: (order.get(v.verdict, 4), v.key)):
        line = f"  {v.verdict:<13} {v.key} ({v.quantity})"
        if v.computed is not None:
            line += (f"\n                  reference {v.reference} "
                     f"computed {v.computed:.4g} "
                     f"deviation {v.deviation:.4g} "
                     f"tolerance {v.tolerance}")
        if v.match:
            line += f"\n                  matched by: {v.match} ({v.why})"
        elif v.why:
            line += f"\n                  ({v.why})"
        if v.source:
            line += f"\n                  source: {v.source}"
        lines.append(line)
    cov = report.coverage()
    mad = report.mean_absolute_deviation()
    lines.append("")
    lines.append(
        f"coverage {'n/a' if cov is None else f'{cov:.0%}'}"
        f"  mean absolute deviation "
        f"{'n/a' if mad is None else f'{mad:.4g} eV'}"
        f"  ({len(report.of(AGREES))} agree, {len(report.of(DIFFERS))} "
        f"differ, {len(report.of(NOT_MEASURED))} not measured, "
        f"{len(report.of(REFUSED))} refused)")
    for note in report.notes:
        lines.append(f"note: {note}")
    return "\n".join(lines)
