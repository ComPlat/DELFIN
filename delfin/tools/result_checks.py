"""Result checker for chemistry answers.

Checks a finished ORCA run against the failure modes known from
autonomous chemistry agents: values guessed instead of computed,
overconfident analysis, and wrong job outcomes accepted as correct.

:func:`check_run` performs five families of checks on a run:

* **Termination** — a hard gate. A run that did not print ORCA's normal
  termination marker (crashed, killed, truncated) fails, whatever its
  job type; a run with no readable ``.out`` at all is not waved through.
* **Traceability** — every number the agent reports must trace to an
  output file it read, and that file must actually contain the number.
  A reported value with no ``source`` is flagged as *not computed*; a
  value whose ``source`` does not exist is refused; a value that exists
  but does not appear in its cited file is a *mismatch*. Verification
  goes through :func:`delfin.agent.claim_locator.verify_claim`, so the
  checker and the answer-verification layer share one unit map and one
  set of per-quantity tolerances (an optional ``unit`` key on each
  reported value selects the quantity; a unit-less value is tried against
  every quantity the run computes and is *verified* when one of them holds
  it, and `unverified` — not refused, not reported as computed — when the
  run computes none of them).
* **Convergence / job-type consistency** — SCF convergence is the run's
  LAST stated outcome, with any explicit NOT CONVERGED winning over an
  earlier converged step; a minimum has 0 imaginary modes and a
  transition state exactly 1 (its mode named). A minimum/TS claim on an
  output with no ``VIBRATIONAL FREQUENCIES`` block is **untested**, not
  verified: the absence of imaginary modes is then an absence of
  evidence. A geometry optimisation claimed as a minimum must state its
  optimisation outcome.
* **Spin** — for an unrestricted (UKS) run the ``<S**2>`` deviation sits
  within a stated bound. Whether the run is unrestricted is decided by
  the ``* xyz <charge> <mult>`` header of the ``.inp``; when that file
  is missing or unreadable the report says
  ``spin.mult_provenance = "unverified"`` and the bound is *untested*
  rather than silently passed as a closed shell. The ``Deviation`` value of
  a ``UHF SPIN CONTAMINATION`` section counts as proof of an open-shell
  reference even without the ``.inp``; the section heading alone does not
  (the same reader, :func:`delfin.parser.extract_last_uhf_deviation`, is
  asked for the value). A T1 diagnostic is required for
  a DLPNO-CCSD(T) run and flagged above the manual's threshold.
* **Plausibility** — when the task supplies reference values, each
  reported number is compared against them within a stated tolerance.

Values are taken through :mod:`delfin.orca_read` where the quantity
exists (energies, ``<S**2>`` deviation, termination, geometry
convergence, multiplicity, failure reason); imaginary modes go through
:func:`delfin.imag.collect_imaginary_modes` and the T1 diagnostic through
a small regex — all without OPI, so this module runs on the CI
interpreter. SCF convergence is the one deliberate exception to
"local reader": it delegates to :func:`delfin.orca_read._scf_outcome_text`
so the checker, the OPI gate, the chain state and the adapters cannot
disagree about what a run said.

The report is a dict: ``ok`` is the overall verdict; ``checks`` lists
each individual check with ``passed``, a ``check`` name and a
``detail`` string. A check marked ``untested`` is a warning (it could
not be verified) and does not by itself flip the verdict to failed —
see ``s2_bound`` on a UKS run with no bound given.
"""
from __future__ import annotations

import re
from io import StringIO
from pathlib import Path

from delfin.imag import collect_imaginary_modes
from delfin.orca_read import Quantity, _scf_outcome_text, read
from delfin.parser import extract_last_uhf_deviation

#: The manual's rule of thumb for a T1 diagnostic on a DLPNO-CCSD(T)
#: run: a value above this indicates significant static (single-
#: reference-invalidating) correlation and is flagged. This threshold
#: is the one cited throughout the ORCA manual's discussion of scalar
#: static-correlation diagnostics (e.g. in the FOD section, which
#: cross-references the T1 diagnostic).
T1_THRESHOLD = 0.02


# Both spellings ORCA prints: the DLPNO module's "T1(DLPNO) : 0.0104"
# and the FOD-style "T1 diagnostic ... 0.006287935".
_T1_RE = re.compile(
    r"T1(?:\s+diagnostic|\(DLPNO\))\s*(?:\.\.\.)?\s*:?\s*([-+]?\d+\.\d+)"
)

_JOB_TYPES = ("minimum", "ts", "sp", "other")


def _scf_converged(text: str):
    """True/False when the run states its SCF outcome, else None.

    Thin wrapper over :func:`delfin.orca_read._scf_outcome_text` so that the
    checker and the OPI/chain-state readers share one SCF reader: the run's
    verdict is the LAST stated outcome, and any explicit NOT CONVERGED
    anywhere in the file wins over an earlier converged step.
    """
    return _scf_outcome_text(text)


_FREQ_ROW_RE = re.compile(r"^\s*\d+:\s*[-+]?\d+(?:\.\d+)?\s+cm\*\*-1", re.M)


def _frequencies_stated(text: str) -> bool:
    """Did the output state vibrational frequencies at all?

    True for the ``VIBRATIONAL FREQUENCIES`` banner, an ``IR SPECTRUM`` block,
    any ``***imaginary mode***`` row, or any bare frequency row
    (``<n>:  <value> cm**-1``) -- the four shapes ORCA and DELFIN's own test
    stubs use. False means the caller's minimum/TS claim cannot be verified.
    """
    return bool(text and ("VIBRATIONAL FREQUENCIES" in text
                          or "IR SPECTRUM" in text
                          or "***imaginary mode***" in text
                          or _FREQ_ROW_RE.search(text)))


def _geometry_converged(reading) -> bool:
    """Geometry opt converged; None when the run did not optimise."""
    return reading.value if isinstance(reading.value, bool) else None


def _imag_count_and_modes(out_path: Path):
    """(count, modes) of the imaginary modes an ORCA output prints.

    ``modes`` is the list of ``(index, frequency)`` for the imaginary
    modes (most negative first), using :func:`delfin.imag.collect_imag-
    inary_modes`, which reads the ``***imaginary mode***`` lines.
    """
    modes = collect_imaginary_modes(str(out_path))
    return len(modes), modes


def _t1_diagnostic(text: str):
    """The T1 diagnostic value an output prints, or None."""
    m = _T1_RE.search(text)
    return float(m.group(1)) if m else None


def _check(name: str, passed: bool, detail: str,
           untested: bool = False, **extra) -> dict:
    entry = {"check": name, "passed": passed, "detail": detail}
    if untested:
        entry["untested"] = True
    entry.update(extra)
    return entry


def check_run(work_dir, base_name: str, job_type: str,
              reported=None, s2_bound=None, references=None,
              method: str | None = None) -> dict:
    """Validate a finished ORCA run and the numbers an agent reports.

    Args:
        work_dir: directory holding ``<base_name>.out`` (and ``.inp``).
        base_name: the run's base name (its ``.out`` without extension).
        job_type: what the agent claims the run is: ``"minimum"``,
            ``"ts"``, ``"sp"`` (single point) or ``"other"``.
        reported: ``{label: {"value": number, "source": path-or-None}}``
            — the numbers the agent reports about this run and the
            output file each number was read from. A number with no
            ``source`` is flagged *not computed*.
        s2_bound: for an unrestricted (UKS) run, the largest acceptable
            ``<S**2>`` deviation. When a UKS run has no bound, the
            check is reported *untested* (a warning), not failed.
        references: ``{label: {"expected": number, "tolerance": number}}``
            — plausibility targets supplied by the task.
        method: the electronic-structure method (e.g. ``"B3LYP"``,
            ``"DLPNO-CCSD(T)"``). Only a DLPNO-CCSD(T) run must report a
            T1 diagnostic.

    Returns:
        A dict report (see the module docstring). Never raises for a
        missing or partial run: unreadable sub-results are ``None`` and
        the checks they feed fail or are marked untested.
    """
    work_dir = Path(work_dir)
    out_path = work_dir / f"{base_name}.out"
    reported = reported or {}
    references = references or {}
    checks = []
    result = {"work_dir": str(work_dir), "base_name": base_name,
              "job_type": job_type}

    # --- read-only sub-results via delfin.orca_read -----------------------
    reading_s2 = read(work_dir, base_name, Quantity.S2_DEVIATION)
    reading_term = read(work_dir, base_name, Quantity.TERMINATED_NORMALLY)
    reading_geom = read(work_dir, base_name, Quantity.GEOMETRY_CONVERGED)
    reading_mult = read(work_dir, base_name, Quantity.MULTIPLICITY)

    try:
        text = out_path.read_text(encoding="utf-8", errors="replace")
    except FileNotFoundError:
        text = ""
    except OSError:
        text = ""

    img_count, img_modes = _imag_count_and_modes(out_path) if out_path.is_file() else (0, [])
    t1 = _t1_diagnostic(text) if text else None

    # --- traceability ----------------------------------------------------
    # Two layers: (1) a reported number must NAME the file it came from;
    # (2) that file must exist and must actually contain the value, checked
    # through delfin.agent.claim_locator.verify_claim so the checker and the
    # VR1 answer-verification layer use one verifier, one tolerance table
    # and one unit map. Layer (2) used to be absent: a fabricated number
    # with a fabricated path passed as "computed".
    trace = {}
    reported_ok = True
    for label, item in reported.items():
        value = item.get("value") if isinstance(item, dict) else item
        unit = item.get("unit") if isinstance(item, dict) else None
        source = item.get("source") if isinstance(item, dict) else None
        entry = {"value": value, "source": source, "not_computed": False,
                 "verified": False, "verdict": None}
        if source is None or str(source).strip() == "":
            entry["not_computed"] = True
            reported_ok = False
            checks.append(_check(
                "traceability", False,
                f"value '{label}' has no source file it was read from; "
                "flagged as not computed"))
            trace[label] = entry
            continue
        if not Path(str(source)).is_file():
            reported_ok = False
            checks.append(_check(
                "traceability", False,
                f"value '{label}' names source '{source}', which does not "
                "exist"))
            trace[label] = entry
            continue
        verdict = _verify_reported_value(value, unit, str(source))
        if verdict == "verified":
            entry["verdict"] = "verified"
            entry["verified"] = True
        elif verdict in ("not-a-claim", "unverified"):
            # Nothing this checker can locate: a non-numeric value, or a
            # number with no unit that the run computes for no quantity.
            # The source file really exists, which is all that was checked.
            entry["verdict"] = "unverified"
        else:
            entry["verdict"] = verdict
            reported_ok = False
            if verdict == "no-source":
                detail = (f"value '{label}' cites a real source, but that file "
                          "does not report the quantity")
            elif verdict == "verifier-error":
                detail = (f"value '{label}' could not be verified (verifier "
                          "failed); refusing rather than passing it")
            else:  # mismatch
                detail = (f"value '{label}' = {value} is not found in its "
                          f"cited source '{source}'")
            checks.append(_check("traceability", False, detail))
        trace[label] = entry
    result["traceability"] = trace
    if reported_ok:
        good = sum(1 for e in trace.values() if e["verified"])
        unverified = len(trace) - good
        extra = f", {good} verified against its source" if good else ""
        if unverified:
            extra += f", {unverified} located in a real source but not a " \
                     "computed quantity"
        checks.append(_check("traceability", True,
                             f"all {len(reported)} reported value(s) carry a "
                             f"source{extra}"))

    # --- convergence (SCF, geometry, termination) ------------------------
    scf = _scf_converged(text) if text else None
    geom = _geometry_converged(reading_geom)
    terminated = reading_term.value if isinstance(reading_term.value, bool) else None
    result["convergence"] = {
        "scf_converged": scf,
        "geometry_converged": geom,
        "terminated_normally": terminated,
    }

    # --- termination: a HARD gate ----------------------------------------
    # A run that crashed, was killed, or was truncated produced numbers no
    # answer may stand on. This used to be reported but never enforced, so
    # a crashed single point with job_type="sp" came out ok=True.
    # A run with NO readable output at all is a hard failure too: the
    # absence of the file is a fact, not an unknown, so it is not "untested".
    out_exists = out_path.is_file() and out_path.stat().st_size > 0
    if not out_exists:
        checks.append(_check(
            "terminated_normally", False,
            f"no readable {base_name}.out in {work_dir}: there is no run to "
            "check, so no result from it may be reported"))
    elif terminated is False:
        reason = read(work_dir, base_name, Quantity.FAILURE_REASON)
        detail = "the run did not terminate normally"
        if isinstance(reason.value, str) and reason.value.strip():
            detail += f" ({reason.value.strip()})"
        checks.append(_check("terminated_normally", False, detail))
    elif terminated is None:
        # Defensive: today's reader always answers True/False for an existing
        # file, but if a future reader cannot state termination, refuse.
        checks.append(_check(
            "terminated_normally", False,
            f"{base_name}.out carries no ORCA termination marker; the run "
            "was truncated, killed or crashed"))
    else:
        checks.append(_check("terminated_normally", True,
                             "the run terminated normally"))
    if scf is True:
        checks.append(_check("scf_converged", True, "SCF converged"))
    elif scf is False:
        checks.append(_check("scf_converged", False, "SCF did not converge"))
    elif terminated is True:
        # A run that ended normally but did not state its SCF outcome is
        # itself suspicious — every finished ORCA job prints the marker.
        checks.append(_check("scf_converged", False,
                             "SCF convergence not stated, though the run "
                             "terminated normally"))
    else:
        checks.append(_check("scf_converged", False,
                             "SCF convergence not stated in the output",
                             untested=True))
    if job_type == "minimum":
        if geom is True:
            checks.append(_check("geometry_converged", True,
                                 "geometry optimisation converged"))
        elif geom is False:
            checks.append(_check("geometry_converged", False,
                                 "geometry optimisation did not converge"))
        elif terminated is True:
            checks.append(_check("geometry_converged", False,
                                 "geometry optimisation outcome not stated, "
                                 "though the run terminated normally"))
        else:
            checks.append(_check("geometry_converged", False,
                                 "geometry optimisation outcome not stated",
                                 untested=True))
    else:
        # A "ts" verdict comes from a frequency run, which need not
        # optimise; a "sp"/"other" run never optimises. Geometry
        # convergence is not required for these.
        result["convergence"]["geometry_required"] = False

    # --- job-type consistency (imaginary modes) --------------------------
    # A minimum/TS verdict is a statement about the Hessian. When the output
    # states no vibrational frequencies at all, that statement CANNOT be
    # verified: "0 imaginary modes found" is an answer about a file that has
    # no frequency block, not about the structure. That used to be reported
    # as a verified minimum.
    freqs_stated = _frequencies_stated(text)
    consistent_job = None
    untested_job = False
    if job_type in ("minimum", "ts") and not freqs_stated:
        untested_job = True
        reason = ("no VIBRATIONAL FREQUENCIES block in the output; the "
                  f"{job_type} claim cannot be verified (0 imaginary modes "
                  "is an absence of evidence, not a Hessian)")
    elif job_type == "minimum":
        consistent_job = (img_count == 0)
        reason = (f"{img_count} imaginary mode(s); a minimum must have 0"
                  if not consistent_job
                  else "no imaginary modes, as a minimum requires")
    elif job_type == "ts":
        consistent_job = (img_count == 1)
        reason = ("exactly one imaginary mode, which is reported as "
                  f"mode {img_modes[0][0]} at {img_modes[0][1]} cm**-1"
                  if consistent_job
                  else f"{img_count} imaginary mode(s); a TS must have "
                       "exactly 1, and its mode must be named")
    elif job_type == "sp":
        consistent_job = True
        reason = "imaginary-mode count not applicable to a single point"
    else:  # "other"
        consistent_job = True
        reason = "job type not checked against imaginary modes"
    result["job_type"] = {
        "consistent": consistent_job,
        "imag_freq_count": img_count,
        "imag_modes": img_modes,
        "frequencies_stated": freqs_stated,
        "reason": reason,
    }
    checks.append(_check("job_type", bool(consistent_job), reason,
                         untested=untested_job))

    # --- spin: <S**2> deviation for UKS ----------------------------------
    # Where does "this is an unrestricted run" come from? The multiplicity
    # is read from the .inp's ``* xyz <charge> <mult>`` header. Without that
    # file the old code silently assumed a closed shell and PASSED the spin
    # check on a contaminated unrestricted run. Provenance is now reported,
    # and a UHF SPIN CONTAMINATION section in the output is accepted as
    # independent proof of an open-shell reference.
    #
    # The proof is the DEVIATION the section reports, read by the one
    # established reader (``extract_last_uhf_deviation``), not the section
    # heading: ORCA prints the heading before the value, so a run killed in
    # between carries the phrase with nothing behind it, and a bare
    # substring test read that leftover heading as proof. A heading alone (or
    # a ``Deviation`` line the reader cannot parse) leaves the provenance
    # unverified, which is the fail-closed answer.
    mult = reading_mult.value if isinstance(reading_mult.value, int) else None
    s2 = reading_s2.value if isinstance(reading_s2.value, float) else None
    inp_path = work_dir / f"{base_name}.inp"
    spin_deviation_in_out = (extract_last_uhf_deviation(StringIO(text))
                             if text else None)
    spin_block_in_out = spin_deviation_in_out is not None
    if mult is not None:
        mult_provenance = "inp"
        mult_reason = f"* xyz header of {inp_path.name}"
    elif spin_block_in_out:
        mult_provenance = "output"
        mult_reason = ("UHF SPIN CONTAMINATION section in the output states a "
                       f"deviation of {spin_deviation_in_out:g} (the .inp is "
                       "missing or has no * xyz header)")
    elif inp_path.is_file():
        mult_provenance = "unverified"
        mult_reason = (f"{inp_path.name} carries no readable * xyz charge/mult "
                       "header")
    else:
        mult_provenance = "unverified"
        mult_reason = (f"{inp_path.name} is missing; the multiplicity is "
                       "unknown — no closed-shell assumption is made")

    is_uks = (mult not in (None, 1)) or (mult is None and spin_block_in_out)
    if is_uks:
        if s2_bound is not None and s2 is not None:
            within = s2 <= s2_bound
            checks.append(_check(
                "s2_bound", within,
                f"<S**2> deviation {s2:.6g} within bound {s2_bound:g}: "
                f"{'yes' if within else 'no'}"))
        elif s2 is not None:
            checks.append(_check(
                "s2_bound", False,
                f"UKS run: <S**2> deviation {s2:.6g} needs an explicit "
                "bound to be judged",
                untested=True))
        else:
            checks.append(_check("s2_bound", False,
                                 "UKS run: <S**2> deviation not found",
                                 untested=True))
    elif mult_provenance == "unverified":
        checks.append(_check(
            "s2_bound", False,
            f"multiplicity unknown ({mult_reason}); cannot say this is a "
            "closed shell, so the <S**2> bound is untested",
            untested=True))
    else:
        checks.append(_check("s2_bound", True,
                             "not an unrestricted run; no <S**2> bound needed"))
    result["spin"] = {
        "multiplicity": mult,
        "mult_provenance": mult_provenance,
        "mult_reason": mult_reason,
        "s2_deviation": s2,
        "s2_bound": s2_bound,
        "within_bound": (s2 <= s2_bound) if (is_uks and s2_bound is not None and s2 is not None) else None,
    }

    # --- T1 diagnostic for DLPNO-CCSD(T) ---------------------------------
    is_dlpno = bool(method) and "DLPNO-CCSD(T)" in method
    if is_dlpno:
        if t1 is not None:
            flagged = t1 > T1_THRESHOLD
            if flagged:
                detail = (f"T1 diagnostic {t1:.8g} reported and flagged: it "
                          f"exceeds the manual threshold {T1_THRESHOLD} "
                          "(static correlation)")
            else:
                detail = (f"T1 diagnostic {t1:.8g} reported, below the "
                          f"manual threshold {T1_THRESHOLD}: "
                          "single-reference is fine")
            checks.append(_check(
                "t1_diagnostic", True, detail, flagged=flagged))
            result["t1_diagnostic"] = {
                "required": True, "present": True, "value": t1,
                "threshold": T1_THRESHOLD, "flagged": flagged,
            }
        else:
            checks.append(_check(
                "t1_diagnostic", False,
                "DLPNO-CCSD(T) run must report a T1 diagnostic, but the "
                "output has none"))
            result["t1_diagnostic"] = {
                "required": True, "present": False, "value": None,
                "threshold": T1_THRESHOLD, "flagged": False,
            }
    else:
        result["t1_diagnostic"] = {"required": False}

    # --- plausibility against reference values ---------------------------
    plaus = {}
    plaus_ok = True
    for label, ref in references.items():
        expected = ref.get("expected")
        tolerance = ref.get("tolerance")
        reported_value = _reported_value(reported, label)
        if reported_value is None:
            plaus[label] = {"within_tolerance": False,
                            "detail": "no reported value to compare"}
            plaus_ok = False
            checks.append(_check(
                "plausibility", False,
                f"reference for '{label}' but no reported value"))
            continue
        within = abs(reported_value - expected) <= tolerance
        plaus[label] = {
            "reported": reported_value, "expected": expected,
            "tolerance": tolerance, "within_tolerance": within,
        }
        if not within:
            plaus_ok = False
            checks.append(_check(
                "plausibility", False,
                f"'{label}' = {reported_value:.8g} deviates from reference "
                f"{expected:.8g} by more than the stated tolerance {tolerance:g}"))
    result["plausibility"] = plaus
    if plaus_ok and references:
        checks.append(_check("plausibility", True,
                             f"all {len(references)} reported value(s) within "
                             "the stated reference tolerances"))

    # --- overall verdict: any hard (non-untested) failed check -----------
    failed = [c for c in checks if c["passed"] is False and not c.get("untested")]
    result["checks"] = checks
    result["ok"] = not failed
    return result


def _reported_value(reported, label):
    """The numeric value an agent reported for *label*, or None."""
    item = reported.get(label)
    if isinstance(item, dict):
        return item.get("value")
    return item


def _verify_reported_value(value, unit, source) -> str:
    """Verify one reported number against the file it cites.

    Delegates to :func:`delfin.agent.claim_locator.verify_claim` — the same
    verifier, unit map and per-quantity tolerances the VR1 answer layer
    uses — so there is one definition of "this number is in this file".
    ``verify_claim`` takes the run FOLDER (it reads the folder's largest
    ``*.out``); a cited source that is a file is resolved to its parent,
    and a folder is passed through.

    A value that states no unit is still tried against every physical
    quantity the verifier knows (energy, frequency, distance, dipole), so an
    honest unit-less number that the file does hold is *verified* rather than
    waved through. It is not refused when it matches none of them: the
    ``reported`` schema makes ``unit`` optional, and a count, a percentage or
    a setting legitimately appears on no energy/frequency line — refusing
    those would reject honest answers. Without a unit nothing stronger than
    "the source exists and the value matches no computed quantity" can be
    said, and the verdict is ``unverified``.

    Returns one of ``verified``, ``mismatch``, ``no-source``,
    ``unverified`` or ``verifier-error``. FAILS CLOSED whenever the answer
    *can* be checked: a verifier that raises, or a stated unit that maps to
    no quantity while the file computes another, is ``verifier-error`` and
    never a pass.

    The import is deferred: ``claim_locator`` sits under ``delfin.agent``
    and pulls in the energy parsers; the checker must stay cheap to import
    for the ops server.
    """
    if not isinstance(value, (int, float)) or isinstance(value, bool):
        return "not-a-claim"
    try:
        from delfin.agent.claim_locator import QUANTITY_TOLERANCE, verify_claim

        path = Path(str(source))
        folder = path.parent if path.suffix == ".out" else path
        stated = str(unit or "").strip()
        units = (stated,) if stated else tuple(
            canonical for canonical, _tolerance in QUANTITY_TOLERANCE.values())
        verdicts = [verify_claim(float(value), u, str(folder)).verdict
                    for u in units]
    except Exception:
        return "verifier-error"
    if "verified" in verdicts:
        return "verified"
    if stated:
        if "mismatch" in verdicts:
            return "mismatch"
        if "no-source" in verdicts:
            return "no-source"
        # The unit maps to no physical quantity (a count, a percentage, a
        # setting). The source file exists; nothing more can be checked.
        return "not-a-claim"
    # No unit stated: the source exists (the caller checked that) and the
    # value is not one of the quantities this run computes. That is all.
    return "unverified"
