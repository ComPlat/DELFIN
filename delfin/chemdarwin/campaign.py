"""The campaign manifest: frozen and hashed before the first measurement.

A campaign that can be re-explained after the fact measures nothing. This
module is the mechanism that makes re-explanation impossible: every choice
that could later be rationalised -- the chemical domain, the measurement
protocol, the map, the objective (including what is only a PROXY for it), the
comparison design, the budget accounting, the audit sampling, and the evidence
contract every occupied cell must satisfy -- is declared once in a manifest,
validated without defaults, hashed over its canonical form, and written to a
freeze file BEFORE the first oracle call. Any later run whose manifest does
not hash to the digest already recorded in its own run record or freeze file
REFUSES to continue and names the dotted field paths that changed.

Guarantees, each enforced here and exercised through ``delfin chemdarwin run
--manifest`` (the product path, ``delfin/chemdarwin/cli.py``):

* **No defaults.** Every field in :data:`REQUIRED_SECTIONS` must be present
  and non-empty (a missing section, ``None``, ``""``, ``[]``, ``{}``). A
  number is never "empty": ``0`` and ``False`` are values (an edit radius of
  0 or an audit seed of 0 are legitimate declarations).
* **Unknown fields refuse too.** A misspelled section name would otherwise
  read as "section missing" forever, so any section or field outside the
  schema refuses the run rather than being quietly ignored.
* **The objective names its proxies AS proxies.** When
  ``objective.nature`` is ``"proxy"`` the ``objective.proxies`` list must be
  non-empty and every entry must carry a non-empty ``stands_in_for`` -- an
  orbital gap is not an absorption measurement and the manifest has to say
  so in that field. When the nature is ``"measured"`` the list must still be
  present (empty is the explicit "no proxies"), never absent.
* **The hash is content, not bytes-on-disk.** ``manifest_hexdigest`` hashes
  the canonical JSON form (sorted keys, tight separators, no NaN), so
  reformatting the file changes nothing while any value change flips the
  digest -- and ``changed_fields`` can then name what moved.
* **The freeze precedes the measurement.** ``freeze_manifest`` writes
  ``campaign_freeze.json`` before the run's first oracle call, so a crash
  mid-measurement still leaves the frozen declaration behind; a later run
  against the same directory is checked against it.
* **Fail closed.** An unreadable or corrupt manifest, freeze file or
  existing record is a refusal that says why, never a pass.

This package declares the EVIDENCE CONTRACT (``evidence_contract.required_
links``); package cd-evidence implements the checking of it. Nothing here
runs a measurement: the manifest is paper, and paper is cheap to check.
"""

from __future__ import annotations

import hashlib
import json
import re
from collections.abc import Sequence
from pathlib import Path

__all__ = [
    "FREEZE_NAME",
    "ManifestError",
    "REQUIRED_SECTIONS",
    "changed_fields",
    "check_existing_record",
    "declared_run",
    "freeze_manifest",
    "manifest_from_file",
    "manifest_hash",
    "run_mismatches",
    "validate_manifest",
]

SCHEMA_VERSION = 1

#: The name of the freeze file inside a run directory. Written before the
#: first measurement, checked by every later run of the same directory.
FREEZE_NAME = "campaign_freeze.json"

#: The eight declared sections and the fields each one must carry. A
#: reviewer must be able to check every item here; a field missing from a
#: manifest is a refusal, never a default.
REQUIRED_SECTIONS: dict[str, tuple[str, ...]] = {
    "chemical_domain": (
        "seed_structure",
        "allowed_edits",
        "edit_radius",
        "element_limits",
        "size_limits",
        "charge_limits",
        "spin_limits",
        "identity_rule",
        "deduplication_rule",
        "rejection_rules",
    ),
    "measurement": (
        "method_version",
        "settings",
        "solvent",
        "convergence_checks",
        "conformer_seeds",
        "pruning_rule",
        "aggregation_rule",
        "partial_failure_rule",
    ),
    "map": (
        "descriptor_implementations",
        "twist_geometry",
        "bin_edges",
        "out_of_range_rule",
        "cell_replacement_rule",
        "tie_rule",
    ),
    "objective": (
        "formula",
        "nature",
        "proxies",
        "units",
        "direction",
        "constraints",
        "normalisation",
    ),
    "comparison": (
        "arms",
        "initial_candidates",
        "random_seeds",
        "operators",
        "hyperparameters",
        "primary_endpoint",
        "improvement_margin",
        "inconclusive_rule",
    ),
    "budget": (
        "shared_meter_accounting",
        "cache_hit_charge",
        "failed_attempt_charge",
        "retries",
        "stopping_rules",
        "audit_allocation",
        "total_concurrency",
        "total_threads",
        "total_memory",
        "total_timeouts",
    ),
    "audit": (
        "sampling_algorithm",
        "sampling_seed",
        "strata",
        "independent_protocol",
        "tolerances",
        "rejection_criteria",
    ),
    "evidence_contract": (
        "required_links",
    ),
}

#: Values ``objective.nature`` may take. "proxy" means the formula's quantity
#: stands in for something the campaign never measures directly; "measured"
#: means the campaign measures the formula's quantity itself.
OBJECTIVE_NATURES = ("measured", "proxy")

#: Values ``objective.direction`` may take; the manifest's direction field
#: must be one of them so "lower is better" cannot be worded four ways.
_DIRECTIONS = ("minimize", "maximize")


class ManifestError(ValueError):
    """The manifest refuses the run. The message names why, field by field."""


def _is_empty(value) -> bool:
    """Missing-answer emptiness: None, "", [] or {}.

    ``0`` and ``False`` are NOT empty -- they are declared values. An edit
    radius of 0 or a sampling seed of 0 is a real rule, and treating falsy
    numbers as missing would refuse the honest manifests only.
    """
    if value is None:
        return True
    if isinstance(value, (str, list, dict, tuple)):
        return len(value) == 0
    return False


def validate_manifest(manifest: dict) -> dict:
    """Return *manifest* unchanged, or raise :class:`ManifestError`.

    The error names EVERY offending dotted field path in one message --
    fixing one field at a time makes a person give up and delete fields.
    The checks are: every section and field of :data:`REQUIRED_SECTIONS`
    present and non-empty (``objective.proxies`` excepted, governed by its
    own rule below); no unknown sections or fields; ``objective.nature``
    one of :data:`OBJECTIVE_NATURES`, with proxies declared as proxies when
    the nature is ``"proxy"``; ``objective.direction`` a real direction.
    """
    if not isinstance(manifest, dict):
        raise ManifestError(
            f"campaign manifest must be a JSON object, got "
            f"{type(manifest).__name__}")
    problems: list[str] = []

    for unknown in sorted(k for k in manifest if k not in REQUIRED_SECTIONS):
        problems.append(f"unknown section '{unknown}' (sections are exactly "
                        f"{sorted(REQUIRED_SECTIONS)})")

    for section in sorted(REQUIRED_SECTIONS):
        if section not in manifest:
            problems.append(f"{section} (section missing)")
            continue
        body = manifest[section]
        if not isinstance(body, dict):
            problems.append(f"{section} (must be a mapping, got "
                            f"{type(body).__name__})")
            continue
        wanted = set(REQUIRED_SECTIONS[section])
        for unknown in sorted(k for k in body if k not in wanted):
            problems.append(f"unknown field '{section}.{unknown}'")
        for field in sorted(REQUIRED_SECTIONS[section]):
            if field == "proxies":
                continue  # governed by the nature rule below
            if field not in body:
                problems.append(f"{section}.{field} (missing)")
            elif _is_empty(body[field]):
                problems.append(f"{section}.{field} (present but empty)")

    objective = manifest.get("objective")
    if isinstance(objective, dict):
        problems.extend(_objective_problems(objective))

    if problems:
        raise ManifestError(
            "campaign manifest refused, nothing was measured: "
            + "; ".join(problems))
    return manifest


def _objective_problems(objective: dict) -> list[str]:
    """The proxy discipline, checked on the objective section alone.

    Returns problem strings; empty list means the section is consistent.
    """
    problems: list[str] = []
    nature = objective.get("nature")
    if nature is not None and nature not in OBJECTIVE_NATURES:
        problems.append(
            f"objective.nature must be one of {list(OBJECTIVE_NATURES)}, "
            f"got {nature!r}")
    if "proxies" not in objective:
        problems.append("objective.proxies (missing)")
    elif not isinstance(objective["proxies"], list):
        problems.append("objective.proxies (must be a list)")
    elif nature == "proxy":
        if not objective["proxies"]:
            problems.append(
                "objective.proxies (objective.nature is 'proxy': the "
                "formula stands in for a quantity the campaign does not "
                "measure, so every proxy must be declared here, naming "
                "what it stands in for)")
        for i, entry in enumerate(objective["proxies"]):
            if not isinstance(entry, dict):
                problems.append(f"objective.proxies[{i}] (must name what "
                                f"it stands in for: {{\"proxy\": ..., "
                                f"\"stands_in_for\": ...}})")
            elif _is_empty(entry.get("stands_in_for")):
                problems.append(
                    f"objective.proxies[{i}].stands_in_for (missing: an "
                    f"orbital gap is not an absorption measurement -- say "
                    f"in the manifest what it stands in for)")
    elif nature == "measured" and objective["proxies"]:
        problems.append(
            "objective.proxies (objective.nature is 'measured': a formula "
            "the campaign measures directly declares no proxies -- or the "
            "nature is wrong and should be 'proxy')")
    direction = objective.get("direction")
    if isinstance(direction, str) and direction and \
            direction not in _DIRECTIONS:
        problems.append(f"objective.direction must be one of "
                        f"{list(_DIRECTIONS)}, got {direction!r}")
    return problems


def manifest_hash(manifest: dict) -> str:
    """The manifest's digest over its CANONICAL JSON form, as hex.

    Sorted keys and tight separators mean the digest is a function of the
    declared content only: indenting the file, reordering its keys or
    moving a comment-free line breaks nothing, while changing any value
    flips the digest. NaN/Infinity refuse: they survive no reviewer.
    """
    canonical = json.dumps(manifest, sort_keys=True, ensure_ascii=False,
                           separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(canonical.encode("utf-8")).hexdigest()


def changed_fields(before: dict, after: dict) -> list[str]:
    """Dotted paths where *before* and *after* differ, sorted, topmost only.

    A section that differs wholly is named once (``"budget"``), a single
    field that differs is named precisely (``"budget.total_timeouts"``).
    This is the "which field changed" answer the refusal carries; it is
    computed from the two parsed manifests, not from a diff of prose.
    """
    out: list[str] = []

    def walk(a, b, prefix: str) -> None:
        if isinstance(a, dict) and isinstance(b, dict):
            for key in sorted(set(a) | set(b)):
                path = f"{prefix}{key}"
                if key not in a or key not in b:
                    out.append(path)
                elif a[key] != b[key]:
                    walk(a[key], b[key], path + ".")
            return
        out.append(prefix.rstrip("."))

    if before == after:
        return out
    walk(before, after, "")
    return out


def manifest_from_file(path: Path) -> dict:
    """Read and JSON-parse a manifest file; a corrupt file is a refusal.

    Fail closed: an unreadable or unparsable manifest stops the run with
    the reason, it never counts as "no manifest given".
    """
    try:
        text = Path(path).read_text(encoding="utf-8")
    except OSError as exc:
        raise ManifestError(f"campaign manifest cannot be read "
                            f"({path}): {exc}") from exc
    try:
        return json.loads(text)
    except ValueError as exc:
        raise ManifestError(f"campaign manifest is not valid JSON "
                            f"({path}): {exc}") from exc


def freeze_manifest(out_dir: Path, manifest: dict, digest: str) -> Path:
    """Write (or verify) the freeze file in *out_dir* before any measurement.

    First run into the directory: ``campaign_freeze.json`` is written with
    the full manifest and its digest, BEFORE the caller starts measuring --
    so a crash mid-campaign still leaves the frozen declaration on disk.
    Later run: the stored digest is checked against *digest* and, on a
    mismatch, the refusal names the changed fields. Returns the freeze
    path; a corrupt freeze file refuses rather than being overwritten.
    """
    path = Path(out_dir) / FREEZE_NAME
    if path.exists():
        try:
            stored = json.loads(path.read_text(encoding="utf-8"))
        except (OSError, ValueError) as exc:
            raise ManifestError(
                f"the campaign freeze file {path} cannot be read and "
                f"cannot be trusted or overwritten: {exc}") from exc
        recorded = stored.get("manifest_hash") \
            if isinstance(stored, dict) else None
        if recorded != digest:
            raise ManifestError(_mismatch_message(digest, recorded, stored,
                                                  manifest))
        return path
    payload = {"schema_version": SCHEMA_VERSION,
               "manifest": manifest, "manifest_hash": digest}
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(json.dumps(payload, indent=2, sort_keys=True) + "\n",
                    encoding="utf-8")
    return path


def check_existing_record(out_dir: Path, manifest: dict,
                          digest: str) -> None:
    """Refuse to overwrite a run record the manifest cannot vouch for.

    * No ``run.json`` yet -- nothing to check.
    * A record without ``campaign_manifest_hash`` -- it was written without
      the manifest discipline; overwriting it would erase evidence the
      campaign cannot attest to, so it refuses.
    * A record with a different hash -- refusal naming the changed fields.
    * A record with the same hash -- the run is reproducible and rewrites
      the same bytes; allowed.
    """
    record_path = Path(out_dir) / "run.json"
    if not record_path.is_file():
        return
    try:
        data = json.loads(record_path.read_text(encoding="utf-8"))
    except (OSError, ValueError) as exc:
        raise ManifestError(
            f"the existing run record {record_path} cannot be read, so "
            f"the campaign cannot check it and refuses to overwrite it: "
            f"{exc}") from exc
    recorded = data.get("campaign_manifest_hash") \
        if isinstance(data, dict) else None
    if recorded is None:
        raise ManifestError(
            f"the existing run record {record_path} carries no "
            f"campaign_manifest_hash: it was written without this "
            f"manifest discipline and the campaign refuses to overwrite "
            f"a record it cannot attest to")
    if recorded != digest:
        raise ManifestError(_mismatch_message(digest, recorded, data,
                                              manifest))


def declared_run(manifest: dict) -> dict:
    """What the manifest declares the run must use: seeds and operators.

    The declaration drives the run instead of standing beside it.
    ``comparison.initial_candidates`` are the molecules the search starts
    from and ``comparison.operators`` are the edits it may make. Measured
    before this existed: a manifest declaring xTB measurements and two
    operators accompanied a run that scored QED from four hard-coded seeds,
    and the record attested to that manifest anyway.
    """
    comparison = manifest.get("comparison") or {}
    return {
        "seeds": [str(s) for s in (comparison.get("initial_candidates") or [])],
        "operators": [str(o) for o in (comparison.get("operators") or [])],
    }


def _word_tuple(value) -> tuple:
    """Declared words as single lower-case tokens, or () for anything else.

    A declaration that is not a sequence of strings is not read as words:
    ``None`` crashed the check and a bare ``"qed"`` was taken apart into
    three letters, which then refused the honest formula. A declared word
    that is itself several tokens ("homo_lumo_gap") is split, because the
    formula is compared token by token and the whole phrase would never
    match one.
    """
    if isinstance(value, (str, bytes)):
        return ()
    if not isinstance(value, (tuple, list)):
        # A set has no order, so the refusal text would differ between
        # interpreters; a generator would be consumed once. Only an
        # ordered sequence is read.
        return ()
    out: list[str] = []
    for item in value:
        if not isinstance(item, str):
            return ()
        out.extend(w for w in re.split(r"[^a-z0-9]+", item.lower()) if w)
    return tuple(out)


#: The words that say a formula names a DISTANCE rather than the quantity
#: itself. An oracle may name its own with ``distance_words``.
_DISTANCE_WORDS = ("abs", "distance", "deviation", "penalty", "penalised",
                   "penalized")


def _oracle_declaration(oracle: str) -> dict:
    """What the named oracle says a manifest about it must declare.

    ``quantity`` the formula must name, ``method`` the
    ``measurement.method_version`` must name, ``distance`` whether the
    oracle returns a distance to a target rather than the quantity
    itself (with ``distance_words``, one of which the formula must then
    name), and ``source``:

    * ``"declared"`` -- the oracle said it;
    * ``"unreadable"`` -- it is registered but its declaration cannot be
      read (``quantity_words`` is not an ordered sequence of strings), so
      the words are read off the name;
    * ``"unknown"`` -- no oracle of that name is registered here (a
      plug-in, or an environment without the chemistry stack), so the
      words are read off the name.

    Reading them off the name is a guess -- last word the quantity, the
    rest the method -- right for "qed" and "xtb_gap", wrong for a name
    spelled the other way round, and the refusal says which case it is.
    ``case_mismatch`` names the registered spelling when the name differs
    from it only in case: the engine resolves oracle names exactly, so
    certifying such a name would certify a run that cannot start.
    """
    words = [w for w in re.split(r"[^a-z0-9]+", str(oracle).lower()) if w]
    guessed = {"quantity": tuple(words[-1:]), "method": tuple(words[:-1]),
               "distance": False, "distance_words": (),
               "source": "unknown", "case_mismatch": None}
    try:
        from . import oracles as _shipped  # noqa: F401  (registers them)
        from .registry import ORACLES
    except Exception:
        return guessed
    name = str(oracle)
    cls = ORACLES.get(name)
    if cls is None:
        guessed["case_mismatch"] = next(
            (known for known in sorted(ORACLES)
             if known.lower() == name.lower()), None)
        return guessed
    quantity = _word_tuple(getattr(cls, "quantity_words", ()))
    if not quantity:
        guessed["source"] = "unreadable"
        return guessed
    declared_distance = _word_tuple(getattr(cls, "distance_words", ()))
    return {"quantity": quantity,
            "method": _word_tuple(getattr(cls, "method_words", ())),
            "distance": bool(getattr(cls, "objective_is_a_distance", False)),
            "distance_words": declared_distance or _DISTANCE_WORDS,
            "source": "declared", "case_mismatch": None}


def _leading_sign(formula: str, head_words) -> tuple[bool, bool]:
    """(negated, the formula starts with one of *head_words*).

    Only the LEADING sign run and the first name are read: for a distance
    objective the engine keeps the highest score, so "-abs(logp - 2.0)"
    is maximised and "abs(logp - 2.0)" minimised, and the pair can be
    judged as long as the expression starts with the distance itself. A
    formula that starts with something else ("1 - abs(logp - 2)") is not
    judged, because the leading sign then says nothing about the whole.
    """
    text = str(formula).strip()
    signs = 0
    while text[:1] in ("-", "+", "("):
        if text[0] == "-":
            signs += 1
        text = text[1:].strip()
    match = re.match(r"[A-Za-z0-9_.]+", text)
    head = [w for w in re.split(r"[^a-z0-9]+", (match.group(0).lower()
                                                if match else "")) if w]
    return (signs % 2 == 1, bool(head) and head[0] in tuple(head_words))


def _signed_quantity(formula: str) -> tuple[bool, bool]:
    """Whether *formula* is a signed quantity, and whether it is negated.

    Returns ``(negated, judgeable)``. Judgeable means the formula is one
    name with an optional run of signs and matching wrapping parentheses
    around it -- "qed", "-qed", "-(-qed)", "(homo_lumo_gap_eV)". For
    those the sign is the parity of the minus signs, so a folded double
    negation is the quantity itself.

    Anything else is NOT judged: "-(-qed)**2" opens a parenthesis that
    does not wrap the whole expression, and reading its leading signs
    called it the quantity itself -- maximising a non-negative QED
    minimises that square, so the honest ``minimize`` was refused. The
    check does not parse arithmetic, and a formula it cannot read as a
    signed quantity gets no direction verdict rather than a wrong one.
    """
    text = str(formula).strip()
    signs = 0
    depth = 0
    while text[:1] in ("-", "+", "("):
        if text[0] == "-":
            signs += 1
        elif text[0] == "(":
            depth += 1
        text = text[1:].strip()
    closes = 0
    while text[-1:] == ")":
        closes += 1
        text = text[:-1].strip()
    if closes != depth or not re.fullmatch(r"[A-Za-z0-9_.]+", text):
        return (False, False)
    return (signs % 2 == 1, True)


def run_mismatches(manifest: dict, *, rng_seed: int, oracle: str,
                   operators: Sequence[str] | None) -> list[str]:
    """Every way a command line contradicts its manifest, named by field.

    Checked here, because a reader can check each one mechanically:

    * ``comparison.random_seeds`` -- the run's ``--seed`` must be one of
      the declared seeds: a campaign that declares three and is run on a
      fourth is a different experiment.
    * ``comparison.operators`` -- every operator the command line asks for
      must be declared.
    * ``chemical_domain.seed_structure`` -- must be among
      ``comparison.initial_candidates``, the molecules the run starts from.
    * ``objective.formula`` -- it must name the measurement the oracle
      performs. The ORACLE declares which words that is: its
      ``quantity_words`` have to appear in the formula itself, and its
      ``method_words`` in ``measurement.method_version`` -- the field
      that names the instrument. Accepting a method word in either field
      left the instrument unchecked: a formula of ``rdkit_qed`` satisfied
      ``rdkit`` and the method version was free to name xTB. ``--oracle qed`` under a formula of
      ``-homo_lumo_gap_ev`` is refused even when
      ``measurement.method_version`` says ``rdkit-2025.03/qed``, because
      the declared objective is then a different measurement from the one
      the run optimised; ``--oracle xtb_gap`` under method
      ``xtb-6.7.1/gfn2`` and formula ``homo_lumo_gap_eV`` is accepted,
      because there ``xtb`` names the method and ``gap`` the quantity --
      while the same oracle under method ``gap-v1`` and formula
      ``xtb_total_energy`` is refused, because nothing then declares the
      gap. Words are matched whole: ``gapless_total_energy`` does not
      name the gap.
    * Whether the oracle returns the quantity or a DISTANCE to a target.
      ``penalised_logp`` returns ``-|logP - 2.0|``, so a formula that
      names only the quantity -- ``logp``, ``logp + 0``, ``1.0*logp`` --
      declares an objective the run did not have. The formula has to
      name the distance too, by one of the oracle's ``distance_words``,
      and the direction is then judged against the leading sign: the
      engine keeps the highest score, so the NEGATIVE distance is
      maximised and the distance itself minimised.
    * The SIGN and the DIRECTION of that formula together -- the engine
      keeps the highest score the oracle returns, so the pair must read as
      "maximise the quantity as written": ``maximize`` on ``qed`` or
      ``minimize`` on ``-qed``. ``minimize`` on ``qed`` declares a run that
      searched for the WORST molecule it measured.

    NOT checked, and deliberately not pretended: the prose declarations
    (pruning rule, aggregation rule, audit protocol) have no
    machine-readable counterpart in a run record, and the budget section
    declares its accounting in words rather than a number, so ``--budget``
    cannot be bound to it. Those fields still need a reader.
    """
    problems: list[str] = []
    comparison = manifest.get("comparison") or {}
    domain = manifest.get("chemical_domain") or {}
    measurement = manifest.get("measurement") or {}
    objective = manifest.get("objective") or {}

    seeds_declared = [s for s in (comparison.get("random_seeds") or [])
                      if isinstance(s, int) and not isinstance(s, bool)]
    if rng_seed not in seeds_declared:
        problems.append(
            f"comparison.random_seeds declares {seeds_declared} and the run "
            f"was started with --seed {rng_seed}")

    declared_operators = [str(o) for o in (comparison.get("operators") or [])]
    for name in operators or []:
        if str(name) not in declared_operators:
            problems.append(
                f"comparison.operators does not declare {str(name)!r} "
                f"(declared: {declared_operators})")

    structure = domain.get("seed_structure")
    structures = ([structure] if isinstance(structure, str)
                  else list(structure or []))
    starting = declared_run(manifest)["seeds"]
    for smiles in structures:
        if str(smiles) not in starting:
            problems.append(
                f"chemical_domain.seed_structure {str(smiles)!r} is not among "
                f"comparison.initial_candidates {starting}")

    # The formula alone has to name the measured quantity. Reading the two
    # fields as one string let a manifest name the oracle in
    # measurement.method_version ("rdkit-2025.03/qed") while
    # objective.formula declared a different measurement entirely
    # ("-homo_lumo_gap_ev"): the words were all present somewhere, so the
    # check passed and the record kept a declaration the run never
    # followed. method_version may name the METHOD (xtb-6.7.1/gfn2 is a
    # legitimate value for a gap oracle); the formula names the quantity.
    formula_value = objective.get("formula", "")
    method_value = measurement.get("method_version", "")
    # Both are text, and a value that is not text is refused rather than
    # coerced: str() on a mapping made its KEYS the declared words, so
    # {"qed": "whatever"} named the measurement and a method version of
    # {"tool": "xtb"} named the method.
    readable = (isinstance(formula_value, str)
                and isinstance(method_value, str))
    if not readable:
        problems.append(
            f"objective.formula {formula_value!r} and "
            f"measurement.method_version {method_value!r} must both be "
            f"text; a manifest that declares them any other way declares "
            f"nothing this check can read")
    formula = formula_value if isinstance(formula_value, str) else ""
    named = formula.lower()
    method = method_value.lower() if isinstance(method_value, str) else ""
    # Which word has to appear WHERE: the oracle declares its quantity
    # words, which must appear in the formula -- the field that says what
    # was optimised -- and its method words, which may appear in
    # measurement.method_version instead, but in one of the two they must
    # appear. For an oracle this package does not know the words are read
    # off the name (last word the quantity, the rest the method), which
    # is a guess and is recorded as one in _declared_formula_words.
    # Matching is by WORD, not by substring: "gapless_total_energy"
    # contains the letters of "gap" and names a different measurement.
    declaration = _oracle_declaration(oracle)
    quantity_words = declaration["quantity"]
    method_words = declaration["method"]
    if declaration["case_mismatch"]:
        problems.append(
            f"--oracle {oracle!r} is not a registered oracle name: the "
            f"engine resolves them exactly and would refuse it; the "
            f"registered spelling is {declaration['case_mismatch']!r}")
    from_the_name = {
        "declared": "",
        "unreadable": (", read off the oracle name because that oracle's "
                       "own declaration cannot be read"),
        "unknown": (", read off the oracle name because this package does "
                    "not know that oracle"),
    }[declaration["source"]]
    tokens = {w for w in re.split(r"[^a-z0-9]+", named) if w}
    method_tokens = {w for w in re.split(r"[^a-z0-9]+", method) if w}
    # The quantity in the formula, the method words in the METHOD
    # VERSION. Accepting a method word in either field left the
    # instrument unchecked after all: --oracle qed with a formula of
    # "rdkit_qed" satisfied "rdkit" and measurement.method_version was
    # free to name xTB.
    missing = [w for w in quantity_words if w not in tokens] if readable else []
    unaccounted = ([w for w in method_words if w not in method_tokens]
                   if readable else [])
    if missing:
        problems.append(
            f"objective.formula {objective.get('formula')!r} does not name "
            f"the measurement the run performed (--oracle {oracle}"
            f"{from_the_name}): {', '.join(missing)} does not appear in it")
    if unaccounted:
        problems.append(
            f"measurement.method_version "
            f"{measurement.get('method_version')!r} does not name the "
            f"instrument --oracle {oracle} measures with"
            f"{from_the_name}: {', '.join(unaccounted)} does not appear "
            f"in it")
    # Sign and direction have to agree with what the engine does: it keeps
    # the HIGHEST oracle score, so the manifest must read as "maximise the
    # quantity as written" -- either direction maximize on the plain
    # quantity, or direction minimize on its negation. "minimize qed" and
    # "maximize -qed" both declare the opposite of the run that was
    # performed, and both passed the name check before this.
    # What this reads, exactly: a SIGNED QUANTITY, nothing more -- an
    # optional run of signs and wrapping parentheses around one name
    # ("-qed", "-(-qed)", "(gap)"). Anything else is not judged at all:
    # folding the leading signs of "-(-qed)**2" read it as the quantity
    # itself and refused the honest "minimize", because maximising a
    # non-negative QED minimises the negative square. A composite
    # objective therefore has no machine-checked direction here, stated
    # rather than implied, because a reader of this check must know which
    # declarations it can and cannot judge.
    direction = str(objective.get("direction") or "").lower()
    negated, judgeable = _signed_quantity(formula)
    if (not missing and judgeable and direction in _DIRECTIONS
            and not declaration["distance"]):
        agrees = ((direction == "maximize" and not negated)
                  or (direction == "minimize" and negated))
        if not agrees:
            problems.append(
                f"objective.direction {direction!r} and objective.formula "
                f"{formula!r} declare the opposite of the run: the engine "
                f"keeps the HIGHEST score --oracle {oracle} returns, which "
                f"is 'maximize' on the quantity or 'minimize' on its "
                f"negation")
    # An oracle that returns a DISTANCE to a target does not return the
    # quantity its name contains: penalised_logp returns -|logP - 2.0|,
    # so a formula of "logp" -- or "logp + 0", or "1.0*logp" -- declares
    # an objective the run never had, and the name check alone blessed it
    # because the formula does name logP. The formula has to NAME the
    # distance, by one of the words the oracle declares for it.
    if readable and declaration["distance"] and not missing:
        distance_words = declaration["distance_words"]
        if not (set(distance_words) & tokens):
            problems.append(
                f"objective.formula {formula!r} names the quantity but not "
                f"the distance, and --oracle {oracle} returns the DISTANCE "
                f"of {', '.join(quantity_words)} to a target: the formula "
                f"has to name it (one of {', '.join(distance_words)}), as "
                f"in -abs(logp - 2.0)")
        else:
            # The engine keeps the HIGHEST score, so the NEGATIVE distance
            # is maximised and the distance itself minimised. Judged only
            # when the formula starts with the distance or the quantity:
            # otherwise its leading sign says nothing about the whole.
            lead_negated, starts_there = _leading_sign(
                formula, tuple(distance_words) + tuple(quantity_words))
            if starts_there and direction in _DIRECTIONS:
                agrees = ((direction == "maximize" and lead_negated)
                          or (direction == "minimize" and not lead_negated))
                if not agrees:
                    problems.append(
                        f"objective.direction {direction!r} and "
                        f"objective.formula {formula!r} declare the "
                        f"opposite of the run: the engine keeps the HIGHEST "
                        f"score --oracle {oracle} returns, so the NEGATIVE "
                        f"distance is maximised and the distance itself "
                        f"minimised")
    return problems

def _mismatch_message(digest: str, recorded, stored, live: dict) -> str:
    """The refusal text: hash mismatch plus the fields that moved.

    The changed-field list compares the manifest stored alongside the
    recorded hash (the freeze file keeps ``manifest``, the run record
    keeps ``campaign_manifest``) against the LIVE manifest being refused,
    so the person sees WHICH field was edited, not just "hash differs".
    When the stored side carries no manifest copy the refusal still
    stands, without names -- it never passes.
    """
    message = (f"campaign manifest refused: its hash ({digest}) does not "
               f"match the hash recorded for this campaign "
               f"({recorded!r}) -- the manifest was changed after the "
               f"record was written")
    if isinstance(stored, dict):
        stored_manifest = stored.get("manifest") \
            if "manifest" in stored else stored.get("campaign_manifest")
        if isinstance(stored_manifest, dict):
            fields = changed_fields(stored_manifest, live)
            if fields:
                message += "; fields changed since the record: " + \
                    ", ".join(fields)
    return message
