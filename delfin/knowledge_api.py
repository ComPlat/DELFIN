"""Read-only knowledge tools: the curated DELFIN feature explainer, ORCA
keyword and coverage lookup, and on-demand PDF reading.

Moved verbatim out of ``delfin/api.py``; every statement below is the original
text. ``delfin.api`` re-exports each of these names, so every import path that
predates the move still resolves to the object defined here.

Why this section: it reads nothing from the rest of ``delfin.api`` (only
builtins) and nothing else in that module reads what it defines, so the move
needs no import back and cannot form a cycle. The functions delegate to
``delfin.orca_knowledge`` and ``delfin.doc_server`` for their substance; this
module holds the argument handling, the curated knowledge table and the
result shapes the agent tools answer with.
"""
from __future__ import annotations


# ---------------------------------------------------------------------------
# DELFIN-feature explainer (curated knowledge base of DELFIN's own concepts)
# ---------------------------------------------------------------------------

_DELFIN_FEATURES: dict[str, dict] = {
    # CONTROL.txt keys
    "control": {
        "category": "config",
        "summary": (
            "DELFIN's master configuration file. Plain key=value lines "
            "drive every workflow — functional, basis, charge, "
            "multiplicity, solvent, redox steps, etc."
        ),
        "see_also": [
            "delfin/utils.py", "delfin/common/control_validator.py",
            "delfin/dashboard/constants.py",
        ],
    },
    "control_keys": {
        "category": "config",
        "summary": (
            "Common keys: functional, main_basisset, metal_basisset, "
            "aux_jk, disp_corr, solvent, solvation_model, freq_type, "
            "geom_opt, charge, multiplicity, PAL, maxcore, "
            "redox_steps, parallel_workflows. Relativistic variants "
            "carry a `_rel` suffix (main_basisset_rel etc.) and only "
            "fire when `relativity` is set (ZORA, IORA, DKH, DKH1, X2C, "
            "DLU-X2C)."
        ),
        "see_also": ["delfin/common/control_validator.py"],
    },
    "relativistic_methods": {
        "category": "methodology",
        "summary": (
            "Every scalar-relativistic Hamiltonian of ORCA 6.1.1: ZORA "
            "and IORA (regular approximations; IORA runs on the ZORA "
            "bases, ORCA has no IORA-contracted sets), DKH (= DKH2) and "
            "DKH1 (Douglas-Kroll-Hess), X2C and DLU-X2C (exact two-"
            "component; ORCA's recommended Hamiltonian). When "
            "`relativity` is set, the `*_rel` keys select the basis "
            "sets: ZORA-def2-* / SARC-ZORA-* / SARC/J for ZORA and IORA, "
            "DKH-def2-* / SARC-DKH-* / SARC/J for DKH, x2c-*all / x2c/J "
            "for X2C. A *_rel key left at the template follows the "
            "Hamiltonian (relativity_basis=auto). def2/J is fitted for "
            "ECP cores and wrong with all-electron heavy atoms under any "
            "Hamiltonian (about 190 Eh in the RI-J energy). The non-rel "
            "keys stay as-is."
        ),
        "see_also": ["delfin/utils.py"],
    },
    # Workflow concepts
    "pipeline": {
        "category": "workflow",
        "summary": (
            "DELFIN's main pipeline runs the full QM-chemistry workflow "
            "for one CONTROL.txt: prepare geometry → optimize → "
            "frequencies → optional redox / solvation steps → property "
            "extraction. Driven by `delfin run` or `pipeline_run` MCP "
            "tool. Stages can run in parallel via `parallel_workflows`."
        ),
        "see_also": ["delfin/cli.py", "delfin/runtime_setup.py"],
    },
    "smart_recalc": {
        "category": "workflow",
        "summary": (
            "Re-submit an existing job with only resource overrides "
            "changed (PAL, maxcore, time-limit, basis swap). The "
            "Smart-Recalc panel auto-loads CONTROL.txt into an editor "
            "so you make a targeted edit (`/ui calc-editor replace "
            "PAL=40 PAL=12`) and click `calc-override-btn`. Faster "
            "than a from-scratch recalc; reuses .gbw and .opt when "
            "available."
        ),
        "see_also": [
            "delfin/dashboard/tab_calculations_browser.py",
            "delfin/orca_recovery.py",
        ],
    },
    "occupier": {
        "category": "module",
        "summary": (
            "Spin/occupation-state explorer: enumerates plausible "
            "(charge, multiplicity, occupation) combinations for "
            "open-shell metal complexes, runs each as a sub-job, and "
            "ranks by SCF + geometry quality. Drives the "
            "OCCUPIER_FOB job tree under each calc folder. Triggered "
            "by `OCCUPIER=auto` in CONTROL or via the typed "
            "build_mult/co2_species_delta override."
        ),
        "see_also": [
            "delfin/occupier.py", "delfin/occupier_flat_extraction.py",
        ],
    },
    "guppy": {
        "category": "module",
        "summary": (
            "GUPPY = generative ULFP/structure sampling. Generates "
            "diverse 3D conformers + spin states for SMILES input "
            "before the QM stages, using deterministic seed schedules "
            "(env-var DELFIN_GUPPY_SEEDS) plus optional ML-potential "
            "rescoring. Used as the front-end for SMILES → 3D in the "
            "ORCA Builder and batch flows."
        ),
        "see_also": [
            "delfin/guppy_sampling.py",
        ],
    },
    "csp": {
        "category": "module",
        "summary": (
            "Crystal Structure Prediction via Genarris. Generates "
            "candidate periodic structures from a molecular input. "
            "Triggered by `csp` workflow in CONTROL or `csp_check` "
            "MCP tool to verify Genarris availability."
        ),
        "see_also": ["delfin/csp_tools/"],
    },
    "mlp": {
        "category": "module",
        "summary": (
            "Machine-learning potentials for fast geometry pre-relax: "
            "TorchANI, AIMNet2, MACE backends. Used to cheap-relax "
            "before the expensive DFT step, especially in batch "
            "screening. Available via `mlp_check` MCP tool."
        ),
        "see_also": ["delfin/mlp_tools/"],
    },
    # Modes
    "modes": {
        "category": "agent",
        "summary": (
            "Agent operating modes: dashboard (UI-control, restricted "
            "tools), solo (full code access), quick (lightweight "
            "pipeline), reviewed (with critic), tdd (test-first), "
            "cluster (multi-system), full (everything). Set via "
            "`/mode <name>` slash command or the Mode dropdown."
        ),
        "see_also": ["delfin/agent/pack/agents/"],
    },
    "permissions": {
        "category": "agent",
        "summary": (
            "Four permission profiles: plan (read-only everywhere), "
            "ask_all (confirm every change, default), repo_free "
            "(repo edits free, calc asks), all_free (full mutation "
            "rights, archive stays read-only). Set via `/perms` slash."
        ),
        "see_also": ["delfin/dashboard/tab_agent.py"],
    },
    # Other concepts
    "co2": {
        "category": "workflow",
        "summary": (
            "CO2 Coordinator: aligns the complex, places CO2 on the metal "
            "(place_co2_general: axis, side-on/end-on, optional direction "
            "search), scans the orientation at a fixed distance (single "
            "points) and then relaxes the distance (OPT), keeping the "
            "lowest-energy binding mode. Two CONTROL keys switch it: "
            "`co2_coordination` (default off; on/yes/true/1) and "
            "`co2_species_delta` (integer, which oxidation/reduction "
            "species the CO2 is placed on). Two entry paths: a submit "
            "with the key on runs the DELFIN pipeline, then chain_setup "
            "builds CO2_coordination/ from its outputs, then `delfin co2` "
            "runs there (mode delfin-co2-chain); a recalc with the key "
            "on re-runs it via _run_co2_recalc_if_enabled. With the key "
            "off every gate returns early: no CO2_coordination/ folder, "
            "no scan, and an override cascade leaves an old folder alone. "
            "The `co2` MCP tool only dispatches `delfin co2`; the "
            "mechanics live in CO2_Coordinator6.main()."
        ),
        "see_also": [
            "delfin/co2/CO2_Coordinator6.py (main: align_complex, "
            "place_co2_general, orientation_scan_at_fixed_distance, "
            "distance scan; write_default_files for its own CONTROL)",
            "delfin/co2/chain_setup.py (setup_co2_from_delfin, "
            "species_delta_to_name)",
            "delfin/cli.py (_run_co2_recalc_if_enabled; the override "
            "cascade guarded by co2_coordination)",
            "delfin/dashboard/tab_submit.py (delfin-co2-chain submit mode)",
            "delfin/define.py (co2_coordination=off, co2_species_delta=0)",
        ],
    },
    "tadf_xtb": {
        "category": "workflow",
        "summary": (
            "TADF (thermally activated delayed fluorescence) workflow "
            "via xTB. Computes S0/S1/T1 energies, ΔEST, oscillator "
            "strength, and relevant kinetics. Faster than full DFT "
            "TDDFT; useful for screening dye candidates."
        ),
        "see_also": ["delfin/cli.py (tadf-xtb subcommand)"],
    },
    "hyperpol": {
        "category": "workflow",
        "summary": (
            "Hyperpolarizability (β, γ) workflow: ORCA-driven "
            "calculation of nonlinear-optical properties for "
            "chromophores. Reads orca.out for β-tensor components "
            "(beta_zzz etc.) and aggregates into DELFIN_Data.json."
        ),
        "see_also": ["delfin/cli.py (hyperpol subcommand)"],
    },
    "outcomes": {
        "category": "agent",
        "summary": (
            "Persistent log of every agent turn: outcome_history.jsonl "
            "in ~/.delfin/. Each entry has provider, model, mode, "
            "verdict (PASS/FAIL/PARTIAL, computed via heuristics on "
            "denied-commands + give-up phrases + QUESTION tag), "
            "cost_usd_delta (per-turn spend), retries, denied_commands. "
            "Activity tab visualises this history."
        ),
        "see_also": ["delfin/agent/outcome_tracker.py"],
    },
    "session_boot": {
        "category": "agent",
        "summary": (
            "Every fresh dashboard session injects a one-shot "
            "[Session boot context] block on the first send: last 5 "
            "outcomes, active SLURM jobs, recent commits, branch, "
            "active calc folder. Lets the agent answer 'where are we?'"
            " without spending tool calls."
        ),
        "see_also": [
            "delfin/dashboard/tab_agent.py "
            "(_build_dashboard_session_boot)",
        ],
    },
    "live_state": {
        "category": "agent",
        "summary": (
            "Per-turn snapshot in the system prompt's `--- Live state "
            "---` section: current CONTROL, ORCA-Builder values, "
            "active calc folder, workspace files, recent jobs, "
            "permissions. Updated each send so the agent is always "
            "aware of UI state without round-trips. Lives in the "
            "system prompt (cache-friendly), not user messages."
        ),
        "see_also": [
            "delfin/dashboard/tab_agent.py (_build_dashboard_context)",
            "delfin/agent/engine.py (set_live_state)",
        ],
    },
}


def list_delfin_features(category: str = "") -> list[dict]:
    """Return the catalog of DELFIN concept entries, optionally filtered.

    Each entry: {name, category, summary}. Use this BEFORE describe_-
    delfin_feature to find the right name for a concept the user
    asked about.
    """
    cat = (category or "").strip().lower()
    out = []
    for name, info in sorted(_DELFIN_FEATURES.items()):
        if cat and info["category"].lower() != cat:
            continue
        out.append({
            "name": name,
            "category": info["category"],
            "summary": info["summary"][:140],
        })
    return out


# ---------------------------------------------------------------------------
# ORCA knowledge on demand (wave14/w04 RULE 1)
# ---------------------------------------------------------------------------


def orca_explain(word: str) -> dict:
    """Explain one ORCA keyword/block option from the shipped knowledge.

    Use when an ORCA input must mention a keyword and its meaning,
    requirements or manual section is not already known. Answers come
    from ``delfin/orca_knowledge`` (the keyword dictionary and the
    verified knowledge cards); nothing is run. Unknown words return
    ``found: false`` plus near-miss suggestions, not an error.

    Args:
        word: ORCA simple-input keyword, alias or block option,
            case-blind (e.g. ``TightSCF``, ``3conv``, ``NoSplitRIJ``).
    """
    from delfin.orca_knowledge.dictionary import explain as _dict_explain
    from delfin.orca_knowledge.dictionary import records as _records

    if not isinstance(word, str) or not word.strip():
        return {"found": False, "error": "no keyword given"}
    record = _dict_explain(word.strip())
    if record is None:
        query = word.strip().lower()
        scored = []
        for rec in _records():
            for key in {rec.get("keyword"), *rec.get("aliases", [])}:
                if isinstance(key, str) and key:
                    k = key.lower()
                    scored.append((_prefix_score(query, k), -len(k), k, rec))
        scored.sort(key=lambda t: (-t[0], t[1], t[2]))
        suggestions = []
        for prefix, _neglen, _k, rec in scored[:5]:
            if prefix > 0 and rec["keyword"] not in suggestions:
                suggestions.append(rec["keyword"])
        return {
            "found": False,
            "word": word.strip(),
            "suggestions": suggestions,
        }
    return {
        "found": True,
        "id": record.get("id"),
        "keyword": record.get("keyword"),
        "aliases": list(record.get("aliases") or []),
        "category": record.get("category"),
        "purpose": record.get("purpose") or "",
        "requires": record.get("requires"),
        "excludes": record.get("excludes"),
        "pairs_with": record.get("pairs_with"),
        "defaults": record.get("defaults"),
        "typical_use": record.get("typical_use"),
        "opi": record.get("opi"),
        "note": record.get("note"),
        "status": record.get("status"),
        "manual": dict(record.get("manual") or {}),
    }


def _prefix_score(query: str, candidate: str) -> int:
    """Longest common prefix length of query and candidate, capped at 3."""
    n = 0
    for a, b in zip(query, candidate):
        if a != b:
            break
        n += 1
        if n >= 3:
            break
    return n


def orca_check_input(calc_description: str) -> dict:
    """Check a described ORCA calculation against the knowledge cards.

    Use before writing or submitting an ORCA input: the verified
    knowledge cards (``delfin/orca_knowledge``) are matched against the
    description. Cards whose executable ``check`` applies and fails come
    back as ``findings`` (severity, statement, sources, detail); the
    remaining relevant cards for the described method/job come back as
    ``relevant_cards`` (id, severity, statement, sources). Nothing is run.

    ``ok`` is true only when a check RAN and produced its verdict. Every
    shipped card is a v1 statement card (no executable ``applies``), so the
    card store alone cannot fail anything; the keyword dictionary is asked
    as well, because a name no manual defines is the failure a described
    calculation most often has. A description that names no keyword at all
    is refused rather than passed: ``ok: true`` on it would say
    "nothing wrong with this input" about an input nobody checked.

    Args:
        calc_description: JSON object describing the calculation, e.g.
            ``{"keywords": ["RKS", "TightSCF"], "blocks": {"scf":
            {"maxiter": 200}}, "method_family": "dft", "job": "opt",
            "charge": 0, "mult": 1, "elements": ["Fe"],
            "orca_version": "6.1.1"}``.
    """
    import json as _json

    import delfin.orca_knowledge as _ok
    from delfin.orca_knowledge.checks import applies as _applies
    from delfin.orca_knowledge.checks import findings as _findings

    try:
        calc = _json.loads(calc_description)
    except (TypeError, ValueError) as exc:
        return {"ok": False, "error": f"calc_description is not JSON: {exc}",
                "findings": [], "relevant_cards": []}
    if not isinstance(calc, dict):
        return {"ok": False,
                "error": "calc_description must be a JSON object",
                "findings": [], "relevant_cards": []}
    try:
        found = _findings(calc, _ok.cards())
    except Exception as exc:  # malformed card must not break the answer
        return {"ok": False, "error": str(exc),
                "findings": [], "relevant_cards": []}
    # The card store is v1 only, so `found` can never fail anything by
    # itself. Ask the keyword dictionary too: a name that no shipped record
    # defines (a mistyped basis set, an invented keyword) is the defect a
    # described calculation most often carries, and it used to come back as
    # `ok: true` with an empty findings list. Measured in a real run: a model
    # sent `nonexistent-basis-xyz` and `{}`, got `ok: true` twice, and wrote
    # that "a checker that passes deliberate garbage validates nothing".
    unknown = _unknown_keywords(calc)
    if unknown:
        found = list(found) + unknown
    # Audit row 9: one science-rule entry point for every path. A hand-
    # described ORCA input goes through the same 19 physics rules as an
    # agent-built spec, via the spec adapter. Findings of level "error"
    # (e.g. multiplicity < 1) make the input not-ok; warnings ride along
    # as findings so the writer sees them before spending queue time.
    from delfin.tools.science_gate import calc_description_to_spec, science_gate

    gate = science_gate(calc_description_to_spec(calc))
    for f in gate.get("findings") or []:
        if any(existing.get("id") == f"science.{f.get('rule')}" for existing in found):
            continue
        found.append({
            "id": f"science.{f.get('rule')}",
            "kind": "science_rule",
            "severity": f.get("level") or "warning",
            "statement": f.get("message") or "",
            "step": f.get("step") or "",
            "rule": f.get("rule") or "",
            "sources": [],
        })
    if gate.get("gate_error"):
        found.append({
            "id": "science.gate-unavailable",
            "kind": "science_rule",
            "severity": "error",
            "statement": gate["gate_error"],
            "sources": [],
        })
    described = bool(calc.get("keywords") or calc.get("blocks")
                     or calc.get("method_family") or calc.get("job"))
    if not described:
        return {"ok": False,
                "error": ("calc_description names no keyword, block or "
                          "method: nothing to check — pass the calculation "
                          "you intend to run"),
                "findings": found, "n_findings": len(found),
                "relevant_cards": []}
    # Cards without an executable check are statements, not findings —
    # but the ones that describe THIS calculation are exactly what the
    # model needs before writing the input, so surface them.
    relevant = []
    try:
        for card in _ok.cards():
            if card["id"] in {f["id"] for f in found}:
                continue
            if not _card_matches(card, calc):
                continue
            relevant.append({
                "id": card.get("id"),
                "severity": card.get("severity"),
                "statement": card.get("statement"),
                "sources": card.get("sources") or [],
            })
    except Exception:
        pass
    blocking = [f for f in found if str(f.get("severity")) == "error"]
    return {"ok": not blocking, "findings": found, "n_findings": len(found),
            "relevant_cards": relevant,
            "n_relevant_cards": len(relevant),
            "checked": {"keyword_dictionary": True,
                        "knowledge_cards": len(_ok.cards()),
                        "science_rules": gate.get("gate_error") is None}}


def _unknown_keywords(calc: dict) -> list:
    """Findings for every described keyword no shipped record defines.

    The dictionary holds 1,481 ORCA keywords, aliases and block options. A
    described keyword that resolves nowhere is either a typo or a name that
    does not exist, and both make the input unrunnable — so it is reported
    with severity ``error``.

    Two shapes are NOT accusations, and both were measured before this was
    written: a value that only qualifies a keyword (``CPCM(water)`` — the
    dictionary holds ``CPCM`` but no solvent names, and DELFIN's own ORCA
    inputs write the parenthesised form), and a pure number or unit
    (``5000``, ``300K``) which no record claims to define. The keyword part
    of a qualified token is what gets checked, so ``CPCM(water)`` is spelled
    ``CPCM`` before the lookup and never reported as unknown.
    """
    from delfin.orca_knowledge.dictionary import explain as _dict_explain

    findings = []
    seen = set()
    for raw in calc.get("keywords") or []:
        word = str(raw).strip()
        if not word or word in seen:
            continue
        seen.add(word)
        bare = word.split("(", 1)[0].strip() if "(" in word else word
        if not bare or bare[0].isdigit():
            continue
        if _dict_explain(bare) is not None:
            continue
        # The dictionary is not the whole of what ORCA knows. ORCA's own
        # catalog does: the pinned OPI keyword list plus the words ORCA's
        # parser was measured accepting. Manual 2.16 names STABILITY and
        # SCFSTABILITY on the simple input line, and the dictionary holds
        # only STAB/SCFSTAB -- refusing that input as "cannot run as written"
        # was a false accusation about a calculation that runs. A word
        # neither witness knows is still the mistyped or invented keyword
        # this rule exists to catch, so both are asked and only a double miss
        # is reported.
        try:
            from delfin.orca_knowledge import known_keyword as _known
        except Exception:
            _known = None
        if _known is not None and _known(bare):
            continue
        findings.append({
            "id": f"unknown-keyword.{bare.lower()}",
            "kind": "unknown_keyword",
            "severity": "error",
            "statement": (f"{bare} is not a keyword, alias or block option "
                          f"in ORCA's shipped dictionary (1,481 records): "
                          f"the input cannot run as written"),
            "keyword": bare,
            "sources": [],
        })
    return findings


def _card_matches(card: dict, calc: dict) -> bool:
    """Whether a statement card describes ``calc`` (topic/keyword match).

    Executable conditions (``applies``) are honoured by ``findings``; this
    is the descriptive match for v1 cards: a card matches when its topic
    or one of its keywords appears in the calculation description's
    method family, keywords or blocks.
    """
    from delfin.orca_knowledge.checks import applies as _applies

    if card.get("applies") and not _applies(card, calc):
        return False
    ks = {str(k).lower() for k in calc.get("keywords") or []}
    ks |= {str(v).lower() for b in (calc.get("blocks") or {}).values()
           for v in (b if isinstance(b, dict) else [b])}
    family = str(calc.get("method_family") or "").lower()
    job = str(calc.get("job") or "").lower()
    topic = str(card.get("topic") or "").lower()
    card_kws = {str(k).lower() for k in card.get("keywords") or []}
    if card_kws and (card_kws & ks):
        return True
    if topic and (topic == family or topic == job):
        return True
    # topic-to-method-family synonyms the manual itself uses
    synonyms = {
        "tddft": ("tddft", "esd", "excited-states"),
        "esd": ("esd", "tddft"),
        "scf": ("scf", "dft", "hf"),
        "optimization": ("opt",),
        "transition-state": ("ts", "neb", "irc"),
        "frequencies": ("freq",),
        "solvation": ("solv",),
        "ri": ("ri",),
        "parallel": ("par",),
    }
    if topic in synonyms and family in synonyms[topic]:
        return True
    return False


def workflow_candidates(task_text: str, available=None) -> list:
    """Rank DELFIN's existing workflows against a calculation request.

    Rule: an existing workflow first; extend it when it lacks a step;
    compose from the ORCA building blocks only when nothing fits. This
    tool is the deterministic (no model call) first step: it returns the
    ranked candidates, each with the reason it matched and the CONTROL
    keys to set. An empty list means nothing fits — extend or compose.

    Args:
        task_text: the request as the chemist phrases it, e.g.
            ``redox potential of this Fe complex``.
        available: optional list of workflow names to rank among
            (default: everything registered).
    """
    from delfin.tools.workflow_candidates import workflow_candidates as _rank

    return _rank(task_text, available)


def explain_delfin_feature(name: str) -> dict:
    """Return a curated explanation of one DELFIN feature/concept.

    Use when the user asks "wie funktioniert X in DELFIN?" / "was
    macht OCCUPIER?" / "was sind die Modi?". The returned dict has:

    - ``name``, ``category``, ``summary`` (full prose)
    - ``see_also``: list of source-file pointers if you want to dig
      deeper (Read tool).

    Unknown name → returns hint with the available concept names so
    the agent can self-correct.

    Args:
        name: concept name (case-insensitive). E.g. ``occupier``,
            ``smart_recalc``, ``relativistic_methods``,
            ``control_keys``, ``modes``, ``guppy``.
    """
    if not name:
        return {
            "error": "no name given",
            "available": [k for k in _DELFIN_FEATURES],
        }
    key = (
        str(name).strip().lower()
        .replace("-", "_").replace(" ", "_")
    )
    info = _DELFIN_FEATURES.get(key)
    if info is None:
        # Fuzzy: substring match
        candidates = [
            k for k in _DELFIN_FEATURES
            if key in k.lower() or k.lower() in key
        ]
        if len(candidates) == 1:
            info = _DELFIN_FEATURES[candidates[0]]
            key = candidates[0]
        else:
            return {
                "error": f"unknown feature: {name!r}",
                "candidates": candidates,
                "available": sorted(_DELFIN_FEATURES),
            }
    return {
        "name": key,
        "category": info["category"],
        "summary": info["summary"],
        "see_also": list(info.get("see_also", [])),
    }


# ---------------------------------------------------------------------------
# PDF on-demand reading (no pre-indexing required)
# ---------------------------------------------------------------------------


def _pdf_pages(path: str) -> list[dict]:
    """Page-wise plain text via pypdf. Empty list on missing/errored PDFs."""
    from pathlib import Path as _P
    p = _P(path).expanduser()
    if not p.exists() or p.suffix.lower() != ".pdf":
        return []
    try:
        from delfin.doc_server.indexer import _extract_pdf_text
        return _extract_pdf_text(p, quiet=True)
    except Exception:
        return []


def _parse_page_range(spec: str, total: int) -> list[int]:
    """Turn '5-10,12,15-20' into a sorted unique 1-based page list.

    Empty / invalid input returns every page (1..total).
    """
    if not spec:
        return list(range(1, total + 1))
    pages: set[int] = set()
    for part in str(spec).split(","):
        part = part.strip()
        if not part:
            continue
        if "-" in part:
            try:
                a, b = (int(x) for x in part.split("-", 1))
            except ValueError:
                continue
            if a > b:
                a, b = b, a
            pages.update(range(max(1, a), min(total, b) + 1))
        else:
            try:
                v = int(part)
            except ValueError:
                continue
            if 1 <= v <= total:
                pages.add(v)
    return sorted(pages) if pages else list(range(1, total + 1))


def read_pdf(
    path: str,
    *,
    pages: str = "",
    max_chars: int = 50000,
) -> dict:
    """Read plain text from a PDF without indexing it first.

    Use for ad-hoc PDFs the user dropped in the Literature tab when
    you don't need persistent search. For repeated lookups, prefer
    ``index_new_pdf`` + ``search_docs``.

    Args:
        path: absolute path to the PDF.
        pages: optional 1-based page selector — ``"5"`` / ``"3-7"`` /
            ``"1,5-10,15"``. Empty → entire document.
        max_chars: cap on returned text size (default 50 000). The
            text is truncated WITH a ``[truncated …]`` marker so the
            agent knows there's more.

    Returns dict with: ``path``, ``n_pages_total``, ``n_pages_read``,
    ``text`` (page-tagged), ``truncated`` (bool), ``error``.
    """
    from pathlib import Path as _P
    p = _P(path).expanduser()
    if not p.exists():
        return {"path": str(p), "error": "file not found",
                "text": "", "n_pages_total": 0, "n_pages_read": 0,
                "truncated": False}
    if p.suffix.lower() != ".pdf":
        return {"path": str(p), "error": "not a PDF file",
                "text": "", "n_pages_total": 0, "n_pages_read": 0,
                "truncated": False}

    page_list = _pdf_pages(str(p))
    if not page_list:
        return {"path": str(p),
                "error": "could not extract text (pypdf missing or empty)",
                "text": "", "n_pages_total": 0, "n_pages_read": 0,
                "truncated": False}

    selected = _parse_page_range(pages, len(page_list))
    by_num = {entry["page"]: entry["text"] for entry in page_list}
    out_chunks = [
        f"--- PAGE {n} ---\n{by_num[n]}"
        for n in selected if n in by_num
    ]
    full = "\n\n".join(out_chunks)

    truncated = False
    if len(full) > max_chars:
        full = full[: max_chars - 32] + "\n\n[truncated — larger than max_chars]"
        truncated = True

    return {
        "path": str(p),
        "n_pages_total": len(page_list),
        "n_pages_read": len(selected),
        "text": full,
        "truncated": truncated,
        "error": "",
    }


def search_pdf_local(
    path: str,
    query: str,
    *,
    context_lines: int = 3,
    max_hits: int = 20,
    case_sensitive: bool = False,
) -> dict:
    """Substring-search inside ONE PDF, return matching paragraphs.

    Cheaper than indexing for one-off lookups. Returns hits with
    surrounding context (``context_lines`` per side) so the agent
    can quote the relevant passage.

    Args:
        path: absolute path to the PDF.
        query: substring to look for.
        context_lines: lines of context above/below each hit.
        max_hits: cap on returned hits.
        case_sensitive: default False — lowercase compare.

    Returns dict with ``path``, ``query``, ``hits`` (list of
    {page, line, snippet}), ``error``.
    """
    if not query.strip():
        return {"path": path, "query": query, "hits": [],
                "error": "empty query"}
    page_list = _pdf_pages(path)
    if not page_list:
        return {"path": path, "query": query, "hits": [],
                "error": "could not extract text"}
    needle = query if case_sensitive else query.lower()
    hits: list[dict] = []
    for entry in page_list:
        text = entry["text"]
        lines = text.splitlines()
        for i, line in enumerate(lines):
            cmp_line = line if case_sensitive else line.lower()
            if needle in cmp_line:
                lo = max(0, i - context_lines)
                hi = min(len(lines), i + context_lines + 1)
                snippet = "\n".join(lines[lo:hi])
                hits.append({
                    "page": entry["page"],
                    "line": i + 1,
                    "snippet": snippet,
                })
                if len(hits) >= max_hits:
                    return {"path": path, "query": query,
                            "hits": hits, "error": ""}
    return {"path": path, "query": query, "hits": hits, "error": ""}


def extract_pdf_section(
    path: str,
    heading: str,
    *,
    max_chars: int = 8000,
) -> dict:
    """Pull a single section starting at the given heading.

    Searches for the heading line in the PDF text, then returns
    everything from there until the next heading-like line (or the
    end of the document). Useful when ``search_docs`` returned a hit
    and you want the full section text without a separate
    ``read_section`` call.

    Args:
        path: absolute path to the PDF.
        heading: heading text to match (case-insensitive substring).
        max_chars: cap on returned text.

    Returns dict with ``path``, ``heading_found`` (bool), ``text``,
    ``next_heading`` (str), ``error``.
    """
    import re as _re
    page_list = _pdf_pages(path)
    if not page_list:
        return {"path": path, "heading_found": False,
                "text": "", "next_heading": "",
                "error": "could not extract text"}

    full = "\n\n".join(
        f"--- PAGE {p['page']} ---\n{p['text']}" for p in page_list
    )
    needle = heading.strip()
    if not needle:
        return {"path": path, "heading_found": False,
                "text": "", "next_heading": "", "error": "empty heading"}

    # Find heading position (case-insensitive)
    idx = full.lower().find(needle.lower())
    if idx == -1:
        return {"path": path, "heading_found": False,
                "text": "", "next_heading": "",
                "error": f"heading {heading!r} not found"}

    after = full[idx:]
    # Heuristic for "next heading": next line that looks like a
    # numbered or capitalised heading, with at least one blank line
    # before it.
    heading_re = _re.compile(
        r"\n\n(\d+(?:\.\d+)*\s+[A-Z][^\n]{2,80}|[A-Z][A-Z\s]{4,80})\n",
    )
    m = heading_re.search(after, pos=len(needle) + 1)
    if m:
        text = after[: m.start()]
        next_heading = m.group(1).strip()
    else:
        text = after
        next_heading = ""

    truncated = False
    if len(text) > max_chars:
        text = text[: max_chars - 32] + "\n\n[truncated]"
        truncated = True

    return {
        "path": path,
        "heading_found": True,
        "text": text,
        "next_heading": next_heading,
        "truncated": truncated,
        "error": "",
    }


def list_literature_files(
    folder: str = "",
    *,
    extensions: tuple = (".pdf", ".md", ".txt"),
) -> list[dict]:
    """List documents available in a Literature folder.

    Empty folder → uses the Literature directory next to the DELFIN
    repo (same path the indexer auto-detects). Recursive.

    Each entry: {path, name, size_bytes, mtime_iso, ext}.
    """
    from pathlib import Path as _P
    from datetime import datetime as _dt
    if folder:
        root = _P(folder).expanduser()
    else:
        try:
            from delfin.doc_server.indexer import get_default_literature_dir
            root = get_default_literature_dir() or _P.home() / "literature"
        except Exception:
            root = _P.home() / "literature"
    if not root.exists() or not root.is_dir():
        return []
    files: list[dict] = []
    exts = tuple(e.lower() for e in extensions)
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        if p.suffix.lower() not in exts:
            continue
        try:
            stat = p.stat()
        except OSError:
            continue
        files.append({
            "path": str(p),
            "name": p.name,
            "size_bytes": int(stat.st_size),
            "mtime_iso": _dt.fromtimestamp(stat.st_mtime).isoformat(),
            "ext": p.suffix.lower(),
        })
    return files


def check_orca_manual_indexed() -> dict:
    """Quick-check whether the ORCA manual is in the doc-search index.

    Returns a dict with:
    - ``indexed`` (bool): True iff at least one indexed doc looks like
      the ORCA manual (title or doc_id contains "orca").
    - ``doc_ids`` (list): matching ids if found.
    - ``hint`` (str): if not indexed, a suggestion the agent should
      pass to the user (e.g. "drop the ORCA manual PDF into the
      Literature tab and call index_new_pdf").
    """
    import json as _json
    from pathlib import Path as _P
    try:
        from delfin.doc_server.indexer import get_default_index_path
        index_path = get_default_index_path()
    except Exception as exc:
        return {"indexed": False, "doc_ids": [],
                "hint": f"could not locate doc index: {exc}"}
    if not index_path.exists():
        return {
            "indexed": False, "doc_ids": [],
            "hint": (
                f"No doc index at {index_path}. Drop a PDF into the "
                f"Literature tab and call index_new_pdf, or run "
                f"`delfin-docs-index` once to build the initial index."
            ),
        }
    try:
        data = _json.loads(_P(index_path).read_text(encoding="utf-8"))
    except Exception as exc:
        return {"indexed": False, "doc_ids": [],
                "hint": f"index read error: {exc}"}
    docs = (data or {}).get("documents", {}) or {}
    matches: list[str] = []
    for doc_id, meta in docs.items():
        title = (meta or {}).get("title", "") or ""
        if "orca" in doc_id.lower() or "orca" in title.lower():
            matches.append(doc_id)
    if matches:
        return {"indexed": True, "doc_ids": matches, "hint": ""}
    return {
        "indexed": False, "doc_ids": [],
        "hint": (
            "ORCA manual not found in the index. Ask the user to drop "
            "the ORCA manual PDF (e.g. ORCA_6_1_1.pdf) into the "
            "Literature tab, then call index_new_pdf with the path."
        ),
    }


def index_new_pdf(
    path: str,
    *,
    doc_id: str = "",
    title: str = "",
) -> dict:
    """Add (or refresh) one PDF to the doc-search index.

    Re-builds the existing index PLUS the new PDF as an extra entry.
    Use after the user uploads a new manual / paper into Literature.
    The PDF must already exist on disk; this tool does NOT move or
    copy files.

    Args:
        path: absolute path to the PDF.
        doc_id: explicit id (defaults to filename stem).
        title: human-readable title (defaults to filename stem).

    Returns dict with ``ok`` (bool), ``doc_id``, ``sections_indexed``
    (int), ``error`` (str on failure).
    """
    from pathlib import Path as _P
    p = _P(path).expanduser()
    if not p.exists():
        return {"ok": False, "error": f"file not found: {path}"}
    if p.suffix.lower() != ".pdf":
        return {"ok": False, "error": "not a PDF file"}

    try:
        from delfin.doc_server.indexer import (
            build_index,
            get_default_index_path,
            get_default_literature_dir,
            shared_index_reason,
        )
    except Exception as exc:
        return {"ok": False, "error": f"indexer import failed: {exc}"}
    refused = shared_index_reason(get_default_index_path())
    if refused:
        return {"ok": False, "error": refused}

    lit = get_default_literature_dir() or _P.home() / "literature"
    final_doc_id = doc_id or p.stem
    final_title = title or p.stem.replace("_", " ")
    try:
        index = build_index(
            literature_dir=lit,
            extra_paths=[{
                "path": str(p),
                "doc_id": final_doc_id,
                "title": final_title,
            }],
            quiet=True,
        )
    except Exception as exc:
        return {"ok": False, "error": f"build_index failed: {exc}"}

    out_path = get_default_index_path()
    try:
        out_path.parent.mkdir(parents=True, exist_ok=True)
        import json as _json
        out_path.write_text(_json.dumps(index, indent=2), encoding="utf-8")
    except Exception as exc:
        return {"ok": False, "error": f"index write failed: {exc}"}

    docs = (index or {}).get("documents", {}) or {}
    sections = 0
    if final_doc_id in docs:
        sections = len((docs[final_doc_id] or {}).get("sections", {}))
    return {
        "ok": True,
        "doc_id": final_doc_id,
        "title": final_title,
        "sections_indexed": sections,
        "index_path": str(out_path),
    }
