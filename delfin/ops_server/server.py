"""MCP server for DELFIN runtime actions.

Exposes ``delfin.api`` functions as MCP tools so an agent can invoke DELFIN
workflows in a structured, typed way (no fragile ACTION-string parsing).

Tools provided
--------------
Read-only (safe):
    - ``qm_check``         — inspect QM tool resolution
    - ``csp_check``        — CSP tool availability
    - ``mlp_check``        — MLP backend availability
    - ``analysis_check``   — analysis tool availability
    - ``stop_dry_run``     — list DELFIN processes that *would* be signaled

Mutating (require the host's grant):
    - ``cleanup``          — remove scratch artifacts (supports dry_run)
    - ``stop``             — signal DELFIN processes
    - ``pipeline_run``     — full DELFIN pipeline
    - ``pipeline_prepare`` — generate CONTROL template
    - ``run_orca_input``   — run ORCA on a .inp file
    - ``co2``              — CO2 Coordinator workflow
    - ``tadf_xtb``         — TADF xTB workflow
    - ``hyperpol``         — hyperpolarisability workflow

Mutating tools refuse to execute unless the process that started this server
set ``DELFIN_OPS_ALLOW_MUTATE``.  The consent used to be an ``allow_mutate``
parameter ON the mutating tool, which meant the caller being gated supplied
its own permission — self-attested consent, invisible to every gate
upstream.  The MCP-facing wrappers therefore drop the parameter from the
schema entirely: there is nothing for a caller to pass.  The Python
functions keep the keyword so in-process callers (dashboard, tests) can
still pass a decision they actually made.

The tool functions are defined at module level so they can be imported and
tested without the optional MCP SDK installed.  ``run_server`` only loads
the SDK's server class when actually starting the stdio server, and reaches
it through ``delfin.mcp_compat`` because the class changed module and name
between the SDK's 1.x and 2.x lines.
"""

from __future__ import annotations

import argparse
import json
import os
from typing import Any

from delfin import api as delfin_api
from delfin import mcp_host_grant as host_grant
from delfin import structure_edit


# ---------------------------------------------------------------------------
# Result formatting
# ---------------------------------------------------------------------------

_STDOUT_TRUNC = 16_000  # chars; large enough for normal CLI output


def _format_result(rc: delfin_api.CommandResult, *, action: str, dry_run: bool = False) -> str:
    """Format a ``CommandResult`` as a JSON string for the MCP tool reply."""
    stdout = rc.stdout or ""
    stderr = rc.stderr or ""
    if len(stdout) > _STDOUT_TRUNC:
        stdout = stdout[:_STDOUT_TRUNC] + (
            f"\n... [truncated {len(rc.stdout) - _STDOUT_TRUNC} chars]"
        )
    if len(stderr) > _STDOUT_TRUNC:
        stderr = stderr[:_STDOUT_TRUNC] + (
            f"\n... [truncated {len(rc.stderr) - _STDOUT_TRUNC} chars]"
        )
    payload: dict[str, Any] = {
        "action": action,
        "dry_run": dry_run,
        "returncode": rc.returncode,
        "ok": rc.ok,
        "stdout": stdout,
        "stderr": stderr,
        "argv": rc.argv,
    }
    return json.dumps(payload, separators=(",", ":"), ensure_ascii=False)


def _refuse_mutation(action: str) -> str:
    """Standard refusal payload when the host has not granted mutation.

    The message deliberately does NOT tell the caller to pass a flag. It
    used to, and that was the whole gate: ``allow_mutate`` was a parameter
    on the tool the model was calling, so the consent for
    delete-calc-folder, kill-all-user-jobs, pipeline-run and move-to-archive
    was supplied by the same party the consent was protecting against, and
    the permission gate upstream never saw it. Consent now comes from the
    process that STARTED this server.
    """
    return host_grant.refusal(
        action, "mutation_blocked",
        f"The tool '{action}' modifies state and this server was not "
        "started with mutation granted. Ask the USER to approve the "
        "action; there is no argument that turns it on.")


# Environment variable the host sets when the user has granted this server
# permission to change things. Read at call time, never taken from the tool
# arguments, so nothing the model emits can set it.
_MUTATION_ENV = "DELFIN_OPS_ALLOW_MUTATE"


def host_grants_mutation() -> bool:
    """Whether the process that started this server granted mutation.

    Out of band by construction: an MCP tool argument travels with the
    model's message, so a boolean parameter named ``allow_mutate`` is the
    model attesting its own consent. This is read from the environment the
    host controls.
    """
    return host_grant.host_grants(_MUTATION_ENV)


def _host_gated(fn):
    """Expose *fn* without its ``allow_mutate`` parameter.

    The wrapper keeps the same call, drops the flag from the schema the
    model sees, and supplies the value from :func:`host_grants_mutation`.
    Anything the model sends under that name is discarded.
    """
    import functools
    import inspect

    sig = inspect.signature(fn)
    params = [p for n, p in sig.parameters.items() if n != "allow_mutate"]

    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        kwargs.pop("allow_mutate", None)
        return fn(*args, allow_mutate=host_grants_mutation(), **kwargs)

    wrapper.__signature__ = sig.replace(parameters=params)
    wrapper.__doc__ = _strip_allow_mutate_doc(fn.__doc__)
    return wrapper


def _strip_allow_mutate_doc(doc: str | None) -> str:
    """Drop any ``allow_mutate`` line from a docstring shown to the model.

    A description that tells the model to pass a flag it no longer has
    teaches it to retry with an argument that is thrown away.
    """
    if not doc:
        return ""
    kept = [ln for ln in doc.splitlines()
            if "allow_mutate" not in ln]
    return "\n".join(kept).rstrip()


# ---------------------------------------------------------------------------
# Read-only tool implementations
# ---------------------------------------------------------------------------

def tool_qm_check(tools: str = "") -> str:
    """Check QM tool resolution (xtb, crest, xtb4stda, std2, stda, dftb+).

    Args:
        tools: optional comma-separated subset (e.g. "xtb,crest"). Empty = all.
    """
    names = [t.strip() for t in tools.split(",") if t.strip()] or None
    rc = delfin_api.qm_check(tools=names)
    return _format_result(rc, action="qm_check")


def tool_csp_check() -> str:
    """Check CSP (genarris) tool availability."""
    return _format_result(delfin_api.csp_check(), action="csp_check")


def tool_mlp_check() -> str:
    """Check MLP backend availability (torchani, AIMNet2, MACE)."""
    return _format_result(delfin_api.mlp_check(), action="mlp_check")


def tool_analysis_check() -> str:
    """Check analysis tools (Multiwfn, CENSO, ANMR, morfeus)."""
    return _format_result(delfin_api.analysis_check(), action="analysis_check")


def tool_mlp_list_backends() -> str:
    """List MLP backends with availability, elements and install hint. Read-only."""
    return _dumps(delfin_api.mlp_list_backends())


def tool_mlp_single_point(xyz: str, backend: str = "ani2x",
                          charge: int = 0, mult: int = 1,
                          device: str = "cpu") -> str:
    """MLP single-point energy/forces for one xyz structure (screening, eV)."""
    return _dumps(delfin_api.mlp_single_point(xyz, backend, charge=charge,
                                              mult=mult, device=device))


def tool_mlp_optimize(xyz: str, backend: str = "ani2x", fmax: float = 0.05,
                      steps: int = 200, optimizer: str = "LBFGS",
                      charge: int = 0, mult: int = 1,
                      device: str = "cpu") -> str:
    """Optimise one xyz structure with an MLP; geometry is a starting guess."""
    return _dumps(delfin_api.mlp_optimize(xyz, backend, fmax=fmax,
                                          steps=steps, optimizer=optimizer,
                                          charge=charge, mult=mult,
                                          device=device))


def tool_mlp_rank(xyz_ensemble: str, backend: str = "ani2x", charge: int = 0,
                  mult: int = 1, device: str = "cpu") -> str:
    """Rank a multi-structure xyz ensemble by MLP energy (lowest first)."""
    return _dumps(delfin_api.mlp_rank(xyz_ensemble, backend, charge=charge,
                                      mult=mult, device=device))


def tool_mlp_preoptimize(xyz: str, backend: str = "ani2x", fmax: float = 0.05,
                         steps: int = 200, charge: int = 0, mult: int = 1,
                         device: str = "cpu",
                         refuse_noncommercial_weights: bool = False) -> str:
    """MLP pre-optimisation before ORCA; confirm everything with DFT."""
    return _dumps(delfin_api.mlp_preoptimize(xyz, backend, fmax=fmax,
                                             steps=steps, charge=charge,
                                             mult=mult, device=device,
                                             refuse_noncommercial_weights=refuse_noncommercial_weights))


def tool_mlp_extopt_plan(
    xyz: str, run_type: str = "opt", provider: str = "delfin",
    backend: str = "ani2x", mlips_backend: str = "uma", model: str = "",
    device: str = "cpu", solvent: str = "", charge: int = 0, mult: int = 1,
    gpu_partitions: str = "", gres: str = "gpu:1", env_activation: str = "",
    job_name: str = "extopt_job", allow_local: bool = False,
    work_dir: str = "", goat_options: str = "", goat_variant: str = "GOAT",
    goat_max_workers: int = 0,
) -> str:
    """Plan an ORCA+ExtOpt MLP job (dry run: input + script, nothing submitted).

    run_type goat: orca_mlips on a GPU partition; goat_options is a JSON
    object of %goat options, goat_max_workers caps the workers (multiple
    of 4, 0 = no cap); the result names the ensemble files it will write.
    """
    return _dumps(delfin_api.mlp_extopt_plan(
        xyz, run_type=run_type, provider=provider, backend=backend,
        mlips_backend=mlips_backend, model=model or None, device=device,
        solvent=solvent or None, charge=charge, mult=mult,
        gpu_partitions=gpu_partitions, gres=gres,
        env_activation=env_activation, job_name=job_name,
        allow_local=allow_local, work_dir=work_dir,
        goat_options=goat_options or None, goat_variant=goat_variant,
        goat_max_workers=goat_max_workers or None,
    ))


def tool_mlp_setup_probe() -> str:
    """Probe this host for an orca-mlips set-up (read-only): Slurm GPU partitions and gres, NVIDIA driver, CUDA modules, ORCA 6.1, conda tool, MLIP envs and their ProgExt commands, current runtime.mlp settings."""
    return _dumps(delfin_api.mlp_setup_probe())


def tool_mlp_setup_plan(backend: str = "", partition: str = "",
                        env_name: str = "delfin-mlip", cuda: str = "") -> str:
    """orca-mlips set-up plan (read-only): partition, backend (uma|orb|mace|aimnet2) with code/weight licences, install commands to run one per bash call (each asked), settings diff, removal command."""
    return _dumps(delfin_api.mlp_setup_plan(backend=backend, partition=partition,
                                            env_name=env_name, cuda=cuda))


def tool_mlp_setup_verify_result(job_dir: str) -> str:
    """Read an MLIP verify job directory (read-only): pass/fail, cold vs warm ProgExt call, ExtOpt timings, likely cause on failure."""
    return _dumps(delfin_api.mlp_setup_verify_result(job_dir))


def tool_mlp_setup_configure(backend: str = "", partition: str = "",
                             env_name: str = "delfin-mlip", cuda: str = "",
                             write: bool = False, allow_mutate: bool = False) -> str:
    """Write the plan's runtime.slurm.gpu_partitions / runtime.mlp.* settings (write=true) or show the diff (write=false)."""
    if write and not allow_mutate:
        return _dumps({"ok": False, "written": False,
                       "error": "writing settings needs the host's grant; "
                                "call with write=false for the diff"})
    return _dumps(delfin_api.mlp_setup_configure(
        backend=backend, partition=partition, env_name=env_name, cuda=cuda,
        write=bool(write)))


def tool_mlp_setup_verify(backend: str = "", job_dir: str = "", orca: str = "orca",
                          allow_mutate: bool = False) -> str:
    """Write the MLIP verify job directory (dry run, nothing submitted); submit with the returned sbatch command via bash."""
    if not allow_mutate:
        return _dumps({"ok": False, "error": "writing the verify job needs the host's grant"})
    return _dumps(delfin_api.mlp_setup_verify(backend=backend, job_dir=job_dir, orca=orca))


def tool_result_checks(work_dir: str, base_name: str, job_type: str,
                       reported: str = "", s2_bound: float | None = None,
                       references: str = "", method: str = "") -> str:
    """Validate a finished ORCA run and the numbers a chemistry answer reports.

    Runs the job-type, traceability, spin and T1 checks from
    delfin.tools.result_checks on the run in ``work_dir`` named
    ``base_name`` (its *.out without extension), holding the output to
    the reported-value/plausibility contracts the task supplies.

    Args:
        work_dir: directory of the run (its ``<base_name>.out``).
        base_name: the run's base name (its ``.out`` without extension).
        job_type: what the job is claimed to be: "minimum", "ts", "sp"
            or "other".
        reported: optional JSON object ``{label: {"value": n,
            "source": path}}`` — the numbers the answer reports and the
            output file each was read from. A value with no source is
            flagged "not_computed".
        s2_bound: for an unrestricted run (UKS), the largest acceptable
            ``<S**2>`` deviation.
        references: optional JSON object ``{label: {"expected": n,
            "tolerance": n}}`` — plausibility targets from the task.
        method: the electronic-structure method; only a
            "DLPNO-CCSD(T)" run must report a T1 diagnostic.

    Returns: the checker's JSON report: "ok" (bool, the overall
    verdict), "convergence", "job_type", "spin", "t1_diagnostic",
    "traceability", "plausibility", and "checks" (one entry per check
    with check/passed/detail). Missing values are null, never an error.
    """
    import json as _json

    def _parse_obj(text: str) -> dict:
        text = (text or "").strip()
        return _json.loads(text) if text else {}

    report = delfin_api.result_checks(
        work_dir=work_dir, base_name=base_name, job_type=job_type,
        reported=_parse_obj(reported), s2_bound=s2_bound,
        references=_parse_obj(references), method=method or None)
    return _dumps(report)


def tool_list_dashboard_patterns() -> str:
    """List the names of operational-pattern recipes available on demand.

    Each name maps to a concrete slash-chain recipe for one dashboard
    workflow (batch jobs, smart recalc, ORCA submit, …). Use the
    returned list to pick a name, then call get_dashboard_pattern(name)
    to fetch only the recipe you need — none are pre-loaded into the
    system prompt, so this is the only way to see them.
    """
    names = delfin_api.list_dashboard_patterns()
    return "Available dashboard pattern names:\n- " + "\n- ".join(names)


def tool_get_dashboard_pattern(name: str) -> str:
    """Return the slash-chain recipe for a named dashboard workflow.

    Available names (call list_dashboard_patterns to see them all):
    batch, control_edit, smart_recalc, submit_orca, analyze, recalc,
    cancel.

    Use this when the user asks for one of those workflows and you
    aren't 100% sure of the exact ACTION: chain — the recipe contains
    the verbatim slash commands you should emit, plus the don't-
    reinvent rules (e.g. never hand-roll batch text, always use
    /batch from-calc).

    Args:
        name: the pattern to fetch (case-insensitive; "-" / " " also OK).
    """
    return delfin_api.get_dashboard_pattern(name)


# ---------------------------------------------------------------------------
# P1 — Output parsing tools (read-only, structured returns)
# ---------------------------------------------------------------------------


def _dumps(obj) -> str:
    """Every tool result, as compact JSON.

    The engine caps a tool result at 5000 chars for a model whose profile
    sets no larger cap, and cuts the middle out of anything longer. Over
    the nine-run archive fixture the pretty-printed ranking was 6244
    chars and the comparison 5863: the model read a table with its
    middle missing, marked as truncated (2026-09-11). Compact, the same
    tables are 4338 and 3871. Indentation is for people; the reader here
    is a model, and every char of it is a token it pays for.
    """
    import json as _json
    return _json.dumps(obj, ensure_ascii=False, separators=(",", ":"))


def _safe(name: str, fn):
    """A tool that raises answers with the reason, as JSON.

    The MCP layer turns an uncaught exception into 'Error executing tool
    <name>' and nothing else; a model that got that for a figure it was
    told to draw could not tell a missing directory from a missing
    library, and drew the figure by hand (2026-09-11). The signature and
    docstring are the wrapped function's, so the schema the model sees
    is unchanged.
    """
    import functools

    @functools.wraps(fn)
    def _call(*args, **kwargs):
        try:
            return fn(*args, **kwargs)
        except Exception as exc:               # noqa: BLE001 - reported, not hidden
            return _dumps({"error": f"{type(exc).__name__}: {exc}", "tool": name})
    return _call


def _orca_parse_to_dict(parsed) -> dict:
    """Render an OrcaParseResult as a stable JSON-friendly dict."""
    return {
        "path": parsed.path,
        "final_single_point": parsed.final_single_point,
        "gibbs_free_energy": parsed.gibbs_free_energy,
        "zpe": parsed.zpe,
        "scf_converged": parsed.scf_converged,
        "opt_converged": parsed.opt_converged,
        "imag_freq_count": parsed.imag_freq_count,
        "walltime_s": parsed.walltime_s,
        "n_atoms": parsed.n_atoms,
        "functional": parsed.functional,
        "basis": parsed.basis,
        "error_summary": parsed.error_summary,
        "status": getattr(parsed, "status", "ok"),
        "outcome": getattr(parsed, "outcome", ""),
        # How complete the output is -- the tool docstring promises both so
        # a stub with one energy line can be told from a full run.
        "output_lines": getattr(parsed, "output_lines", None),
        "blocks_present": list(getattr(parsed, "blocks_present", []) or []),
    }


def tool_parse_orca_output(path: str) -> str:
    """Parse one ORCA .out file and return a structured snapshot.

    Returns a JSON object with: final_single_point (Hartree),
    gibbs_free_energy (Hartree), zpe (Hartree), scf_converged (bool),
    opt_converged (bool), imag_freq_count (int), walltime_s (float),
    n_atoms (int), functional (str), basis (str), error_summary (str),
    status ("ok" | "no_output" | "missing" | "read_error") and outcome
    (how the run ended, e.g. "failed (exit code 1025)" -- the same
    phrase calc_status gives). status says whether there was an output
    to parse at all; "no_output" is a run that has not written yet, not
    a parse failure. functional/basis come from the output when it
    states them, else from the folder (DELFIN_Data.json, CONTROL.txt,
    .inp) -- a DELFIN run's output does not name its method. Missing
    values are null. Use this BEFORE writing a Python script to grep
    the file — one tool call replaces dozens of regexes.

    Args:
        path: absolute path to the ORCA .out file, or to the calculation
            folder (its largest .out is parsed).
    
    output_lines and blocks_present say how complete the output is
    (which named blocks it holds: scf_iterations, final_energy,
    geometry_optimization, frequencies, thermochemistry, ...), so a
    stub with one energy line is told apart from a full run before
    a number in it is trusted.
    """
    parsed = delfin_api.parse_orca_output(path)
    return _dumps(_orca_parse_to_dict(parsed))


def tool_calc_status(folder: str) -> str:
    """Did this calculation succeed, fail, or is it still running -- with the evidence.

    Returns {"folder", "state", "outcome", "method", "evidence",
    "last_activity", "last_activity_age_s"}.
    state: succeeded | failed | finished | running | interrupted | stalled |
    pending | not started | unknown | missing. "interrupted" is a step of a
    DELFIN calculation chain whose run verifiably ended without a result
    (its process is gone or its heartbeat stopped, said in evidence) --
    leftover temporary files and a fresh output do not make a run
    "running". "stalled" is a run with no exit code
    whose files have not been written for over six hours
    (last_activity_age_s says how long); "running" is one written
    recently; "not started" is an input with no output that no scheduler
    job lists and that nothing has written to for over six hours (a
    fresh one is "pending"). outcome: the phrase
    with its source ("failed (exit code
    1025)", "running or crashed (run log present, no exit code)", "no
    output yet (input present; not started or still running)",
    "finished per ORCA output (no exit code file)"). evidence: every
    file that had a say -- the exit-code marker, the run log's last
    line, the state file's status, the output's termination line -- and
    what it said, so the answer can be cited. One call per folder; for
    a table over many folders use extract_energy_table, whose outcome
    column is the same phrase. list_active_calculations is NOT this: it
    lists the scheduler's jobs, not the state of a folder on disk.

    Args:
        folder: absolute path to the calculation folder.
    """
    from dataclasses import asdict as _asdict
    return _dumps(_asdict(delfin_api.calculation_status(folder)))


def tool_extract_spectra_table(folders: str) -> str:
    """One row per folder with what the spectroscopy tools each give.

    Returns {"root", "rows": [{folder, method, outcome, gap_ev, homo_ev,
    lumo_ev, homo_line, lumo_line, first_bright_nm, first_bright_fosc,
    first_bright_in_visible, first_bright_line, brightest_visible_nm,
    brightest_visible_fosc, brightest_visible_line, strongest_visible_nm,
    strongest_visible_fosc, strongest_visible_line, n_imag, is_minimum,
    most_negative_cm, most_negative_line, notes}]}, folders relative to
    root. first_bright is the lowest-energy bright line wherever it lies
    (the UV included; first_bright_in_visible says); brightest_visible is
    null when every bright line is outside the visible, and notes then
    says where they lie and how dark the strongest visible line is.
    strongest_visible is that line at any strength. The *_line fields are line numbers in the folder's output, so a
    value can be cited as file:line without reading the file again. Answers "which run has the
    smallest gap, which dye is bright in the visible, which structure is
    no minimum" over many folders in one call, the way
    extract_energy_table answers for energies. A value the output cannot
    give is null, and notes says why (no TDDFT block, no frequencies, no
    bright line in the visible). Bright means fosc >= 0.01, visible means
    380-780 nm, as extract_excited_states states.

    Args:
        folders: comma-separated absolute paths.
    """
    folder_list = [f.strip() for f in folders.split(",") if f.strip()]
    rows = delfin_api.extract_spectra_table(folder_list)
    root = _common_root([r.get("folder") for r in rows])
    return _dumps({"root": root, "rows": _relative_to_root(rows, root)})


def tool_find_orca_errors(folder: str) -> str:
    """Scan all *.out files in ``folder`` for known ORCA error patterns.

    Returns a JSON list of {type, message, line_number, suggestion}
    entries. Empty list = no patterns matched (NOT proof of success —
    use parse_orca_output for that).

    Detected error types: scf_diverge, oom, basis, multiplicity, mpi,
    timeout, other.

    Args:
        folder: absolute path to the calc folder containing .out files.
    """
    from dataclasses import asdict as _asdict
    errors = delfin_api.find_orca_errors(folder)
    return _dumps([_asdict(e) for e in errors])


def tool_extract_thermochem(folder: str) -> str:
    """Extract the full thermochemistry block from an ORCA Freq output.

    Picks the first .out in ``folder`` containing thermochemistry data.
    Returns JSON with: temperature_k, pressure_atm, zpe, thermal_corr,
    enthalpy_corr, entropy_total, gibbs_corr, final_gibbs (all in
    Hartree except T and P).

    Args:
        folder: absolute path to a calc folder.
    """
    from dataclasses import asdict as _asdict
    result = delfin_api.extract_thermochem(folder)
    return _dumps(_asdict(result))


def _common_root(paths: list) -> str:
    """The directory every path shares, or "" when there is none."""
    import os as _os
    clean = [str(p) for p in paths if p]
    if not clean:
        return ""
    try:
        root = _os.path.commonpath(clean)
    except ValueError:
        return ""
    if root and any(_os.path.normpath(p) == root for p in clean):
        root = _os.path.dirname(root)
    return root


def _relative_to_root(rows: list, root: str) -> list:
    """Rows with their folder spelled relative to *root*.

    An absolute path repeated once per row and once per skipped folder
    was what pushed a nine-run table past the tool-result cap -- and
    by how much depended on where the archive happened to live. The
    root is said once; a row names its folder the way a person does.
    """
    import os as _os
    if not root:
        return rows
    out = []
    for row in rows:
        if isinstance(row, dict) and row.get("folder"):
            row = dict(row)
            try:
                row["folder"] = _os.path.relpath(str(row["folder"]), root)
            except ValueError:
                pass
        out.append(row)
    return out


def _grouped_by_method(rows: list, root: str | None = None) -> dict:
    """Rows -> {"note", "root", "groups": [{"method", "rows"}]}, in row
    order, folders relative to the shared root.

    ``root`` is the directory the row folders are made relative to; by
    default the common root of the rows. A caller whose answer also names
    folders outside the rows (``tool_find_calculation_extreme``) passes the
    root it computed over ALL folders, so every folder in the answer joins
    with the ONE reported root.

    The rule travels with the data: a caller that reads the JSON reads
    that energies compare only within a method before it reads a number.
    """
    if root is None:
        root = _common_root([r.get("folder") for r in rows
                             if isinstance(r, dict)])
    groups: list = []
    index: dict = {}
    for row in _relative_to_root(rows, root):
        method = row.get("method") if isinstance(row, dict) else None
        if method not in index:
            index[method] = len(groups)
            groups.append({"method": method, "rows": []})
        groups[index[method]]["rows"].append(row)
    return {"note": delfin_api.METHOD_NOTE, "root": root, "groups": groups}


def tool_extract_energy_table(
    folders: str,
    properties: str = "",
) -> str:
    """Walk a list of folders and collect energies into rows.

    Returns a JSON list of rows. Each row has ``folder``, ``status``
    ("ok" / "missing" / "no_output"), ``method`` ("PBE0/def2-SVP/DMF":
    functional, dispersion, basis and solvent -- a total energy compares
    only within one method, and the gas phase is not a solvent), ``outcome``
    (succeeded / failed (exit code N) / running or crashed / unknown --
    "no_output" alone does not say which), ``state`` (one word by the
    same rule calc_status uses: succeeded / failed / finished / running /
    interrupted / stalled / pending / not started / unknown -- "running" when the
    scheduler has a job on the folder or it was written recently,
    "stalled" after six hours without a write), ``last_activity`` and
    ``last_activity_age_s`` (when the newest file in the folder was
    written), and one entry per requested property. Rows with status !=
    "ok" carry None for properties. A row whose output has no
    thermochemistry carries ``notes`` saying so: gibbs and zpe are null
    because the run was a single point (or an OPT without FREQ), and
    single_point is the energy it has.

    Recognised properties: gibbs, zpe, single_point, scf_converged,
    opt_converged, imag_freqs, walltime_s.

    Args:
        folders: comma-separated absolute paths (or a single path).
        properties: comma-separated property names. Empty → defaults
            to "gibbs,zpe,single_point".
    
    """
    folder_list = [f.strip() for f in folders.split(",") if f.strip()]
    prop_list = [p.strip() for p in properties.split(",") if p.strip()]
    rows = delfin_api.extract_energy_table(
        folder_list, properties=prop_list or None,
    )
    return _dumps(rows)


def tool_plot_energy_distribution(
    folders: str,
    properties: str = "gibbs,single_point",
    plot_type: str = "histogram",
    title: str = "",
    bins: int = 30,
    output_path: str = "",
) -> str:
    """Plot energy distributions across calculations and write a PNG.

    Reads ``properties`` from each folder's largest .out, then renders:
    - histogram (default) — one panel per property with mean + median lines.
    - bar — one bar per folder per property (good for small N).
    - boxplot — distribution summary side-by-side.
    - bar_by_method — one bar per folder, grouped and coloured by method
      (functional/dispersion/basis/solvent): the figure for "which run is
      lowest", since a total energy compares only within a method.
      statistics carries every bar as a row {folder, method, value}, the
      lowest per group, and the excluded folders.

    Output PNG lands in agent_workspace/ where the dashboard's inline-
    artifact hook displays it in the chat automatically. Returns JSON
    with: path, n_points, title, properties, statistics (per-property
    {n, min, max, mean, range}), error.

    Args:
        folders: comma-separated absolute paths.
        properties: comma-separated subset of gibbs/zpe/single_point.
        plot_type: histogram | bar | boxplot | bar_by_method.
        title: figure title (auto-generated if empty).
        bins: histogram bin count (only used for plot_type=histogram).
        output_path: where to write the PNG (default: the agent workspace).
    """
    from dataclasses import asdict as _asdict
    folder_list = [f.strip() for f in folders.split(",") if f.strip()]
    prop_list = [p.strip() for p in properties.split(",") if p.strip()]
    result = delfin_api.plot_energy_distribution(
        folder_list,
        properties=prop_list or None,
        plot_type=plot_type,
        title=title,
        bins=int(bins), output_path=output_path)
    return _dumps(_asdict(result))


def tool_list_tools(category: str = "", query: str = "") -> str:
    """Browse the typed-tool catalog without paying for full schemas.

    Returns JSON list of {name, category, summary} entries. Use this
    BEFORE making up a tool name — the catalog is the source of truth.
    Filter by category (checks/workflow/parsing/plotting/jobs/...) or
    query (case-insensitive substring match).

    Args:
        category: optional category to filter by.
        query: optional substring to match against name/summary/category.
    """
    import json as _json
    return _json.dumps(
        delfin_api.list_tools(category=category, query=query),
        separators=(",", ":"),
    )


def tool_describe_tool(name: str) -> str:
    """Return the full description + signature of one typed tool.

    Use AFTER list_tools to read the docstring for one specific tool
    before deciding to call it. Unknown name → JSON with hint.

    Args:
        name: exact tool name (case-insensitive).
    """
    return _dumps(delfin_api.describe_tool(name))


def tool_list_dashboard_widgets(tab: str = "") -> str:
    """Catalog of widgets the agent can drive via /ui ACTION commands.

    Returns JSON list of {name, tab, type, purpose} entries plus, for
    dropdowns, an explicit ``values`` list — no /ui options round-trip
    needed. Filter by ``tab`` (submit/orca/calc/agent) for fewer rows.

    Args:
        tab: optional tab name to filter by.
    """
    import json as _json
    return _json.dumps(
        delfin_api.list_dashboard_widgets(tab=tab),
        separators=(",", ":"),
    )


def tool_get_widget_options(name: str) -> str:
    """Return the allowed values for a dropdown widget.

    Use BEFORE setting a value so /ui doesn't reject it. Empty list
    when the widget isn't a dropdown (or doesn't exist).

    Args:
        name: widget name (e.g. "orca-method").
    """
    return _dumps(delfin_api.get_widget_options(name))


def tool_validate_orca_input(inp_text: str) -> str:
    """Sanity-check the text of an ORCA .inp and report issues.

    Use this when the user asks "is everything OK in the ORCA Builder?" — read
    the orca-preview widget value first (via /ui orca-preview show),
    then pass it here. Returns JSON list of
    {severity, code, message, suggestion} entries.

    Severities: error (definitely broken), warning (probably wrong),
    info (style hint). Empty list = no obvious problems detected (NOT
    proof the calculation is correct).

    Args:
        inp_text: raw ORCA .inp file content.
    """
    from dataclasses import asdict as _asdict
    issues = delfin_api.validate_orca_input(inp_text)
    return _dumps([_asdict(i) for i in issues])


def tool_submit_calculation(
    folder: str,
    job_name: str = "",
    mode: str = "delfin",
    time_limit: str = "12:00:00",
    pal: int = 12,
    maxcore: int = 6000,
    allow_mutate: bool = False,
) -> str:
    """Submit a folder via the live backend (DESTRUCTIVE — needs allow_mutate).

    Default ``allow_mutate=False`` returns a "would submit" preview
    with the full args so you can confirm with the user. Set
    allow_mutate=True ONLY after the user explicitly says yes.

    Returns JSON with: job_id, submitted (bool), folder, backend,
    message, error.

    Args:
        folder: absolute path to the job folder.
        job_name: defaults to folder basename.
        mode: "delfin" (full pipeline) or "orca" (single-step).
        time_limit: SLURM HH:MM:SS.
        pal: cores. maxcore: per-core memory in MB.
        allow_mutate: must be True for the submit to actually run.
    """
    from dataclasses import asdict as _asdict
    result = delfin_api.submit_calculation(
        folder, job_name=job_name, mode=mode, time_limit=time_limit,
        pal=int(pal), maxcore=int(maxcore),
        allow_mutate=bool(allow_mutate),
    )
    return _dumps(_asdict(result))


def tool_cancel_calculation(
    job_id: str,
    allow_mutate: bool = False,
) -> str:
    """Cancel a running job by id (DESTRUCTIVE — needs allow_mutate).

    Default returns a "would cancel" hint without scancel. Confirm
    with the user, then re-call with allow_mutate=True.

    Args:
        job_id: SLURM job id (or local PID).
        allow_mutate: must be True for actual cancel.
    """
    import json as _json
    return _json.dumps(
        delfin_api.cancel_calculation(
            job_id, allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


# ---------------------------------------------------------------------------
# Calculations-tab folder management (mutating, allow_mutate-gated)
# ---------------------------------------------------------------------------


def _split_csv(value: str) -> list[str]:
    return [v.strip() for v in (value or "").split(",") if v.strip()]


def tool_rename_calc_folder(
    src: str,
    new_name: str,
    allowed_roots: str = "",
    allow_mutate: bool = False,
) -> str:
    """Rename one calc folder in place (DESTRUCTIVE).

    new_name must be a basename (no slashes). Default-blocks until
    allow_mutate=True; first call returns a "would rename" hint with
    src/dst so you can confirm with the user.

    Args:
        src: absolute path to the folder.
        new_name: new basename (no slashes, no spaces).
        allowed_roots: comma-separated list of writable roots. Empty =
            inferred from cwd (calculations/ + calc/, never archive/).
        allow_mutate: must be True for the actual rename.
    """
    import json as _json
    return _json.dumps(
        delfin_api.rename_calc_folder(
            src, new_name,
            allowed_roots=_split_csv(allowed_roots) or None,
            allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


def tool_create_calc_folder(
    parent: str,
    name: str,
    allowed_roots: str = "",
    allow_mutate: bool = False,
) -> str:
    """mkdir one new sub-folder under ``parent`` (DESTRUCTIVE).

    Args:
        parent: absolute path to the parent directory.
        name: new folder basename.
        allowed_roots: comma-separated writable roots. Empty = inferred.
        allow_mutate: required for actual mkdir.
    """
    import json as _json
    return _json.dumps(
        delfin_api.create_calc_folder(
            parent, name,
            allowed_roots=_split_csv(allowed_roots) or None,
            allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


def tool_move_calc_folder(
    src: str,
    dst_parent: str,
    allowed_roots: str = "",
    allow_mutate: bool = False,
) -> str:
    """Move one calc folder into another calc/ location (DESTRUCTIVE).

    Use for re-organizing the calculations tree. For sending things to
    archive use ``move_to_archive`` instead — it enforces direction.

    Args:
        src: absolute path to the folder being moved.
        dst_parent: absolute path to the new parent directory.
        allowed_roots: comma-separated writable roots. Empty = inferred.
        allow_mutate: must be True for the actual move.
    """
    import json as _json
    return _json.dumps(
        delfin_api.move_calc_folder(
            src, dst_parent,
            allowed_roots=_split_csv(allowed_roots) or None,
            allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


def tool_move_to_archive(
    src: str,
    archive_root: str = "",
    allowed_roots: str = "",
    allow_mutate: bool = False,
) -> str:
    """Move a folder calc/ -> archive/ (DESTRUCTIVE, direction enforced).

    Args:
        src: absolute path to the folder being archived.
        archive_root: absolute path to the archive directory. Empty =
            uses ``./archive`` next to the cwd.
        allowed_roots: comma-separated source-side roots. Empty = inferred.
        allow_mutate: required for the actual move.
    """
    import json as _json
    return _json.dumps(
        delfin_api.move_to_archive(
            src, archive_root=archive_root,
            allowed_roots=_split_csv(allowed_roots) or None,
            allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


def tool_delete_calc_folder(
    folder: str,
    confirm_token: str = "",
    allowed_roots: str = "",
    allow_mutate: bool = False,
) -> str:
    """Permanently delete a calc folder (DESTRUCTIVE — 3-lock gate).

    Three locks: ``allow_mutate=True``, target inside calc roots
    (NEVER archive/), and ``confirm_token`` MUST equal the folder's
    basename verbatim. Missing any lock → safe refusal.

    Args:
        folder: absolute path to the folder.
        confirm_token: must equal the folder's basename.
        allowed_roots: comma-separated writable roots.
        allow_mutate: must be True for actual rmtree.
    """
    import json as _json
    return _json.dumps(
        delfin_api.delete_calc_folder(
            folder, confirm_token=confirm_token,
            allowed_roots=_split_csv(allowed_roots) or None,
            allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


# ---------------------------------------------------------------------------
# Bulk job control + recalc preparation + (Options) dispatcher
# ---------------------------------------------------------------------------


def tool_list_ssh_transfer_jobs(limit: int = 8) -> str:
    """List queued/running/finished SSH transfer jobs (read-only).

    Returns up to ``limit`` most-recently-updated entries. The actual
    ``run_transfer_job`` step is dashboard-only, started from the
    Calculations tab's SSH Transfer button — there is no slash command
    that starts one, so do not emit an ACTION line to drive it. To read
    a job's folder afterwards, ``/calc info <folder>`` is the dashboard
    verb for it.

    Args:
        limit: max entries (default 8, most recent first).
    """
    import json as _json
    return _json.dumps(
        delfin_api.list_ssh_transfer_jobs(limit=int(limit)),
        separators=(",", ":"),
    )


def tool_kill_all_user_jobs(
    only_running: bool = False,
    allow_mutate: bool = False,
) -> str:
    """Cancel every active job for the current user (DESTRUCTIVE).

    Default-blocks: returns a list of job_ids that WOULD be cancelled
    so you can confirm with the user. Pass ``only_running=True`` to
    skip PENDING jobs.

    Args:
        only_running: skip PENDING jobs.
        allow_mutate: required for actual scancel.
    """
    import json as _json
    return _json.dumps(
        delfin_api.kill_all_user_jobs(
            only_running=bool(only_running),
            allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


def tool_prepare_recalc(
    folder: str,
    mode: str = "smart",
    time_limit: str = "24:00:00",
    override: str = "",
    allow_mutate: bool = False,
) -> str:
    """Pre-flight + submit a Smart-Recalc / classic Recalc / Override.

    Reads PAL/maxcore from CONTROL.txt or the largest .inp, validates
    the time-limit format, and either returns a dry-run plan
    (allow_mutate=False) or submits via the live backend.

    Args:
        folder: absolute path to the calc folder.
        mode: 'smart' (delfin-recalc), 'classic' (delfin-recalc-classic),
            or 'override' (delfin-recalc-override; needs override=).
        time_limit: SLURM time spec HH:MM:SS.
        override: only used when mode='override' (STAGE=INDEX[,...]).
        allow_mutate: required for actual submission.
    """
    from dataclasses import asdict as _asdict
    plan = delfin_api.prepare_recalc(
        folder, mode=mode, time_limit=time_limit,
        override=override, allow_mutate=bool(allow_mutate),
    )
    return _dumps(_asdict(plan))


def tool_list_calc_options(filename: str) -> str:
    """Return the (Options)-dropdown items for one selected basename.

    Mirrors the dashboard's context-aware menu; the file_type field
    shows which classification was applied (control_txt / occupier_txt
    / inp / out / xyz / csv_complete / final_interp / other).
    """
    import json as _json
    return _json.dumps(
        delfin_api.list_calc_options(filename),
        separators=(",", ":"),
    )


def tool_run_calc_option(
    folder: str,
    option: str,
    target_file: str = "",
    time_limit: str = "24:00:00",
    override: str = "",
    allow_mutate: bool = False,
) -> str:
    """Dispatch one (Options) action.

    Recalc / Smart Recalc / Override route to ``prepare_recalc``;
    everything else (Visualize, MO Plot, Print NMR, Plot Trajectory,
    Preselection, RMSD, Build Batch from XYZ, Calc NMR, Calc CENSO/ANMR,
    hyperpol_xtb, tadf_xtb) returns a hint to drive it via ACTION:
    slash-commands (those run inside the dashboard UI).

    Args:
        folder: absolute path to the calc folder.
        option: dropdown text — see list_calc_options output.
        target_file: optional basename when the option needs one.
        time_limit: SLURM time for recalcs.
        override: STAGE=INDEX when option='Override'.
        allow_mutate: required for any submission.
    """
    import json as _json
    return _json.dumps(
        delfin_api.run_calc_option(
            folder, option,
            target_file=target_file,
            time_limit=time_limit,
            override=override,
            allow_mutate=bool(allow_mutate),
        ),
        separators=(",", ":"),
    )


def tool_read_pdf(
    path: str,
    pages: str = "",
    max_chars: int = 50000,
) -> str:
    """Read plain text from a PDF without indexing it first.

    Use for ad-hoc PDFs the user dropped in the Literature tab when
    you don't need persistent search. For repeated lookups, prefer
    index_new_pdf + search_docs.

    Args:
        path: absolute path to the PDF.
        pages: optional 1-based page selector — "5" / "3-7" /
            "1,5-10,15". Empty → entire document.
        max_chars: cap on returned text size (default 50000).

    Returns JSON: {path, n_pages_total, n_pages_read, text,
    truncated, error}.
    """
    import json as _json
    return _json.dumps(
        delfin_api.read_pdf(path, pages=pages, max_chars=int(max_chars)),
        separators=(",", ":"),
    )


def tool_search_pdf_local(
    path: str,
    query: str,
    context_lines: int = 3,
    max_hits: int = 20,
    case_sensitive: bool = False,
) -> str:
    """Substring-search inside ONE PDF; return matching paragraphs.

    Cheaper than indexing for one-off lookups. Each hit carries
    surrounding context so the agent can quote the relevant passage.

    Args:
        path: absolute path to the PDF.
        query: substring to look for.
        context_lines: lines above/below each hit (default 3).
        max_hits: cap on returned hits (default 20).
        case_sensitive: default False.

    Returns JSON: {path, query, hits: [{page, line, snippet}], error}.
    """
    import json as _json
    return _json.dumps(
        delfin_api.search_pdf_local(
            path, query,
            context_lines=int(context_lines),
            max_hits=int(max_hits),
            case_sensitive=bool(case_sensitive),
        ),
        separators=(",", ":"),
    )


def tool_extract_pdf_section(
    path: str,
    heading: str,
    max_chars: int = 8000,
) -> str:
    """Pull a single section from a PDF by heading.

    Searches for the heading line, then returns everything from there
    until the next heading-like line. Useful when search_docs returned
    a hit and you want the full section without round-tripping through
    read_section.

    Args:
        path: absolute path to the PDF.
        heading: heading text to match (case-insensitive substring).
        max_chars: cap on returned text (default 8000).

    Returns JSON: {path, heading_found, text, next_heading, error}.
    """
    import json as _json
    return _json.dumps(
        delfin_api.extract_pdf_section(
            path, heading, max_chars=int(max_chars),
        ),
        separators=(",", ":"),
    )


def tool_list_literature_files(folder: str = "") -> str:
    """List PDFs / MDs / TXTs in the Literature folder.

    Empty folder → uses the Literature directory the indexer
    auto-detects (next to the DELFIN repo or ~/literature). Recursive.

    Returns JSON list of {path, name, size_bytes, mtime_iso, ext}.

    Args:
        folder: optional explicit folder to scan.
    """
    import json as _json
    return _json.dumps(
        delfin_api.list_literature_files(folder=folder),
        separators=(",", ":"),
    )


def tool_check_orca_manual_indexed() -> str:
    """Quick-check whether the ORCA manual is in the doc-search index.

    ALWAYS call this FIRST when the user asks an ORCA-specific question
    (keyword syntax, %block, methodology, basis pairing). If the
    ``indexed`` field comes back False, surface the ``hint`` to the
    user verbatim — it asks them to drop the manual into the
    Literature tab and call index_new_pdf.

    Returns JSON: {indexed, doc_ids, hint}.
    """
    return _dumps(delfin_api.check_orca_manual_indexed())


def tool_index_new_pdf(
    path: str,
    doc_id: str = "",
    title: str = "",
) -> str:
    """Add a PDF to the doc-search index.

    Use after the user drops a new manual / paper into the Literature
    tab so subsequent search_docs calls find it. Re-builds the
    existing index plus the new PDF.

    Returns JSON: {ok, doc_id, title, sections_indexed, index_path,
    error}.

    Args:
        path: absolute path to the PDF on disk.
        doc_id: explicit identifier (defaults to filename stem).
        title: human-readable title (defaults to filename stem).
    """
    import json as _json
    return _json.dumps(
        delfin_api.index_new_pdf(
            path, doc_id=doc_id, title=title,
        ),
        separators=(",", ":"),
    )


def tool_list_delfin_features(category: str = "") -> str:
    """Browse the curated catalog of DELFIN concepts/features.

    Use before explain_delfin_feature when you're not sure of the
    exact concept name. Each entry: {name, category, summary
    (truncated to 140 chars)}.

    Args:
        category: optional filter (config / workflow / module /
            agent / methodology).
    """
    import json as _json
    return _json.dumps(
        delfin_api.list_delfin_features(category=category),
        separators=(",", ":"),
    )


def tool_explain_delfin_feature(name: str) -> str:
    """Explain a DELFIN concept (CONTROL keys, Smart Recalc, OCCUPIER, …).

    Use when the user asks "how does X work in DELFIN?" or "what
    does <feature> do?". Returns curated prose + source-file pointers
    so you can read deeper if needed. Unknown name → JSON with
    candidates and available list.

    Available concepts: control, control_keys, relativistic_methods,
    pipeline, smart_recalc, occupier, guppy, csp, mlp, modes,
    permissions, co2, tadf_xtb, hyperpol, outcomes, session_boot,
    live_state.

    Args:
        name: concept name (case-insensitive; "-" / " " also ok).
    """
    import json as _json
    return _json.dumps(
        delfin_api.explain_delfin_feature(name),
        separators=(",", ":"),
    )


def tool_list_active_calculations() -> str:
    """Live list of the scheduler's running/pending jobs (read-only).

    Returns JSON list of {job_id, name, status, runtime_s, directory}
    entries. Empty when no jobs are active -- which says nothing about
    folders on disk: a calculation submitted elsewhere, or one that
    crashed, is not in this list. For "which of these folders is still
    running" read the ``outcome`` column of extract_energy_table
    (running or crashed / no output yet / failed (exit code N)).
    """
    return _dumps(delfin_api.list_active_calculations())


def tool_plot_energy_correlation(
    folders: str,
    x: str = "single_point",
    y: str = "gibbs",
    title: str = "",
    output_path: str = "",
) -> str:
    """Scatter plot one energy property against another across folders.

    Pearson correlation + linear best-fit line are drawn on top so the
    user can see at a glance whether ``y`` tracks ``x`` linearly.
    Returns JSON with path, n_points, title, properties=[x, y], and
    statistics={n, pearson_r, slope, intercept}.

    Args:
        folders: comma-separated absolute paths.
        x: gibbs | zpe | single_point.
        y: gibbs | zpe | single_point.
        title: figure title (auto-generated if empty).
        output_path: where to write the PNG (default: the agent workspace).
    """
    from dataclasses import asdict as _asdict
    folder_list = [f.strip() for f in folders.split(",") if f.strip()]
    result = delfin_api.plot_energy_correlation(
        folder_list, x=x, y=y, title=title, output_path=output_path)
    return _dumps(_asdict(result))


def tool_plot_orbital_diagram(
    folder: str,
    n_below: int = 5,
    n_above: int = 5,
    title: str = "",
    output_path: str = "",
) -> str:
    """Render an MO level diagram around HOMO/LUMO; PNG → workspace.

    Reads the LAST ORBITAL ENERGIES block from the folder's largest
    .out, then draws horizontal lines at each orbital's eV value.
    HOMO highlighted blue, LUMO red. JSON return carries the PNG path
    so the dashboard's inline-render hook displays it in chat.

    Args:
        folder: absolute path to one calculation folder.
        n_below: occupied orbitals to show below HOMO (default 5).
        n_above: virtuals above LUMO (default 5).
        title: optional figure title.
        output_path: where to write the PNG (default: the agent workspace).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.plot_orbital_diagram(
            folder, n_below=n_below, n_above=n_above, title=title, output_path=output_path)),
        separators=(",", ":"),
    )


def tool_plot_optimization_convergence(
    folder: str,
    title: str = "",
    output_path: str = "",
) -> str:
    """Render energy + ΔE per cycle for an Opt run; PNG → workspace.

    Two panels: absolute energy (Eh) and ΔE (kcal/mol on symlog).
    Title carries the converged/not-converged status. Direct answer
    to 'why did the optimization take 50 steps?'.
        output_path: where to write the PNG (default: the agent workspace).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.plot_optimization_convergence(
            folder, title=title, output_path=output_path)),
        separators=(",", ":"),
    )


def tool_plot_uvvis_spectrum(
    folder: str,
    fwhm_nm: float = 20.0,
    wavelength_min: float = 200.0,
    wavelength_max: float = 800.0,
    n_points: int = 1000,
    title: str = "",
    output_path: str = "",
) -> str:
    """Gaussian-broadened UV/Vis from TDDFT; PNG → workspace.

    Uses the LAST ABSORPTION SPECTRUM block from the folder's .out.
    Stick spectrum drawn underneath the broadened curve.

    Args:
        folder: absolute path to a TDDFT calc folder.
        fwhm_nm: broadening FWHM in nm (default 20).
        wavelength_min, wavelength_max: plot window in nm.
        n_points: convolution grid resolution.
        title: optional figure title.
        output_path: where to write the PNG (default: the agent workspace).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.plot_uvvis_spectrum(
            folder,
            fwhm_nm=fwhm_nm,
            wavelength_min=wavelength_min,
            wavelength_max=wavelength_max,
            n_points=n_points,
            title=title, output_path=output_path)),
        separators=(",", ":"),
    )


def tool_plot_scf_convergence(
    folder: str,
    cycle_index: int = -1,
    title: str = "",
    output_path: str = "",
) -> str:
    """Plot SCF iteration curves (energy vs iteration); PNG → workspace.

    For multi-cycle output (geom optimization), draws one curve per
    geom step. Set cycle_index >= 0 to plot a single cycle.
    Default = -1 (treat as None → all cycles overlaid).

    Direct answer to 'why does the SCF not converge?'.
        output_path: where to write the PNG (default: the agent workspace).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    ci = None if int(cycle_index) < 0 else int(cycle_index)
    return _json.dumps(
        _asdict(delfin_api.plot_scf_convergence(
            folder, cycle_index=ci, title=title, output_path=output_path)),
        separators=(",", ":"),
    )


def tool_plot_population_charges(
    folder: str,
    method: str = "mulliken",
    title: str = "",
    output_path: str = "",
) -> str:
    """Bar chart of atomic charges (Mulliken or Loewdin); PNG → workspace.

    Args:
        folder: absolute path to a calc folder.
        method: 'mulliken' (default) or 'loewdin'.
        title: optional figure title.
        output_path: where to write the PNG (default: the agent workspace).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.plot_population_charges(
            folder, method=method, title=title, output_path=output_path)),
        separators=(",", ":"),
    )


def tool_plot_vibrational_spectrum(
    folder: str,
    fwhm_cm: float = 12.0,
    freq_min: float = 0.0,
    freq_max: float = 4000.0,
    n_points: int = 1500,
    title: str = "",
    output_path: str = "",
) -> str:
    """Lorentzian-broadened IR spectrum from full mode list; PNG.

    Direct answer to 'what does the IR spectrum look like?' / 'which
    vibrational modes are IR-active?'.

    Args:
        folder: absolute path to a Freq calc folder.
        fwhm_cm: Lorentzian FWHM in cm-1 (default 12).
        freq_min, freq_max: window in cm-1 (default 0-4000).
        n_points: convolution grid resolution.
        title: optional figure title.
        output_path: where to write the PNG (default: the agent workspace).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.plot_vibrational_spectrum(
            folder,
            fwhm_cm=fwhm_cm,
            freq_min=freq_min,
            freq_max=freq_max,
            n_points=n_points,
            title=title, output_path=output_path)),
        separators=(",", ":"),
    )


def tool_find_calculation_extreme(
    folders: str,
    property: str = "gibbs",
    extreme: str = "min",
    n: int = 5,
) -> str:
    """The N lowest/highest folders by a property, PER METHOD.

    Returns {"note", "root", "property_requested", "property_used",
    "groups": [{"method", "rows"}], "skipped": [{"folder", "reason",
    "outcome"}]}. Folders are given relative to "root", the directory
    they all share, so a long path is said once:
    within each method (functional/basis) the top n rows, ranked; groups
    are not ranked against each other, because a total energy compares
    only within one method. "Find the .out with the lowest Gibbs energy"
    is answered per method.

    Every folder that is not in a group is in "skipped" with the reason
    -- missing, no output (the outcome says whether it is still running,
    crashed or never started), or the property is not in its output.
    When NO folder carries the requested property but single point
    energies are there, the ranking uses single_point and says so in
    property_used and in the note; an archive of single points has no
    Gibbs energy to rank by.

    Args:
        folders: comma-separated absolute paths.
        property: gibbs (default) | zpe | single_point | imag_freqs |
            walltime_s.
        extreme: "min" (lowest, default) or "max" (highest).
        n: how many top entries per method to return (default 5).
    
    """
    folder_list = [f.strip() for f in folders.split(",") if f.strip()]
    res = delfin_api.find_calculation_extreme_explained(
        folder_list, property=property, extreme=extreme, n=int(n),
    )
    # One root for every folder the answer names (ranked rows AND skipped):
    # the rows and the skipped folders are relativised against the SAME
    # root, so root + folder always joins to the real path. Relativising
    # the rows to a rows-only root and then reporting a shallower root
    # over rows+skipped pointed at a folder that does not exist.
    root = _common_root([r.get("folder") for r in res["rows"] + res["skipped"]])
    out = _grouped_by_method(res["rows"], root=root)
    out["property_requested"] = res["property_requested"]
    out["property_used"] = res["property_used"]
    out["skipped"] = _relative_to_root(res["skipped"], root)
    if res["property_used"] != res["property_requested"]:
        out["note"] += (f" No folder carries {res['property_requested']}; "
                        f"ranked by {res['property_used']} instead.")
    if not res["rows"]:
        out["note"] += (" Nothing to rank: 'skipped' says why each "
                        "folder is left out.")
    return _dumps(out)


def tool_extract_imaginary_frequencies(folder: str) -> str:
    """List imaginary modes (n_imag, mode_index, frequency_cm) for one folder.

    Reads the largest ``*.out`` containing a VIBRATIONAL FREQUENCIES
    block and returns:

    - ``n_imag``: count of imaginary modes
    - ``modes``: list of {mode_index, frequency_cm}
    - ``most_negative``: most negative cm**-1 value (None if no imag)
    - ``is_minimum`` (n_imag == 0), ``is_ts`` (n_imag == 1)
    - ``error``: filled when no Freq output is present

    Use this when the user asks "is X a minimum?" / "find the TS" /
    "compare imaginary frequencies". Combine with
    ``compare_across_functionals`` to scan many folders.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_imaginary_frequencies(folder)),
        separators=(",", ":"),
    )


def tool_compare_calculations(folder_a: str, folder_b: str) -> str:
    """Side-by-side diff of two calculation folders.

    Returns: method/basis/dispersion/solvent match flags, both
    functionals, bases, dispersion corrections, solvents and solvation
    models (``dispersion_match`` null: a side's correction was unread),
    Gibbs/SPE for each, ``delta_*_kcal`` (B - A in kcal/mol), imag-freq
    counts, and human notes (e.g. "different functional", "B has 1 imag
    freq — not a minimum").

    Use this when the user wants to compare two single calculations
    head-to-head. For more than 2 folders use
    ``compare_across_functionals``.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.compare_calculations(folder_a, folder_b)),
        separators=(",", ":"),
    )


def tool_compare_across_functionals(
    folders: str,
    include_imag: bool = True,
    sort_by: str = "gibbs",
) -> str:
    """Multi-folder comparison table grouped by method (functional/basis).

    Returns {"note", "groups": [{"method", "rows"}]}: one row per folder
    with functional, basis, gibbs, single_point, zpe, n_imag,
    is_minimum, status. Sorting by gibbs (default), single_point or zpe
    orders rows WITHIN a method; groups are never ranked against each
    other, because a total energy compares only within one method.
    Answers "which run is lowest within each method" and "compare
    imaginary frequencies across functionals" -- not "which functional
    gives the lowest minimum", which has no answer.

    Args:
        folders: comma-separated absolute paths.
        include_imag: if True (default), also extract imaginary-freq
            counts (slightly slower but usually wanted).
        sort_by: gibbs | single_point | zpe | functional | folder.
    
    """
    from dataclasses import asdict as _asdict
    folder_list = [f.strip() for f in folders.split(",") if f.strip()]
    rows = delfin_api.compare_across_functionals(
        folder_list, include_imag=include_imag, sort_by=sort_by,
    )
    return _dumps(_grouped_by_method([_asdict(r) for r in rows]))


def tool_extract_orbital_energies(folder: str) -> str:
    """Pull the LAST ORBITAL ENERGIES block + HOMO/LUMO/gap.

    Returns the full orbital list (index, occupation, energy_eh,
    energy_ev) plus homo_index/lumo_index/homo_ev/lumo_ev/gap_ev.
    Direct answer to "where is the HOMO?" / "how large is the gap?".
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_orbital_energies(folder)),
        separators=(",", ":"),
    )


def tool_extract_excited_states(folder: str) -> str:
    """Pull the TDDFT/CIS transition table from a folder's .out.

    Selects the LAST ABSORPTION SPECTRUM block (post-optimization).
    Each row has state_from, state_to, energy_ev, energy_cm,
    wavelength_nm, fosc. Use for UV/Vis spectrum analysis. Also answers
    the questions the table alone did not: first_bright (the lowest
    bright transition, wherever it lies -- the UV included), brightest,
    brightest_visible (the strongest bright line inside
    visible_range_nm), first_bright_visible (the lowest bright line
    inside it) and strongest_visible (the strongest line inside it at
    ANY strength, so a dark visible line is not read as no line), each
    as {index, state, wavelength_nm, energy_ev, fosc, line, in_visible}
    -- with the definitions stated (bright_threshold_fosc,
    visible_range_nm) so the answer can be quoted with its rule. Every
    transition row also carries bright and in_visible. null when no
    transition qualifies, and visible_note then says why (the bright
    lines lie in the UV at ..., the strongest visible line is dark at
    ...).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_excited_states(folder)),
        separators=(",", ":"),
    )


def tool_extract_dipole(folder: str) -> str:
    """Pull the dipole-moment vector + magnitude from a folder's .out.

    Returns dx/dy/dz (a.u.), magnitude_au, and magnitude_debye
    (computed if ORCA didn't print Debye explicitly).
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_dipole(folder)),
        separators=(",", ":"),
    )


def tool_extract_optimization_trajectory(folder: str) -> str:
    """Per-cycle energies + convergence flag for an Opt run.

    Each row carries cycle, energy_eh, delta_e (Δ to previous cycle).
    ``converged`` follows ORCA's OPTIMIZATION RUN DONE / HAS
    CONVERGED markers. Useful for "why did the optimization take 50
    steps?" and trajectory plotting.
    
    A single point (one energy, no optimization block) is an error,
    not a one-cycle trajectory.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_optimization_trajectory(folder)),
        separators=(",", ":"),
    )


def tool_extract_scf_convergence(folder: str) -> str:
    """Per-iteration SCF history for every geom-step in a folder.

    Returns one entry per SCF cycle with the full iteration table
    (iteration #, energy, ΔE, max density change). Useful for
    'why does the SCF not converge?' diagnostics + plotting
    energy(iter) curves to spot oscillation / divergence.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_scf_convergence(folder)),
        separators=(",", ":"),
    )


def tool_extract_mulliken_charges(folder: str) -> str:
    """Mulliken atomic charges + spin populations from .out.

    Returns the LAST Mulliken block (post-optimization). Open-shell
    calculations include spin_population per atom; closed-shell omit
    it. Direct answer to 'what is the charge distribution?'.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_mulliken_charges(folder)),
        separators=(",", ":"),
    )


def tool_extract_loewdin_charges(folder: str) -> str:
    """Loewdin atomic charges (basis-set-stable alternative to Mulliken).

    Loewdin charges are the preferred metric for cross-method
    comparison (Mulliken charges depend on basis-set choice). Same
    return shape as extract_mulliken_charges.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_loewdin_charges(folder)),
        separators=(",", ":"),
    )


def tool_extract_vibrational_modes(folder: str) -> str:
    """All vibrational modes (real + imaginary) + IR intensities.

    Each row: mode_index, frequency_cm, ir_intensity (km/mol if
    present), is_imaginary. Use for full vibrational spectrum
    analysis or to pick a mode for animation.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_vibrational_modes(folder)),
        separators=(",", ":"),
    )


def tool_extract_delfin_json(folder: str) -> str:
    """Read the structured DELFIN_Data.json pipeline state.

    Returns workflow_stages, per-stage energies + timings, total
    cost (USD), and raw_keys (for schema-version discovery).
    Direct answer to 'what has the pipeline done so far?'.
    """
    import json as _json
    from dataclasses import asdict as _asdict
    return _json.dumps(
        _asdict(delfin_api.extract_delfin_json(folder)),
        separators=(",", ":"),
    )


def tool_extract_calc_summary_table(folders: str) -> str:
    """Multi-property comparison row per folder.

    For each folder: functional, basis, gibbs, single_point, zpe,
    HOMO/LUMO/gap, n_imag, dipole_debye, walltime. Useful for
    benchmark tables across methods/molecules.

    Args:
        folders: comma-separated absolute paths.
    """
    from dataclasses import asdict as _asdict
    folder_list = [f.strip() for f in folders.split(",") if f.strip()]
    rows = delfin_api.extract_calc_summary_table(folder_list)
    return _dumps([_asdict(r) for r in rows])


def tool_stop_dry_run(workspace: str) -> str:
    """List DELFIN processes that would be signaled (no actual signal sent)."""
    rc = delfin_api.stop(workspace=workspace, dry_run=True)
    return _format_result(rc, action="stop_dry_run", dry_run=True)


# ---------------------------------------------------------------------------
# Mutating tool implementations (require allow_mutate=True)
# ---------------------------------------------------------------------------

def tool_cleanup(
    orca: bool = False,
    dry_run: bool = True,
    workspace: str = "",
    scratch: str = "",
    allow_mutate: bool = False,
) -> str:
    """Remove DELFIN scratch artifacts.

    Defaults to dry_run=True for safety.  To actually delete, pass
    dry_run=False AND allow_mutate=True.
    """
    if not dry_run and not allow_mutate:
        return _refuse_mutation("cleanup")
    rc = delfin_api.cleanup(
        orca=orca, dry_run=dry_run, workspace=workspace,
        scratch=scratch or None,
    )
    return _format_result(rc, action="cleanup", dry_run=dry_run)


def tool_stop(
    signal_name: str = "INT",
    workspace: str = "",
    dry_run: bool = True,
    cleanup_after: bool = False,
    wait_seconds: float = 3.0,
    allow_mutate: bool = False,
) -> str:
    """Signal running DELFIN processes."""
    if not dry_run and not allow_mutate:
        return _refuse_mutation("stop")
    rc = delfin_api.stop(
        workspace=workspace, signal_name=signal_name, dry_run=dry_run,
        cleanup_after=cleanup_after, wait_seconds=wait_seconds,
    )
    return _format_result(rc, action="stop", dry_run=dry_run)


def tool_pipeline_prepare(
    control_file: str = "CONTROL.txt",
    overwrite: bool = False,
    allow_mutate: bool = False,
) -> str:
    """Generate a CONTROL.txt template (``delfin --define``)."""
    if not allow_mutate:
        return _refuse_mutation("pipeline_prepare")
    rc = delfin_api.pipeline_prepare(control_file=control_file, overwrite=overwrite)
    return _format_result(rc, action="pipeline_prepare")


def tool_pipeline_run(
    control_file: str = "CONTROL.txt",
    cleanup: bool = True,
    recalc: bool = False,
    overwrite: bool = False,
    define: str = "",
    extra_args: str = "",
    allow_mutate: bool = False,
) -> str:
    """Run the full DELFIN pipeline."""
    if not allow_mutate:
        return _refuse_mutation("pipeline_run")
    extras = extra_args.split() if extra_args else None
    rc = delfin_api.pipeline_run(
        control_file=control_file, cleanup=cleanup, recalc=recalc,
        overwrite=overwrite, define=define or None, extra_args=extras,
    )
    return _format_result(rc, action="pipeline_run")


def tool_run_orca_input(
    input_file: str = "",
    output: str = "",
    allow_mutate: bool = False,
) -> str:
    """Run ORCA on a .inp file via DELFIN's ORCA resolver."""
    if not allow_mutate:
        return _refuse_mutation("run_orca_input")
    rc = delfin_api.run_orca_input(
        input_file=input_file or None, output=output or None,
    )
    return _format_result(rc, action="run_orca_input")


def tool_co2(
    define: bool = False,
    force: bool = False,
    recalc: bool = False,
    charge: int = 0,
    multiplicity: int = 0,
    solvent: str = "",
    metal: str = "",
    broken_sym: str = "",
    allow_mutate: bool = False,
) -> str:
    """CO2 Coordinator workflow."""
    if not allow_mutate:
        return _refuse_mutation("co2")
    rc = delfin_api.co2(
        define=define, force=force, recalc=recalc,
        charge=charge if charge else None,
        multiplicity=multiplicity if multiplicity else None,
        solvent=solvent or None, metal=metal or None,
        broken_sym=broken_sym or None,
    )
    return _format_result(rc, action="co2")


def tool_tadf_xtb(extra_args: str = "", allow_mutate: bool = False) -> str:
    """Run the TADF xTB workflow."""
    if not allow_mutate:
        return _refuse_mutation("tadf_xtb")
    extras = extra_args.split() if extra_args else None
    rc = delfin_api.tadf_xtb(extra_args=extras)
    return _format_result(rc, action="tadf_xtb")


def tool_hyperpol(extra_args: str = "", allow_mutate: bool = False) -> str:
    """Run the hyperpolarisability workflow."""
    if not allow_mutate:
        return _refuse_mutation("hyperpol")
    extras = extra_args.split() if extra_args else None
    rc = delfin_api.hyperpol(extra_args=extras)
    return _format_result(rc, action="hyperpol")


# ---------------------------------------------------------------------------
# Chemotion ELN (delfin/lab/eln_tools.py). FOUR reads and one write. The
# write is registered here, on this agent-started server, WITHOUT
# ``_host_gated`` -- and the omission is the design: this server is started
# with DELFIN_OPS_ALLOW_MUTATE=1, so the host gate would wave a draft
# through on a standing permission granted once for calculations. An ELN
# write is a different act every time (an element the API cannot undelete),
# so its gate is one approval PER WRITE, filed and signed by a person
# (delfin/lab/eln_write.py), which no environment variable and no tool
# argument can satisfy. The reads carry no gate at all.
# ---------------------------------------------------------------------------

def _eln(name: str, arguments: dict) -> str:
    """Run one ELN tool function. ``permissions`` stays None on purpose.

    The eln_* entry points take the session's ``KitToolPermissions`` only
    so a refusal here can SAY which permission mode decided nothing. From
    this server there is no such session, so None is passed and nothing is
    read as consent.
    """
    from delfin.lab import eln_tools
    return _safe(name, lambda: eln_tools.execute(name, arguments, None))()


def tool_eln_find(collection: str = "", element: str = "samples",
                  query: str = "", max_pages: int = 20, smiles: str = "",
                  inchikey: str = "", in_full: bool = False) -> str:
    """Chemotion ELN read: your collections, one collection's elements, or a STRUCTURE.

    ``element="collections"`` (no ``collection``) lists the collections
    this account can read, own and shared, with their ids. Any other
    element searches inside ``collection`` (its name or id), which the
    search needs. ``query`` is a JSON OBJECT as a string (the search body
    the server takes).

    ``smiles`` or ``inchikey`` asks a different question -- "is this
    MOLECULE in the notebook, whatever it was called" -- and is answered by
    the structure the samples carry, not by their names: the SMILES is
    canonicalised (RDKit) to the InChIKey the notebook stores, and a row
    counts as a match only when its own molecule carries that exact key.
    Give one of the two, never both. Nothing is written.

    ``in_full`` reads every match one by one: a list says nothing about a
    sample's analyses or a reaction's materials, so a question about those
    ("which samples have no analysis?") needs it. Research plans are listed
    per collection and cannot be searched.
    """
    args: dict = {"element": element or "samples", "max_pages": max_pages}
    if collection:
        args["collection"] = collection
    if query:
        args["query"] = query
    if smiles:
        args["smiles"] = smiles
    if inchikey:
        args["inchikey"] = inchikey
    if in_full:
        args["in_full"] = True
    return _eln("eln_find", args)


def tool_eln_read(element: str = "samples", id: "str | int" = "") -> str:
    """Chemotion ELN read: one element in full, with its analyses.

    ``element``: samples, reactions, research_plans, wellplates, screens,
    cell_lines, device_descriptions, vessels, macromolecule_sample or
    generic_elements. ``id`` is a number (a vessel's is a uuid).
    """
    if str(id).strip().isdigit():
        id = int(id)
    return _eln("eln_read", {"element": element or "samples", "id": id})


def _given(**args) -> dict:
    """The arguments a caller filled in; a JSON text becomes its value."""
    out = {}
    for key, value in args.items():
        if value in ("", None, 0, False) or value == []:
            continue
        if isinstance(value, str) and value.lstrip()[:1] in ("[", "{"):
            try:
                value = json.loads(value)
            except ValueError:
                pass
        out[key] = value
    return out


def _numbers(value) -> list:
    """``"12, 15"``, ``12`` or a list, as a list."""
    if isinstance(value, str):
        return [p.strip() for p in value.strip("[] ").split(",") if p.strip()]
    return value if isinstance(value, list) else [value]


def tool_eln_search(mode: str = "", element: str = "", collection: str = "",
                    id: int = 0, smiles: str = "", inchikey: str = "",
                    threshold: float = 0, text: str = "", field: str = "",
                    filters: "str | list | dict" = "", combine: str = "",
                    created_from: str = "", created_to: str = "",
                    changed_from: str = "", changed_to: str = "",
                    product_only: bool = False, page: int = 0,
                    per_page: int = 0) -> str:
    """Chemotion ELN read: search by structure, text, field or date.

    ``mode`` with what it needs (``collection`` defaults to 'All',
    ``element`` to samples):

    * ``exact`` / ``substructure`` / ``similar`` (threshold): ``smiles``
    * ``text``: ``text``, and ``field`` (name, short_label, formula, cas,
      iupac_name, status, ...) or any
    * ``filter``: ``filters`` [{"field": "location", "is": "contains",
      "value": "fridge"}], joined by ``combine`` and/or. Fields such as
      name, location, purity, amount, melting_point [low, high], status,
      temperature, description, analysis_kind, analysis_text
    * ``list``: newest change first; ``created_from``/``created_to`` or
      ``changed_from``/``changed_to`` (YYYY-MM-DD), ``product_only``
    * ``comments`` (element, id); ``literature`` (element, id; or collection)

    The answer says how many there are in all and how to get the next page.
    """
    return _eln("eln_search", _given(
        mode=mode, element=element, collection=collection, id=id,
        smiles=smiles, inchikey=inchikey, threshold=threshold, text=text,
        field=field, filters=filters, combine=combine,
        created_from=created_from, created_to=created_to,
        changed_from=changed_from, changed_to=changed_to,
        product_only=product_only, page=page, per_page=per_page))


def tool_eln_files(action: str = "files", element: str = "", id: int = 0,
                   dataset: int = 0, box: int = 0, page: int = 0,
                   per_page: int = 0) -> str:
    """Chemotion ELN read: which files there are. Copies none.

    ``files`` (element, id; ``dataset`` for one in full): the analyses with
    datasets, texts and file ids. ``inbox`` (``box`` for a device folder):
    files that belong to no element yet. ``reports``: the reports made.
    """
    return _eln("eln_files", _given(
        action=action, element=element, id=id, dataset=dataset, box=box,
        page=page, per_page=per_page))


def _eln_download_args(action: str = "", element: str = "", id: int = 0,
                       box: int = 0, file_ids="", kind: str = "", ids="",
                       everything: bool = False, collection: str = "",
                       page: int = 0) -> dict:
    # The two actions share no argument that says which: ids of files, or a kind.
    if not action and bool(file_ids) != bool(kind):
        action = "download" if file_ids else "export"
    args = _given(action=action, element=element, id=id, box=box, kind=kind,
                  everything=everything, collection=collection, page=page)
    for key, value in (("files", file_ids), ("ids", ids)):
        if value not in ("", None, 0, []):
            args[key] = _numbers(value)
    return args


def tool_eln_download(action: str = "", element: str = "", id: int = 0,
                      box: int = 0, file_ids: "str | int | list" = "",
                      kind: str = "", ids: "str | int | list" = "",
                      everything: bool = False, collection: str = "",
                      page: int = 0) -> str:
    """Copy files from the Chemotion ELN into the workspace (eln_files/).

    ``action`` ``download``: ``file_ids`` as ``eln_files`` lists them, with their
    ``element`` and ``id`` (or element ``inbox``, with ``box``). ``export``:
    ``kind`` table, structures, reaction_smiles (``ids`` or ``everything``
    of a ``collection``) or reaction_document (one id in ``ids``).
    At most 20 files and 50 MB each. Changes nothing in the notebook, never
    replaces a file here, and opens or runs none.
    """
    return _eln("eln_download", _eln_download_args(
        action, element, id, box, file_ids, kind, ids, everything,
        collection, page))


def tool_eln_pending() -> str:
    """Chemotion ELN: the writes waiting for a person's approval, and the
    approved ones not sent yet (``eln_send`` sends one)."""
    return _eln("eln_pending", {})


def _keeps_its_call(fn):
    """``fn`` with its call kept on the request it files, for ``eln_send``.

    The agent's own dispatch has set the call already when it runs ``fn``.
    """
    import functools
    import inspect

    @functools.wraps(fn)
    def run(*args, **kwargs):
        from delfin.lab import eln_write
        if eln_write.CURRENT_CALL.get() is not None:
            return fn(*args, **kwargs)
        given = inspect.signature(fn).bind(*args, **kwargs).arguments
        token = eln_write.CURRENT_CALL.set(
            (fn.__name__[len("tool_"):], dict(given)))
        try:
            return fn(*args, **kwargs)
        finally:
            eln_write.CURRENT_CALL.reset(token)
    return run


@_keeps_its_call
def tool_eln_draft(element: str = "", name: str = "",
                   collection_id: int = 0, materials: str = "",
                   approval: str = "", scheme: str = "",
                   structure: str = "", allow_duplicate: bool = False) -> str:
    """Create ONE element in the Chemotion ELN as a DRAFT.

    A name in a collection and little else; for a structure, amounts, a
    reaction's materials or any text use ``eln_change``.

    ``materials`` is a JSON OBJECT as a string (``{"reactants": [ids]}``).
    ``scheme`` (a reaction drafted from a page or picture) is a JSON
    OBJECT as a string: the SMILES read off it plus the ``source``
    page/figure, the same shape ``check_scheme`` takes. A scheme that
    fails the RDKit check is answered ``scheme_failed`` and files
    nothing — the refusal arrives before any approval request.
    Without ``approval`` a request is filed and the refusal names the draft,
    its id and the person's command; with one, the same body is sent once.

    ``structure`` is the sample's own SMILES, and it is what the duplicate
    lookup compares: a collection that already holds it answers
    ``duplicate_found`` naming the existing sample (id, name, amount) instead
    of filing a second one. It is a CALL argument and not a field, because
    fields are the body the create route receives and that body is a shape a
    capture must establish. ``allow_duplicate`` is the chemist's answer
    "create a second one anyway": the same call with it set files the draft.
    """
    args: dict = {"element": element, "name": name}
    if structure:
        args["structure"] = structure
    if allow_duplicate:
        args["allow_duplicate"] = True
    if collection_id:
        args["collection_id"] = collection_id
    if materials:
        # Parsed, like `scheme` below, because this signature declares it a
        # JSON object and a string reached _draft as a value the mismatch
        # check cannot read (it returned [] for a non-dict) and draft_body
        # cannot use (it drops one). The draft was then filed with NO
        # materials and NO refusal, and the approval text showed no counts
        # -- quieter than a wrong draft. A malformed string is answered, not
        # dropped.
        try:
            args["materials"] = json.loads(materials)
        except ValueError as exc:
            return _dumps({"error": f"materials must be a JSON object: {exc}",
                           "code": "bad_materials"})
    if scheme:
        try:
            args["scheme"] = json.loads(scheme)
        except ValueError as exc:
            return _dumps({"error": f"scheme must be a JSON object: {exc}",
                           "code": "bad_scheme"})
    if approval:
        args["approval"] = approval
    return _eln("eln_draft", args)


def tool_eln_send(approval: str = "") -> str:
    """Send ONE ELN write a person approved, exactly as it was filed.

    ``approval`` is the request id (``eln-...``) and all this takes: the
    stored call is used, so nothing is typed again. One id, one send. A
    request that is not approved yet, expired or used is refused, and so is
    one whose element or file changed since.
    """
    return _eln("eln_send", {"approval": approval})


def tool_eln_approve(request_id: str = "") -> str:
    """Refused: approving an ELN write is a person's command."""
    return _eln("eln_approve", {"request_id": request_id})


def tool_check_scheme(scheme: str = "") -> str:
    """Check a reaction scheme read off a PDF page or picture, read-only.

    ``scheme`` is a JSON object: ``{"reactants": [SMILES...], "reagents":
    [SMILES...], "products": [SMILES...], "source": "page 3, scheme 2"}``
    (reactants/reagents may also be given as a single SMILES string).
    Every structure is parsed and sanitised with RDKit; the scheme then
    needs every product element present on the left side and the formal
    charge to balance across the arrow. Atom counts are NOT required to
    match — drawn schemes omit byproducts on purpose, and the verdict
    says so. Nothing is filed, written or sent: this is the check a
    specialist runs BEFORE ``eln_draft`` (which refuses an unchecked
    failing scheme itself, whether or not this tool was called).
    """
    import json as _json
    try:
        data = _json.loads(scheme) if str(scheme).strip() else {}
    except ValueError as exc:
        return _dumps({"ok": False,
                       "reasons": [f"scheme must be a JSON object: {exc}"],
                       "species": {}, "source": ""})
    from delfin.lab import scheme_check
    verdict = scheme_check.check_scheme(data)
    out = scheme_check._public(verdict)
    out["summary"] = scheme_check.summarize(verdict)
    return _dumps(out)


@_keeps_its_call
def tool_eln_attach(path: str = "", element_type: str = "",
                    element_id: int = 0, filename: str = "",
                    approval: str = "") -> str:
    """Attach ONE file to ONE ELN element, after a person's approval.

    ``path`` is a file on this machine (a lab run's export, a spectrum). It
    arrives as a new analysis named after the file; to give it a kind, a text
    or several files, use ``eln_change`` with ``add_analysis``. Without
    ``approval`` the request is filed and the refusal names what would be
    written, its id and the person's command. ``element_type`` is
    ``Sample``, ``Reaction`` or ``ResearchPlan``.
    """
    args: dict = {}
    for key, value in (("path", path), ("element_type", element_type),
                       ("filename", filename), ("approval", approval)):
        if value:
            args[key] = value
    if element_id:
        args["element_id"] = element_id
    return _eln("eln_attach", args)


@_keeps_its_call
def tool_eln_change(action: str = "", element: str = "", id: str = "",
                    collection: str = "", fields: str = "",
                    files: str = "", from_collection: str = "",
                    allow_duplicate: bool = False,
                    approval: str = "") -> str:
    """Everyday work in the Chemotion ELN, after a person's approval.

    ``action`` with what it needs (``fields`` is a JSON OBJECT as a string;
    what stands in brackets is an argument of its own, never inside fields):

    * ``create_sample`` (collection): name, smiles, amount "250 mg",
      real_amount, purity "98 %", density, molarity, solvent, description,
      external_label, location, cas, melting_point, boiling_point [low, high].
    * ``create_reaction`` (collection): name, materials, status, temperature
      "80 °C", duration "16 h", conditions, description, observation,
      purification, start, stop, tlc_solvents, rf_value. ``materials`` is
      {"starting_materials", "reactants", "solvents", "products": [...]} and
      each entry is {"sample_id" or "smiles", name, amount, equivalent,
      real_amount, reference}. A sample_id takes a portion of that sample.
    * ``create_research_plan`` (collection): name, text, table {"columns",
      "rows"}, link_samples, link_reactions.
    * ``update_sample`` / ``update_reaction`` / ``update_research_plan``
      (id): the same fields; append_description and append_observation keep
      the present text; add_materials, and change_materials
      [{"sample_id", "amount", "real_amount", "equivalent"}]. A plan's
      text, table and links are added at its end.
    * ``add_analysis`` (element, id, files): name, kind ("1H NMR", "IR",
      "MS", "HPLC", ...), text, status, instrument.
    * ``create_collection``: fields {"name"}, the new one's name;
      ``collection`` is an existing one it goes into, left out at the top.
    * ``add_to_collection`` / ``move_to_collection`` (element, id,
      collection; from_collection for a move).
    * ``create_entries`` (collection): entries [{"ref", "action", "fields"}],
      several linked creates under ONE approval; a later one names an earlier
      as "@ref". For a whole experiment or a route. Example: [{"ref":
      "acid", "action": "create_sample", "fields": {"name": "acid", "smiles":
      "CC(=O)O", "amount": "1 g"}}, {"ref": "rxn", "action":
      "create_reaction", "fields": {"name": "ester", "materials":
      {"starting_materials": [{"sample_id": "@acid"}],
      "products": [{"smiles": "CCOC(C)=O"}]}}}]
    * ``edit_research_plan`` (id): edits [{"block", "find", "replace"}, ...];
      ``add_variations`` (id): variations [{temperature, duration, notes,
      materials}]; ``add_literature`` (element, id): doi, url or title, kind
      (citedOwn, citedRef or referTo).
    * ``create_`` / ``update_`` + ``wellplate``, ``screen``, ``cell_line``,
      ``device_description``, ``vessel``, ``macromolecule_sample``,
      ``generic_element``, and ``resize_wellplate``. A plate: name, size
      "12x8", readout_titles, wells {"A1": {"sample_id", "readouts"}}.
    * ``create_report``: name, kind, samples, reactions (ids).

    The skills eln-linked-entries and eln-other-elements list every field.

    ``id`` is one id or a comma list for collections; ``files`` one path or a
    JSON list. Without ``approval`` nothing is sent: the refusal names every
    change and the person's command. Nothing here deletes an element.
    """
    args: dict = {"action": action, "element": element,
                  "collection": collection,
                  "from_collection": from_collection}
    if fields:
        try:
            args["fields"] = (fields if isinstance(fields, dict)
                              else json.loads(fields))
        except ValueError as exc:
            return _dumps({"error": f"fields must be a JSON object: {exc}",
                           "code": "bad_fields"})
    if files:
        args["files"] = _list_argument(files)
    if id:
        args["id"] = [part.strip() for part in
                      str(id).strip("[] ").split(",") if part.strip()]
    if allow_duplicate:
        args["allow_duplicate"] = True
    if approval:
        args["approval"] = approval
    return _eln("eln_change", args)


def _list_argument(value) -> list:
    """One path, or a JSON list of them, as a list."""
    if isinstance(value, list):
        return value
    if str(value).lstrip().startswith("["):
        try:
            return json.loads(value)
        except ValueError:
            pass
    return [value]


def tool_eln_upload_run(run_id: str = "", collection_id: int = 1,
                        dry_run: bool = True, approval: str = "") -> str:
    """Upload ONE finished lab run's record to the Chemotion ELN, as drafts.

    The run is a ``delfin-agent lab run`` run: its ``record.json`` is mapped by
    ``record.to_chemotion`` -- the SAME model ``chemotion_import.zip`` holds --
    and each request of ``chemotion.request_sequence`` goes through
    ``eln_api.Client.send_approved``, which needs a grant a person signed.
    ``dry_run`` defaults to TRUE and prints the request sequence; without
    ``approval`` the call files the one request and answers with its id and the
    person's command; a second upload of the same run REFUSES and names the ids
    it already has, so no duplicate plan, reaction or sample is created.

    The person's command is ``delfin-agent lab upload RUN_ID``: the same call
    with no flag is the dry run, ``--send`` files the approval, ``--approval ID``
    sends it. It is named here because this tool is a WRITE (its dry run stores
    the plan it prints, so a person approves a digest that does not change under
    them) and the permission gate therefore refuses it wherever no dialog can be
    answered. A model refused that way has to be able to tell the person what to
    run instead, rather than describe a path they cannot take.

    Registered through ``_safe`` and never ``_host_gated``, for the reason the
    sibling writers give: this server runs with ``DELFIN_OPS_ALLOW_MUTATE=1``,
    a standing host grant, and an ELN write is a different act every time.
    """
    from delfin.lab import tools as _lab_tools

    args: dict = {"run_id": run_id, "dry_run": bool(dry_run)}
    if collection_id:
        # ``collection_id`` is typed int on this tool, but a caller at the MCP
        # boundary can hand it a string: refuse it here with a sentence rather
        # than raising out of the tool.
        try:
            args["collection_id"] = int(collection_id)
        except (TypeError, ValueError):
            return _dumps({"error": f"collection_id must be a whole number; "
                                    f"{collection_id!r} is not one. Nothing "
                                    "was built and nothing was sent.",
                           "code": "refused_bad_collection",
                           "tool": "eln_upload_run"})
    if approval:
        args["approval"] = approval
    return _dumps(_lab_tools.upload_run({}, args))


# ---------------------------------------------------------------------------
# geometry_edit — coordinate manipulation on instruction (read-only wrappers
# over delfin.tools.geometry_edit; chemistry toolset group, never always-on).
# ---------------------------------------------------------------------------

def tool_geometry_read_xyz(xyz: str) -> str:
    """Parse an xyz block into symbols, coords, charge, multiplicity."""
    return _dumps(delfin_api.geometry_read_xyz(xyz))


def tool_geometry_set_bond(xyz: str, i: int, j: int, length: float) -> str:
    """Set the i-j bond length (Angstrom), moving the smaller fragment."""
    return _dumps(delfin_api.geometry_set_bond(xyz, i, j, length))


def tool_geometry_set_angle(xyz: str, i: int, j: int, k: int,
                            degrees: float) -> str:
    """Set the i-j-k angle (vertex j, degrees), moving the smaller fragment."""
    return _dumps(delfin_api.geometry_set_angle(xyz, i, j, k, degrees))


def tool_geometry_set_dihedral(xyz: str, i: int, j: int, k: int, l: int,
                               degrees: float) -> str:
    """Set the i-j-k-l dihedral (degrees); refuses a dihedral across a ring."""
    return _dumps(delfin_api.geometry_set_dihedral(xyz, i, j, k, l, degrees))


def tool_geometry_translate(xyz: str, indices: list, vector) -> str:
    """Translate the selected atoms by a 3-vector (Angstrom)."""
    return _dumps(delfin_api.geometry_translate(xyz, indices, vector))


def tool_geometry_rotate(xyz: str, indices: list, axis, degrees: float) -> str:
    """Rotate the selected atoms about an axis through a centre by degrees."""
    return _dumps(delfin_api.geometry_rotate(xyz, indices, axis, degrees))


def tool_trajectory_xyz(orca_out: str) -> str:
    """Every CARTESIAN COORDINATES (ANGSTROEM) block of an ORCA output
    (relaxed scan, opt, IRC) as one multi-frame xyz {xyz, n_frames};
    write xyz to a file and show_molecule opens the rotation movie."""
    return _dumps(delfin_api.trajectory_xyz(orca_out))


def tool_geometry_add_atom(xyz: str, element: str, bonded_to: int,
                           bond_length: float) -> str:
    """Add an atom at a bond length from an existing atom."""
    return _dumps(delfin_api.geometry_add_atom(xyz, element, bonded_to,
                                               bond_length))


def tool_geometry_remove_atoms(xyz: str, indices: list) -> str:
    """Remove atoms by index; the remaining atoms are renumbered."""
    return _dumps(delfin_api.geometry_remove_atoms(xyz, indices))


def tool_geometry_replace_ligand(xyz: str, connect: int, ligand: str) -> str:
    """Replace the ligand on atom ``connect`` with an element or SMILES."""
    return _dumps(delfin_api.geometry_replace_ligand(xyz, connect, ligand))


def tool_geometry_mirror(xyz: str, plane: str = "yz") -> str:
    """Mirror the structure across a coordinate plane (xy/xz/yz)."""
    return _dumps(delfin_api.geometry_mirror(xyz, plane))


def tool_geometry_align_rmsd(mobile_xyz: str, reference_xyz: str) -> str:
    """Kabsch-align a mobile structure onto a reference; report the RMSD."""
    return _dumps(delfin_api.geometry_align_rmsd(mobile_xyz, reference_xyz))


def tool_frame_lineage(stage_dirs: list, rmsd_tol: float = 1e-3,
                       conn_required: bool = True) -> str:
    """Match pipeline-stage frames by geometry (never by index): lineage."""
    return _dumps(delfin_api.frame_lineage(stage_dirs, rmsd_tol=rmsd_tol,
                                           conn_required=conn_required))


def tool_geometry_merge(fragments: list) -> str:
    """Concatenate xyz fragments into one structure (earlier atoms first)."""
    return _dumps(delfin_api.geometry_merge(fragments))


def tool_geometry_freeze(xyz: str, indices: list) -> str:
    """Mark atoms frozen for a following constrained optimisation."""
    return _dumps(delfin_api.geometry_freeze(xyz, indices))


def tool_geometry_constraints_block(xyz: str) -> str:
    """ORCA %geom Constraints block for the structure's frozen atoms."""
    return _dumps(delfin_api.geometry_constraints_block(xyz))


def tool_geometry_build_smiles(smiles: str) -> str:
    """Embed a 3D structure from SMILES (RDKit)."""
    return _dumps(delfin_api.geometry_build_smiles(smiles))


def tool_geometry_write_orca_block(xyz: str, charge: int = 0,
                                   multiplicity: int = 1) -> str:
    """Serialise an xyz block as an ORCA coordinate block."""
    return _dumps(delfin_api.geometry_write_orca_block(xyz, charge,
                                                       multiplicity))


def tool_geometry_renumber(xyz: str, reference_xyz: str) -> str:
    """Renumber ``xyz`` onto ``reference_xyz`` atom order (atom_mapping).

    Returns the reordered xyz block, the renumbering table and checks. The
    tool writes nothing to disk: the caller (the structure expert) writes the
    NEW file with ``write_file``, whose gate refuses overwriting. A formula
    mismatch surfaces as an error, never silently.
    """
    return _dumps(structure_edit.renumber_to_reference(xyz, reference_xyz))


def tool_geometry_fix_hydrogens(xyz: str) -> str:
    """Add missing coordinating / implicit hydrogens to an xyz structure.

    Only adds hydrogens (never removes); placement uses DELFIN's covalent
    radii and connectivity. Returns the corrected xyz block and a diff; the
    tool writes nothing to disk (the expert writes the NEW file via
    ``write_file``, whose gate refuses overwriting).
    """
    return _dumps(structure_edit.fix_hydrogens(xyz))


def tool_geometry_diff(xyz: str, reference_xyz: str) -> str:
    """Per-atom diff of ``xyz`` against ``reference_xyz`` plus checks.

    Reports changed elements, moved atoms, composition equality and
    charge/multiplicity consistency.
    """
    return _dumps(structure_edit.structure_diff(xyz, reference_xyz))


def tool_weddell_judge(path: str = "", xyz: str = "", smiles: str = "",
                       mode: str = "full", config: str = "best",
                       max_findings: int = 20) -> str:
    """WEDDELL structure judge (delfin.weddell) of an .xyz file (``path``) or
    xyz text (``xyz``); read-only, writes nothing, reads no crystal data.

    mode=full: the calibrated battery on the first frame -> realism_score,
    n_findings, n_hard, findings [{type, where, detail, severity, hard, atoms,
    atom_names}] (hard first, at most max_findings). mode=coverage: the whole
    file as an ensemble -> coordination isomers built vs the Polya count (gap,
    verdict). smiles optional: without it the graph-based checks are skipped
    (notes say so) and coverage has no theoretical count. config: best (the
    best judge configuration DELFIN ships; default) | default (the judge as
    installed) | paper_2026 (the judge switches of the MANTA/WEDDELL paper).
    """
    return _dumps(delfin_api.weddell_judge(path=path, xyz=xyz, smiles=smiles,
                                           mode=mode, config=config,
                                           max_findings=max_findings))


# ---------------------------------------------------------------------------
# Server bootstrap
# ---------------------------------------------------------------------------

def run_server(argv: list[str] | None = None) -> None:
    """Start the MCP server on stdio."""
    parser = argparse.ArgumentParser(prog="delfin-ops-server")
    parser.add_argument(
        "--workspace",
        default=os.getcwd(),
        help="Default workspace directory used when tools take a workspace arg.",
    )
    args = parser.parse_args(argv)
    default_workspace = args.workspace

    from ..mcp_compat import load_server_class

    mcp = load_server_class()(
        "delfin-ops",
        instructions=(
            "DELFIN operations server. Run DELFIN workflows (pipeline, "
            "ORCA, TADF, hyperpol, CO2), inspect tool availability, and "
            "control running processes. Read-only tools are always safe; "
            "mutating tools need the host's grant, which no tool argument "
            "can set — ask the user, then let them grant it."
        ),
    )

    # Read-only — register module functions directly
    mcp.tool(name="qm_check")(_safe("qm_check", tool_qm_check))
    mcp.tool(name="csp_check")(_safe("csp_check", tool_csp_check))
    mcp.tool(name="mlp_check")(_safe("mlp_check", tool_mlp_check))
    mcp.tool(name="mlp_list_backends")(_safe("mlp_list_backends", tool_mlp_list_backends))
    mcp.tool(name="mlp_setup_probe")(_safe("mlp_setup_probe", tool_mlp_setup_probe))
    mcp.tool(name="mlp_setup_plan")(_safe("mlp_setup_plan", tool_mlp_setup_plan))
    mcp.tool(name="mlp_setup_verify_result")(_safe("mlp_setup_verify_result", tool_mlp_setup_verify_result))
    mcp.tool(name="analysis_check")(_safe("analysis_check", tool_analysis_check))
    mcp.tool(name="result_checks")(_safe("result_checks", tool_result_checks))
    mcp.tool(name="list_dashboard_patterns")(_safe("list_dashboard_patterns", tool_list_dashboard_patterns))
    mcp.tool(name="get_dashboard_pattern")(_safe("get_dashboard_pattern", tool_get_dashboard_pattern))
    # P1 — output parsing (read-only, structured returns)
    mcp.tool(name="parse_orca_output")(_safe("parse_orca_output", tool_parse_orca_output))
    mcp.tool(name="calc_status")(_safe("calc_status", tool_calc_status))
    mcp.tool(name="extract_spectra_table")(_safe("extract_spectra_table", tool_extract_spectra_table))
    mcp.tool(name="find_orca_errors")(_safe("find_orca_errors", tool_find_orca_errors))
    mcp.tool(name="extract_thermochem")(_safe("extract_thermochem", tool_extract_thermochem))
    mcp.tool(name="extract_energy_table")(_safe("extract_energy_table", tool_extract_energy_table))
    mcp.tool(name="find_calculation_extreme")(_safe("find_calculation_extreme", tool_find_calculation_extreme))
    # geometry_edit — coordinate manipulation on instruction (read-only)
    mcp.tool(name="geometry_read_xyz")(_safe("geometry_read_xyz", tool_geometry_read_xyz))
    mcp.tool(name="geometry_set_bond")(_safe("geometry_set_bond", tool_geometry_set_bond))
    mcp.tool(name="geometry_set_angle")(_safe("geometry_set_angle", tool_geometry_set_angle))
    mcp.tool(name="geometry_set_dihedral")(_safe("geometry_set_dihedral", tool_geometry_set_dihedral))
    mcp.tool(name="geometry_translate")(_safe("geometry_translate", tool_geometry_translate))
    mcp.tool(name="geometry_rotate")(_safe("geometry_rotate", tool_geometry_rotate))
    mcp.tool(name="trajectory_xyz")(_safe("trajectory_xyz", tool_trajectory_xyz))
    mcp.tool(name="geometry_add_atom")(_safe("geometry_add_atom", tool_geometry_add_atom))
    mcp.tool(name="geometry_remove_atoms")(_safe("geometry_remove_atoms", tool_geometry_remove_atoms))
    mcp.tool(name="geometry_replace_ligand")(_safe("geometry_replace_ligand", tool_geometry_replace_ligand))
    mcp.tool(name="geometry_mirror")(_safe("geometry_mirror", tool_geometry_mirror))
    mcp.tool(name="geometry_align_rmsd")(_safe("geometry_align_rmsd", tool_geometry_align_rmsd))
    mcp.tool(name="frame_lineage")(_safe("frame_lineage", tool_frame_lineage))
    mcp.tool(name="geometry_merge")(_safe("geometry_merge", tool_geometry_merge))
    mcp.tool(name="geometry_freeze")(_safe("geometry_freeze", tool_geometry_freeze))
    mcp.tool(name="geometry_constraints_block")(_safe("geometry_constraints_block", tool_geometry_constraints_block))
    mcp.tool(name="geometry_build_smiles")(_safe("geometry_build_smiles", tool_geometry_build_smiles))
    mcp.tool(name="geometry_write_orca_block")(_safe("geometry_write_orca_block", tool_geometry_write_orca_block))
    # XE1 — structure department (renumber / fix H / diff, over structure_edit)
    mcp.tool(name="geometry_renumber")(_safe("geometry_renumber", tool_geometry_renumber))
    mcp.tool(name="geometry_fix_hydrogens")(_safe("geometry_fix_hydrogens", tool_geometry_fix_hydrogens))
    mcp.tool(name="geometry_diff")(_safe("geometry_diff", tool_geometry_diff))
    # WEDDELL judge -- reads an xyz, judges it in a child process, writes nothing
    mcp.tool(name="weddell_judge")(_safe("weddell_judge", tool_weddell_judge))
    # Imaginary-frequency + functional-comparison helpers
    mcp.tool(name="extract_imaginary_frequencies")(_safe("extract_imaginary_frequencies", tool_extract_imaginary_frequencies))
    mcp.tool(name="compare_calculations")(_safe("compare_calculations", tool_compare_calculations))
    mcp.tool(name="compare_across_functionals")(_safe("compare_across_functionals", tool_compare_across_functionals))
    # Output-analysis depth (orbitals / TDDFT / dipole / opt trajectory)
    mcp.tool(name="extract_orbital_energies")(_safe("extract_orbital_energies", tool_extract_orbital_energies))
    mcp.tool(name="extract_excited_states")(_safe("extract_excited_states", tool_extract_excited_states))
    mcp.tool(name="extract_dipole")(_safe("extract_dipole", tool_extract_dipole))
    mcp.tool(name="extract_optimization_trajectory")(_safe("extract_optimization_trajectory", tool_extract_optimization_trajectory))
    # Phase E parsers (SCF / population / vib modes / DELFIN json / summary table)
    mcp.tool(name="extract_scf_convergence")(_safe("extract_scf_convergence", tool_extract_scf_convergence))
    mcp.tool(name="extract_mulliken_charges")(_safe("extract_mulliken_charges", tool_extract_mulliken_charges))
    mcp.tool(name="extract_loewdin_charges")(_safe("extract_loewdin_charges", tool_extract_loewdin_charges))
    mcp.tool(name="extract_vibrational_modes")(_safe("extract_vibrational_modes", tool_extract_vibrational_modes))
    mcp.tool(name="extract_delfin_json")(_safe("extract_delfin_json", tool_extract_delfin_json))
    mcp.tool(name="extract_calc_summary_table")(_safe("extract_calc_summary_table", tool_extract_calc_summary_table))
    # P1 — statistical plots (PNG → agent_workspace, auto-displayed)
    mcp.tool(name="plot_energy_distribution")(_safe("plot_energy_distribution", tool_plot_energy_distribution))
    mcp.tool(name="plot_energy_correlation")(_safe("plot_energy_correlation", tool_plot_energy_correlation))
    # Phase D plots (orbitals / opt convergence / UV/Vis spectrum)
    mcp.tool(name="plot_orbital_diagram")(_safe("plot_orbital_diagram", tool_plot_orbital_diagram))
    mcp.tool(name="plot_optimization_convergence")(_safe("plot_optimization_convergence", tool_plot_optimization_convergence))
    mcp.tool(name="plot_uvvis_spectrum")(_safe("plot_uvvis_spectrum", tool_plot_uvvis_spectrum))
    # Phase E plots (SCF / charges / vibrational IR spectrum)
    mcp.tool(name="plot_scf_convergence")(_safe("plot_scf_convergence", tool_plot_scf_convergence))
    mcp.tool(name="plot_population_charges")(_safe("plot_population_charges", tool_plot_population_charges))
    mcp.tool(name="plot_vibrational_spectrum")(_safe("plot_vibrational_spectrum", tool_plot_vibrational_spectrum))
    # Tool / widget catalogs (cheap on-demand discovery)
    mcp.tool(name="list_tools")(_safe("list_tools", tool_list_tools))
    mcp.tool(name="describe_tool")(_safe("describe_tool", tool_describe_tool))
    mcp.tool(name="list_dashboard_widgets")(_safe("list_dashboard_widgets", tool_list_dashboard_widgets))
    mcp.tool(name="get_widget_options")(_safe("get_widget_options", tool_get_widget_options))
    # ORCA Builder validation
    mcp.tool(name="validate_orca_input")(_safe("validate_orca_input", tool_validate_orca_input))
    # MLP run tools (wave19 m4): compute energies/geometries with an ML
    # potential. NOT read-only -- they run a model and can cost minutes --
    # so they are registered after the read-only block and default to
    # gated by the agent's side-effect gate, like every other run tool.
    mcp.tool(name="mlp_single_point")(_safe("mlp_single_point", tool_mlp_single_point))
    mcp.tool(name="mlp_optimize")(_safe("mlp_optimize", tool_mlp_optimize))
    mcp.tool(name="mlp_rank")(_safe("mlp_rank", tool_mlp_rank))
    mcp.tool(name="mlp_preoptimize")(_safe("mlp_preoptimize", tool_mlp_preoptimize))
    mcp.tool(name="mlp_extopt_plan")(_safe("mlp_extopt_plan", tool_mlp_extopt_plan))
    # MLIP set-up, acting: settings write and the verify job directory.
    # Installs, the verify submission and the env removal are NOT tools:
    # the agent runs them as bash commands, which the shell gate asks for
    # in every mode -- a side-effecting MCP tool is admitted unasked under
    # bypassPermissions.
    mcp.tool(name="mlp_setup_configure")(_host_gated(_safe("mlp_setup_configure", tool_mlp_setup_configure)))
    mcp.tool(name="mlp_setup_verify")(_host_gated(_safe("mlp_setup_verify", tool_mlp_setup_verify)))
    # Job lifecycle (read-only list + mutating submit/cancel)
    mcp.tool(name="list_active_calculations")(_safe("list_active_calculations", tool_list_active_calculations))
    mcp.tool(name="submit_calculation")(_host_gated(tool_submit_calculation))
    mcp.tool(name="cancel_calculation")(_host_gated(tool_cancel_calculation))
    # Calc folder management (mutating, allow_mutate-gated)
    mcp.tool(name="rename_calc_folder")(_host_gated(tool_rename_calc_folder))
    mcp.tool(name="create_calc_folder")(_host_gated(tool_create_calc_folder))
    mcp.tool(name="move_calc_folder")(_host_gated(tool_move_calc_folder))
    mcp.tool(name="move_to_archive")(_host_gated(tool_move_to_archive))
    mcp.tool(name="delete_calc_folder")(_host_gated(tool_delete_calc_folder))
    # Bulk job control + recalc preparation + Options dispatcher
    mcp.tool(name="kill_all_user_jobs")(_host_gated(tool_kill_all_user_jobs))
    mcp.tool(name="prepare_recalc")(_host_gated(tool_prepare_recalc))
    mcp.tool(name="list_calc_options")(_safe("list_calc_options", tool_list_calc_options))
    mcp.tool(name="run_calc_option")(_host_gated(tool_run_calc_option))
    mcp.tool(name="list_ssh_transfer_jobs")(_safe("list_ssh_transfer_jobs", tool_list_ssh_transfer_jobs))
    # ORCA-manual lookup + literature indexing
    mcp.tool(name="check_orca_manual_indexed")(_safe("check_orca_manual_indexed", tool_check_orca_manual_indexed))
    mcp.tool(name="index_new_pdf")(_safe("index_new_pdf", tool_index_new_pdf))
    # PDF on-demand reading (no pre-indexing)
    mcp.tool(name="read_pdf")(_safe("read_pdf", tool_read_pdf))
    mcp.tool(name="search_pdf_local")(_safe("search_pdf_local", tool_search_pdf_local))
    mcp.tool(name="extract_pdf_section")(_safe("extract_pdf_section", tool_extract_pdf_section))
    mcp.tool(name="list_literature_files")(_safe("list_literature_files", tool_list_literature_files))
    # DELFIN-feature explainer
    mcp.tool(name="list_delfin_features")(_safe("list_delfin_features", tool_list_delfin_features))
    mcp.tool(name="explain_delfin_feature")(_safe("explain_delfin_feature", tool_explain_delfin_feature))

    # stop_dry_run needs the default workspace closed over
    @mcp.tool(name="stop_dry_run", description=tool_stop_dry_run.__doc__)
    def _stop_dry_run(workspace: str = "") -> str:
        return tool_stop_dry_run(workspace or default_workspace)

    # Mutating wrappers default workspace = server cwd. No allow_mutate
    # parameter: the value comes from the host, never from the caller.
    @mcp.tool(name="cleanup",
              description=_strip_allow_mutate_doc(tool_cleanup.__doc__))
    def _cleanup(
        orca: bool = False,
        dry_run: bool = True,
        workspace: str = "",
        scratch: str = "",
    ) -> str:
        return tool_cleanup(
            orca=orca, dry_run=dry_run,
            workspace=workspace or default_workspace,
            scratch=scratch, allow_mutate=host_grants_mutation(),
        )

    @mcp.tool(name="stop",
              description=_strip_allow_mutate_doc(tool_stop.__doc__))
    def _stop(
        signal_name: str = "INT",
        workspace: str = "",
        dry_run: bool = True,
        cleanup_after: bool = False,
        wait_seconds: float = 3.0,
    ) -> str:
        return tool_stop(
            signal_name=signal_name,
            workspace=workspace or default_workspace,
            dry_run=dry_run, cleanup_after=cleanup_after,
            wait_seconds=wait_seconds, allow_mutate=host_grants_mutation(),
        )

    mcp.tool(name="pipeline_prepare")(_host_gated(tool_pipeline_prepare))
    mcp.tool(name="pipeline_run")(_host_gated(tool_pipeline_run))
    mcp.tool(name="run_orca_input")(_host_gated(tool_run_orca_input))
    mcp.tool(name="co2")(_host_gated(tool_co2))
    mcp.tool(name="tadf_xtb")(_host_gated(tool_tadf_xtb))
    mcp.tool(name="hyperpol")(_host_gated(tool_hyperpol))

    # e5 — scheme checking. SMILES read off a PDF page or scheme picture,
    # verified with RDKit; files and writes nothing (see tool_check_scheme).
    # Registered outside the read-only block above because that block is
    # slice-pinned by tests/test_a_read_only_tool_is_callable_in_default_mode
    # to names that are already in the gate's read-only allowlist; until
    # ``check_scheme`` is added to ``_MCP_READONLY_TOOL_BASES`` (the change
    # rides in scratch/api_client.patch), the gate treats it as
    # side-effecting and asks — which for a pure read is the wrong answer,
    # and the patch is what makes default mode able to answer it.
    mcp.tool(name="check_scheme")(_safe("check_scheme", tool_check_scheme))

    # Chemotion ELN. The reads are open; ``eln_draft`` is NOT host-gated on
    # purpose (see the block above): its gate is one person's approval per
    # write, which this server's standing DELFIN_OPS_ALLOW_MUTATE cannot
    # stand in for.
    mcp.tool(name="eln_find")(_safe("eln_find", tool_eln_find))
    mcp.tool(name="eln_read")(_safe("eln_read", tool_eln_read))
    mcp.tool(name="eln_search")(_safe("eln_search", tool_eln_search))
    mcp.tool(name="eln_files")(_safe("eln_files", tool_eln_files))
    mcp.tool(name="eln_download")(_safe("eln_download", tool_eln_download))
    mcp.tool(name="eln_pending")(_safe("eln_pending", tool_eln_pending))
    mcp.tool(name="eln_draft")(_safe("eln_draft", tool_eln_draft))
    mcp.tool(name="eln_attach")(_safe("eln_attach", tool_eln_attach))
    mcp.tool(name="eln_change")(_safe("eln_change", tool_eln_change))
    mcp.tool(name="eln_send")(_safe("eln_send", tool_eln_send))
    mcp.tool(name="eln_approve")(_safe("eln_approve", tool_eln_approve))
    mcp.tool(name="eln_upload_run")(_safe("eln_upload_run",
                                          tool_eln_upload_run))

    mcp.run(transport="stdio")
