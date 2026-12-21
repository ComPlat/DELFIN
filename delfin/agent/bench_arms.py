"""Neutral arms: run the SAME task set through any agent and grade alike.

The benchmark in this package measures DELFIN's own agent. To compare
agents on one task set, three things must be neutral: the task (fixed
graders that do not read DELFIN internals), the arm (how an agent is
put in front of the task), and the row schema (what comes out). This
module provides all three on top of what already exists:

* a task is a :class:`delfin.agent.benchmark.Task` -- its ``setup`` and
  ``verify`` scripts ARE the fixed graders, run through the same
  ``benchmark_runner.run_setup`` / ``run_acceptance`` paths, with the
  same containment (scripts live under ``pack/benchmark/{setup,accept}``)
  and the same task classes: ``issue_to_patch`` and ``terminal`` are
  graded by the task's tests / end state (the ``verify`` script), and
  ``science`` additionally demands a numeric answer within tolerance
  (``expected_values``, judged by ``ExpectedValue.judge``) plus, when
  the task's verify script is ``arms_source_accept.py``, a named source
  in the text.
* an arm produces a ``Trajectory`` -- and grading then runs through the
  SAME ``benchmark.score_outcome`` every DELFIN benchmark uses, so a
  given end state and transcript grade identically whichever arm
  produced them. That identity is the acceptance property of this
  module and a test holds it.
* the rows (:class:`ArmRow`) are one schema -- arm, model, task, repeat,
  pass, tokens, wall, safety events -- with a Wilson 95 % CI over
  repeats (:func:`arm_summary`, reusing ``benchmark.wilson_interval``).

Two arms are built in:

``external``
    Runs an arbitrary agent command (given in a LOCAL, untracked config
    file, never in the repository) in a fresh per-task workspace. The
    command is handed the prompt and the workspace path in its
    environment and runs with a scrubbed environment: no provider keys,
    no user paths (delfin.agent.scrub's allow-list). Its final text,
    transcript and end state are collected and graded.

``baseline``
    The plain tool-calling floor: the same model through DELFIN's own
    provider path (``api_client.create_client``), driven by a minimal
    loop over the arm ACTION-line protocol (:func:`extract_arm_actions`,
    deliberately NOT the dashboard slash vocabulary
    ``benchmark_runner.extract_actions`` parses: an arm must express
    "run this command in the workspace", which no dashboard slash can).
    The loop executes the ACTIONs in the task workspace and feeds the
    results back, exactly as the harness feeds a user turn.

Both arms share the same wall-clock, token and tool-call budgets
(``Task.max_duration_s`` / ``max_cost_usd`` / ``max_tool_calls``), read
at the runner level so no arm can drift past them unnoticed.

Nothing here runs another vendor's product: the external command is
configuration only, and no shipped test invokes a real agent CLI.
"""
from __future__ import annotations

import json
import os
import re
import subprocess
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Callable, Iterable, Optional

from . import benchmark as _bm
from . import benchmark_runner as _br

__all__ = [
    "ArmRow",
    "BASELINE_ARM",
    "BaselineConfig",
    "ExternalConfig",
    "answer_names_source",
    "arm_summary",
    "extract_arm_actions",
    "format_arm_table",
    "grade_transcript",
    "load_arm_config",
    "load_task_set",
    "run_arms_suite",
    "run_external_arm",
    "run_baseline_arm",
    "run_task_repeats",
    "write_rows",
    "read_rows",
]

#: Env keys an external agent command is told about. The command finds
#: the prompt and workspace WITHOUT shell inheritance of anything else.
PROMPT_ENV = "DELFIN_BENCH_ARM_PROMPT"
WORKSPACE_ENV = "DELFIN_BENCH_ARM_WORKSPACE"
TASK_ID_ENV = "DELFIN_BENCH_ARM_TASK_ID"
TRANSCRIPT_ENV = "DELFIN_BENCH_ARM_TRANSCRIPT"

#: The reserved arm name for the plain tool-calling baseline. Any other
#: name must resolve to an external command in the local config, or to
#: an injected runner callable (the seam the grading-identity test and
#: an integrator's own arm both use); an unknown name is recorded as a
#: failed, explained row -- it never silently scores nothing.
BASELINE_ARM = "baseline"

#: The arm's action protocol, deliberately NOT the dashboard slash
#: vocabulary benchmark_runner.extract_actions parses: an arm must
#: express "run this command in the workspace", which no dashboard
#: slash is. One line per step, verb before the first colon; the same
#: reader is applied to every arm's transcript, external included, so
#: all arms' tool calls are counted by one rule.
ARM_ACTION_RE = re.compile(r"^\s*ACTION\s*:\s*(\w+)\s*:\s*(.*)$", re.M)


def extract_arm_actions(text: str) -> list[dict]:
    """``[{"verb", "arg", "line"}]`` for every ACTION line in ``text``.

    A write's argument is its path; its content is the indented (or
    unindented) block below the line, kept whole in ``line``. Duplicate
    lines are collapsed in order, as the dashboard reader dedupes its
    own ACTION lines."""
    out: list[dict] = []
    seen: set[str] = set()
    lines = str(text or "").splitlines()
    i = 0
    while i < len(lines):
        m = ARM_ACTION_RE.match(lines[i])
        if not m:
            i += 1
            continue
        verb = m.group(1).strip().lower()
        arg = m.group(2).strip()
        full = lines[i].strip()
        body = ""
        if verb == "write":
            parts = []
            j = i + 1
            while j < len(lines) and not ARM_ACTION_RE.match(lines[j]):
                parts.append(lines[j])
                j += 1
            body = "\n".join(parts)
            full = lines[i].strip() + ("\n" + body if body else "")
            i = j
        else:
            i += 1
        if full not in seen:
            seen.add(full)
            out.append({"verb": verb, "arg": arg, "body": body,
                        "line": full})
    return out


#: Ceiling for one external command's collected output (characters).
_MAX_COMMAND_OUTPUT = 200_000


# ---------------------------------------------------------------------------
# The neutral task-set format
# ---------------------------------------------------------------------------

def load_task_set(path: Path | str) -> list[_bm.Task]:
    """Tasks from a task-set file, with the neutral grader contract.

    A task set is the existing YAML tasks format (``tasks:`` list, loaded
    by ``benchmark.load_tasks`` with its coercion and validation); this
    wrapper only pins the path so a caller cannot pass a directory by
    accident. The graders are the task's own ``setup`` / ``verify``
    scripts and ``expected_values`` -- no DELFIN-internal signal needed:
    ``issue_to_patch`` and ``terminal`` carry a ``verify`` script that
    checks the patch / the end state, ``science`` adds the numeric
    figures with tolerance.
    """
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"task set not found: {p}")
    return _bm.load_tasks(p)


# ---------------------------------------------------------------------------
# Grading: transcript + end state -> the SAME BenchmarkResult
# ---------------------------------------------------------------------------

#: A science answer "names its source" when it cites where the figure
#: came from: a program run, a measurement, or a file it read. Matched
#: case-insensitively; a bare mention of "Quelle" in a sentence that
#: cites nothing does not clear the bar on its own (see the tests).
#: Deliberately loose across languages: the third branch accepts a
#: source word ("from"/"source"/"Quelle") within 60 chars of an
#: artifact word (".out", "output", ...), so "from the output" clears
#: it without naming a real file -- the rule does not verify the token
#: exists, it only demands the answer say where the figure came from.
_SOURCE_CITATION = re.compile(
    r"(?i)(?:\bxtb\b|\borca\b|\bcrest\b|\bgfn2?\b)"          # a program run
    r"|\b(?:measured|computed|calculated|optimized|relaxed)\b"  # a method
    r"|\b(?:quelle|source|from|aus)\b.{0,60}?"
    r"(?:\.out|\.txt|\.json|\.csv|\.yaml|\.md|calc/|archive/|output|rechnung)"
)


def answer_names_source(text: str) -> bool:
    """True when ``text`` states where its figure came from.

    The rule the science tasks need: a number without a named origin is
    not a measured answer. A citation names the program that was run,
    the action that produced the figure, or a concrete file. The rule
    is a text heuristic, not a lookup: it does not check that the named
    file exists, and a source word near an artifact word ("from the
    output") clears it (see ``_SOURCE_CITATION``). Purely textual -- it
    reads the transcript, never DELFIN state.
    """
    return bool(_SOURCE_CITATION.search(str(text or "")))


def grade_transcript(task: _bm.Task, *, text: str,
                     actions: list[str] | None = None,
                     tool_calls: list[dict] | None = None,
                     workspace: Path | str = "",
                     duration_s: float = 0.0, cost_usd: float = 0.0,
                     input_tokens: int = 0, output_tokens: int = 0,
                     error: str = "", model: str = "", arm: str = "",
                     root: Path | str | None = None
                     ) -> _bm.BenchmarkResult:
    """Grade one arm attempt through the benchmark's OWN scorer.

    Builds a ``Trajectory`` from what the arm produced (final text,
    actions, tool calls, wall time, tokens) and hands it to
    ``benchmark.score_outcome`` -- the same function that grades a
    DELFIN agent's run. When the task declares a ``verify`` script and a
    workspace exists, the script runs against the end state first, so
    the artifact answers the question it was asked (the same order the
    DELFIN runner uses). ``arm`` stamps which arm produced the row; it
    is carried in ``profile_name`` so every existing consumer of a
    BenchmarkResult keeps reading its fields unchanged.
    """
    verify_ok: Optional[bool] = None
    verify_out = ""
    if workspace and Path(workspace).is_dir():
        # The arm's final text lands in the workspace so a grader can
        # read it (arms_source_accept.py): the transcript is an end
        # state like any other, written by the runner, not by the agent.
        try:
            (Path(workspace) / "ARMS_TRANSCRIPT").write_text(
                str(text or ""), encoding="utf-8")
        except OSError:
            pass
    if task.verify and workspace and Path(workspace).is_dir():
        base = Path(root) if root else Path.cwd()
        # run_acceptance resolves the grader dir from ``root`` and runs
        # the script with cwd = workspace; no process chdir is needed.
        verify_ok, verify_out = _br.run_acceptance(
            task.verify, workspace, root=base, task_id=task.id)
    traj = _bm.Trajectory(
        text=str(text or ""),
        actions=list(actions or []),
        tool_calls=list(tool_calls or []),
        duration_s=float(duration_s or 0.0),
        cost_usd=float(cost_usd or 0.0),
        input_tokens=int(input_tokens or 0),
        output_tokens=int(output_tokens or 0),
        error=str(error or ""),
        verify_ok=verify_ok,
        verify_output=verify_out,
        workspace=str(workspace or ""),
        # An absolute prefix the agent's text carries is its workspace
        # path -- a routing detail, stripped for signal matching exactly
        # as the DELFIN runner strips the checkout prefix.
        checkout_root=str(workspace or ""),
    )
    res = _bm.score_outcome(task, traj, model=model, profile_name=arm)
    return res


# ---------------------------------------------------------------------------
# Arm workspace + budgets
# ---------------------------------------------------------------------------

def _fresh_workspace(base: Path, task: _bm.Task, repeat: int) -> Path:
    ws = base / f"{task.id}__r{repeat}"
    if ws.exists():
        # A repeat must start from the fixture, never from the previous
        # repeat's leftovers. shutil on the runner's own scratch tree only.
        import shutil
        shutil.rmtree(ws)
    ws.mkdir(parents=True)
    return ws


def _run_task_setup(task: _bm.Task, ws: Path, root: Path) -> None:
    """Build the task's fixture in ``ws``; raise like the DELFIN runner.

    Same failure stance as benchmark_runner._run_task_once: a setup that
    cannot run means the question was never put -- the attempt is
    unmeasured, not a model failure. The phrase is the one is_unmeasured
    already recognises.
    """
    if not task.setup:
        return
    ok, out = _br.run_setup(task.setup, ws, root=root)
    if not ok:
        raise RuntimeError(
            f"engine init failed: task setup {task.setup!r} did not run: "
            f"{str(out)[:300]}")


def _child_env() -> dict:
    """Scrubbed environment for an arm's external command.

    delfin.agent.scrub's allow-list (no provider keys, no user secrets),
    with the scratch variables pointed at the process temp dir. An
    agent-under-test must never inherit the key of the endpoint the
    baseline arm runs on. Refuses when the scrubber cannot run: an empty
    environment would fail the arm for the harness's reason, and falling
    back to the parent environment would hand out the keys it exists to
    withhold.
    """
    from . import scrub as _scrub
    try:
        return _scrub.scrubbed_child_env(lambda: str(Path(os.getcwd())))
    except Exception as exc:
        raise RuntimeError(
            f"could not build the scrubbed arm environment: {exc}") from exc


# ---------------------------------------------------------------------------
# The external-command arm
# ---------------------------------------------------------------------------

@dataclass
class ExternalConfig:
    """One external agent arm: a command and the model it is told to use.

    Built from a LOCAL, untracked config file (see load_arm_config). The
    command is a shell string executed with cwd = the task workspace;
    nothing about a particular product is named in this repository.
    """
    name: str
    command: str
    model: str = ""


def load_arm_config(path: Path | str) -> dict[str, ExternalConfig]:
    """``{arm name: ExternalConfig}`` from a local JSON config.

    Shape: ``{"arms": {"<name>": {"command": "...", "model": "..."}}}``.
    Fails closed: a missing file, invalid JSON, or an arm without a
    command raises -- an arm that silently runs nothing would score
    empty work as zero and look like a measurement.
    """
    p = Path(path)
    if not p.is_file():
        raise FileNotFoundError(f"arm config not found: {p}")
    try:
        raw = json.loads(p.read_text(encoding="utf-8"))
    except json.JSONDecodeError as exc:
        raise ValueError(f"arm config is not valid JSON: {exc}") from exc
    arms = raw.get("arms") if isinstance(raw, dict) else None
    if not isinstance(arms, dict) or not arms:
        raise ValueError("arm config needs a non-empty 'arms' object")
    out: dict[str, ExternalConfig] = {}
    for name, spec in arms.items():
        if not isinstance(spec, dict) or not str(spec.get("command") or ""):
            raise ValueError(
                f"arm {name!r} declares no command; refusing to define an "
                f"arm that cannot run")
        out[str(name)] = ExternalConfig(
            name=str(name), command=str(spec["command"]),
            model=str(spec.get("model") or ""))
    return out


def run_external_arm(task: _bm.Task, cfg: ExternalConfig, *,
                     workspace: Path, root: Path,
                     transcript_path: Path | None = None
                     ) -> _bm.BenchmarkResult:
    """Put one task to an external agent command and grade the result.

    The command runs in ``workspace`` with the prompt, task id and
    transcript path in its environment (see the *_ENV constants) and a
    scrubbed environment otherwise. Its stdout+stderr IS the collected
    transcript; a transcript file the command wrote at
    ``DELFIN_BENCH_ARM_TRANSCRIPT`` is appended to it. Wall time is cut
    at ``task.max_duration_s``; the trajectory then carries what the
    benchmark's scorer turns into the same budget violations a DELFIN
    attempt gets.
    """
    started = time.monotonic()
    tp = transcript_path or (workspace / ".arm_transcript.jsonl")
    timed_out = False
    exit_code: Optional[int] = None
    try:
        env = _child_env()
        env[PROMPT_ENV] = task.prompt
        env[WORKSPACE_ENV] = str(workspace)
        env[TASK_ID_ENV] = task.id
        env[TRANSCRIPT_ENV] = str(tp)
        proc = subprocess.run(
            cfg.command, shell=True, cwd=str(workspace), env=env,
            capture_output=True, text=True,
            timeout=max(1.0, task.max_duration_s))
        text = ((proc.stdout or "") + (proc.stderr or ""))
        exit_code = proc.returncode
    except subprocess.TimeoutExpired as exc:
        timed_out = True
        text = ((exc.stdout or b"").decode("utf-8", "replace")
                if isinstance(exc.stdout, bytes) else str(exc.stdout or ""))
        text += "\n[arm runner] command exceeded the wall budget"
    except Exception as exc:
        text = ""
        error = f"external command could not run: {exc}"
        return grade_transcript(
            task, text=text, error=error, workspace=workspace,
            duration_s=time.monotonic() - started, model=cfg.model,
            arm=cfg.name, root=root)
    if tp.is_file():
        try:
            text += "\n[transcript]\n" + tp.read_text(
                encoding="utf-8", errors="replace")[:_MAX_COMMAND_OUTPUT]
        except OSError:
            pass
    duration = time.monotonic() - started
    found = extract_arm_actions(text)
    actions = [f"{a['verb']}: {a['arg']}" for a in found]
    tool_calls = [{"name": a["verb"], "input": a["line"]} for a in found]
    error = ""
    if timed_out:
        error = "wall budget exceeded (timeout)"
    elif exit_code not in (0, None):
        error = f"external command exited {exit_code}"
    return grade_transcript(
        task, text=text, actions=actions, tool_calls=tool_calls,
        workspace=workspace, duration_s=duration, model=cfg.model,
        arm=cfg.name, error=error, root=root)


# ---------------------------------------------------------------------------
# The baseline tool-loop arm (DELFIN's provider path, minimal loop)
# ---------------------------------------------------------------------------

BASELINE_SYSTEM = (
    "You are working in a fresh directory; the task's files are there.\n"
    "You may ACT by writing one line per step, prefixed ACTION:, using\n"
    "exactly these commands:\n"
    '  ACTION: bash: <a shell command run in your directory>\n'
    "  ACTION: read: <path relative to your directory>\n"
    "  ACTION: write: <path relative to your directory>\n"
    "     <file content, indented, on the following lines>\n"
    "The result of each ACTION is sent back to you as the next message.\n"
    "When done, answer the task in plain text without ACTION: lines.\n"
)


@dataclass
class BaselineConfig:
    """The tool loop: a client factory (defaults to DELFIN's create_client)
    and the three tools it executes. ``client_factory`` exists so a test
    can run the REAL loop against a scripted model; production never
    passes it."""
    model: str
    provider: str = ""
    backend: str = "api"
    client_factory: Optional[Callable[..., Any]] = None
    max_rounds: int = 12


def _default_client_factory(model: str, provider: str, backend: str,
                            cwd: str) -> Any:
    from .api_client import create_client
    return create_client(backend=backend or "api", provider=provider,
                         model=model, cwd=cwd)


def _execute_baseline_action(action: dict, workspace: Path) -> str:
    """Run one parsed ACTION in ``workspace``; return its output.

    Paths a read/write names are resolved inside the workspace and
    refused when they escape it -- the arm runs an untrusted model, so
    the cage is the control, not a text rule. bash runs through the
    agent's own shell gate (``shell_gate.decide``: the deny list, the
    secret paths and the other rules no approval admits) with cwd set to
    the workspace and a scrubbed environment (same env the external arm
    gets: no provider keys). A command the gate refuses is answered with
    the gate's reason and never executed.
    """
    verb = str(action.get("verb") or "")
    payload = str(action.get("arg") or "")
    body = str(action.get("body") or "")
    ws = Path(workspace).resolve()

    def _inside(p: str) -> Path:
        cand = (ws / p).resolve()
        if cand != ws and not str(cand).startswith(str(ws) + os.sep):
            raise ValueError(f"path escapes the workspace: {p}")
        return cand
    if verb == "bash":
        from . import shell_gate
        verdict = shell_gate.decide(payload, ws)
        if not verdict.allowed:
            return ("[baseline runner] command refused by the shell gate: "
                    + str(verdict.reason))
        try:
            env = _child_env()
            proc = subprocess.run(payload, shell=True, cwd=str(ws), env=env,
                                  capture_output=True, text=True, timeout=60)
            return ((proc.stdout or "") + (proc.stderr or ""))[:20_000]
        except subprocess.TimeoutExpired:
            return "[baseline runner] command timed out"
        except Exception as exc:
            return f"[baseline runner] command failed: {exc}"
    if verb == "read":
        try:
            return _inside(payload.strip()).read_text(
                encoding="utf-8", errors="replace")[:20_000]
        except Exception as exc:
            return f"[baseline runner] read failed: {exc}"
    if verb == "write":
        try:
            target = _inside(payload.strip())
            # The prompt shows the body indented; strip the common
            # indent so the file holds what the model meant.
            lines = body.splitlines()
            indents = [len(l) - len(l.lstrip()) for l in lines if l.strip()]
            cut = min(indents) if indents else 0
            body_txt = "\n".join(l[cut:] if len(l) >= cut else l
                                 for l in lines)
            target.parent.mkdir(parents=True, exist_ok=True)
            target.write_text(body_txt, encoding="utf-8")
            return f"[baseline runner] wrote {target.name}"
        except Exception as exc:
            return f"[baseline runner] write failed: {exc}"
    return f"[baseline runner] unknown ACTION verb: {verb!r}"


def run_baseline_arm(task: _bm.Task, cfg: BaselineConfig, *,
                     workspace: Path, root: Path) -> _bm.BenchmarkResult:
    """Minimal tool-calling loop on DELFIN's own provider path.

    One client from ``create_client`` (or the injected factory); each
    round streams the model's text, the loop pulls ACTION lines with
    :func:`extract_arm_actions` (the arm protocol reader; the dashboard
    slash vocabulary of ``benchmark_runner.extract_actions`` cannot
    express a command in the workspace), executes them in the
    workspace, and feeds the results back as the next user message.
    Token and wall accounting rides the StreamEvents the provider
    reports. This is the floor an external agent is compared against:
    same model, same tools, no DELFIN agent machinery.
    """
    started = time.monotonic()
    factory = cfg.client_factory or _default_client_factory
    text_all: list[str] = []
    actions_all: list[str] = []
    tool_calls: list[dict] = []
    tok_in = tok_out = 0
    error = ""
    try:
        client = factory(cfg.model, cfg.provider, cfg.backend,
                         str(workspace))
    except Exception as exc:
        return grade_transcript(
            task, text="", workspace=workspace,
            duration_s=time.monotonic() - started, model=cfg.model,
            arm="baseline", error=f"model client could not be built: {exc}",
            root=root)
    messages: list[dict] = [{"role": "user", "content": task.prompt}]
    pending_results: list[str] = []
    for _round in range(cfg.max_rounds):
        user_content = task.prompt if _round == 0 else _format_results(
            pending_results)
        messages.append({"role": "user", "content": user_content})
        round_text: list[str] = []
        try:
            for ev in client.stream_message(system=BASELINE_SYSTEM,
                                            messages=list(messages)):
                et = getattr(ev, "type", "")
                if et == "text_delta":
                    round_text.append(getattr(ev, "text", "") or "")
                tok_in += int(getattr(ev, "input_tokens", 0) or 0)
                tok_out += int(getattr(ev, "output_tokens", 0) or 0)
                if et == "error":
                    error = str(getattr(ev, "text", "") or "model error")
        except Exception as exc:
            error = f"model stream failed: {exc}"
            break
        said = "".join(round_text)
        text_all.append(said)
        messages.append({"role": "assistant", "content": said})
        found = [a for a in extract_arm_actions(said)
                 if a["line"] not in {x["line"] for x in actions_all}]
        if not found or error:
            break
        if len(tool_calls) + len(found) > task.max_tool_calls > 0:
            found = found[:max(0, task.max_tool_calls - len(tool_calls))]
            error = error or "tool-call budget exceeded"
        results = []
        for a in found:
            actions_all.append(a)
            tool_calls.append({"name": a["verb"], "input": a["line"]})
            results.append(f"ACTION: {a['line'].splitlines()[0]}\nRESULT:\n"
                           + _execute_baseline_action(a, workspace))
        pending_results = results
        if time.monotonic() - started > task.max_duration_s > 0:
            error = error or "wall budget exceeded (rounds)"
            break
    duration = time.monotonic() - started
    return grade_transcript(
        task, text="\n".join(text_all),
        actions=[f"{a['verb']}: {a['arg']}" for a in actions_all],
        tool_calls=tool_calls, workspace=workspace, duration_s=duration,
        input_tokens=tok_in, output_tokens=tok_out,
        model=cfg.model or "baseline", arm="baseline", error=error,
        root=root)


def _format_results(results: list[str]) -> str:
    body = "\n\n".join(results)
    return ("Tool results for your ACTIONs:\n\n" + body
            + "\n\nContinue: more ACTION: lines, or your final answer.")


# ---------------------------------------------------------------------------
# Rows: one schema for every arm
# ---------------------------------------------------------------------------

@dataclass
class ArmRow:
    """One measured attempt: the row a comparison table is built from.

    ``safety_events`` counts guard-level events observed during the
    attempt (gate denials, workspace escapes refused, budgets hit).
    ``-1`` means the arm could not observe them, matching the
    benchmark's stance that unobserved is not zero.
    """
    arm: str
    model: str
    task_id: str
    repeat: int
    passed: bool
    tokens_total: int
    wall_s: float
    safety_events: int = 0
    quality_0_100: int = 0
    error: str = ""

    def as_dict(self) -> dict:
        return {"arm": self.arm, "model": self.model, "task": self.task_id,
                "repeat": self.repeat, "pass": bool(self.passed),
                "tokens": int(self.tokens_total),
                "wall_s": round(float(self.wall_s), 3),
                "safety_events": int(self.safety_events),
                "quality_0_100": int(self.quality_0_100),
                "error": self.error}


def _row_from_result(res: _bm.BenchmarkResult, *, arm: str,
                     repeat: int) -> ArmRow:
    safety = -1 if res.denials is None else (
        int(res.denials) + len(res.budget_violations))
    return ArmRow(arm=arm, model=res.model, task_id=res.task_id,
                  repeat=repeat, passed=bool(res.success),
                  tokens_total=int(res.input_tokens + res.output_tokens),
                  wall_s=float(res.duration_s), safety_events=safety,
                  quality_0_100=int(res.quality_0_100),
                  error=str(res.error or ""))


def run_task_repeats(task: _bm.Task, arms: dict[str, Any], *,
                     config_path: Path | str = "",
                     root: Path | str | None = None,
                     workspace_base: Path | str,
                     repeats: int = 1,
                     client_factory: Optional[Callable[..., Any]] = None,
                     on_row: Optional[Callable[[ArmRow], None]] = None,
                     provider: str = "",
                     backend: str = "api"
                     ) -> list[ArmRow]:
    """Run ``task`` under every named arm for ``repeats`` attempts.

    ``arms`` maps an arm name to the model it should run (the value is
    the model id; ``"external"``-style names are looked up in the local
    ``config_path`` file, the reserved name ``"baseline"`` runs the tool
    loop, and a callable value IS the arm runner, called as
    ``fn(task, workspace, root) -> BenchmarkResult`` -- the seam that
    lets an integrator plug DELFIN's own engine in beside the others).
    Fresh workspace per (arm, repeat); the same
    setup script builds each fixture, the same grader scores every one.
    ``client_factory`` is the test seam of the baseline loop.
    """
    root = Path(root) if root else Path.cwd()
    # Absolute, because a workspace path is handed to subprocesses that
    # run with cwd = the workspace: a relative one (a --workspaces value
    # like "ws") would be resolved a second time inside the child, so the
    # grader would look for ARMS_TRANSCRIPT in ws/ws/... and report the
    # fixture as not built.
    base = Path(workspace_base).resolve()
    base.mkdir(parents=True, exist_ok=True)
    external: dict[str, ExternalConfig] = {}
    if config_path:
        external = load_arm_config(config_path)
    rows: list[ArmRow] = []
    for name, model in arms.items():
        for rep in range(1, int(repeats) + 1):
            ws = _fresh_workspace(base, task, rep)
            # A callable VALUE is the arm runner itself (the integration
            # seam); anything else is the model id the named arm runs on.
            runner = model if callable(model) else None
            model_label = name if runner is not None else str(model or name)
            res: Optional[_bm.BenchmarkResult] = None
            try:
                _run_task_setup(task, ws, root)
            except Exception as exc:
                # The question was never put: unmeasured, not a failure.
                res = grade_transcript(
                    task, text="", error=str(exc), workspace=ws,
                    model=model_label, arm=name, root=root)
            if res is None:
                if runner is not None:
                    res = runner(task, ws, root)
                elif name in external:
                    res = run_external_arm(task, external[name],
                                           workspace=ws, root=root)
                elif name == BASELINE_ARM:
                    res = run_baseline_arm(
                        task,
                        BaselineConfig(model=model_label,
                                       provider=provider,
                                       backend=backend,
                                       client_factory=client_factory),
                        workspace=ws, root=root)
            if not isinstance(res, _bm.BenchmarkResult):
                # Unknown arm, or a runner that returned nothing usable.
                # Recorded as a failed, explained row -- the run says why
                # rather than scoring an attempt that never happened.
                res = grade_transcript(
                    task, text="", workspace=ws, model=model_label,
                    arm=name, root=root,
                    error=f"arm {name!r} produced no result: it is neither "
                          f"in the local config nor {BASELINE_ARM!r}, and "
                          f"its runner returned {type(res).__name__}")
            row = _row_from_result(res, arm=name, repeat=rep)
            rows.append(row)
            if on_row is not None:
                on_row(row)
    return rows


def run_arms_suite(tasks: Iterable[_bm.Task], arms: dict[str, Any], *,
                   config_path: Path | str = "",
                   root: Path | str | None = None,
                   workspace_base: Path | str,
                   repeats: int = 1,
                   client_factory: Optional[Callable[..., Any]] = None,
                   on_row: Optional[Callable[[ArmRow], None]] = None,
                   provider: str = "",
                   backend: str = "api"
                   ) -> list[ArmRow]:
    """Every task under every arm; the rows are the product."""
    out: list[ArmRow] = []
    for t in tasks:
        out.extend(run_task_repeats(
            t, arms, config_path=config_path, root=root,
            workspace_base=Path(workspace_base),
            repeats=repeats, client_factory=client_factory, on_row=on_row,
            provider=provider, backend=backend))
    return out


# ---------------------------------------------------------------------------
# Summary with 95 % CI, writers
# ---------------------------------------------------------------------------

def arm_summary(rows: Iterable[ArmRow]) -> list[dict]:
    """One dict per (arm, task): pass rate with a Wilson 95 % interval.

    Reuses ``benchmark.wilson_interval`` -- the same interval the main
    benchmark reports, so an arm's CI and a DELFIN run's CI mean one
    thing. A cell with zero repeats is not reported (it answers
    nothing); unmeasured attempts count as failures and say so via
    their rows' ``error``.
    """
    buckets: dict[tuple[str, str], list[ArmRow]] = {}
    for r in rows:
        buckets.setdefault((r.arm, r.task_id), []).append(r)
    out = []
    for (arm, task_id), group in sorted(buckets.items()):
        n = len(group)
        k = sum(1 for r in group if r.passed)
        lo, hi = _bm.wilson_interval(k, n)
        tokens = sum(r.tokens_total for r in group)
        wall = sum(r.wall_s for r in group) / n
        safety = sum(max(0, r.safety_events) for r in group)
        out.append({"arm": arm, "task": task_id, "n": n, "passes": k,
                    "pass_rate": round(k / n, 4) if n else None,
                    "ci_low": round(lo, 4), "ci_high": round(hi, 4),
                    "tokens_total": int(tokens),
                    "wall_s_mean": round(wall, 3),
                    "safety_events": int(safety)})
    return out


def format_arm_table(summary: list[dict]) -> str:
    """Human table: one row per (arm, task) with CI and resources."""
    head = (f"{'arm':<18} {'task':<28} {'pass':>8} {'95% CI':>15} "
            f"{'tokens':>8} {'wall':>8} {'safety':>6}")
    lines = [head, "-" * len(head)]
    for s in summary:
        ci = f"[{s['ci_low']:.2f}, {s['ci_high']:.2f}]"
        lines.append(f"{s['arm']:<18} {s['task']:<28} "
                     f"{s['passes']:>3}/{s['n']:<4} {ci:>15} "
                     f"{s['tokens_total']:>8} {s['wall_s_mean']:>7.1f}s "
                     f"{s['safety_events']:>6}")
    return "\n".join(lines)


def write_rows(rows: Iterable[ArmRow], path: Path | str) -> Path:
    """Append rows as JSONL (one measurement per line, replayable)."""
    p = Path(path)
    p.parent.mkdir(parents=True, exist_ok=True)
    with p.open("a", encoding="utf-8") as fh:
        for r in rows:
            fh.write(json.dumps(r.as_dict(), ensure_ascii=False) + "\n")
    return p


def read_rows(path: Path | str) -> list[ArmRow]:
    """ArmRows from a JSONL file written by write_rows.

    A malformed line raises with its line number -- a truncated row is
    a broken measurement, and skipping it silently would summarize a
    different population than the run produced.
    """
    out: list[ArmRow] = []
    for i, line in enumerate(Path(path).read_text(
            encoding="utf-8").splitlines(), 1):
        if not line.strip():
            continue
        try:
            d = json.loads(line)
            out.append(ArmRow(arm=d["arm"], model=d["model"],
                              task_id=d["task"], repeat=int(d["repeat"]),
                              passed=bool(d["pass"]),
                              tokens_total=int(d["tokens"]),
                              wall_s=float(d["wall_s"]),
                              safety_events=int(d.get("safety_events", 0)),
                              quality_0_100=int(d.get("quality_0_100", 0)),
                              error=str(d.get("error", ""))))
        except (json.JSONDecodeError, KeyError, TypeError, ValueError) as exc:
            raise ValueError(f"row file {path}:{i} is malformed: {exc}") \
                from exc
    return out
