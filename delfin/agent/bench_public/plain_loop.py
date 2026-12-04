"""The control arm: a bare four-tool chat loop on the same endpoint.

Why this module exists
----------------------
A comparison needs a control that differs from DELFIN in the scaffold and
in nothing else. The engine cannot be "switched off" piecewise -- its
prompt, its tools, its gates and its compaction are one behaviour -- so
the honest control is a separate, minimal loop: the same model on the same
endpoint, four tools, one committed prompt, and no DELFIN machinery.

What "the same" means here, exactly
-----------------------------------
*Model and endpoint* come from the caller and are recorded with every
attempt (:func:`endpoint_identity`), so a pair that used different models
can be refused rather than read as a result.

*Execution* goes through DELFIN's own containment, not around it:
``contained_run.run`` gives process-group containment, and the shell's argv
comes from ``api_client._bash_isolation_argv`` -- the one choke point every
bash command of an engine session goes through -- for a workspace-LOCKED
session, which is what this arm is. That used to read this way while the
code took a different path: when no container was configured (the normal
case) it fell back to ``/bin/bash -c``, which has no cage at all, and a
scripted call wrote outside the workspace. Now a host with no layer able to
hold a command gets the builder's refusal and the command does NOT run: an
unattended benchmark has nobody to approve an unconfined command, and an arm
measuring an uncaged shell is not measuring the environment the other arm
runs in. When the OPERATOR configured container isolation the argv comes
from ``container_exec.session_argv``, so both arms run in the same image
with the same mounts; a runtime merely being installed does not move this
arm somewhere the other one is not. Only the provider under test's
credential crosses into the shell (``_shell_env``). The model-side gate is
deliberately absent: a control arm that asked DELFIN's permission rules
would no longer be a control.

*Nothing else is shared.* No system-prompt assembly, no tool catalogue
brain, no compaction, no retries beyond what the HTTP client does, no
memory, no hooks. The tool output is capped at :data:`MAX_TOOL_OUTPUT`,
the run ends at ``max_turns``, and that is all the behaviour there is.

The return value is the dict ``benchmark_runner.trajectory_from_run``
already consumes, so scoring, run writing and the cancellation counts work
unchanged.
"""

from __future__ import annotations

import dataclasses
import json
import os
import subprocess
from pathlib import Path
from typing import Any, Callable, Optional

#: The arm's name, as it appears in a run row and in ``--arm``.
ARM = "plain"

#: A tool result longer than this is cut. A bare loop has no other bound:
#: without it one ``cat`` of a 20 MB log ends the run at the context window
#: in a way that is the tool's fault, not the model's.
MAX_TOOL_OUTPUT = 20_000

#: The argv of a command that only says it was not run. Reached when even
#: DELFIN's builder could not be asked (an import error, a permissions object
#: that would not build). The shape is ``api_client._refusal_argv``'s; the
#: literal exists because the case that needs it is "api_client is
#: unreachable", where calling that function is not an option. The
#: alternative this replaced was ``/bin/bash -c <command>``, and a shell with
#: no cage is exactly what this arm must not have.
_NO_CAGE_ARGV: tuple[str, ...] = (
    "/bin/sh", "-c", 'printf "%s\\n" "$1" >&2; exit 126', "refused",
    "refused: no cage could be built for the control arm's shell. "
    "The command was not run.",
)


#: The four tools this arm has. Nothing may add to this list without the
#: control no longer being the control.
TOOL_NAMES: tuple[str, ...] = ("bash", "read_file", "write_file", "edit_file")

#: The committed system prompt. Its identity is part of the measurement:
#: ``tests/test_the_plain_control_arm_uses_only_four_tools_and_the_same_
#: endpoint.py`` compares this text byte for byte against its own copy,
#: and against the request bodies the endpoint received. Editing it here
#: therefore fails that test on purpose -- a control whose prompt moved
#: between arms is not a control.
SYSTEM_PROMPT = """\
You are a software engineering agent working in a single directory.

You have exactly four tools and no others:
  bash        run a shell command in the working directory
  read_file   read a text file
  write_file  create or overwrite a file with given content
  edit_file   replace one exact string in a file with another

Rules for using them:
- Every path is relative to the working directory. Absolute paths outside
  it are refused, and so is anything that resolves out through a symlink.
- Read a file before you change it. Do not rewrite a file you have not
  read, and do not replace content you have only guessed at.
- Prefer edit_file for a small change and write_file only for a new file
  or a full rewrite. An edit that should have matched but did not means
  the file differs from what you assumed: read it again rather than
  widening the match.
- A command's output is truncated. Ask narrow questions of a large file
  -- a line range, a match count, the head -- instead of printing it
  whole and losing the part that mattered.
- When a command fails, read the error and act on it. Do not repeat a
  command that failed for the same reason; a second identical attempt
  costs a turn and tells you nothing new.
- Prefer a narrow command to a broad one: a listing before a search,
  a search before a rewrite.

What your environment gives you:
- The working directory is the whole of your world: no memory of an
  earlier session and no notes left by one.
- You cannot rely on the network. A command that needs to reach outside
  may fail; that is information about the environment, not about the
  code you are changing.
- The run ends when you stop calling tools. That is the normal ending.

How to work:
- Restate the goal to yourself before the first tool call. Then find the
  smallest set of steps that reaches it, and take the first step.
- Look at the code you are about to change: its callers, its tests, and
  any comment explaining why it is the way it is. Code that looks wrong
  is often a deliberate workaround for something you have not seen yet.
- Make one coherent change at a time and check it before moving on. A
  large change that half works is harder to diagnose than four small ones
  that each work.
- Run the test that covers what you changed. That a change looks right is
  not evidence that it is; the test is the evidence.
- If a test fails for a reason your change does not touch, report it and
  leave it alone; do not fix an unrelated failure unasked.
- If you cannot verify something, say so. An honest "unverified" is worth
  more than a confident guess.
- Never claim a result you did not observe: not a command's output you did
  not see, not a file you did not write, not a test you did not run.
- When you change something, say which requirement of the task it
  answers.

When you are finished, answer in prose: what you changed, where, why, and
what you ran to check it. Name the files and the tests. If something is
left undone or unverified, say which part and what would settle it. If you
stopped early, say where you stopped and what the next step would be.
Keep the answer short and specific: a person reading it wants the change,
its reason, and its evidence, not a narration of every step you took.
"""


def _tool_schema(name: str) -> dict[str, Any]:
    """One function-tool schema, in the OpenAI chat format."""
    params: dict[str, Any] = {"type": "object", "properties": {}, "required": []}
    if name == "bash":
        params = {
            "type": "object",
            "properties": {
                "command": {"type": "string",
                            "description": "The shell command line to run."},
            },
            "required": ["command"],
        }
    elif name == "read_file":
        params = {
            "type": "object",
            "properties": {
                "path": {"type": "string"},
                "offset": {"type": "integer",
                           "description": "First line, 1-based."},
                "limit": {"type": "integer",
                          "description": "Maximum lines to return."},
            },
            "required": ["path"],
        }
    elif name == "write_file":
        params = {
            "type": "object",
            "properties": {
                "path": {"type": "string"},
                "content": {"type": "string"},
            },
            "required": ["path", "content"],
        }
    elif name == "edit_file":
        params = {
            "type": "object",
            "properties": {
                "path": {"type": "string"},
                "old_string": {"type": "string"},
                "new_string": {"type": "string"},
                "replace_all": {"type": "boolean"},
            },
            "required": ["path", "old_string", "new_string"],
        }
    return {"type": "function", "function": {"name": name,
                                             "description": name,
                                             "parameters": params}}


#: The complete tool list sent on every request. Built from
#: :data:`TOOL_NAMES` so the names and the schemas cannot drift apart.
TOOLS: list[dict[str, Any]] = [_tool_schema(n) for n in TOOL_NAMES]


class _UnknownTool(Exception):
    """The model named a tool this arm does not have."""


def _cap(text: str) -> str:
    """Cut *text* to :data:`MAX_TOOL_OUTPUT`, saying that it was cut."""
    text = str(text or "")
    if len(text) <= MAX_TOOL_OUTPUT:
        return text
    head = text[:MAX_TOOL_OUTPUT]
    return (head + f"\n[truncated: {len(text) - MAX_TOOL_OUTPUT} more "
                   f"characters]")


def _inside(workspace: Path, raw: str) -> Path:
    """*raw* resolved under *workspace*, or ValueError.

    The four tools are allowed to touch the working directory and nothing
    else. This is not DELFIN's permission model -- it is the minimum that
    makes the tool list safe to hand a model at all.
    """
    if not str(raw or "").strip():
        raise ValueError("no path given")
    p = Path(raw)
    p = (p if p.is_absolute() else (workspace / p))
    try:
        resolved = p.resolve()
    except (OSError, RuntimeError) as exc:
        raise ValueError(f"cannot resolve {raw!r}: {exc}") from exc
    try:
        resolved.relative_to(workspace)
    except ValueError:
        raise ValueError(f"{raw!r} is outside the working directory") from None
    return resolved


def _shell_env(provider: str) -> dict[str, str]:
    """The environment one shell command of this arm runs in.

    Only the provider under test's credential crosses. ``PROVIDER_KEY_NAMES``
    in ``cli_bench_public`` names one variable per provider and was declared
    without a caller; a benchmark measures an agent that can run shell
    commands, so a key it can read is a key it can spend, and the token of a
    provider nobody is testing is not the experiment's to risk.

    Everything else is inherited: this arm is a control, and a shell without
    ``PATH`` or ``HOME`` would measure the harness rather than the model. The
    engine's own ``_scrubbed_bash_env`` is deliberately NOT applied here --
    it also drops the ``DELFIN_*`` state a nested program may legitimately
    read, and the engine's shell is not the arm's shell.
    """
    from delfin.agent import cli_bench_public as _cbp

    keep = _cbp.PROVIDER_KEY_NAMES.get(
        str(provider or "").strip().lower(),
        _cbp.PROVIDER_KEY_NAMES[_cbp.DEFAULT_KEY_PROVIDER])
    dropped = set(_cbp.PROVIDER_KEY_NAMES.values()) - {keep}
    env = {k: v for k, v in os.environ.items() if k not in dropped}
    return env


def _bash_argv(command: str, workspace: Path) -> list[str]:
    """The argv for one shell command: the container's, or the engine's cage.

    This arm is driven by a MODEL, so its shell is held the way DELFIN holds
    its own: the argv comes from ``api_client._bash_isolation_argv`` -- the
    single choke point every bash command of a session goes through -- asked
    for a workspace-LOCKED session, which is what this arm is (the workspace
    is the whole of the model's world, by its own prompt).

    It used to fall back to ``/bin/bash -c`` whenever no container was
    configured, which is the normal case: measured, a scripted ``bash`` call
    wrote a file outside the workspace and printed every provider key in the
    process environment. The docstring claimed DELFIN's containment while the
    code took the one path that has none.

    With no layer on the host able to hold a command, the engine's builder
    answers with a REFUSAL argv, and that refusal is what runs: the command
    does not. An unattended benchmark has nobody to approve an unconfined
    command, and an arm that measured an uncaged shell would be measuring a
    different environment from the arm it is the control for.

    A container is used only when the OPERATOR configured container
    isolation (``container_exec._configured_mode``), so both arms run in the
    same image; a runtime merely being installed does not put this arm
    somewhere the other one is not.
    """
    from delfin.agent import api_client as _ac

    try:
        perms = _ac._workspace_sandbox(
            str(workspace), "default", None, None, None, None)
        # The arm's prompt says the directory is the whole of its world, and
        # this makes the cage agree with the prompt: a locked scope takes the
        # strict branch, where a host with no layer REFUSES instead of
        # running the command with the filesystem as it is.
        perms = dataclasses.replace(perms, lock_workspace=True)
    except Exception:
        perms = None

    if perms is not None:
        try:
            from delfin.agent import container_exec as _ce
            if str(_ce._configured_mode()).strip().lower() == "container":
                boxed = _ce.session_argv(command, workspace, perms)
                if boxed:
                    return [str(a) for a in boxed]
        except Exception:
            pass
        try:
            return [str(a) for a in
                    _ac._bash_isolation_argv(command, str(workspace), perms,
                                             mode="auto")]
        except Exception:
            pass
    return list(_NO_CAGE_ARGV)


def _exec(name: str, args: dict[str, Any], workspace: Path,
          provider: str = "") -> str:
    """Run one tool call. Raises :class:`_UnknownTool` for anything else.

    *provider* names the provider under test, and only its credential reaches
    the shell (``_shell_env``).
    """
    if name not in TOOL_NAMES:
        raise _UnknownTool(name)
    if name == "bash":
        from delfin.agent import contained_run as _cr
        argv = _bash_argv(str(args.get("command") or ""), workspace)
        try:
            done = _cr.run(argv, cwd=str(workspace), timeout=120.0,
                           env=_shell_env(provider))
        except subprocess.TimeoutExpired as exc:
            out = exc.output or b""
            if isinstance(out, bytes):
                out = out.decode("utf-8", "replace")
            return _cap(f"{out}\n[timed out after 120 s]")
        out = done.stdout or ""
        err = done.stderr or ""
        if isinstance(out, bytes):
            out = out.decode("utf-8", "replace")
        if isinstance(err, bytes):
            err = err.decode("utf-8", "replace")
        return _cap(f"exit {done.returncode}\n{out}{err}")
    target = _inside(workspace, str(args.get("path") or ""))
    if name == "read_file":
        if not target.is_file():
            raise ValueError(f"{args.get('path')!r} is not a file")
        lines = target.read_text(encoding="utf-8",
                                 errors="replace").splitlines(True)
        offset = int(args.get("offset") or 1)
        limit = int(args.get("limit") or 0)
        window = lines[max(0, offset - 1):]
        if limit > 0:
            window = window[:limit]
        return _cap("".join(window))
    if name == "write_file":
        if target.exists() and not target.is_file():
            raise ValueError(f"{args.get('path')!r} is not a file")
        target.parent.mkdir(parents=True, exist_ok=True)
        content = str(args.get("content") or "")
        target.write_text(content, encoding="utf-8")
        return _cap(f"wrote {len(content)} characters to {args.get('path')}")
    # edit_file
    old = str(args.get("old_string") or "")
    new = str(args.get("new_string") or "")
    if not old:
        raise ValueError("old_string is empty; use write_file for a new file")
    if not target.is_file():
        raise ValueError(f"{args.get('path')!r} is not a file")
    text = target.read_text(encoding="utf-8")
    count = text.count(old)
    if count == 0:
        raise ValueError("old_string was not found in the file")
    if count > 1 and not args.get("replace_all"):
        raise ValueError(f"old_string appears {count} times; pass "
                         "replace_all to replace every one")
    target.write_text(text.replace(old, new), encoding="utf-8")
    return _cap(f"replaced {count} occurrence(s) in {args.get('path')}")


def _default_base_url(provider: str) -> str:
    """The endpoint the named provider's own client would use."""
    p = str(provider or "").strip().lower()
    try:
        from delfin.agent import model_capabilities as _mc
        if p == "kit":
            return str(getattr(_mc, "_KIT_BASE_URL", "") or "")
        if p == "blablador":
            return str(getattr(_mc, "_BLABLADOR_BASE_URL", "") or "")
    except Exception:
        pass
    if p == "ollama":
        host = (os.environ.get("OLLAMA_HOST")
                or os.environ.get("OLLAMA_BASE_URL")
                or "http://localhost:11434")
        return host.rstrip("/") if host.rstrip("/").endswith("/v1") else \
            host.rstrip("/") + "/v1"
    return ""


def _key_for(provider: str, api_key: str) -> str:
    """The credential for *provider*: the caller's, else the stored one."""
    if api_key:
        return api_key
    p = str(provider or "").strip().lower()
    name = {"kit": "KIT_TOOLBOX_API_KEY",
            "blablador": "BLABLADOR_API_KEY",
            "openai": "OPENAI_API_KEY"}.get(p, "OPENAI_API_KEY")
    try:
        from delfin.agent.credentials import load_credential as _load
        stored = _load(name)
        if stored:
            return stored
    except Exception:
        pass
    if p == "ollama":
        # Ollama's OpenAI surface needs no auth; the SDK needs something.
        return "ollama-local"
    return os.environ.get(name, "")


def endpoint_identity(*, model: str, provider: str,
                      base_url: str = "") -> dict[str, str]:
    """What produced an attempt: the model and the endpoint it was served by.

    Recorded per attempt because a pair of arms that used different models
    is not a comparison. The refusal itself lives in the comparison's own
    engine (``paired_compare.identity_mismatch``, called by
    ``compare``): one rule for every pair of arms, rather than a second
    one here that only the control arm's callers would reach.
    """
    return {"model": str(model or ""),
            "provider": str(provider or ""),
            "endpoint": str(base_url or "")}


def run_once(prompt: str, *, workspace: str | Path, model: str,
             provider: str = "openai", api_key: str = "",
             base_url: str = "", max_turns: int = 20,
             max_tokens: int = 4096, client: Any = None,
             on_tool_result: Optional[Callable[[str, str], None]] = None,
             should_stop: Optional[Callable[[], bool]] = None) -> dict[str, Any]:
    """Run one plain-loop attempt and return a trajectory dict.

    The dict carries the keys ``benchmark_runner.trajectory_from_run``
    reads -- ``text``, ``tool_calls``, ``tool_results``, ``error``,
    ``input_tokens``, ``output_tokens``, ``stop_reason``, ``model_rounds``
    -- plus ``arm`` and the endpoint identity. ``tool_calls`` entries are
    ``{"name": ..., "input": {...}}``, the shape ``cli._run_once`` builds,
    so the scorer sees one shape from both arms.
    """
    ws = Path(workspace).expanduser().resolve()
    root = str(ws)
    endpoint = str(base_url or _default_base_url(provider))
    out: dict[str, Any] = {
        "text": "", "tool_calls": [], "tool_results": [],
        "error": "", "input_tokens": 0, "output_tokens": 0,
        "stop_reason": "", "arm": ARM,
        "model_rounds": 0,
        **endpoint_identity(model=model, provider=provider, base_url=endpoint),
    }
    if client is None:
        try:
            import openai
            kwargs: dict[str, Any] = {"api_key": _key_for(provider, api_key)}
            if endpoint:
                kwargs["base_url"] = endpoint
            client = openai.OpenAI(**kwargs)
        except Exception as exc:                  # pragma: no cover - env
            out["error"] = f"endpoint init failed: {exc}"
            out["stop_reason"] = "error"
            return out

    messages: list[dict[str, Any]] = [
        {"role": "system", "content": SYSTEM_PROMPT},
        {"role": "user", "content": str(prompt or "")},
    ]
    chunks: list[str] = []
    turns = max(1, int(max_turns or 20))
    for _round in range(turns):
        if should_stop is not None and should_stop():
            out["stop_reason"] = "stopped"
            break
        try:
            response = client.chat.completions.create(
                model=model, messages=messages, tools=TOOLS,
                max_tokens=max_tokens or 4096)
        except Exception as exc:
            out["error"] = f"{type(exc).__name__}: {exc}"
            out["stop_reason"] = "error"
            break
        out["model_rounds"] = int(out["model_rounds"]) + 1
        usage = getattr(response, "usage", None)
        if usage is not None:
            out["input_tokens"] = int(out["input_tokens"]) + int(
                getattr(usage, "prompt_tokens", 0) or 0)
            out["output_tokens"] = int(out["output_tokens"]) + int(
                getattr(usage, "completion_tokens", 0) or 0)
        choice = (getattr(response, "choices", None) or [None])[0]
        message = getattr(choice, "message", None)
        if message is None:
            out["error"] = "the endpoint answered without a message"
            out["stop_reason"] = "error"
            break
        text = getattr(message, "content", "") or ""
        if text:
            chunks.append(str(text))
        calls = list(getattr(message, "tool_calls", None) or ())
        if not calls:
            out["stop_reason"] = "end_turn"
            break
        # The assistant turn that asked for the tools goes back verbatim,
        # with one "tool" message per call -- the endpoint rejects the next
        # request otherwise.
        messages.append({
            "role": "assistant", "content": text or None,
            "tool_calls": [
                {"id": str(getattr(c, "id", "") or f"call_{i}"),
                 "type": "function",
                 "function": {
                     "name": str(getattr(getattr(c, "function", None),
                                         "name", "") or ""),
                     "arguments": str(getattr(getattr(c, "function", None),
                                              "arguments", "") or "{}"),
                 }}
                for i, c in enumerate(calls)],
        })
        for i, call in enumerate(calls):
            fn = getattr(call, "function", None)
            name = str(getattr(fn, "name", "") or "")
            raw_args = str(getattr(fn, "arguments", "") or "{}")
            try:
                args = json.loads(raw_args) if raw_args.strip() else {}
                if not isinstance(args, dict):
                    args = {"raw": raw_args}
            except (json.JSONDecodeError, TypeError):
                args = {"raw": raw_args}
            out["tool_calls"].append({"name": name, "input": args})
            try:
                result = _exec(name, args, ws, provider=provider)
            except _UnknownTool:
                # Not executed, and said so: the four tools are the arm.
                result = (f"error: {name!r} is not one of this session's "
                          f"tools; available: {', '.join(TOOL_NAMES)}")
            except Exception as exc:
                result = f"error: {type(exc).__name__}: {exc}"
            result = _cap(result)
            out["tool_results"].append(result)
            if on_tool_result is not None:
                try:
                    on_tool_result(name, result)
                except Exception:
                    pass
            messages.append({"role": "tool",
                             "tool_call_id": str(getattr(call, "id", "")
                                                 or f"call_{i}"),
                             "content": result})
    else:
        out["stop_reason"] = "max_turns"
    out["text"] = "\n".join(chunks)
    out["workspace"] = root
    return out
