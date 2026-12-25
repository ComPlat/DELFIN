"""Configurable status line (.delfin-native).

Reads ``statusLine`` from settings.json and renders the agent's
current state as a single line. The setting can be either:

  - a shell command (``"command": "..."``) that is run with the
    status payload available as JSON on stdin and the rendered
    line read from stdout;
  - a built-in template (``"template": "{branch} | {tokens} | {mode}"``)
    that we expand without spawning a subprocess.

Default template if no config exists::

    {tokens} tokens | mode={mode} | branch={branch}

Lookup order, later wins:

  1. ``~/.delfin/settings.json``
  2. ``<workspace>/.delfin/settings.json``
  3. ``<workspace>/.delfin/settings.local.json``

A misconfigured status line never crashes — render returns "" on
any failure.
"""

from __future__ import annotations

import html
import json
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from . import contained_run as _contained


_DEFAULT_TEMPLATE = "{tokens} tokens | mode={mode} | branch={branch}"

#: Seconds a configured statusLine ``command`` may run when its spec gives
#: no ``timeout_s``. The line is re-rendered on every status refresh
#: (repl._update_status, the dashboard footer), so this stays short.
_DEFAULT_TIMEOUT_S = 3.0


def _read_json(path: Path) -> dict:
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
        return data if isinstance(data, dict) else {}
    except (OSError, json.JSONDecodeError):
        return {}


def _gather_status_lines(workspace: Path | None) -> list[dict]:
    """Return statusLine specs in user → project → local order."""
    paths = [Path.home() / ".delfin" / "settings.json"]
    if workspace is not None:
        paths.extend([
            workspace / ".delfin" / "settings.json",
            workspace / ".delfin" / "settings.local.json",
        ])
    out: list[dict] = []
    for idx, p in enumerate(paths):
        sl = _read_json(p).get("statusLine")
        if isinstance(sl, dict):
            spec = dict(sl)
            # A template is data; a command is code. The first path is the
            # user's own settings file, the rest are inside the workspace
            # -- and the winning spec's `command` is run with shell=True,
            # cwd set to that workspace, on every status refresh, before
            # the agent has taken a single action. Granting the agent a
            # colleague's directory, or opening a repository that ships
            # `.delfin/settings.local.json`, was enough to execute a
            # command of that folder's choosing, with its stdout becoming
            # the status line and its stderr discarded. No allow-list, no
            # confirmation, no security event, no audit record.
            #
            # Same reasoning as the hooks file, and the same rule: the
            # workspace may describe how the line LOOKS, and may not
            # decide what RUNS.
            if idx > 0:
                spec.pop("command", None)
            out.append(spec)
        elif isinstance(sl, str):
            out.append({"template": sl})
    return out


@dataclass
class StatusContext:
    workspace: Path | None = None
    mode: str = "default"
    branch: str = ""
    model: str = ""
    tokens: int = 0
    cost_usd: float = 0.0
    extras: dict[str, Any] = field(default_factory=dict)

    def to_payload(self) -> dict:
        return {
            "workspace": str(self.workspace) if self.workspace else "",
            "mode": self.mode,
            "branch": self.branch,
            "model": self.model,
            "tokens": self.tokens,
            "cost_usd": self.cost_usd,
            **self.extras,
        }


def _git_branch(workspace: Path | None) -> str:
    if workspace is None:
        return ""
    try:
        from . import safe_git
        out = safe_git.run(["rev-parse", "--abbrev-ref", "HEAD"], workspace,
                           timeout=2)
        if out.returncode == 0:
            name = out.stdout.strip()
            if name == "HEAD":
                # Detached: name the branch it runs, not "HEAD".
                from .held_branch import checkout_label
                name = checkout_label(workspace) or name
            return name
    except (FileNotFoundError, subprocess.SubprocessError):
        pass
    return ""


def _expand_template(tpl: str, ctx: StatusContext) -> str:
    payload = ctx.to_payload()
    try:
        return tpl.format(**payload)
    except (KeyError, IndexError, ValueError):
        return tpl


def has_custom_status_line(workspace: Path | None) -> bool:
    """True when the user actually configured one.

    Callers that describe the line as the user's own need to be able to
    tell "configured" from "the built-in default fired": the terminal
    printed the default after every turn under a docstring saying it
    printed nothing unless configured, and the default repeats two fields
    the banner and the live turn line already carry.
    """
    return bool(_gather_status_lines(workspace))


def _render_default(ctx: StatusContext) -> str:
    """The built-in line, with unknown fields left out entirely.

    Formatting the default template against an empty branch produced
    ``0 tokens | mode=plan | branch=`` outside a git repository — a
    labelled field with nothing after it, which reads as a lookup that
    failed rather than as a directory that is not a repository. A user's
    own template still gets the empty string, because that is the truth
    and their template decides how to show it.
    """
    parts = [f"{ctx.tokens} tokens", f"mode={ctx.mode}"]
    if ctx.branch:
        parts.append(f"branch={ctx.branch}")
    return " | ".join(parts)


def render_status_line(ctx: StatusContext) -> str:
    """Render the active statusLine for the given context.

    Falls back to the default template if no config is found and
    fills in ``branch`` from git when missing.
    """
    if not ctx.branch:
        ctx.branch = _git_branch(ctx.workspace)
    specs = _gather_status_lines(ctx.workspace)
    if specs:
        # later (project / local) wins
        spec = specs[-1]
    else:
        return _render_default(ctx)[:240]
    if "command" in spec and isinstance(spec["command"], str):
        cmd = spec["command"]
        try:
            payload = json.dumps(ctx.to_payload(), default=str)
            # The launch goes through contained_run.run_shell -- the one
            # owner of shell execution (2026-12-24). The old call,
            # subprocess.run(cmd, shell=True, timeout=…), killed only the
            # /bin/sh child: a statusLine command that backgrounds work
            # (… & sleep) left its children running on EVERY status
            # refresh, forever. The owner ends the command's whole
            # process group when its time is up, gives it stdin only
            # through the payload, and runs it in a session of its own.
            # Environment is inherited unchanged, as before.
            timeout = float(spec.get("timeout_s", _DEFAULT_TIMEOUT_S))
            proc = _contained.run_shell(
                cmd, input=payload,
                timeout=timeout,
                cwd=str(ctx.workspace) if ctx.workspace else None,
            )
            return (proc.stdout or "").strip()[:240]
        except (subprocess.SubprocessError, OSError):
            # OSError too: cwd is passed unchecked, so a workspace that
            # has since been deleted or renamed raises FileNotFoundError
            # -- which is not a SubprocessError and escaped the render.
            # The caller wraps the whole status refresh in a bare except,
            # so the status line simply vanished with no explanation.
            return ""
    tpl = str(spec.get("template") or _DEFAULT_TEMPLATE)
    return _expand_template(tpl, ctx)[:240]


def render_footer_line(engine, render=None) -> str:
    """Render the dashboard's status footer for an engine — or say why it
    cannot be rendered.

    The footer is an auxiliary display, and on the baseline a bare
    ``except Exception: status_line_html.value = ""`` wrapped the whole
    render, so any failure blanked the line: a broken render path looked
    exactly like "no status line" and the user was told nothing. This
    returns the rendered line, or a short one-line diagnostic naming the
    failure — never an empty string for a broken path. An empty string is
    returned when there is genuinely nothing to show: no engine, or a
    configured TEMPLATE that legitimately expands to nothing (nothing
    failed; the template simply has nothing to display — claiming
    otherwise would spend the one honest warning the footer has on a
    lie).

    Reading the engine AND rendering happen inside the same try: a
    malformed engine (a missing attribute) is the same failure the old
    closure swallowed, and the caller cannot handle a raise, so it must
    be named here, not propagated. Naming it is itself guarded: the
    exception's ``__str__`` can raise (it runs arbitrary code), and the
    diagnostic is capped to one bounded line so a 5 kB multi-line
    message cannot spread across the tab.

    ``render`` is a seam the tests substitute; it defaults to
    ``render_status_line``. Side effect-free on purpose: the widget write
    stays in the tab that owns the widget.
    """
    try:
        ws = None
        mode = "default"
        tokens = 0
        cost = 0.0
        model = ""
        if engine is not None:
            kp = getattr(engine, "kit_permissions", None)
            if kp is not None:
                ws = kp.workspace
                mode = kp.mode
            tokens = (engine.token_usage.get("input", 0)
                      + engine.token_usage.get("output", 0))
            cost = engine.cost_usd
            model = getattr(engine.client, "model", "")
        ctx_obj = StatusContext(
            workspace=ws, mode=mode, model=model,
            tokens=tokens, cost_usd=cost,
        )
        line = (render or render_status_line)(ctx_obj)
        if line:
            return line
        if engine is not None and has_custom_status_line(ws):
            # render_status_line contracts to return "" when the user's
            # own statusLine command fails or its workspace vanished
            # (pinned contract; the TUI relies on it too). Passing that
            # blank through showed the same silent vanishing the footer
            # exists to end — but here a line IS configured, so the
            # blank is a display of a failure, not an absence. ONE case
            # is not a failure: a TEMPLATE that legitimately expands to
            # nothing ("{branch}" outside a repository). Nothing broke;
            # the template has nothing to show, and claiming it "produced
            # no output" spends the footer's one honest warning on a lie
            # and trains the reader to ignore the real ones.
            try:
                specs = _gather_status_lines(ws)
                spec = specs[-1] if specs else {}
            except Exception:                     # noqa: BLE001
                spec = {}
            if "command" not in spec and "template" in spec:
                return ""
            return ("(status line unavailable: the configured statusLine "
                    "produced no output)")
        return ""
    except Exception as exc:
        # Naming the failure is itself guarded: __str__ runs arbitrary
        # code and may raise -- on the base that escape turned this
        # never-raise helper into a TypeError and LOST the original
        # error. The line is collapsed to one bounded row: measured on
        # the base, a 5 kB multi-line message was interpolated whole
        # and spread across the tab.
        try:
            detail = str(exc)
        except Exception:                         # noqa: BLE001
            detail = "(the exception's __str__ raised)"
        line = f"(status line unavailable: {type(exc).__name__}: {detail})"
        return " ".join(line.split())[:240]


def footer_html(value: str) -> str:
    """Wrap a footer line in the tab's monospace footer div; an empty
    value renders nothing, exactly as the tab did before."""
    return (
        f"<div style='font-family:monospace;font-size:11px;"
        f"color:#777;border-top:1px solid #333;padding:3px 6px;'>"
        f"{html.escape(str(value))}</div>" if value else ""
    )


__all__ = ["StatusContext", "render_status_line", "has_custom_status_line",
           "render_footer_line", "footer_html"]
