"""The built system prompt and tool surface, rendered byte-exactly per surface.

Why this module exists
----------------------
Token-budget ratchet tests (``tests/test_tool_schema_budget.py``) measure
the *size* of the prompt and the schema block, so a prompt rule deleted
from the pack, or a tool description quietly reworded, lands unnoticed:
the totals barely move. The prefix cache pays the same price silently —
volatile text in a stable position invalidates the cached prefix for
every later turn. This module renders the full request head (the built
system prompt plus the advertised tool array) for each product surface,
so a committed snapshot under ``tests/fixtures/prompt_surface/`` can be
compared byte for byte by ``tests/``, and any text drift shows up in the
review diff instead of in a cache miss.

What is rendered, from where
----------------------------
Nothing here re-implements composition: the prompts come from
``PromptLoader.build_system_prompt`` (the one builder the engine calls in
``Agent._build_current_system_prompt``) and the tool arrays from
``api_client.advertisable_tools`` / ``deferred_tool_listing`` (the same
product functions ``role_tool_surface_report`` and the REPL ``/tools``
command call). The four surfaces mirror their real product entry points:

* ``repl``          — ``delfin-agent chat`` default (role ``solo_agent``,
                      mode ``solo``; ``cli.py`` ``--mode`` default).
* ``dashboard``     — the dashboard agent tab (role ``dashboard_agent``,
                      mode ``dashboard``; ``tab_agent.py``).
* ``swarm-member``  — a swarm member's ``chat`` run: same solo role in a
                      member worktree with ``--permission-mode
                      bypassPermissions`` (``delfin.agent.swarm.job`` /
                      ``wave.member_argv``).
* ``subagent``      — a delegated sub-agent's system prompt: the preset
                      body prefixed by the principles and the channel
                      rule, exactly as ``subagents`` assembles it, plus
                      the depth-1 tool context the child inherits.

The fixed fake environment
--------------------------
Every host-dependent input is pinned so the bytes are the same on every
machine: fake HOME and ``DELFIN_STATE`` (supplied by the *runner's*
environment, because ``outcome_tracker`` binds its history path at import
time), a fake provider id and model name, a fake session key, empty
task/memory/live-state, and a fake workspace directory that does not
exist, so the session-environment block degrades to its deterministic
"status: clean" form with no branch, commits or home path. The tools[]
snapshot is the product-function output (``advertisable_tools`` with
``defer=True`` plus the deferred-name listing); the model-capability and
MCP filters that live inline in ``stream_message`` are excluded because
the fixed environment selects a strong model (no weak-model/vision
stripping) and no MCP servers. The request-time mutations that live
inline in ``stream_message`` — appending the deferred listing and the
skill listing onto tool DESCRIPTIONS — are captured by content instead:
the deferred listing rides here as its own field of the snapshot, and
the skill listing is per-session host state (user skills), not surface
text, so it is not pinned. See the package notes in PR.md.

One command regenerates the snapshots (documented and tested):

    HOME=<empty fake home> DELFIN_STATE=<empty fake state dir> \\
    python -m delfin.agent.prompt_surface --write tests/fixtures/prompt_surface

``--check`` renders the same and reports drift, failing closed: a render
that raises is reported as drift for that surface, never as "clean".
"""

from __future__ import annotations

import argparse
import copy
import json
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable

#: Where the committed snapshots live, relative to this file
#: (``<repo>/delfin/agent/prompt_surface.py`` -> repo root).
FIXTURE_ROOT = Path(__file__).resolve().parents[2] / "tests" / "fixtures" / "prompt_surface"

# -- the fixed fake environment (values are placeholders, never real) ----
#: Provider id that matches no learned-profile row, so the briefing and
#: profile sections compose their "no history" form everywhere.
FAKE_PROVIDER = "prompt-surface"
#: Model name that is neither weak nor a vision model, so the
#: model-conditional prompt parts compose their default form.
FAKE_MODEL = "prompt-surface-model"
#: Session key/ids: fixed strings (the real engine passes an
#: engine-internal serial; nothing host-derived must leak).
FAKE_SESSION = "prompt-surface-session"

#: Deterministic stand-in for ``project_memory._FENCE_KEY``, which is
#: drawn fresh per process (secrets.token_bytes): the untrusted-content
#: fences around recalled notes/knowledge blocks carry an HMAC-of-content
#: nonce, so without pinning the key the SAME prompt differs in those
#: bytes on every render. Pinning the key makes the render reproducible
#: across processes, exactly like a fixed RNG seed; the real product
#: keeps its per-process key (this constant lives in this snapshot
#: module only, never in the fence itself).
FAKE_FENCE_KEY = b"\x00" * 32

#: Fake workspace directories. Relative and non-existent on purpose: the
#: session-environment block then holds only the cwd line plus the
#: source-tree note, with no branch, commit list, or absolute path in it.
FAKE_WORKSPACES: dict[str, str] = {
    "repl": "prompt-surface-workspace",
    "dashboard": "prompt-surface-workspace",
    "swarm-member": "prompt-surface-member-worktree",
    "subagent": "prompt-surface-subagent-workspace",
}

#: The subagent snapshot models one delegate of the generalist, with the
#: two fixed strings the product splices into the child's prompt tail.
FAKE_PRESET = "explore"
FAKE_TASK_LABEL = "Render the prompt-surface snapshot"
FAKE_SUBAGENT_DEPTH = 1


@dataclass
class Surface:
    """One product surface: what the builder is called with when it runs."""

    name: str
    kind: str  # "role" -> PromptLoader composition; "preset" -> subagent
    role_id: str = ""
    mode_id: str = ""
    permission_mode: str = "default"
    preset: str = ""
    ctx_role: str = ""
    subagent_depth: int = 0


def surface_specs() -> list[Surface]:
    """The four surfaces with the arguments their entry point uses."""
    return [
        Surface(name="repl", kind="role", role_id="solo_agent",
                mode_id="solo", permission_mode="default",
                ctx_role="solo_agent"),
        Surface(name="dashboard", kind="role", role_id="dashboard_agent",
                mode_id="dashboard", permission_mode="default",
                ctx_role="dashboard_agent"),
        Surface(name="swarm-member", kind="role", role_id="solo_agent",
                mode_id="solo", permission_mode="bypassPermissions",
                ctx_role="solo_agent"),
        Surface(name="subagent", kind="preset", preset=FAKE_PRESET,
                ctx_role="solo_agent", subagent_depth=FAKE_SUBAGENT_DEPTH),
    ]


def surfaces_by_name() -> dict[str, Surface]:
    return {s.name: s for s in surface_specs()}


def _pin_fake_environment() -> None:
    """Make the render process deterministic without touching product code.

    Two per-process sources leak into the built bytes:

    * ``project_memory._FENCE_KEY`` — the untrusted-content fences around
      recalled notes/knowledge blocks carry an HMAC-of-content nonce, so
      the same prompt would differ in those bytes on every render (and
      every CI run) without a fixed key;
    * the clock — ``knowledge`` marks catalogue lines "(review date
      passed)" by comparing ``dt.date.today()`` to each entry's
      ``review_by``. A fixture committed today would otherwise go red on
      a machine whose clock crosses those dates, with no product change.

    Both are pinned only inside this snapshot process (``--write`` and
    ``--check`` do it identically); the product keeps its random key and
    live clock.
    """
    import datetime as _dt
    import types

    from . import knowledge as _knowledge
    from . import project_memory as _pm

    _pm._FENCE_KEY = FAKE_FENCE_KEY

    class _FixedDate(_dt.date):
        @classmethod
        def today(cls):
            return cls(2026, 1, 1)

    _knowledge.dt = types.SimpleNamespace(
        date=_FixedDate, timezone=_dt.timezone)


# ---------------------------------------------------------------------------
# prompt rendering
# ---------------------------------------------------------------------------

def make_loader(repo_dir: Path | str | None = None):
    """A ``PromptLoader`` pinned to the fixed fake environment.

    Default construction reads the shipped pack (the same object the
    engine builds when no ``pack_dir`` override is set — see the
    ``prompt-size`` command), so the snapshot renders the shipped text.
    A ``repo_dir`` (expecting ``pack/`` and ``pack_lite/`` inside) is the
    test/override path the loader itself documents — the falsifier tests
    use it on a copied pack with one rule deleted.
    The attributes mirror what ``AgentEngine`` sets on its loader
    (engine.py, constructor + ``set_progressive_disclosure``); they are
    set here explicitly so a settings change on the host cannot move the
    bytes.
    """
    from .prompt_loader import PromptLoader

    loader = PromptLoader(repo_dir=None if repo_dir is None else Path(repo_dir))
    loader.workspace_root = None  # per-surface, set by build_prompt
    loader.is_delfin_workspace = True
    loader.toolsets = None
    loader._active_provider = FAKE_PROVIDER
    loader._progressive_disclosure = False
    loader.stateful_backend = False
    loader.skip_external_memory = False
    return loader


def build_prompt(surface: Surface, loader=None, live_state: str = "",
                 task_text: str = "") -> str:
    """The built system prompt for *surface*, from the product builder.

    Mirrors ``Agent._build_current_system_prompt`` + ``_prompt_build_args``
    for a turn that has no memory, no prior outputs and no live state
    (the fixed fake environment); ``live_state`` / ``task_text`` exist so
    the pin's falsifier can pass a volatile field through the real
    builder. For a ``preset`` surface the subagent assembly is used
    instead (:func:`build_subagent_prompt`).
    """
    if surface.kind == "preset":
        return build_subagent_prompt(surface, live_state=live_state)
    loader = loader or make_loader()
    loader.workspace_root = Path(FAKE_WORKSPACES[surface.name])
    mode_data = loader.load_mode(surface.mode_id)
    return loader.build_system_prompt(
        role_id=surface.role_id,
        mode_id=surface.mode_id,
        mode_description=mode_data.get("description", ""),
        route=mode_data.get("route", []),
        role_index=0,
        prior_outputs=None,
        memory_context="",
        task_text=task_text,
        session_key=FAKE_SESSION,
        live_state=live_state,
        model=FAKE_MODEL,
        permission_mode=surface.permission_mode,
        conversation_text="",
        session_language="",
        session_id=FAKE_SESSION,
    )


def build_subagent_prompt(surface: Surface, live_state: str = "") -> str:
    """The child's system prompt, assembled the way ``subagents`` does.

    ``subagents`` composes the delegate's prompt as
    ``_principles_text() + preset.system_prompt + _CHANNEL_RULE`` plus
    the workspace/task-label tail (subagents.py, the delegation
    assembly). The per-session inherited-context block (parent goal and
    memories) is deliberately NOT part of the snapshot: it is the
    session's own material, not surface text. ``live_state`` is appended
    so the pin's falsifier can drive a volatile field through it.
    """
    from .subagents import _CHANNEL_RULE, _build_preset_registry, _principles_text

    registry = _build_preset_registry()
    preset = registry.get(surface.preset)
    if preset is None:
        # Fail closed: a snapshot surface that quietly renders an empty
        # prompt would pin nothing.
        raise KeyError(f"subagent preset {surface.preset!r} is not registered")
    return (
        _principles_text()
        + preset.system_prompt
        + _CHANNEL_RULE
        + f"\n\nWorkspace: {FAKE_WORKSPACES[surface.name]}"
        + f"\nTask label: {FAKE_TASK_LABEL}"
        + (f"\n\n{live_state}" if live_state else "")
    )


# ---------------------------------------------------------------------------
# tools[] rendering
# ---------------------------------------------------------------------------

def surface_context(surface: Surface):
    """The ``ToolSurfaceContext`` the request path would build here.

    Mirrors ``stream_message``'s context assembly (role off the
    permissions, subagent depth off the child permissions) with the
    fixed environment's full-index defaults — the same defaults
    ``role_tool_surface_report`` measures with. For the delegate surface
    the child's ``session_allowed_tools`` is computed with the product's
    own narrowing function (``subagents._narrow_allowed_tools``) from the
    preset's tool list and an unrestricted parent, exactly as
    ``_derive_perms`` does on a real delegation.
    """
    from .api_client import ToolSurfaceContext

    session_allowed: frozenset[str] = frozenset()
    if surface.kind == "preset":
        from .subagents import (
            SubagentPermissionsError, _build_preset_registry, _narrow_allowed_tools,
        )

        preset = _build_preset_registry().get(surface.preset)
        if preset is None:
            raise KeyError(f"subagent preset {surface.preset!r} is not registered")

        class _FakeParent:
            session_allowed_tools: frozenset[str] = frozenset()
            session_denied_tools: frozenset[str] = frozenset()

        try:
            narrowed = _narrow_allowed_tools(_FakeParent(), preset.tools)
        except SubagentPermissionsError:
            narrowed = None
        if narrowed is not None:
            session_allowed = frozenset(narrowed)

    return ToolSurfaceContext(
        role=surface.ctx_role,
        subagent_depth=surface.subagent_depth,
        chemistry_workspace=True,
        session_allowed=session_allowed,
    )


def build_tools(surface: Surface, catalogue: list[dict[str, Any]] | None = None) -> str:
    """The shipped tool array + deferred-name listing as stable JSON.

    ``advertisable_tools(..., defer=True)`` is the product function that
    answers "what does this context ship in the request" (the same call
    the budget report and the REPL's ``/tools`` make); the deferred names
    are the listing the request carries on ``describe_native_tool``. The
    catalogue argument exists so the pin's falsifier can edit one tool
    description in a copy; ``None`` takes the shipped catalogue.
    """
    from .api_client import _DOC_TOOLS_OPENAI, advertisable_tools, deferred_tool_listing

    cat = _DOC_TOOLS_OPENAI if catalogue is None else catalogue
    ctx = surface_context(surface)
    shipped = advertisable_tools(cat, ctx, defer=True)
    listing = deferred_tool_listing(role=ctx.role, tools=cat)
    return json.dumps(
        {"role": ctx.role, "subagent_depth": surface.subagent_depth,
         "tools": shipped, "deferred_listing": listing},
        indent=2, sort_keys=True, ensure_ascii=True) + "\n"


# ---------------------------------------------------------------------------
# render / write / check
# ---------------------------------------------------------------------------

def render_surface(surface: Surface) -> dict[str, str]:
    """Every snapshot file of *surface* as ``{filename: text}``.

    A failure to render raises — callers of the CLI report it as that
    surface's drift, never as a pass.
    """
    return {
        "prompt.txt": build_prompt(surface),
        "tools.json": build_tools(surface),
    }


def render_all() -> dict[str, dict[str, str]]:
    """``{surface: {filename: text}}`` for every surface."""
    return {s.name: render_surface(s) for s in surface_specs()}


def fixture_files() -> dict[str, list[str]]:
    """The per-surface file list, from the surface spec (not the disk)."""
    return {s.name: ["prompt.txt", "tools.json"] for s in surface_specs()}


def write_fixtures(out_dir: Path | str) -> list[Path]:
    """Render everything and write it under *out_dir*; returns paths."""
    _pin_fake_environment()
    out_root = Path(out_dir)
    written: list[Path] = []
    for name, files in render_all().items():
        for fname, text in files.items():
            path = out_root / name / fname
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(text, encoding="utf-8", newline="\n")
            written.append(path)
    return written


def check_fixtures(root: Path | str) -> list[str]:
    """Drift report: one line per file that differs or is missing.

    Fail closed: a surface that cannot render contributes a line naming
    the exception — an empty list means every surface rendered and
    matched byte for byte.
    """
    _pin_fake_environment()
    root = Path(root)
    problems: list[str] = []
    for surface in surface_specs():
        try:
            rendered = render_surface(surface)
        except Exception as exc:  # noqa: BLE001 — reported, never swallowed
            problems.append(f"{surface.name}: render failed: {exc!r}")
            continue
        for fname, text in rendered.items():
            path = root / surface.name / fname
            if not path.is_file():
                problems.append(f"{surface.name}/{fname}: fixture missing at {path}")
                continue
            # Byte comparison (not text): the claim is byte-exact, and a
            # newline-normalising text read could pass across a CRLF copy.
            if path.read_bytes() != text.encode("utf-8"):
                problems.append(
                    f"{surface.name}/{fname}: built text differs from the "
                    f"committed fixture ({path}) — if the change is intended, "
                    f"regenerate with: python -m delfin.agent.prompt_surface "
                    f"--write {root}")
    return problems


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        prog="python -m delfin.agent.prompt_surface",
        description="Render and pin the built system prompt + tools[] per "
                    "surface. Run with a fixed fake HOME/DELFIN_STATE "
                    "(see the module docstring).")
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--write", metavar="DIR",
                        help="Render every surface and write the snapshots under DIR")
    action.add_argument("--check", nargs="?", const=str(FIXTURE_ROOT),
                        default=argparse.SUPPRESS,
                        help="Render and byte-compare against DIR "
                             "(default: tests/fixtures/prompt_surface); "
                             "exit 1 on drift")
    args = parser.parse_args(argv)
    if args.write:
        for path in write_fixtures(Path(args.write)):
            print(f"wrote {path}")
        return 0
    problems = check_fixtures(Path(args.check))
    for line in problems:
        print(line, file=sys.stderr)
    if problems:
        print(f"prompt-surface: {len(problems)} drifted/missing file(s)",
              file=sys.stderr)
        return 1
    print("prompt-surface: every surface matches byte for byte")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
