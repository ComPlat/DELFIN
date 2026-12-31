"""swarm launch: build the per-member launch plan (package SW1).

Read-only planning lives here; the actual start is a side effect and
lives in the same module behind ``execute=True`` on ``start_members`` --
one function per verb, JSON-able in and out, so the CLI, the SW2
dashboard and the SW3 lead call the same code.

The plan is the whole truth a member starts from: its own worktree and
branch (the existing worktree machinery), the write scope from the spec
(enforced by the existing permission gate -- nothing new is bypassed),
a permission mode that is never bypass, the role prompt built from the
built-in templates, and the task text. A dry run prints exactly this.
"""

from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path
from typing import Any

from . import prompts as _prompts
from .spec import validate_spec

#: Directory the member worktrees are created under, relative to the
#: repo root. ``.swarm`` is git-ignored material, like node_modules.
WORKTREE_DIR = ".swarm"

ROLE_SUFFIX = {"builder": "builder", "reviewer": "reviewer", "qs": "qs"}


class LaunchError(RuntimeError):
    """A swarm cannot be started, with the reason in prose."""


def _git(repo: Path, *args: str) -> str:
    # Repo invariant: every git call in delfin/ goes through
    # delfin.agent.safe_git (tests/test_delfins_own_git_reads_...).
    from ..safe_git import run as _safe_git_run
    result = _safe_git_run(list(args), cwd=repo)
    if result.returncode != 0:
        raise LaunchError(f"git {' '.join(args)} failed: "
                          f"{(result.stderr or result.stdout or '').strip()}")
    return result.stdout


def plan_members(spec: dict[str, Any]) -> list[dict[str, Any]]:
    """One entry per member session, with everything start needs.

    JSON-able; no state changes. Branch and worktree names are derived
    deterministically from package and role so two planning runs agree.
    """
    validate_spec(spec)
    members: list[dict[str, Any]] = []
    for pkg in spec["packages"]:
        roles = pkg.get("roles") or {"builder": True}
        for role in roles:
            mode = member_mode(pkg, role)
            name = f"{pkg['name']}-{role}"
            branch = f"swarm/{pkg['name']}-{role}"
            worktree = f"{WORKTREE_DIR}/{pkg['name']}-{role}"
            members.append({
                "name": name,
                "package": pkg["name"],
                "role": role,
                "branch": branch,
                "worktree": worktree,
                "owned": list(pkg["owned"]),
                "task": pkg.get("task", ""),
                "goal": spec["goal"],
                "permission_mode": mode,
                "role_prompt": f"delfin/agent/swarm/prompts/{role}.md",
                "prompt_text": _prompts.render(role, {
                    "goal": spec["goal"],
                    "package": pkg["name"],
                    "task": pkg.get("task", ""),
                    "owned": ", ".join(pkg["owned"]),
                    "branch": branch,
                }),
                "memory_gate": True,
            })
    return members


def member_mode(pkg: dict[str, Any], role: str) -> str:
    """The permission mode a member of *pkg* in *role* starts in.

    The package's ``permission_mode`` (the person's decision, validated
    by the spec: never bypass) applies to its builder, the member that
    writes the owned files. Reviewer and QS read and run; they stay at
    ``default`` unless the package says ``plan``, which holds for all.
    Without the key every member starts at ``default``.
    """
    mode = str(pkg.get("permission_mode") or "default")
    if role == "builder" or mode == "plan":
        return mode
    return "default"


def plan_launch(spec: dict[str, Any]) -> dict[str, Any]:
    """The full launch plan: members + start order + what the user sees."""
    members = plan_members(spec)
    # The example spec (and the help) put both under ``limits:``; a
    # top-level key still wins, as before.
    limits = spec.get("limits") if isinstance(spec.get("limits"), dict) \
        else {}
    return {
        "goal": spec["goal"],
        "members": members,
        "start_spacing_s": spec.get("start_spacing_s",
                                    limits.get("start_spacing_s", 15)),
        "memory_gate": spec.get("memory_gate",
                                limits.get("memory_gate", True)),
        "dry_run": True,
    }


def start_members(spec: dict[str, Any], *, execute: bool = False,
                  repo: Path | str | None = None) -> dict:
    """Start the swarm: one worktree + branch per member.

    The default refuses: starting paid sessions must be a deliberate act
    (``execute=True``), and the dry-run plan is what a user confirms.
    Real session processes are started by the caller (the CLI's launch
    path); this function creates the worktrees, branches and per-member
    settings, then returns the launch checklist.
    """
    plan = plan_launch(spec)
    if not execute:
        raise LaunchError(
            "refusing to start without execute=True -- pass --dry-run to "
            "see the plan, or execute to start it")
    # The posture question, BEFORE any side effect (self-a2 A9). A swarm
    # member is a start with nobody at it, and until here nothing asked
    # ``security_posture.start_refusal`` at this entry point: a host whose
    # audit chain is missing -- or shows an edited record (TAMPERED) --
    # gained member worktrees, branches and settings anyway, and the
    # members' own ``chat`` start refused only after the repository had
    # been changed. The same refusal text the CLI's ``run`` door, the
    # schedule daemon and the SSH door print, from the same call.
    #
    # ``unattended=True`` unconditionally, not ``unattended_here()``: that
    # helper answers "nobody is at THIS process's stdin", and a person who
    # types `delfin-agent swarm start` has a terminal -- but the members it
    # creates do not. Measured (2026-12-12): with ``unattended_here()`` a
    # person-typed swarm start on a chain with an edited record created the
    # worktrees and returned them. The start is unattended by what it
    # starts, which is the question this checks.
    #
    # ``perms`` and ``asked_mode`` stay unset as in the schedule path: no
    # session exists yet to read a mode from, no member mode is bypass (the
    # spec forbids it), and the layers reachable without a session (audit
    # log, cage, credentials) are the ones this can refuse for. If the
    # posture itself cannot be computed, the start is refused for that
    # reason -- fail closed, like ``scheduled_refusal``.
    try:
        from ..security_posture import start_refusal
        _refusal = start_refusal(unattended=True, source="swarm member")
    except Exception as exc:                       # noqa: BLE001
        raise LaunchError(
            f"a swarm: refused, the security posture could not be verified "
            f"({type(exc).__name__}); run `delfin-agent security posture` "
            f"to see why") from exc
    if _refusal:
        raise LaunchError(_refusal)
    # Never on a shared login node (issue #640): there a swarm is
    # submitted as a SLURM job (delfin.agent.swarm.job) and its job body
    # calls this on the compute node.
    from delfin.hpc_guard import on_login_node
    if on_login_node():
        raise LaunchError(
            "a swarm does not start on a login node: it runs as a SLURM "
            "job. Start it with `delfin-agent swarm start [swarm.yaml]` or "
            "the Start button in the dashboard's Swarm tab; both submit "
            "the job for you.")
    # The repository the worktrees go into: the caller's (the dashboard
    # passes the spec's repository), else the working directory as before.
    repo = Path(repo) if repo else Path.cwd()
    started = []
    for member in plan["members"]:
        wt_path = repo / member["worktree"]
        if not wt_path.exists():
            _git(repo, "worktree", "add", "-b", member["branch"],
                 str(wt_path), "HEAD")
        write_member_settings(member, repo)
        started.append(member)
        from . import status as _status
        _status.emit_event({"kind": "phase_change",
                            "package": member["package"],
                            "member": member["name"],
                            "phase": "building"})
    return {"dry_run": False, "goal": plan["goal"], "started": started}


def render_dry_run(plan: dict[str, Any]) -> str:
    """The human-readable dry-run text: exactly what would start."""
    lines = [f"swarm: {plan['goal']}",
             f"{len(plan['members'])} member(s), spaced "
             f"{plan['start_spacing_s']}s, memory gate "
             f"{'on' if plan['memory_gate'] else 'off'}:",
             ""]
    for m in plan["members"]:
        lines.append(
            f"  {m['name']}: role={m['role']} branch={m['branch']} "
            f"worktree={m['worktree']}")
        lines.append(f"    writes: {m['owned']}")
        lines.append(f"    permission_mode: {m['permission_mode']} "
                     f"(never bypass)")
        lines.append(f"    task: {m['task']}")
        lines.append("")
    lines.append("Nothing started (dry run).")
    return "\n".join(lines)


EXAMPLE_SPEC = """\
# swarm.yaml -- what agents run in this swarm. Edit, then:
#   delfin-agent swarm plan "<goal>"   # propose a spec draft from your tree
#   delfin-agent swarm start --dry-run # see exactly what would start
spec_version: 1

goal: "Ship the feature in three packages"

limits:
  max_sessions: 8        # every member is a paid session with a worktree
  memory_gate: true      # each start passes the memory gate first
  start_spacing_s: 15    # starts are spaced, not stampeded

packages:
  - name: core
    owned: ["delfin/agent/swarm/**"]   # write scope, enforced by the gate
    permission_mode: acceptEdits   # builder writes its owned files unasked; never bypass
    task: |
      Build the swarm core package. Red test first; commit per thought.
    roles:
      builder: true
      reviewer: true
  - name: ui
    owned: ["delfin/agent/dashboard/**"]
    permission_mode: acceptEdits   # builder writes its owned files unasked; never bypass
    task: |
      Build the dashboard view on the status API.
    roles:
      builder: true
"""


def write_example_spec(path: Path | str, *, force: bool = False) -> Path:
    """Write the commented example swarm.yaml; refuse to overwrite."""
    target = Path(path)
    if target.exists() and not force:
        raise LaunchError(f"{target} already exists -- not overwriting")
    target.write_text(EXAMPLE_SPEC, encoding="utf-8")
    return target


def write_member_settings(member: dict[str, Any], repo_dir: Path,
                          *, home: Path | str | None = None) -> Path:
    """Persist the member's role policy + write scope into ITS repo settings.

    Writes only to the member's own worktree settings file
    (``<worktree>/.delfin/settings.json``), never the user's. The file is
    MERGED, never replaced, so it can only TIGHTEN:

    - the role's deny patterns are unioned on top of any existing deny
      patterns (an existing pattern is never dropped),
    - ``write_allow_globs`` is narrowed to the member's owned scope
      INTERSECTED with whatever is already there (never widened); a fresh
      member gets exactly its owned scope, and an intersection that comes
      out empty is refused (:class:`PolicyError`), because an empty list
      means no write scope at all,
    - the permission mode is never written as bypass: the member starts
      in the mode the person named for its package in the spec
      (``permission_mode``, see :func:`member_mode`), else ``default`` --
      only the person grants more trust,
    - an unknown role is refused before anything is written.

    The role policy comes from :func:`delfin.agent.swarm.policy` so a
    member's effective policy equals its role policy (deny patterns are
    tighten-only in ``kit_settings._merge``, so reading the file back
    through ``kit_settings.load`` on the worktree yields the same policy).
    """
    from .policy import PolicyError, deny_patterns_for
    from .. import kit_settings as _ks

    wt = repo_dir / member["worktree"]
    settings_path = wt / ".delfin" / "settings.json"

    role = member["role"]
    # Unknown role -> PolicyError (a ValueError) raised BEFORE any write.
    role_deny = deny_patterns_for(role, home=home)
    scope = list(member["owned"])
    requested_mode = member["permission_mode"]

    # The worktree is the member's, and this runs on every launch into an
    # existing one: read and written through member_files, so a link at
    # .delfin or settings.json refuses the launch instead of being followed
    # (reproduced 2026-11-29: a linked settings.json took the write).
    from . import member_files
    # The worktree root is the harness's to make (a first launch writes the
    # settings before git has made the tree); everything below it is the
    # member's and goes through member_files.
    os.makedirs(wt, exist_ok=True)
    existing: dict[str, Any] = {}
    try:
        existing = json.loads(member_files.read_text(wt, ".delfin/settings.json",
                                                     limit=1 << 20))
    except FileNotFoundError:
        pass
    existing_kit = existing.get("kit", {}) if isinstance(existing, dict) else {}

    # deny patterns union -- existing survive, role patterns added.
    merged_deny: list[str] = []
    for pattern in (list(existing_kit.get("deny_patterns", [])) + role_deny):
        if pattern not in merged_deny:
            merged_deny.append(pattern)

    # write_allow_globs narrow: owned scope must still be inside what the
    # worktree already allowed (intersection); a fresh member gets its own.
    existing_globs = list(existing_kit.get("write_allow_globs", []))
    if existing_globs:
        merged_globs = [g for g in scope if g in set(existing_globs)]
    else:
        merged_globs = scope
    # An EMPTY list is not "nothing may be written": the write gate reads
    # no globs as no write scope at all (api_client._write_in_scope), i.e.
    # the whole worktree. An owned scope that shares no glob with what the
    # worktree already allows (another spelling, or another package) would
    # have widened the member to everything; it is refused instead.
    if not merged_globs:
        raise PolicyError(
            f"member {member.get('name') or member['worktree']!r}: its owned "
            f"scope {scope} shares no glob with the write scope its worktree "
            f"already has {existing_globs}; an empty write scope would allow "
            f"every path, so the launch is refused (align the spec's owned "
            f"globs with the worktree, or start the member in a new one)")

    # never a bypass mode: valid non-bypass modes pass through, everything
    # else (bypass included) falls back to the safe default.
    _SAFE_MODES = {"plan", "default", "diff_approval", "acceptEdits"}
    safe_mode = requested_mode if requested_mode in _SAFE_MODES else "default"

    settings = {
        "kit": {
            "deny_patterns": merged_deny,
            "write_allow_globs": merged_globs,
            "default_mode": safe_mode,
        },
    }
    member_files.mkdir(wt, ".delfin")
    member_files.write_text(wt, ".delfin/settings.json", json.dumps(settings, indent=2))
    return settings_path


#: The roles a wave member's task id can name (``inspect.role_of``), mapped
#: to the policy role whose deny patterns the member carries. A wave task
#: has no ``role`` key -- only swarm.yaml specs do -- so the id is the only
#: record of what a member was asked to be. ``"member"`` (an id of no known
#: shape) is an ordinary member: the builder policy, which is COMMON +
#: home-derived + NO_PUSH with no role extras.
WAVE_ROLE_POLICY = {
    "builder": "builder",
    "arm": "builder",
    "integrator": "builder",
    "lander": "builder",
    "fixer": "builder",
    "reviewer": "reviewer",
    "qs": "qs",
    "member": "builder",
}


def wave_role_policy_role(tid: str, task: dict[str, Any] | None = None) -> str:
    """The policy role a wave task of id ``tid`` carries, or ``""``.

    The task's own ``role`` key wins when it names a known policy role;
    else :func:`delfin.agent.swarm.inspect.role_of` reads the id's shape.
    An id that matches no known shape is an ordinary member (``builder``
    policy -- the same policy every composed wave's lander and fixer run
    under); an explicit ``role`` key that is not a known policy role is
    refused with ``""``, because a task that claims a role the policy does
    not define cannot be given one safely. Fail closed: the caller must
    treat ``""`` as a reason not to launch.
    """
    from . import inspect as _inspect
    from .policy import ROLE_DENY
    named = str((task or {}).get("role") or "")
    if named:
        return named if named in ROLE_DENY else ""
    role = _inspect.role_of(tid, task)
    return WAVE_ROLE_POLICY.get(role, "")


def write_wave_member_policy(tid: str, task: dict[str, Any], wt: Path) -> Path:
    """Install the role deny policy of a wave member through
    :func:`write_member_settings` -- the one installer, called once.

    ``wt`` is the member's worktree (the wave's ``<waves root>/<run>/<tid>``).
    A wave task declares no write scope (the brief names files, not globs),
    and the write gate reads no globs as "every path", so the member dict
    carries the whole worktree as its scope -- exactly as wide as the
    member is. The role's deny patterns come from
    :mod:`delfin.agent.swarm.policy`, merged tighten-only. An unknown role
    raises :class:`ValueError` (a ``PolicyError``) BEFORE anything is
    written: the member is not started without a policy.
    """
    role = wave_role_policy_role(tid, task)
    if not role:
        raise ValueError(
            f"member {tid!r}: its task names no role this policy knows "
            f"(role {str((task or {}).get('role') or '')!r}); a member is "
            "never started without its role's deny policy")
    settings_path = write_member_settings(
        {"name": tid,
         "role": role,
         "worktree": str(wt.name),
         "owned": ["**"],
         "permission_mode": "default"},
        wt.parent)
    return settings_path


def install_wave_member_policy(run: str, tid: str, task: dict[str, Any],
                               wt: Path, record=None) -> Path:
    """Install the member's policy and refuse the launch fail-closed.

    ``wave._launch`` calls this one entry point: the policy is written
    through :func:`write_wave_member_policy` (the one installer), and a
    task whose role the policy cannot resolve is recorded as
    ``start_refused`` (``record``, wave's own) and raised as wave's
    ``WaveError`` -- a member is never started without a policy. Kept
    here so ``wave.py`` stays within its module-size ceiling; the
    behaviour is the one the wave tests prove.
    """
    try:
        return write_wave_member_policy(tid, task, wt)
    except ValueError as exc:
        if record is not None:
            record(run, "start_refused", tid,
                    why=f"role policy: {exc}"[:200])
        raise


def hidden_cage_paths(task: dict[str, Any], cfg: dict[str, Any], *,
                      run: str = "", record=None) -> list[str]:
    """The cage-hide list of a wave member: the task's ``hide`` entries add;
    the operator directory is hidden by default, off only via settings
    ``hide_ops: false`` (a bool). A launch that runs with it off records a
    ``hidden_ops_off`` event. Kept here so ``wave.py`` stays within its
    module-size ceiling (the same move as :func:`install_wave_member_policy`);
    the behaviour is the one the wave tests prove.
    """
    from .approval import operator_dir
    from .wave import WaveError
    hide = [str(Path(p).expanduser()) for p in task.get("hide") or [] if p]
    hide.append(str(Path.home() / ".delfin"))
    if not isinstance(cfg.get("hide_ops", True), bool):
        raise WaveError("agent.swarm.hide_ops must be a boolean")
    if cfg.get("hide_ops") is False:
        if run:
            record(run, "hidden_ops_off", "", path=str(operator_dir()))
    else:
        hide.append(str(operator_dir()))
    return list(dict.fromkeys(hide))


def cage_hide_env(task: dict[str, Any], run: str, cfg: dict[str, Any],
                  repo) -> str:
    """The member's ``DELFIN_CAGE_HIDE`` launch value: the cage-hide list
    (``wave._hidden`` -> :func:`hidden_cage_paths`) merged with the repo's
    denied local paths, deduplicated and joined with ``os.pathsep``. Kept
    here so ``wave.py`` stays within its module-size ceiling (the same move
    as :func:`install_wave_member_policy` and :func:`hidden_cage_paths`)."""
    from . import wave as _wave
    return os.pathsep.join(list(dict.fromkeys(
        _wave._hidden(task, run, cfg) + _wave.denied_local_paths(repo, cfg))))
