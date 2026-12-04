"""Automations: a process the agent repeated, scripted once and reused.

An automation is born when the agent has done the same multi-step
process twice — detected from the session tool traces
(``~/.delfin/tool_traces/<session>.jsonl``, read through
``tool_trace.read``) by the SHAPE of the tool sequence and the pattern
of its arguments. The proposal is then a parameterised Python script
plus a skill that calls it, stored per person under
``<state root>/automations/<name>/``::

    script.py        the parameterised process (runnable in the sandbox)
    SKILL.md         the skill that names the script and its interface
    test_replay.py   the replay test, run on the two real sessions
    version          plain integer, monotonically bumped on re-propose
    provenance.json  the session ids the automation was learned from
    code.sha256.json the digests of script.py and test_replay.py as
                     propose wrote them; run, verify and accept refuse
                     code that differs
    runs.jsonl       one row per use, or per fallback to the manual way

Storage follows the skills' own convention (``state_root()``, so
``DELFIN_STATE`` relocates it in tests exactly as ``skill_proposals``
does). A proposed automation is NOT live discovery fodder until a
person accepts it — the same rule ``skill_proposals`` keeps for skills
("no evidence, no rule").
"""

from __future__ import annotations

import hashlib
import json
import re
from dataclasses import dataclass, field
from pathlib import Path
from typing import Optional

from .state_paths import state_root
from . import tool_trace

#: The shape a repeated process must have before it is an automation:
#: a MINIMUM, not a target — one step repeated twice is a retry, not a
#: process, so a two-step sequence is refused outright.
MIN_STEPS = 3

#: Sequences longer than this are not a "process", they are a session:
#: an automation that large would be untestable against real cases.
MAX_STEPS = 12

#: The run records cap: append-only JSONL like outcome_history, trimmed
#: on read, never rewritten in place.
_RUN_CAP = 2000


# ---------------------------------------------------------------------------
# detection: same shape, same argument pattern, twice
# ---------------------------------------------------------------------------

#: Tools whose calls make up an ELN process (the bare name; the traces
#: record ``mcp__delfin-ops__eln_find`` and the ``eln__`` suffixed
#: spellings both, so the bare name is the shape).
_ELN_TOOLS = ("eln_find", "eln_read", "eln_pending",
              "eln_draft", "eln_attach")

#: Which argument each ELN step is matched on: two calls are the "same
#: argument pattern" when the parameter the STEP is about agrees — the
#: collection a find lists, the element a draft creates.
_ARG_KEYS = {
    "eln_find": ("collection",),
    "eln_read": ("element", "id"),
    "eln_pending": (),
    "eln_draft": ("element",),
    "eln_attach": ("element", "path"),
}


def bare_tool_name(name: str) -> str:
    """``mcp__delfin-ops__eln_find`` / ``eln__find`` -> ``eln_find``.

    The traces store the name the dispatcher saw; the shape is the bare
    tool. ``activity.bare_tool_name`` answers the same question for the
    activity line, and this answers it for ELN names specifically.
    """
    return str(name or "").rsplit("__", 1)[-1]


def _args_of(entry: dict) -> dict:
    """The call's arguments as a mapping (the trace reader's own parse)."""
    return tool_trace.call_args(entry)


def _same_argument_pattern(a: dict, b: dict, tool: str) -> bool:
    """Two calls share the argument pattern when their STEP parameters
    agree — what the step was about, not the incidental values."""
    keys = _ARG_KEYS.get(tool, ())
    if not keys:
        return True
    for key in keys:
        av, bv = a.get(key), b.get(key)
        if av != bv:
            return False
    return True


def _sequence(entries: list[dict]) -> list[dict]:
    """The ELN steps of one trace, in order, with their arguments."""
    out = []
    for entry in entries:
        bare = bare_tool_name(entry.get("tool", ""))
        if bare in _ELN_TOOLS:
            out.append(entry)
    return out


def match_sequences(first: list[dict], second: list[dict]) -> Optional[str]:
    """The shared process shape of two session traces, or None.

    Two sessions hold the same process when the ELN steps agree in
    order and count, and every step agrees on its argument pattern.
    The shared sequence is the automation's body — parameterised by the
    argument pattern, so the script that ships is one process, not a
    transcript.
    """
    a, b = _sequence(first), _sequence(second)
    if not a or len(a) != len(b) or not (MIN_STEPS <= len(a) <= MAX_STEPS):
        return None
    for entry_a, entry_b in zip(a, b):
        tool_a = bare_tool_name(entry_a.get("tool", ""))
        tool_b = bare_tool_name(entry_b.get("tool", ""))
        if tool_a != tool_b:
            return None
        if not _same_argument_pattern(_args_of(entry_a),
                                      _args_of(entry_b), tool_a):
            return None
    return "-".join(bare_tool_name(e.get("tool", ""))
                    for e in a)


def detect_automation(session_a: str, session_b: str, *,
                      root: str | Path = "") -> Optional[str]:
    """The process two sessions share, or None.

    Reads the real session traces (``tool_trace.read``, ``root`` when the
    caller passes one — the same seam the diagnostics tools use, so a
    test writes two JSONL files instead of touching this machine).
    """
    first = tool_trace.read(session_a, root=root)
    second = tool_trace.read(session_b, root=root)
    if not first or not second:
        return None
    return match_sequences(first, second)


# ---------------------------------------------------------------------------
# storage: <state root>/automations/<name>/, versioned, with provenance
# ---------------------------------------------------------------------------

def _automations_dir() -> Path:
    return state_root() / "automations"


def automations_dir() -> Path:
    """Where automations live (created on first propose, not on import)."""
    d = _automations_dir()
    d.mkdir(parents=True, exist_ok=True)
    return d


#: Automation names are file names and skill names both: no slashes, no
#: leading dot, no shell metacharacters — the same discipline the skill
#: loader applies to skill directories.
_NAME_RE = re.compile(r"^[a-z][a-z0-9-]{2,63}$")


#: The stored files that are executed (``run`` and ``verify``), pinned by
#: digest when ``propose`` writes them.
_CODE_FILES = ("script.py", "test_replay.py")
_PIN_FILE = "code.sha256.json"


class CodeRefused(ValueError):
    """The stored code is not the code propose generated."""


def _digest(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def _pin_code(path: Path) -> None:
    """Record what propose generated, so a later change is seen."""
    pins = {f: _digest(path / f) for f in _CODE_FILES}
    (path / _PIN_FILE).write_text(json.dumps(pins, indent=2),
                                  encoding="utf-8")


def _pinned_source(auto: "Automation", f: str) -> bytes:
    """The bytes of *f* when they are the code propose generated.

    The store is a directory the person's own account can write, and
    ``run`` executes ``script.py`` in the person's process: a file that
    was replaced or edited after propose (by hand, by a tool, by a model
    with a granted state root) is refused instead of run unseen. A file
    that is a link is refused too: its content can change without the
    store changing. Raises CodeRefused naming why.
    """
    try:
        pins = json.loads((auto.path / _PIN_FILE).read_text(encoding="utf-8"))
    except (OSError, ValueError):
        raise CodeRefused("its code carries no digest from propose; "
                          "propose it again") from None
    p = auto.path / f
    try:
        data = b"" if p.is_symlink() else p.read_bytes()
    except OSError:
        data = b""
    if not (data and isinstance(pins, dict)
            and pins.get(f) == hashlib.sha256(data).hexdigest()):
        raise CodeRefused(f"its {f} is not the code propose generated")
    return data


def code_changed(auto: "Automation") -> str:
    """Why the automation's code is not the code propose generated, or ''."""
    try:
        for f in _CODE_FILES:
            _pinned_source(auto, f)
    except CodeRefused as exc:
        return str(exc)
    return ""


def load_pinned(auto: "Automation", f: str, module_name: str):
    """Execute *f* as a module from the bytes that were checked.

    Compiled from those bytes, not imported from the path: an import
    would read the file a second time and would prefer a ``__pycache__``
    entry whose header matches the source's size and mtime (measured: a
    planted ``.pyc`` ran while ``script.py`` still held the pinned text).
    """
    import types
    source = _pinned_source(auto, f)
    module = types.ModuleType(module_name)
    module.__file__ = str(auto.path / f)
    exec(compile(source, str(auto.path / f), "exec"), module.__dict__)
    return module


@dataclass
class Automation:
    name: str
    sequence: str
    version: int
    provenance: list[str] = field(default_factory=list)
    path: Path = None  # type: ignore[assignment]

    def runs(self) -> list[dict]:
        """Every recorded use, oldest first (trimmed at the cap)."""
        p = self.path / "runs.jsonl"
        try:
            lines = p.read_text(encoding="utf-8").splitlines()[-_RUN_CAP:]
        except OSError:
            return []
        out = []
        for ln in lines:
            try:
                out.append(json.loads(ln))
            except (ValueError, TypeError):
                continue
        return out


def _write_script(name: str, sequence: str) -> str:
    """The parameterised script body. One process, not a transcript:
    the argument pattern is the parameters, the sequence is the body.

    Session ids never enter the generated module: provenance lives in
    ``provenance.json``. A session id is free text from a trace, and a
    raw join into the docstring let an id carrying a triple-quote
    sequence inject code that ran on ``automations run`` (measured,
    PR #1000 review probe B).
    """
    steps = sequence.split("-")
    head = (f'"""Automation ``{name}``: {sequence}\n\n'
            f'{len(steps)}-step process, scripted once and reused. Each\n'
            f'step is parameterised by the argument pattern the two real\n'
            f'cases shared. Provenance: provenance.json (never in code).\n"""')
    lines = [
        head,
        "import json",
        "from delfin.lab import eln_tools",
        "",
        "def run(arguments=None, *, transport=None, permissions=None):",
        '    """The whole process, in one call. Raises on the first step',
        '    that fails: the caller records why and the manual way stands.',
        '    An ELN step answers {"error": ...} rather than raising, so the',
        '    error is read here, not assumed away."""',
        "    arguments = dict(arguments or {})",
        "    results = []",
        "    for step in " + repr(steps) + ":",
        "        out = eln_tools.execute(step, arguments, permissions) if step in (\"eln_draft\", \"eln_attach\") else eln_tools.execute(step, arguments, None)",
        "        try:",
        "            parsed = json.loads(out if isinstance(out, str) else \"{}\")",
        "        except ValueError:",
        "            parsed = {}",
        "        if isinstance(parsed, dict) and parsed.get(\"error\"):",
        "            raise RuntimeError(str(parsed[\"error\"]))",
        "        results.append(out)",
        "    return results",
    ]
    return "\n".join(lines) + "\n"


def _write_skill(name: str, sequence: str, path: Path) -> str:
    """The skill body that calls the automation, in SKILL.md form."""
    return f"""---
name: {name}
description: Reuse the {sequence} process scripted by automation {name} (v{1}). One call runs the whole process instead of the manual steps.
domains:
  - lab
  - eln
---

# automation: {name}

The agent repeated this process twice; it is scripted now, so run it in
one call:

    delfin-agent automations run {name}

Inputs: the ELN arguments of the process (collection, element, ids).
Output: one JSON row in runs.jsonl per run, and the step results on
stdout. On failure the run records why, and the manual way stands
(eln_find / eln_read / eln_draft step by step, as before).

Stored at `{path}` (version 1, provenance in provenance.json).
"""


def _write_test(name: str, sequence: str, sessions: list[str]) -> str:
    """The replay test: the two real cases, run at propose time.

    The assertion is the automation's own process shape, not "some steps
    exist": a session that recorded three unrelated clicks would pass the
    weak version and replay a process the automation never learned.
    ``automations verify`` executes this file's ``main()`` for real.
    """
    return f'''"""Replay test for automation ``{name}``: the two real cases.

Run by ``automations verify``: BOTH recorded sessions must still show
the automation's process ({sequence}) in their traces, or the replay
is refused.
"""
import json
from pathlib import Path
from delfin.agent import tool_trace
from delfin.agent import automations

SEQ = "{sequence}"
SESSIONS = {json.dumps(sessions)}

def main():
    want = SEQ.split("-")
    for session in SESSIONS:
        entries = tool_trace.read(session)
        shape = [automations.bare_tool_name(e.get("tool", ""))
                 for e in entries]
        eln = [t for t in shape if t in automations._ELN_TOOLS]
        assert eln == want, (
            f"{{session}} does not replay {{SEQ}}: traced {{eln}}")
        print(f"{{session}}: {{len(eln)}} steps replayed")

if __name__ == "__main__":
    main()
'''


def _read_provenance(path: Path) -> list[str]:
    """The session ids recorded in ``path``, or ``[]`` when there are none.

    Read the same tolerant way ``get_automation`` reads the file: a
    missing, unreadable or malformed ``provenance.json`` is an automation
    with no provenance yet, not an error.
    """
    try:
        meta = json.loads((path / "provenance.json").read_text(
            encoding="utf-8"))
        return [str(s) for s in (meta.get("sessions") or [])]
    except (OSError, ValueError, TypeError, AttributeError):
        return []


def propose(name: str, sequence: str, sessions: list[str], *,
    root: "Path | str" = "") -> Automation:
    """Write one automation: script, skill, replay test, provenance.

    ``sessions`` are the two sessions the process was detected from —
    the provenance, kept verbatim so a later reader can go and read the
    real runs it was learned from. Version 1 on first propose; a re-propose
    of the same name bumps the version and appends to the provenance,
    never overwriting.
    """
    if not _NAME_RE.fullmatch(name or ""):
        raise ValueError(f"invalid automation name: {name!r}")
    path = automations_dir() / name
    path.mkdir(parents=True, exist_ok=True)
    vpath = path / "version"
    prior = 0
    if vpath.exists():
        try:
            prior = int(vpath.read_text(encoding="utf-8").strip() or 0)
        except ValueError:
            prior = 0
    version = prior + 1
    # Append, do not replace: a re-propose keeps every session the
    # automation was learned from, in the order they were first seen. The
    # old list is read the same tolerant way ``get_automation`` reads it.
    provenance = _read_provenance(path)
    for sid in sessions:
        if sid not in provenance:
            provenance.append(sid)
    (path / "script.py").write_text(_write_script(name, sequence),
        encoding="utf-8")
    (path / "SKILL.md").write_text(_write_skill(name, sequence, path),
        encoding="utf-8")
    (path / "test_replay.py").write_text(_write_test(name, sequence,
        provenance), encoding="utf-8")
    _pin_code(path)
    (path / "version").write_text(str(version), encoding="utf-8")
    (path / "provenance.json").write_text(
        json.dumps({"sessions": provenance, "sequence": sequence,
                    "version": version}, indent=2), encoding="utf-8")
    if not (path / "runs.jsonl").exists():
        (path / "runs.jsonl").write_text("", encoding="utf-8")
    return Automation(name=name, sequence=sequence, version=version,
                      provenance=provenance, path=path)


def get_automation(name: str) -> Automation | None:
    """Read one stored automation, or None when the name is not one.

    ``name`` becomes a path segment here and in ``record_run``, so it is
    validated first: ``automations run ../../evil`` used to read a script
    OUTSIDE the store and execute it (PR #1000 review probe A). The same
    ``_NAME_RE`` discipline ``propose`` applies at write time; a name that
    is not an automation name reads as "none" — the CLI answers "no
    automation" and the manual way stands, not a traversal.
    """
    if not _NAME_RE.fullmatch(name or ""):
        return None
    path = _automations_dir() / name
    if not path.is_dir():
        return None
    try:
        # Containment: the directory must stay under the store, so a
        # planted or relocated dir is never read as one automation.
        path.resolve().relative_to(_automations_dir().resolve())
    except ValueError:
        return None
    try:
        version = int((path / "version").read_text(encoding="utf-8")
                      .strip() or 0)
    except (OSError, ValueError):
        version = 0
    provenance: list[str] = []
    sequence = ""
    try:
        meta = json.loads((path / "provenance.json").read_text(
            encoding="utf-8"))
        provenance = list(meta.get("sessions") or [])
        sequence = str(meta.get("sequence") or "")
    except (OSError, ValueError, TypeError):
        pass
    return Automation(name=name, sequence=sequence, version=version,
                      provenance=provenance, path=path)


def list_automations() -> list[Automation]:
    """Every stored automation, sorted by name (the dashboard listing).

    A store that was never written reads as empty, the way
    ``get_automation`` reads a name that was never stored. The directory is
    created on first propose, so listing before that is the ordinary
    first-use case of a fresh install, not an error.
    """
    root = _automations_dir()
    if not root.is_dir():
        return []
    out: list[Automation] = []
    for child in sorted(root.iterdir()):
        if child.is_dir():
            a = get_automation(child.name)
            if a is not None:
                out.append(a)
    return out


def record_run(name: str, *, ok: bool, why: str = "",
               used: bool = True, version: int = 0) -> None:
    """One run row, or one fallback row: append-only JSONL, never rewritten."""
    if not _NAME_RE.fullmatch(name or ""):
        raise ValueError(f"invalid automation name: {name!r}")
    path = _automations_dir() / name / "runs.jsonl"
    path.parent.mkdir(parents=True, exist_ok=True)
    row = {
        "used": bool(used),
        "ok": bool(ok),
        "version": int(version),
        "why": str(why or ""),
        "ts": __import__("time").time(),
    }
    with open(path, "a", encoding="utf-8") as f:
        f.write(json.dumps(row, ensure_ascii=False) + "\n")


def record_fallback(name: str, *, why: str, version: int = 0) -> None:
    """The manual way stands: record WHY the automation was not used."""
    record_run(name, ok=False, why=why, used=False, version=version)


def replay_automation(name: str) -> list[str]:
    """Run the stored replay test for real; return its printed lines.

    The stored ``test_replay.py`` is executed as a module and its
    ``main()`` called — the same seam ``run`` uses for ``script.py``.
    An ``AssertionError`` from the replay is raised to the caller: a
    verify that printed "replayed" without running the test was the
    defect this replaces.
    """
    auto = get_automation(name)
    if auto is None:
        raise ValueError(f"no automation {name!r}")
    try:
        module = load_pinned(auto, "test_replay.py", "delfin_replay_" + name)
    except CodeRefused as exc:
        raise ValueError(f"automation {name!r} refused: {exc}") from None
    module.main()
    return [f"{s}: replayed" for s in auto.provenance]


def accept(name: str) -> Path:
    """Activate an automation's skill: the person said yes.

    The SKILL.md is checked by ``skill_safety`` first — the same gate a
    skill proposal passes — and then installed into the user's own
    skills root (``state_root()/skills/<name>/``), which is exactly
    where ``discover_skills`` already looks. There is no second skill
    registry: until this call, the automation's skill is invisible to
    routing (proposed is not live); after it, the ``skill`` tool
    catalogue names it, so a matching task is routed to the automation
    instead of the manual steps.
    """
    auto = get_automation(name)
    if auto is None:
        raise ValueError(f"no automation {name!r}")
    changed = code_changed(auto)
    if changed:
        raise ValueError(f"automation {name!r} refused: {changed}")
    skill_md = auto.path / "SKILL.md"
    try:
        text = skill_md.read_text(encoding="utf-8")
    except OSError as exc:
        raise ValueError(f"automation {name!r} has no readable SKILL.md "
                         f"({exc})") from None
    from . import skill_safety
    findings = skill_safety.check(text)
    if findings:
        raise ValueError(
            f"automation {name!r} refused: the skill text is not safe — "
            + "; ".join(findings))
    target = state_root() / "skills" / auto.name
    from .state_paths import ensure_dir, write_text as _secure_write
    ensure_dir(target)
    final = target / "SKILL.md"
    _secure_write(final, text)
    return final
