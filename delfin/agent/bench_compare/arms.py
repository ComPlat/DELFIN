"""The arms of a comparison: DELFIN itself, and reference agents by label.

DELFIN's arm is built here (:func:`delfin_command`): its own CLI, ``chat
-p``, unattended, from a read-only copy of the DELFIN commit under test,
the way the swarm's real runs start it (``swarm.realrun``). The copy holds
every fix up to its commit, so what of it would answer the task is named in
``DELFIN_CAGE_HIDE`` (``harness.delfin_hidden``): DELFIN's file tools
refuse it and its command cage masks it.

A reference agent is described in an ARMS FILE the operator keeps outside
the repository (the repository names labels only, ``ref-a`` ...)::

    {"ref-a": {"install": "<prefix>",            # its pinned install, read-only
               "argv": ["{install}/bin/agent", "--task", "{prompt}", ...],
               "key_env": "OPENAI_API_KEY",       # gets a placeholder value
               "env": {"SOME_BASE_URL": "{base_url}"},
               "path": ["{install}/bin"],         # PATH entries before the system's
               "files": {".config/agent.json": "..."},   # written into HOME
               "version": "...", "licence": "MIT"}}

Placeholders: ``{prompt}``, ``{prompt_file}``, ``{workspace}``, ``{home}``,
``{model}``, ``{base_url}``, ``{install}``, ``{max_turns}``, ``{wall}``.
The program an arm runs must lie inside its install, so only the pinned
copy ever runs, and only in the cage.
"""
from __future__ import annotations

import json
import os
import re
import sys
from dataclasses import dataclass, field
from pathlib import Path

_LABEL = re.compile(r"^ref-[a-z]$")
_ENV_NAME = re.compile(r"^[A-Z][A-Z0-9_]{0,60}$")
_PLACE = re.compile(r"\{(prompt|prompt_file|workspace|home|model|base_url|install|"
                    r"max_turns|wall)\}")


@dataclass
class Arm:
    label: str
    install: str = ""
    argv: list = field(default_factory=list)
    key_env: str = ""
    env: dict = field(default_factory=dict)
    path: list = field(default_factory=list)
    files: dict = field(default_factory=dict)
    version: str = ""
    licence: str = ""

    def public(self) -> dict:
        """What a run row records of the arm: label, version, licence and the
        argv template (no value of a run)."""
        return {"label": self.label, "version": self.version, "licence": self.licence,
                "argv": list(self.argv), "env": dict(self.env)}


class ArmError(ValueError):
    """An arms file entry that cannot be run as described."""


def load(path) -> dict[str, Arm]:
    """The reference arms of an arms file, checked (:class:`ArmError`)."""
    raw = json.loads(Path(path).read_text())
    out: dict[str, Arm] = {}
    for label, spec in raw.items():
        if not _LABEL.match(label):
            raise ArmError(f"{label!r} is not a neutral label (ref-a .. ref-z)")
        arm = Arm(label=label, install=str(spec.get("install") or ""),
                  argv=[str(a) for a in spec.get("argv") or []],
                  key_env=str(spec.get("key_env") or ""),
                  env={str(k): str(v) for k, v in (spec.get("env") or {}).items()},
                  path=[str(p) for p in spec.get("path") or []],
                  files={str(k): str(v) for k, v in (spec.get("files") or {}).items()},
                  version=str(spec.get("version") or ""),
                  licence=str(spec.get("licence") or ""))
        if arm.licence not in ("MIT", "Apache-2.0"):
            raise ArmError(f"{label}: licence {arm.licence!r} is not MIT or Apache-2.0")
        if not arm.install or not os.path.isdir(arm.install):
            raise ArmError(f"{label}: install {arm.install!r} is not a directory")
        if not arm.argv:
            raise ArmError(f"{label}: no argv")
        from delfin.common.paths import is_within
        prog = arm.argv[0].replace("{install}", arm.install)
        if not is_within(prog, arm.install, include_root=False):
            raise ArmError(f"{label}: the program must lie inside its install")
        if arm.key_env and not _ENV_NAME.match(arm.key_env):
            raise ArmError(f"{label}: key_env {arm.key_env!r} is not a variable name")
        for rel in arm.files:
            if rel.startswith("/") or ".." in Path(rel).parts:
                raise ArmError(f"{label}: file {rel!r} is not inside HOME")
        out[label] = arm
    return out


def fill(text: str, values: dict) -> str:
    """*text* with its placeholders replaced (unknown braces are left alone)."""
    return _PLACE.sub(lambda m: str(values[m.group(1)]), text)


def delfin_command(code: Path, values: dict, *, provider: str) -> list[str]:
    """DELFIN's own headless run, as ``swarm.realrun`` starts it."""
    return [sys.executable, "-P", "-m", "delfin.agent.cli", "chat", "-p", values["prompt"],
            "--cwd", str(values["workspace"]), "--provider", provider,
            "--model", str(values["model"]), "--permission-mode", "default",
            "--unattended", "--isolate", "--max-run-seconds", str(values["wall"]),
            "--max-run-turns", str(values["max_turns"]), "--output-format", "stream-json"]
