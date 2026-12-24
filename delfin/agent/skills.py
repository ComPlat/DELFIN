"""User-invocable skills (.delfin-native).

Skills are short, parameterised playbooks the user can invoke from
the chat input via ``/<skill-name>`` or that the agent can invoke via
the ``Skill`` tool. They live as Markdown files with a YAML
front-matter::

    ---
    name: security-review
    description: Run a security audit of pending changes
    ---

    # Security review

    1. Inspect every changed file for hardcoded secrets …

Search order (built-in < user on a name collision):

  0. ``delfin/agent/pack/skills/``                  — built-in
  1. ``~/.delfin/skills/<name>/SKILL.md``        — user-global
  2. ``~/.delfin/skills/<name>.md``              — user-global flat
  3. ``<workspace>/.delfin/skills/<name>/SKILL.md`` — project-scoped
  4. ``<workspace>/.delfin/skills/<name>.md``    — project-scoped flat

Project skills (3, 4) load only after the user trusted that directory's
content (``/trust grant skills``, workspace_trust kind ``skills``,
digest-bound), only from files inside the workspace, and never replace a
built-in or user skill of the same name: that name keeps its meaning and
the refusal is reported (``shadow_notices``).

The loader is intentionally permissive: missing front-matter is
tolerated (the file's first heading becomes the description). Only
file IO errors silently skip a candidate.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from pathlib import Path
from .state_paths import state_root
from typing import Iterable


@dataclass
class Skill:
    name: str
    description: str
    body: str
    source: Path
    # Where this playbook applies, from the ``domains:`` front-matter key.
    # Empty means everywhere -- a user's own skill keeps working without
    # knowing that domains exist, and nothing can lose a skill it has today.
    domains: tuple[str, ...] = ()

    def applies_to(self, domain: str) -> bool:
        """Whether this skill belongs in a session working in ``domain``.

        A skill is offered where its TOOLS are. The curated set splits
        cleanly: the chemistry playbooks call ``search_docs`` and
        ``search_calcs``, the administrative ones call ``read_document``
        and ``compare_tables``, and neither role can reach the other's
        surface -- so offering both to both meant every session was told
        about playbooks whose first step it could not execute.

        The routing tables are the pointer module's, not a copy here: the
        vocabulary of domains has to have one home, and it is the module
        that already decides which skill a piece of text calls for. This is
        the EXECUTABLE question, which is wider than the advertised one --
        a skill named out loud still loads in a technical session even when
        the folder gave no reason to advertise it.
        """
        from .skill_pointers import applies_in
        return applies_in(domain, self.domains)

    def to_summary(self) -> dict:
        return {
            "name": self.name,
            "description": self.description,
            "source": str(self.source),
            "domains": list(self.domains),
        }


_SKILL_NAME_RE = re.compile(r"^[A-Za-z][A-Za-z0-9_\-]{0,63}$")


def _parse_frontmatter(text: str) -> tuple[dict, str]:
    """Extract YAML-style front-matter; return (meta, remaining_body)."""
    if not text.startswith("---"):
        return {}, text
    parts = text.split("\n", 1)
    if len(parts) < 2:
        return {}, text
    rest = parts[1]
    end = rest.find("\n---")
    if end < 0:
        return {}, text
    block = rest[:end]
    body = rest[end + 4 :].lstrip("\n")
    meta: dict[str, str] = {}
    # A FOLDED BLOCK SCALAR IS ITS CONTINUATION LINES, not the two
    # characters that announce it. `description: >-` with the text
    # beneath was read as the literal ">-" by the line-based reader, so
    # three shipped skills (orca-spectra-ir-raman, -spin-occupier,
    # -uvvis-esd) carried ">-" as their whole description -- and the
    # text it hid is the best metadata in the set: "Use when the user
    # asks for an absorption spectrum, excitation energies, or an
    # excited state of a small molecule." A skill is retrieved by its
    # description (skill_pointers), so that text being dropped made
    # those three reachable by nothing but their exact name.
    #
    # Folded, not literal: the continuation lines join with spaces,
    # which is what `>` means in YAML. `|` keeps newlines, and joining
    # those with spaces too is the right call for a one-line
    # description -- nothing here wants the line breaks.
    key: str = ""
    folding: list[str] = []

    def _flush() -> None:
        if key and folding:
            meta[key] = " ".join(x.strip() for x in folding if x.strip())

    for raw_line in block.splitlines():
        line = raw_line.strip()
        if folding:
            # Inside a block scalar: an indented line continues it, a
            # `key:` at column zero ends it.
            if raw_line[:1] in (" ", "\t") and line and not line.startswith("#"):
                folding.append(line)
                continue
            _flush()
            key, folding = "", []
        if not line or line.startswith("#"):
            continue
        if ":" not in line:
            continue
        k, _, v = line.partition(":")
        v = v.strip().strip("\"").strip("'")
        if v in _BLOCK_INDICATORS:
            key, folding = k.strip(), [""]
            continue
        meta[k.strip()] = v
    _flush()
    return meta, body


def _parse_domains(raw: object) -> tuple[str, ...]:
    """Read a ``domains:`` value as a tuple of lowercase names.

    Accepts what people actually write: ``office``, ``office, code``, or
    the inline YAML list ``[office, code]``. Anything unparseable reads as
    "no domain given", which means universal -- a typo must not be able to
    hide a skill from every session at once.

    Each label is kept AS WRITTEN and folded only where it is read: the
    pointer module's fold runs at the routing question, not here. Folding
    at parse time erased the distinction the partition tests pin -- a
    shipped ``data`` tag and an ``office`` tag both landed on ``general``,
    so the office half leaked into the technical one -- and an exact-tuple
    check (``('general',)`` alone is universal) could not see the skill's
    own word any more. The raw label is what the skill declared; the
    router decides what it means.
    """
    if not isinstance(raw, str):
        return ()
    text = raw.strip().strip("[]")
    parts = [p.strip().strip("\"'").lower()
             for p in text.replace(";", ",").split(",")]
    return tuple(p for p in parts if p)


#: What a YAML block scalar opens with. The front-matter reader is
#: line-based, so these are never a value -- they announce one.
_BLOCK_INDICATORS = frozenset({">", ">-", ">+", "|", "|-", "|+"})


def _first_heading(body: str) -> str:
    """The skill's own one-line statement of what it is FOR.

    The ``>`` line first, the ``#`` heading after it. 28 of the 67
    shipped skills carry no ``description:`` key and open like this:

        # CASSCF setup
        > Set up a CASSCF/NEVPT2 calculation with a justified active
          space -- every keyword grounded in the manual.

    Taking the heading left those skills describable only by their
    title, so their whole retrievable vocabulary was {casscf, setup}:
    the words that say WHEN to reach for the playbook -- nevpt2, active
    space -- were in the file and never read. A heading names the
    document; the quoted line names the situation, which is what a
    reader and a matcher both need (delfin/agent/skill_pointers.py).

    BOTH when both exist, heading first: "CASSCF setup -- Set up a
    CASSCF/NEVPT2 calculation with a justified active space". The title
    alone is too thin to retrieve on and the quoted line alone drops the
    name a person scanning a list looks for.

    Taken by PREFERENCE, not in file order: the heading is written above
    the quoted line in every shipped skill, so reading the first of
    either would always return the heading and never the line -- which
    is the bug this docstring replaced.
    """
    heading = ""
    cue = ""
    for line in body.splitlines()[:40]:
        line = line.strip()
        if not heading and line.startswith("#"):
            heading = line.lstrip("#").strip()
        elif not cue and line.startswith(">"):
            cue = line.lstrip(">").strip()
        if heading and cue:
            break
    if heading and cue:
        return f"{heading} -- {cue}"
    return cue or heading


# Built-in "curated set" skills shipped with the package.
_PACK_SKILLS_DIR = Path(__file__).resolve().parent / "pack" / "skills"


def _skill_dirs(workspace: Path | None) -> list[Path]:
    # Pack (built-in) skills first — the lowest-precedence curated base — then
    # user-global, then project-scoped. user overrides pack; a project
    # skill only fills names nobody else has (discover_skills). Without the pack dir the 9
    # shipped chemistry skills were undiscoverable by the `skill` tool.
    out: list[Path] = [_PACK_SKILLS_DIR, state_root() / "skills"]
    if workspace is not None:
        out.append(Path(workspace) / ".delfin" / "skills")
    return out


def _candidates_in_dir(d: Path) -> Iterable[Path]:
    if not d.is_dir():
        return ()
    found: list[Path] = []
    try:
        for child in d.iterdir():
            if child.is_dir():
                p = child / "SKILL.md"
                if p.is_file():
                    found.append(p)
            elif child.suffix == ".md" and child.name != "SKILL.md":
                found.append(child)
    except OSError:
        pass
    return found


def skill_files_in(d: Path, root: Path | None = None) -> list[Path]:
    """The skill files the loader reads in ``d``, sorted.

    With ``root``, a file that resolves outside it (a link out of the
    workspace) is left out. The trust digest (workspace_trust, kind
    ``skills``) and the loader both call this, so what the user trusted
    is exactly what is read.
    """
    out: list[Path] = []
    resolved_root = None
    if root is not None:
        try:
            resolved_root = Path(root).resolve()
        except (OSError, RuntimeError):
            return []
    for p in _candidates_in_dir(Path(d)):
        if resolved_root is not None:
            try:
                p.resolve().relative_to(resolved_root)
            except (OSError, RuntimeError, ValueError):
                continue
        out.append(p)
    return sorted(out)


def is_user_skill_dir(d: Path) -> bool:
    """Whether ``d`` is the user's own ``~/.delfin/skills`` (a session
    rooted in the home directory sees it as ``<ws>/.delfin/skills``)."""
    try:
        return (Path(d).resolve()
                == (state_root() / "skills").resolve())
    except (OSError, RuntimeError):
        return False


def _project_skill_dir(workspace: Path) -> Path | None:
    """``<ws>/.delfin/skills`` when the user trusted exactly its content,
    else None. The trust gate announces a withheld directory once."""
    try:
        from . import workspace_trust as _trust
        decision = _trust.gate(_trust.KIND_SKILLS, workspace)
    except Exception:
        return None
    return decision.paths[0] if decision.trusted and decision.paths else None


def _load_project_skills(
    workspace: Path, taken: dict[str, "Skill"],
) -> tuple[list["Skill"], list[str]]:
    """Trusted project skills, and the names refused for colliding.

    A project skill never replaces a built-in or a user skill: the name
    the user knows keeps its meaning, and the refusal is reported
    (``shadow_notices``). Rejected: namespacing (``project-<name>``) --
    the skill would still load under a name the user never chose, and a
    second name for the same procedure is one more thing to misread.
    """
    d = _project_skill_dir(workspace)
    if d is None:
        return [], []
    loaded: list[Skill] = []
    refused: list[str] = []
    for path in skill_files_in(d, workspace):
        sk = _load_one(path)
        if sk is None:
            continue
        if sk.name in taken:
            refused.append(sk.name)
            continue
        loaded.append(sk)
    return loaded, refused


def shadow_notices(workspace: Path | str | None) -> list[str]:
    """One line per trusted project skill refused for having the name of
    a built-in or user skill. Empty when there is none."""
    if not workspace:
        return []
    taken = {sk.name: sk for sk in discover_skills(None)}
    _, refused = _load_project_skills(Path(workspace), taken)
    return [
        f"project skill '{name}' in .delfin/skills was NOT loaded: a "
        f"{'built-in' if _PACK_SKILLS_DIR in taken[name].source.parents else 'user'} "
        f"skill has that name and keeps it; rename the project skill to "
        f"use it"
        for name in sorted(set(refused))
    ]


def trust_this_workspace(workspace: Path | str) -> dict:
    """Record that the USER trusts *workspace*'s skills. Called only from
    ``/trust grant skills``; workspace_trust refuses any other actor."""
    from . import workspace_trust as _trust
    return _trust.trust_workspace(
        workspace, [_trust.KIND_SKILLS], actor=_trust.ACTOR_USER)


def untrust_this_workspace(workspace: Path | str) -> bool:
    """Withdraw skill trust for *workspace*. ``/trust revoke skills``."""
    from . import workspace_trust as _trust
    return _trust.revoke_workspace(
        workspace, [_trust.KIND_SKILLS], actor=_trust.ACTOR_USER)


def _load_one(path: Path) -> Skill | None:
    try:
        text = path.read_text(encoding="utf-8")
    except OSError:
        return None
    if not text.strip():
        return None
    meta, body = _parse_frontmatter(text)
    name = (meta.get("name") or "").strip()
    if not name:
        # Folder-style: parent dir name; flat-style: stem
        if path.name == "SKILL.md":
            name = path.parent.name
        else:
            name = path.stem
    if not _SKILL_NAME_RE.match(name):
        return None
    description = (meta.get("description") or "").strip()
    if description in _BLOCK_INDICATORS:
        # `description: >-` opens a YAML folded block whose text is on
        # the following lines, and the front-matter reader takes one
        # `key: value` per line -- so three shipped skills
        # (orca-spectra-ir-raman, -spin-occupier, -uvvis-esd) were
        # described by the two characters ">-" and could be retrieved by
        # nothing. Treated as absent, which falls back to the heading
        # and the `>` cue below.
        description = ""
    if not description:
        description = _first_heading(body)
    return Skill(
        name=name,
        description=description,
        body=body.strip() or text.strip(),
        source=path,
        domains=_parse_domains(meta.get("domains")),
    )


def discover_skills(
    workspace: Path | str | None = None, domain: str = "",
) -> list[Skill]:
    """Return the built-in, user and (trusted) project skills.

    Built-in < user on a name collision. A project skill is read only
    when the user trusted the workspace's ``.delfin/skills`` content
    (workspace_trust, kind ``skills``, digest-bound), only from files
    inside the workspace, and never replaces a built-in or user skill
    of the same name (see ``shadow_notices``).

    With ``domain`` set, only the skills that apply there are returned.
    The default returns everything, so a caller that never learned about
    domains sees exactly what it saw before.
    """
    ws = Path(workspace) if workspace else None
    project_dir = ws / ".delfin" / "skills" if ws is not None else None
    if project_dir is not None and is_user_skill_dir(project_dir):
        # Workspace == home: that directory is the user's own.
        project_dir = None
    by_name: dict[str, Skill] = {}
    for d in _skill_dirs(ws):
        if project_dir is not None and Path(d) == project_dir:
            project, _ = _load_project_skills(ws, by_name)
            for sk in project:
                by_name[sk.name] = sk
            continue
        for path in _candidates_in_dir(d):
            sk = _load_one(path)
            if sk is not None:
                by_name[sk.name] = sk
    found = sorted(by_name.values(), key=lambda s: s.name)
    if not domain:
        return found
    # The advertised half, routed: general plus the session's own domain,
    # with "code" refined to "chemistry" when the folder holds DELFIN's
    # artifacts. The refinement lives in skill_pointers and reads the
    # workspace HERE because this is the only call that has both the
    # domain and the folder -- api_client hands the folder to no one else.
    # Offering is narrower than ``applies_to`` on purpose: this list is
    # pasted into the ``skill`` schema on every request, and what a name
    # cannot reach here it can still reach by ``get_skill`` -- routing
    # trims advertising, never the catalogue.
    from .skill_pointers import offered_domain, offered_in
    eff = offered_domain(ws, domain)
    return [s for s in found if offered_in(eff, s.domains)]


# --------------------------------------------------------------------------
# The routing vocabulary, re-exported at the registry's own surface.
#
# One vocabulary, no second registry: ``memory_store`` names office /
# code / general for its own records and this module's names are THE SAME
# NAMES, so ``skills.DOMAIN_OFFICE == memory_store.DOMAIN_OFFICE`` and a
# caller cannot drift between them. ``chemistry`` is the pointer module's
# refinement of ``code`` -- memory_store has no chemistry half.
# --------------------------------------------------------------------------
from .skill_pointers import (DOMAIN_CHEMISTRY, DOMAIN_CODE, DOMAIN_OFFICE,
                             DOMAIN_GENERAL, SESSION_DOMAINS)



def get_skill(
    name: str, workspace: Path | str | None = None, domain: str = "",
) -> Skill | None:
    """Look up a single skill by name.

    ``domain`` filters the same way as ``discover_skills``. Callers that
    need to tell "does not exist" apart from "does not apply here" should
    look it up WITHOUT a domain and ask ``applies_to`` themselves — the
    two cases deserve different messages.
    """
    for sk in discover_skills(workspace, domain=domain):
        if sk.name == name:
            return sk
    return None


def render_skill_invocation(skill: Skill, args: str = "") -> str:
    """Render the skill body into a ready-to-inject prompt block."""
    args = (args or "").strip()
    header = f"--- Skill: {skill.name} ---"
    arg_line = f"\nArguments: {args}\n" if args else "\n"
    return f"{header}{arg_line}\n{skill.body}\n--- end skill ---\n"


__all__ = [
    "Skill",
    "discover_skills",
    "get_skill",
    "render_skill_invocation",
]
