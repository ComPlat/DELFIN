"""``delfin-agent plugins`` — validate a plugin directory against the pinned
contract, and list what the running workspace actually loads.

``validate <dir>`` is the command a plugin repository's CI runs: it walks
the plugin layout (``skills/*.md`` or ``skills/<name>/SKILL.md``,
``commands/*.md``, ``roles/*.md``, ``hooks.json``, ``mcp_servers.json``,
``manifest.yaml``), validates each file against its kind's schema
(``plugin_contract``) and prints one line per file — ``ok`` or the errors
with the failing field named. Exit 1 when anything is invalid, so CI fails
on the commit that breaks the contract.

Fidelity rule: a file is judged by the SAME reader the product uses. The
frontmatter here is parsed by ``skills._parse_frontmatter`` (folded block
scalars included), names come from the loader's stem/folder rules, and the
shape rules live in ``plugin_contract`` — never re-implemented loosely
here, or validate and load would disagree.

That rule governs WHICH files are read, not only how: the skills loader
keeps a file that resolves inside its root and drops one that resolves out
of it (``skills.skill_files_in(d, root)``), so ``validate`` refuses to read
a link out of the plugin directory and says so on the file's line. Every
read goes through :func:`_read_regular_text` — ``O_NOFOLLOW`` on the resolved path,
a ``fstat`` that must say regular file, and a size cap — so a FIFO in the
plugin directory cannot block the command (it did, measured: 20 s, here 0)
and a device or a directory can never be read as text. No code the plugin
ships is imported or run: validate parses text, and nothing else.

``list`` reuses the loaders' own discovery (``skills._skill_dirs``, the
hooks/MCP config paths) to print what DELFIN reads in this workspace and
HOME — read-only, the same files a session would actually pick up.

The parser block lives in ``cli.py`` (one ``sub.add_parser`` block calling
:func:`main`); this module is the mechanism, the CLI is the surface.
"""

from __future__ import annotations

import json
import os
import stat
import tempfile
from pathlib import Path

from delfin.common.paths import is_within

from .plugin_contract import (
    CONTRACT_VERSION,
    SCHEMAS,
    SLASH_NAME_PATTERN,
    SKILL_NAME_PATTERN,
    ROLE_ID_PATTERN,
    name_ok,
    validate,
    write_golden_snapshots,
    schema_snapshot_path,
)

#: The largest file ``validate`` will read as plugin text. A skill, command,
#: role spec, hooks file or manifest is a few kilobytes; the shipped pack's
#: largest skill is 13 kB. The cap is what stops a 4 GB file or an endless
#: ``/dev/zero`` from being slurped into a CI run, and it is generous enough
#: that no real plugin file can be refused for its size.
MAX_FILE_BYTES = 1_000_000


class Unreadable(Exception):
    """A path ``validate`` will not read, with the reason to print."""


def _read_regular_text(path: Path) -> str:
    """The text of ``path``, read only if it is a regular file under root.

    ``root`` containment is checked by the caller (:func:`_contained`),
    because only the caller knows the plugin directory. This function is
    about the inode: the open is ``O_NOFOLLOW`` on the RESOLVED path (so a
    link is not traversed at open time, which closes the
    check-then-open window), ``O_NONBLOCK`` so a FIFO returns instead of
    blocking, and ``fstat`` on the open descriptor so the type check and
    the read see the same file. At most ``MAX_FILE_BYTES + 1`` bytes are
    read whatever ``st_size`` claimed.

    Raises :class:`Unreadable` with a message that names what was found —
    a person reading a CI log needs to know whether they ship a link, a
    pipe, a directory or an oversized file.
    """
    flags = (os.O_RDONLY | getattr(os, "O_NOFOLLOW", 0)
             | getattr(os, "O_NONBLOCK", 0))
    try:
        fd = os.open(str(path), flags)
    except OSError as exc:
        if exc.errno == getattr(os, "ELOOP", 40):
            raise Unreadable("is a symbolic link") from exc
        raise Unreadable(f"cannot be opened ({exc.strerror or exc})") from exc
    try:
        info = os.fstat(fd)
        if stat.S_ISFIFO(info.st_mode):
            raise Unreadable("is a FIFO, not a regular file")
        if stat.S_ISDIR(info.st_mode):
            raise Unreadable("is a directory, not a regular file")
        if not stat.S_ISREG(info.st_mode):
            raise Unreadable("is not a regular file")
        if info.st_size > MAX_FILE_BYTES:
            raise Unreadable(
                f"is {info.st_size} bytes, over the {MAX_FILE_BYTES}-byte "
                "cap this check reads")
        with os.fdopen(fd, "rb") as handle:
            fd = -1
            raw = handle.read(MAX_FILE_BYTES + 1)
        if len(raw) > MAX_FILE_BYTES:
            raise Unreadable(
                f"grew past the {MAX_FILE_BYTES}-byte cap while being read")
    finally:
        if fd != -1:
            os.close(fd)
    try:
        return raw.decode("utf-8")
    except UnicodeDecodeError as exc:
        raise Unreadable("is not UTF-8 text") from exc


def _contained(path: Path, root: Path) -> bool:
    """Whether ``path`` resolves inside ``root`` — the loader's own rule.

    ``skills.skill_files_in(d, root)`` drops a file whose ``resolve()`` is
    not ``relative_to(root.resolve())``; this is that test, in the one
    place it lives (:func:`delfin.common.paths.is_within`), so validate and
    the skills loader refuse the same files. A path that cannot be resolved
    at all (a link loop) is not inside anything.
    """
    return is_within(path, root)


def _read_plugin_file(path: Path, root: Path) -> str:
    """The text of one plugin file, or :class:`Unreadable` saying why not.

    Containment first, so the error names the path a person wrote — and so a
    link that leaves the plugin directory is refused WITHOUT being resolved
    into a read. Inside it, the link is fine: the loader follows an in-root
    link (``skills._candidates_in_dir`` lists it and
    ``skill_files_in(d, root)`` keeps it because it resolves inside), so
    refusing one would be the contract refusing a shape the loader reads.

    The open then targets the RESOLVED path with ``O_NOFOLLOW``: the final
    component that is opened is the real file, so no link is traversed at
    open time, and the resolved-within-root decision cannot be swapped for
    a link out of it between the check and the open.
    """
    if not _contained(path, root):
        raise Unreadable(
            "resolves outside the plugin directory, so the skills/commands/"
            "roles loader would drop it — a plugin link that leaves the "
            "directory is not read")
    try:
        target = Path(path).resolve(strict=True)
    except (OSError, RuntimeError):
        raise Unreadable("cannot be resolved (a dangling or looping link)")
    return _read_regular_text(target)


def _frontmatter(path: Path, root: Path | None = None) -> tuple[dict, list[str]]:
    """(meta, errors) — the SAME reader skills/role_specs use, so folded
    ``description: >`` blocks read here exactly as the loader reads them
    (a line-based clone saw '>-' as the whole description of ten shipped
    skills while the loader saw the text).

    ``root`` is the plugin directory; without it the file is read with the
    inode checks only (the direct-call path the proof file uses).
    """
    try:
        text = (_read_plugin_file(path, root) if root is not None
                else _read_regular_text(path))
    except Unreadable as exc:
        return {}, [f"{path.name}: {exc}"]
    return _parse(text)


def _parse(text: str) -> tuple[dict, list[str]]:
    from .skills import _parse_frontmatter
    meta, _body = _parse_frontmatter(text)
    if not meta and not text.startswith("---"):
        return {}, []          # absent frontmatter: loaders cope with it
    return meta, []


def _body(path: Path, root: Path | None = None) -> str:
    from .skills import _parse_frontmatter
    try:
        text = (_read_plugin_file(path, root) if root is not None
                else _read_regular_text(path))
    except Unreadable:
        return ""
    _meta, body = _parse_frontmatter(text)
    return body


def validate_skill_md(path: Path, root: Path | None = None) -> list[str]:
    """A ``skills/*.md`` file against skill_frontmatter + loader rules.

    The loader (skills._load_one) drops a skill whose name fails
    _SKILL_NAME_RE and falls back to the body's first heading when no
    description is given — so an absent description is only an error when
    the fallback has nothing to work with either.
    """
    meta, errs = _frontmatter(path, root)
    if errs:
        return errs
    name = (meta.get("name") or "").strip()
    if not name:
        # Folder-style: parent dir name; flat-style: stem (skills.py).
        name = path.parent.name if path.name == "SKILL.md" else path.stem
    if not name_ok(SKILL_NAME_PATTERN, name):
        return [f"{path.name}: name {name!r} does not match "
                f"{SKILL_NAME_PATTERN} (the loader drops this skill)"]
    desc = (meta.get("description") or "").strip()
    if not desc:
        from .skills import _first_heading
        if not _first_heading(_body(path, root)):
            return [f"{path.name}: no description and no body heading to "
                    "fall back to — the skill is reachable by nothing"]
    return []


def validate_slash_command_md(path: Path, root: Path | None = None) -> list[str]:
    """A ``commands/*.md`` file. The loader names from the STEM and every
    frontmatter key is optional — so the only hard rule is the stem."""
    meta, errs = _frontmatter(path, root)
    if errs:
        return errs
    if not name_ok(SLASH_NAME_PATTERN, path.stem):
        return [f"{path.name}: file stem {path.stem!r} does not match "
                f"{SLASH_NAME_PATTERN} (the loader will not load it)"]
    errs = validate("slash_command_frontmatter", meta) if meta else []
    return [f"{path.name}: {e}" for e in errs]


def validate_role_md(path: Path, root: Path | None = None) -> list[str]:
    """A ``roles/*.md`` file. role_specs refuses: no frontmatter, an id
    that is not the file stem or fails _ID_RE, a scope_lock outside its
    word set (validate() checks the words)."""
    meta, errs = _frontmatter(path, root)
    if errs:
        return errs
    if not meta:
        return [f"{path.name}: no frontmatter (role_specs refuses)"]
    rid = str(meta.get("id") or meta.get("name") or "").strip()
    if rid != path.stem or not name_ok(ROLE_ID_PATTERN, rid):
        return [f"{path.name}: id {rid!r} must match the file stem and "
                f"{ROLE_ID_PATTERN} (role_specs refuses)"]
    return [f"{path.name}: {e}" for e in validate("role_spec_frontmatter",
                                                  meta)]


def validate_json_kind(path: Path, kind: str,
                       root: Path | None = None) -> list[str]:
    """A JSON file against kind's schema through plugin_contract.validate."""
    try:
        text = (_read_plugin_file(path, root) if root is not None
                else _read_regular_text(path))
    except Unreadable as exc:
        return [f"{path.name}: {exc}"]
    try:
        data = json.loads(text)
    except json.JSONDecodeError as exc:
        return [f"{path.name}: not valid JSON: {exc}"]
    errs = validate(kind, data)
    return [f"{path.name}: {e}" for e in errs] if errs else []


def read_yaml_document(path: Path, root: Path | None,
                       what: str) -> tuple[object, list[str]]:
    """(decoded document, []) or (None, errors) for one YAML file.

    The ONE read of a plugin YAML file: the text comes through
    :func:`_read_plugin_file` (containment, ``O_NOFOLLOW``, size cap) when
    ``root`` is given, else :func:`_read_regular_text`, and is decoded by
    ``yaml.safe_load`` -- the call ``prompt_loader._parse_yaml`` makes.
    ``what`` names the file kind in the missing-pyyaml message.
    """
    try:
        text = (_read_plugin_file(path, root) if root is not None
                else _read_regular_text(path))
    except Unreadable as exc:
        return None, [f"{path.name}: {exc}"]
    try:
        from .prompt_loader import yaml as _yaml
        if _yaml is None:
            raise ImportError("pyyaml is not installed")
        return _yaml.safe_load(text), []
    except ImportError:
        return None, [f"{path.name}: pyyaml is required to validate a {what}"]
    except Exception as exc:                # malformed YAML
        return None, [f"{path.name}: not valid YAML: {exc}"]


def validate_manifest(path: Path, root: Path | None = None) -> list[str]:
    """``manifest.yaml`` against pack_manifest, through the SAME YAML
    reader the pack loader uses.

    The text is read HERE, through :func:`_read_regular_text`, and handed
    to ``yaml.safe_load`` — the call ``prompt_loader._parse_yaml`` makes
    on the text it reads. Going through that helper's file path instead
    would bypass this module's containment and inode checks, which is the
    defect this function had: a symlinked manifest was read from outside
    the plugin directory and its contents echoed in the error lines.
    """
    data, errs = read_yaml_document(path, root, "manifest")
    if errs:
        return errs
    data = data or {}
    if not isinstance(data, dict):
        return [f"{path.name}: manifest must be a mapping"]
    errs = validate("pack_manifest", data)
    return [f"{path.name}: {e}" for e in errs] if errs else []


def _md_files(d: Path, root: Path) -> list[Path]:
    """The markdown files ``d`` holds, in the shape the loader reads.

    Mirrors ``skills._candidates_in_dir`` for the flat case and adds the
    folder-style ``<name>/SKILL.md`` the skills loader reads and the old
    walk never looked at (measured: a skill whose folder name the loader
    would reject passed validate with exit 0).

    A name that is not a directory is taken as a file whether or not it
    exists — a dangling link is then refused BY NAME (it resolves outside
    the directory, or cannot be opened) instead of silently vanishing from
    the one list a person reads to know what was checked.

    A flat file literally named ``SKILL.md`` is skipped: the loader skips
    it too (it is the folder-style marker, never a skill of its own).
    """
    out: list[Path] = []
    try:
        children = sorted(d.iterdir())
    except OSError:
        return []
    for child in children:
        if child.name == "SKILL.md":
            continue
        if child.is_dir():
            candidate = child / "SKILL.md"
            if candidate.exists() or candidate.is_symlink():
                out.append(candidate)
            continue
        if child.suffix == ".md" or child.is_symlink():
            out.append(child)
    return out


def validate_dir(directory: Path) -> tuple[list[str], int]:
    """Validate ``directory`` as a plugin dir; (lines, n_errors).

    One line per file found, ``ok`` or the errors with the field named.
    ``directory`` is the ROOT every file must resolve inside
    (:func:`_contained`), which is the same rule ``skills.skill_files_in``
    applies to what it loads: a link out of the directory is named on its
    line and counted, never read.
    """
    lines: list[str] = []
    n_errors = 0
    root = Path(directory)

    for name, kind in (("hooks.json", "hooks"),
                       ("mcp_servers.json", "mcp_servers")):
        p = root / name
        if not (p.exists() or p.is_symlink()):
            continue
        errs = validate_json_kind(p, kind, root)
        n_errors += bool(errs)
        lines.append(f"{name}: " + ("ok" if not errs else "; ".join(errs)))
    manifest = root / "manifest.yaml"
    if manifest.exists() or manifest.is_symlink():
        errs = validate_manifest(manifest, root)
        n_errors += bool(errs)
        lines.append("manifest.yaml: "
                     + ("ok" if not errs else "; ".join(errs)))

    for sub, fn in (("skills", validate_skill_md),
                    ("commands", validate_slash_command_md),
                    ("roles", validate_role_md)):
        d = root / sub
        if not d.is_dir():
            continue
        for f in _md_files(d, root):
            errs = fn(f, root)
            n_errors += bool(errs)
            rel = f"{sub}/{f.relative_to(d)}"
            lines.append(f"{rel}: " + ("ok" if not errs else "; ".join(errs)))

    stations = root / "stations"
    if stations.is_dir():
        from .stations.spec import load_station_file
        for f in _yaml_files(stations):
            errors = load_station_file(f, root)
            errs = errors if isinstance(errors, list) else []
            n_errors += bool(errs)
            rel = f"stations/{f.relative_to(stations)}"
            lines.append(f"{rel}: " + ("ok" if not errs else "; ".join(errs)))

    return lines, n_errors


def _yaml_files(d: Path) -> list[Path]:
    """The ``stations/*.yaml`` candidates, in the shape the loader reads.

    A name that is not a directory is taken as a file whether or not it
    exists: a dangling link is then refused BY NAME by the containment
    check (``load_station_file`` -> ``_read_plugin_file``) instead of
    silently vanishing from the one list a person reads.
    """
    out: list[Path] = []
    try:
        children = sorted(d.iterdir())
    except OSError:
        return []
    for child in children:
        if child.is_dir():
            continue
        if child.suffix in (".yaml", ".yml") or child.is_symlink():
            out.append(child)
    return out


def list_plugins(workspace: Path | None) -> list[str]:
    """What the loaders read here, workspace and HOME: read-only."""
    from .skills import _skill_dirs, _candidates_in_dir
    from .hooks import _user_settings_path
    from .mcp_client import _user_config_path

    lines: list[str] = []
    for d in _skill_dirs(workspace):
        try:
            n = sum(1 for _ in _candidates_in_dir(d))
        except OSError:
            n = 0
        lines.append(f"skills: {n} candidate(s) in {d}")
    lines.append(f"hooks: {_user_settings_path()}"
                 " (+ trusted workspace settings.json)")
    lines.append(f"mcp servers: {_user_config_path()}"
                 " (+ trusted workspace .delfin/mcp_servers.json)")
    return lines


def main(args) -> int:  # argparse.Namespace from cli.py's parser block
    """Entry point for ``delfin-agent plugins`` (validate | list)."""
    action = getattr(args, "plugins_action", "")
    if action == "validate":
        directory = Path(args.directory).resolve()
        if not directory.is_dir():
            print(f"plugins: no such directory: {directory}")
            return 1
        lines, n_errors = validate_dir(directory)
        for line in lines:
            print(line)
        print(f"contract version {CONTRACT_VERSION}; "
              f"{n_errors} invalid file(s)")
        return 1 if n_errors else 0
    if action == "list":
        for line in list_plugins(Path.cwd()):
            print(line)
        return 0
    if action == "snapshot":
        # The regeneration half of the compatibility promise: the loaders
        # moved, so the snapshot is re-derived HERE. It writes where it is
        # told and nowhere else -- a default of the PACKAGE directory let
        # one run of this command replace the TRACKED goldens, so a loader
        # change failed the drift comparison once and passed on the next
        # run with CONTRACT_VERSION unchanged (measured: one added event).
        # A pin that can be healed by the command it exists to gate pins
        # nothing, so the default is a fresh temp directory and the output
        # says where it went.
        out = getattr(args, "out", "") or None
        target = Path(out) if out else Path(
            tempfile.mkdtemp(prefix="delfin-contract-snapshot-"))
        result = write_golden_snapshots(target)
        if result.refusal:
            print(f"plugins snapshot: {result.refusal}")
            return 1
        print(f"wrote contract version {CONTRACT_VERSION} snapshots to "
              f"{result.directory}")
        if result.absent:
            # A pin the tracked document never carried is being installed,
            # not moved: the golden was not comparing it, so this changes no
            # meaning the current version promises. Named, because it is
            # the one thing the drift test will now start failing on.
            print(f"installed {len(result.absent)} pin(s) the tracked golden "
                  "did not carry: " + ", ".join(result.absent))
        print(f"{len(result.written)} file(s); diff them against "
              f"{schema_snapshot_path()} and commit both together with the "
              "CONTRACT_VERSION bump")
        return 0
    print("plugins: unknown action (validate | list | snapshot)")
    return 1
