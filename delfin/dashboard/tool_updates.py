"""Update the structure builders and the MLIP backends from the Submit tab.

:mod:`delfin.dashboard.tool_install` installs a tool the first time it is
needed; this module brings one that is already installed to the version DELFIN
pins. The pins are read from DELFIN's own installer script
(``delfin/ai_tools/install_ai_tools.sh``), the one place they are written, and
an update is that installer run again for the tool (``installer.install(...,
update=True)``). Never an unpinned "latest": DELFIN tests the pins, and a newer
upstream release is only reported (:func:`check_upstream`), not installed.

What is installed is read from disk -- the ``*.dist-info`` directory of the
tool's distribution in the environment it runs from and the ``direct_url.json``
pip leaves there (the archive's SHA-256 or the commit it came from), whether
everything a build imports is there beside it (``installer.present``: else
"Repair"), and the conda specs and pip dependencies the installer recorded
when it built the environment (``.delfin-pins``: changed pins are an update).
No interpreter is started to find out.

A licensed tool is refused with :func:`tool_install.licence_note`, a tool that
runs from a ``DELFIN_<TOOL>_PYTHON`` of the person's own is not DELFIN's to
rebuild, and every update takes :data:`tool_install._LOCK`, the lock of the
first-use install, so the two never run at once in this kernel; across
kernels and processes the installer holds each environment's file lock
(``external_builders.env_lock``), which builds of that tool respect. The
installer builds a replacement beside the old environment and swaps it in only
when it works: an update that fails, offline say, leaves the tool as it was.
"""

from __future__ import annotations

import json
import os
import re
import threading
from dataclasses import dataclass
from pathlib import Path
from typing import Callable, Dict, Iterable, List, Optional, Tuple

from delfin.dashboard import tool_install

#: Installer tool -> how DELFIN pins it: the distribution that proves the
#: version, and the variables of install_ai_tools.sh that hold the pin (a
#: commit ``ref``, the archive's ``sha`` or the text a ``version`` is in).
#: ``conda`` and ``deps`` name the conda specs and the pinned pip dependencies
#: the environment is built with; the installer records what it built with in
#: the environment (``stamp``, default ``.delfin-pins``), and a difference is
#: an update. ``pypi`` is the name :func:`check_upstream` asks PyPI about.
#: Architector and molSimplify go into DELFIN's own environment unpinned.
PINS: Dict[str, Dict[str, str]] = {
    "rxembed": {"dist": "rxembed", "ref": "RXEMBED_REF", "sha": "RXEMBED_SHA256",
                "conda": "RXEMBED_CONDA_SPECS", "deps": "RXEMBED_PIP_DEPS"},
    "molassembler": {"dist": "scine-molassembler", "sha": "MOLASSEMBLER_SHA256",
                     "version": "MOLASSEMBLER_URL", "pypi": "scine-molassembler",
                     "conda": "MOLASSEMBLER_CONDA_SPECS", "deps": "MOLASSEMBLER_PIP_DEPS"},
    "metallogen": {"dist": "metallogen", "ref": "METALLOGEN_REF", "sha": "METALLOGEN_SHA256",
                   "conda": "METALLOGEN_CONDA_SPECS", "deps": "METALLOGEN_PIP_DEPS"},
    "mecobi": {"dist": "mecobi", "ref": "MECOBI_REF", "sha": "MECOBI_SHA256",
               "conda": "MECOBI_CONDA_SPECS", "deps": "MECOBI_PIP_DEPS"},
    "epic_mace": {"dist": "epic-mace", "ref": "EPIC_MACE_REF", "conda": "EPIC_MACE_CONDA_SPECS"},
    "architector": {"dist": "architector", "pypi": "architector"},
    "molsimplify": {"dist": "molSimplify", "pypi": "molSimplify"},
    "orca_mlips": {"dist": "orca-mlips", "version": "ORCA_MLIPS_SPEC", "pypi": "orca-mlips",
                   "conda": "ORCA_MLIPS_CONDA_SPECS", "deps": "ORCA_MLIPS_PIP_DEPS"},
    "orca_mlips_mace": {"dist": "mace-torch", "version": "ORCA_MLIPS_MACE_PIP_DEPS",
                        "pypi": "mace-torch", "deps": "ORCA_MLIPS_MACE_PIP_DEPS",
                        "stamp": ".delfin-pins-orca_mlips_mace"},
    "orca_mlips_uma": {"dist": "fairchem-core", "version": "ORCA_MLIPS_UMA_PIP_DEPS",
                       "pypi": "fairchem-core", "conda": "ORCA_MLIPS_UMA_CONDA_SPECS",
                       "deps": "ORCA_MLIPS_UMA_PIP_DEPS"},
}

#: Button states that start an update. "Update all" takes "update" and
#: "repair" (the pinned archive without everything a build imports): a tool
#: whose source DELFIN cannot match to its pin ("unknown") is reinstalled only
#: when its own button is pressed.
UPDATABLE = ("update", "unknown", "repair")
UPDATE_ALL = ("update", "repair")

_ASSIGN = re.compile(r'^([A-Z][A-Z0-9_]*)="\$\{\1:-(.*)\}"\s*$', re.M)
_REFERENCE = re.compile(r"\$\{([A-Z][A-Z0-9_]*)\}")


def _dist_key(name: str) -> str:
    """A distribution name as PEP 503 compares it (``scine_molassembler`` == ``scine-molassembler``)."""
    return re.sub(r"[-_.]+", "_", str(name)).lower()


@dataclass(frozen=True)
class Pin:
    version: str = ""
    ref: str = ""
    sha: str = ""
    #: The conda specs and pip dependencies, whitespace-normalised, as the
    #: installer records them in the environment it built.
    conda: str = ""
    deps: str = ""

    def text(self) -> str:
        return self.version or self.ref[:8]


@dataclass(frozen=True)
class Installed:
    version: str = ""
    sha: str = ""
    url: str = ""


@dataclass(frozen=True)
class Row:
    name: str
    label: str
    installed: str
    pinned: str
    #: builtin, missing, up_to_date, update, repair, unknown, unpinned, licensed, external
    state: str
    note: str = ""


def script_text() -> str:
    """DELFIN's packaged install_ai_tools.sh, the copy every install stages."""
    from delfin.runtime_setup import get_packaged_ai_tools_dir

    try:
        return (get_packaged_ai_tools_dir() / "install_ai_tools.sh").read_text(encoding="utf-8")
    except OSError:
        return ""


def pins(text: Optional[str] = None) -> Dict[str, Pin]:
    """What install_ai_tools.sh pins, by installer tool (unpinned ones left out)."""
    values = dict(_ASSIGN.findall(script_text() if text is None else text))
    out: Dict[str, Pin] = {}
    for name, spec in PINS.items():
        version = ""
        if spec.get("version"):
            dist = re.sub(r"[-_.]", "[-_.]", spec["dist"])
            hit = re.search(rf"(?:^|[\s/]){dist}(?:==|-)([0-9][^\s\-]*)",
                            values.get(spec["version"], ""), re.I)
            version = hit.group(1) if hit else ""
        pin = Pin(version, values.get(spec.get("ref", ""), ""), values.get(spec.get("sha", ""), ""),
                  _pin_text_expanded(values, spec.get("conda", "")),
                  _pin_text_expanded(values, spec.get("deps", "")))
        if pin.text() or pin.sha:
            out[name] = pin
    return out


def _pin_text_expanded(values: Dict[str, str], var: str) -> str:
    """*var* of install_ai_tools.sh with each ``${OTHER}`` expanded as the script
    expands it (a URL naming ``${MECOBI_REF}``), whitespace-normalised."""
    return " ".join(_REFERENCE.sub(lambda hit: values.get(hit.group(1), ""),
                                   values.get(var, "")).split())


def built_with(prefix: Path, name: str) -> Optional[Dict[str, str]]:
    """The pins the installer recorded when it built *name*'s environment at *prefix*
    (``conda`` and ``pip``, whitespace-normalised), or None: built before the
    installer recorded them, or the stamp is not readable text (counted as
    unrecorded: the row is read from the archive and what is there)."""
    try:
        text = (Path(prefix) / PINS[name].get("stamp", ".delfin-pins")).read_text(encoding="utf-8")
    except (OSError, UnicodeDecodeError):
        return None
    out = {}
    for line in text.splitlines():
        key, sep, rest = line.partition("=")
        if sep:
            out[key.strip()] = " ".join(rest.split())
    return out


def _pins_changed(name: str, prefix: Optional[Path], pin: Pin) -> List[str]:
    """Which of the conda specs and pip dependencies differ from what *name*
    was built with: ['conda'], ['pip'], both, or none (also when unrecorded)."""
    if prefix is None:
        return []
    stamp = built_with(prefix, name)
    if stamp is None:
        return []
    spec = PINS[name]
    changed = []
    if spec.get("conda") and stamp.get("conda", "") != pin.conda:
        changed.append("conda")
    if spec.get("deps") and stamp.get("pip", "") != pin.deps:
        changed.append("pip")
    return changed


def read_installed(prefix: Path, dist: str) -> Optional[Installed]:
    """*dist* in the environment at *prefix*, from its ``*.dist-info``; None if absent."""
    wanted = _dist_key(dist)
    seen = set()
    for site in sorted(Path(prefix).glob("lib/python*/site-packages")):
        try:
            key = site.resolve()
            if key in seen:   # lib/python3.1 -> python3.12 in a mamba environment
                continue
            seen.add(key)
            entries = sorted(site.iterdir())
        except OSError:
            continue
        for entry in entries:
            if not entry.name.endswith(".dist-info"):
                continue
            stem, _, version = entry.name[:-len(".dist-info")].partition("-")
            if _dist_key(stem) != wanted:
                continue
            sha = url = ""
            try:
                direct = json.loads((entry / "direct_url.json").read_text(encoding="utf-8"))
                url = str(direct.get("url") or "")
                hashes = (direct.get("archive_info") or {}).get("hashes") or {}
                sha = str(hashes.get("sha256") or "")
            except (OSError, ValueError, AttributeError):
                pass
            return Installed(version, sha, url)
    return None


def _environment(name: str) -> Tuple[Optional[Path], bool]:
    """``(prefix, own)``: where *name* is installed, and whether a
    ``DELFIN_<TOOL>_PYTHON`` of the person's own names it (DELFIN did not
    build that environment). ``(None, False)``: DELFIN's own interpreter."""
    import sys

    from delfin import installer
    from delfin.common import external_builders

    tool = installer.find(name)
    key = tool.own_env or next((k for k, v in tool_install.BUILDER_TOOLS.items() if v == name), "")
    if not key:
        return None, False
    named = (os.environ.get(external_builders.own_env(key)["python_env"]) or "").strip()
    python = named or external_builders.tool_python(key)
    if python == sys.executable and not named:
        return None, False
    return Path(python).parent.parent, bool(named)


def _in_delfin_env(dist: str) -> Optional[Installed]:
    """*dist* in the interpreter DELFIN runs in."""
    from importlib import metadata

    try:
        return Installed(metadata.version(dist))
    except metadata.PackageNotFoundError:
        return None


def _newer(a: str, b: str) -> bool:
    try:
        from packaging.version import Version

        return Version(a) > Version(b)
    except Exception:  # noqa: BLE001 - not a version: not newer
        return False


def size_note(name: str) -> str:
    from delfin import installer

    tool = installer.find(name)
    if tool.size:
        return f"rebuilds its environment; {tool.size}"
    return "rebuilds its environment; a few minutes" if tool.own_env else "a few minutes"


def row(name: str, pin_table: Optional[Dict[str, Pin]] = None) -> Row:
    """What the panel shows for installer tool *name*."""
    from delfin import installer

    tool = installer.find(name)
    pin = (pins() if pin_table is None else pin_table).get(name)
    dist = PINS[name]["dist"]
    prefix, external = _environment(name)
    if prefix is not None:
        found = read_installed(prefix, dist)
    else:
        found = None if tool.own_env else _in_delfin_env(dist)
    pinned = pin.text() if pin else ""
    if found is None:
        return Row(name, tool.label, "", pinned, "missing",
                   tool_install.licence_note(name) if tool.licensed else "installed on first use")
    have = found.version or "?"
    if external:
        return Row(name, tool.label, have, pinned, "external",
                   "runs from your own environment (DELFIN_..._PYTHON); "
                   "DELFIN updates only environments it built")
    if pin is None:
        return Row(name, tool.label, have, "", "unpinned",
                   "DELFIN does not pin it; it comes with DELFIN's own environment")
    if pin.sha:
        current = found.sha == pin.sha
    elif pin.ref:
        current = pin.ref in found.url
    else:
        current = _dist_key(found.version) == _dist_key(pin.version)
    if not current and found.sha and not pin.version:
        have = f"{have} ({found.sha[:8]})"
    if current and tool.licensed:
        current = installer.present(tool) and not _pins_changed(name, prefix, pin)
    if current and not installer.present(tool):
        # The pinned archive, and not everything a build imports beside it
        # (MeCoBi without stk, mchammer or torch): its builds fail.
        return Row(name, tool.label, have, pinned, "repair",
                   "installed, but a module it needs is missing; Repair rebuilds it at the pin")
    changed = _pins_changed(name, prefix, pin) if current else []
    if changed:
        return Row(name, tool.label, have, pinned, "update",
                   f"DELFIN's {' and '.join(changed)} pins changed since it was built; "
                   + size_note(name))
    if current:
        return Row(name, tool.label, have, pinned, "up_to_date")
    if tool.licensed:
        return Row(name, tool.label, have, pinned, "licensed", tool_install.licence_note(name))
    if pin.ref and not pin.sha and found.url.startswith("file:"):
        return Row(name, tool.label, have, pinned, "unknown",
                   "installed from a checked archive; DELFIN's pin names no checksum to compare")
    if pin.version and found.version and _newer(found.version, pin.version):
        return Row(name, tool.label, have, pinned, "update",
                   "newer than DELFIN's pin; Update puts the tested version back")
    return Row(name, tool.label, have, pinned, "update", size_note(name))


def manta_row() -> Row:
    from importlib import metadata

    try:
        version = metadata.version("delfin-complat")
    except metadata.PackageNotFoundError:
        version = ""
    return Row("manta", "MANTA", version, version, "builtin", "built into DELFIN")


def rows() -> List[Row]:
    table = pins()
    out = [manta_row()]
    for name in PINS:
        try:
            out.append(row(name, table))
        except Exception as exc:  # noqa: BLE001 - one unreadable tool never hides the rest
            out.append(Row(name, name, "", "", "missing", f"cannot read: {type(exc).__name__}"))
    return out


def button(state: str, pinned: str = "", *, running: bool = False,
           failed: bool = False) -> Tuple[str, bool]:
    """``(caption, disabled)`` of a tool's button."""
    if running:
        return "Updating ...", True
    if failed and state in UPDATABLE:
        return "Retry", False
    return {
        "update": (f"Update to {pinned}", False),
        "unknown": (f"Reinstall {pinned}", False),
        "repair": (f"Repair {pinned}", False),
        "up_to_date": ("Up to date", True),
        "missing": ("Not installed", True),
        "licensed": ("Licensed", True),
        "external": ("Own environment", True),
        "unpinned": ("Not pinned", True),
        "builtin": ("Built in", True),
    }.get(state, ("", True))


def refusal(name: str) -> str:
    """Why *name* is not updated from here, or ''."""
    from delfin import installer

    tool = installer.find(name)
    if tool is None or name not in PINS:
        return f"{name!r} is not a tool this panel updates"
    if tool.licensed:
        return tool_install.licence_note(name)
    if _environment(name)[1]:
        return (f"{tool.label} runs from your own environment (DELFIN_..._PYTHON); "
                "DELFIN updates only environments it built")
    if name == "orca_mlips" and installer.present(installer.find("orca_mlips_mace")):
        return ("Updating orca-mlips rebuilds the environment its licensed MACE plugin lives in; "
                "update both after reading the licence: "
                "python -m delfin.installer --update orca_mlips orca_mlips_mace")
    if name not in pins():
        return f"DELFIN does not pin {tool.label}, so it has no tested version to update to"
    return ""


def update(names: Iterable[str], *, on_line: Optional[Callable[[str], None]] = None
           ) -> Tuple[bool, str]:
    """Run DELFIN's installer again for *names*, to the pinned versions.

    ``(ok, message)``. Refused tools are named and left alone; the others are
    updated in one installer run, under the first-use install's lock. While
    that lock is held the update does not wait: it says so and returns. On a
    login node the installer gets hpc_guard's one-core build environment.
    """
    from delfin import hpc_guard, installer

    names = list(dict.fromkeys(names))
    refused = [text for text in (refusal(name) for name in names) if text]
    todo = [name for name in names if not refusal(name)]
    tail = (" " + " ".join(refused)) if refused else ""
    if not todo:
        return False, " ".join(refused) or "Nothing to update."
    if not tool_install._LOCK.acquire(blocking=False):
        return False, "An install or update is running; try again when it has finished."
    labels = ", ".join(installer.find(name).label for name in todo)
    try:
        if on_line:
            on_line(f"Updating {labels} to DELFIN's pins ({size_note(todo[0])}) ...")
        try:
            outcome = installer.install(todo, on_line=on_line, update=True,
                                        env=hpc_guard.login_build_env() or None)
        except Exception as exc:  # noqa: BLE001 - shown to the person, never raised into a widget
            return False, f"Updating {labels} failed: {type(exc).__name__}: {exc}"
    finally:
        tool_install._LOCK.release()
    busy = [line for result in outcome.get("results") or () if result.get("busy")
            for line in result.get("lines") or ()]
    if busy:
        return False, " ".join(busy) + tail
    table = pins()
    behind = [name for name in todo if row(name, table).state != "up_to_date"]
    if behind or not outcome.get("ok"):
        left = behind or todo
        # The installer's own words when it kept the old environment (offline, say).
        kept = [line.split("WARNING: ", 1)[-1] for result in outcome.get("results") or ()
                for line in result.get("lines") or () if "kept as it was" in line]
        return False, (f"Updating {', '.join(installer.find(n).label for n in left)} did not "
                       f"finish; python -m delfin.installer --update {' '.join(left)} "
                       f"shows why." + "".join(f" {line}" for line in kept[:3]) + tail)
    return True, f"Updated {labels}.{tail}"


def _pypi_latest(dist: str) -> Optional[str]:
    """Newest version PyPI lists for ``dist``, via the public-API owner
    (``source_apis.fetch_json``: guarded stack, size cap, its default
    timeout in place of the bare 8 this call used to hand ``urlopen``).
    The caller turns any exception into 'PyPI could not be reached'."""
    from delfin.agent import source_apis

    record = source_apis.fetch_json(f"https://pypi.org/pypi/{dist}/json")
    return str(record["info"]["version"])


def check_upstream(table: Iterable[Row], *,
                   lookup: Optional[Callable[[str], Optional[str]]] = None) -> List[str]:
    """One line per tool whose newest PyPI release is newer than DELFIN's pin
    (or, unpinned, than what is installed). Only reported: nothing is installed."""
    lookup = lookup or _pypi_latest
    lines = []
    for item in table:
        name = PINS.get(item.name, {}).get("pypi")
        if not name:
            continue
        try:
            latest = lookup(name)
        except Exception:  # noqa: BLE001 - offline is an answer too
            lines.append(f"{item.label}: PyPI could not be reached")
            continue
        base = item.pinned or item.installed.split(" ")[0]
        if latest and base and _newer(latest, base):
            what = "DELFIN pins" if item.pinned else "installed"
            lines.append(f"{item.label}: PyPI has {latest} ({what} {base}); "
                         "not installed here, DELFIN moves its pin after testing it")
    return lines or ["No newer PyPI release than DELFIN's pins (commit-pinned tools are not asked)."]


def panel(schedule: Optional[Callable] = None):
    """The Tools accordion: one row per tool, Update / Update all, a status line.

    Filled when it is first opened, never while the tab is built. *schedule*
    runs a function on the UI thread (the tab's ``_schedule_ui_update``).
    """
    import html

    import ipywidgets as widgets

    schedule = schedule or (lambda func, *a: func(*a))
    body = widgets.VBox([])
    status = widgets.HTML("")
    update_all = widgets.Button(description="Update all", disabled=True,
                                layout=widgets.Layout(width="110px"))
    check = widgets.Button(description="Check for newer releases",
                           tooltip="Asks PyPI; reports only, installs nothing",
                           layout=widgets.Layout(width="200px"))
    box = widgets.Accordion(children=[widgets.VBox([body, widgets.HBox([update_all, check]), status])])
    box.set_title(0, "Tools: versions and updates")
    box.selected_index = None
    seen = {"rows": [], "running": set(), "failed": set(), "buttons": {}}

    def show(lines: List[str]) -> None:
        status.value = "<br>".join(html.escape(str(line)) for line in lines)

    def draw() -> None:
        lines, seen["buttons"] = [], {}
        for item in seen["rows"]:
            caption, disabled = button(item.state, item.pinned,
                                       running=item.name in seen["running"],
                                       failed=item.name in seen["failed"])
            press = widgets.Button(description=caption, disabled=disabled or bool(seen["running"]),
                                   tooltip=item.note, layout=widgets.Layout(width="160px"))
            press.on_click(lambda _b, n=item.name: start([n]))
            seen["buttons"][item.name] = press
            versions = html.escape(item.installed or "not installed")
            if item.pinned and item.state not in ("builtin", "up_to_date"):
                versions += f" &rarr; pin {html.escape(item.pinned)}"
            lines.append(widgets.HBox([
                widgets.HTML(f"<b>{html.escape(item.label)}</b>", layout=widgets.Layout(width="190px")),
                widgets.HTML(f"<span style='font-size:12px'>{versions}</span>",
                             layout=widgets.Layout(width="230px")),
                press,
                widgets.HTML(f"<span style='color:#666;font-size:11px'>{html.escape(item.note)}</span>"),
            ], layout=widgets.Layout(align_items="center", gap="6px")))
        body.children = lines
        update_all.disabled = bool(seen["running"]) or not any(
            item.state in UPDATE_ALL for item in seen["rows"])

    def refresh() -> None:
        seen["rows"] = rows()
        draw()

    def start(names: List[str]) -> None:
        # One update at a time: a second press while one runs (another button,
        # or the same one twice before the redraw) starts nothing.
        if seen["running"]:
            show(["An update is running; the others wait until it has finished."])
            return
        if not names:
            return
        seen["running"] = set(names)
        seen["failed"] -= set(names)
        draw()

        def work():
            ok, message = update(names, on_line=lambda line: schedule(show, [line]))
            schedule(done, names, ok, message)

        threading.Thread(target=work, daemon=True).start()

    def done(names, ok, message) -> None:
        seen["running"] = set()
        if not ok:
            seen["failed"] |= set(names)
        refresh()
        show([message])

    def on_open(change) -> None:
        if change.get("new") == 0 and not seen["rows"]:
            refresh()

    def on_check(_b) -> None:
        show(["Asking PyPI ..."])
        threading.Thread(target=lambda: schedule(show, check_upstream(seen["rows"] or rows())),
                         daemon=True).start()

    box.observe(on_open, names="selected_index")
    update_all.on_click(lambda _b: start([i.name for i in seen["rows"] if i.state in UPDATE_ALL]))
    check.on_click(on_check)
    # What the tests press and read; the tab only shows the box.
    box.delfin_tools = {"refresh": refresh, "start": start, "seen": seen, "status": status,
                        "update_all": update_all}
    return box
