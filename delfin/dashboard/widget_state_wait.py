"""How long a reopened page waits for the dashboard's widgets.

A page that comes back to a running kernel (a kept session, resume_server)
asks the kernel for the state of every widget in one message over the
``jupyter.widget.control`` comm. The widget manager the page loads (from
the ``@jupyter-widgets/jupyterlab-manager`` lab extension that ipywidgets 8
installs) gives that answer four seconds -- a constant in its JavaScript
bundle -- and then falls back to asking for each model on its own.

Four seconds is not enough here. A freshly started dashboard holds about
16 000 widgets whose state is 15 MB (measured on a Pi, 2026-12-04), and
it grows with use. The kernel needs about a second to build the answer;
the server, the SSH tunnel of a remote dashboard and the browser need the
rest, and a session kept for hours is larger again. The fallback opens one
comm per model, some 16 000 at once, and the page stays at "Loading
widget..." for good: that is what a reopened four-hour session did.

The fix is to wait for the answer that is already on its way. The bundle
is not edited in place (it belongs to the installed packages, which may
be read-only and shared by every account): a copy of the one chunk that holds
the timeout, with the number changed, goes into a private directory passed as
``VoilaConfiguration.extra_labextensions_path``. Only the chunk is copied,
without a package.json, so the extension list Voila builds is unchanged.

Two things make this a promise instead of a hope, both measured:

- **"searched first" is a property of the installed Voila, not of Voila in
  general.** 0.5.13 prepends the extra path; 0.5.11 appends it, after the
  installed directories, so the copy would never be served -- the page would
  quietly keep its four seconds. Nothing is reported as built unless the file
  the server would actually hand the browser is the copy. The caller is told,
  in words, that it does not take effect.
- **the manager chunk is not always minified.** jupyterlab_widgets 3.0.17
  ships ``setTimeout(...,4e3)``; 3.0.16 ships a non-minified
  ``const CONTROL_COMM_TIMEOUT = 4000;`` with the name passed as the timer's
  delay. Both forms are patched (checked against the real 3.0.16 wheel and the
  installed 3.0.17 chunk); a bundle where neither is found exactly once is left
  alone, and a run that patches only Voila's own copy -- not the manager the
  page loads -- does not count as patched.

What this does not do: a kernel that is gone still reaches the per-model
fallback, only 120 s later than before. Shortening that would take the case
away again -- a slow link needs the long wait, and the two cannot be told
apart from the page's side.
"""

from __future__ import annotations

import os
import re
import shutil
import tempfile
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Optional

#: How long a reopened page waits for the widget states, in milliseconds.
#: Long enough for a long session over a slow link; a kernel that is gone
#: still ends in Voila's own fallback, only later.
WAIT_MS = 120_000

#: The extension the page takes its widget manager from (measured in a
#: browser against Voila 0.5.13, 2026-12-04). A patch that misses this one
#: changes nothing the page loads, however many other copies it writes.
MANAGER = "@jupyter-widgets/jupyterlab-manager"

# Voila also ships its own copy of the ipywidgets 8 manager. The page does
# not load it while jupyterlab_widgets is installed, so patching it is not
# required -- but it is patched when present, so a Voila that switches is
# covered. widgets-manager7 is for ipywidgets 7, which the dashboard does
# not use, and is left alone.
_WIDGETS8 = "@voila-dashboards/widgets-manager8"
_EXTENSIONS = (MANAGER, _WIDGETS8)

_MESSAGE = "Control comm did not respond in time"

# The two shapes the timeout has been shipped in.
#
#   minified (jupyterlab_widgets 3.0.17, Voila widgets-manager8):
#     setTimeout(()=>l("Control comm did not respond in time"),4e3)
#     setTimeout((()=>i("Control comm did not respond in time")),4e3)
#
#   as tsc writes it (jupyterlab_widgets 3.0.16, chunk
#   packages_base-manager_lib_index_js, 43 985 characters):
#     const CONTROL_COMM_TIMEOUT = 4000;
#     setTimeout(() => reject('Control comm did not respond in time'),
#                CONTROL_COMM_TIMEOUT);
#
# Both are anchored to the timeout itself, not to a bare number: a `,4e3)`
# anywhere in a bundle is another timer, and shortening it would be a
# different change to code nobody measured.
_MINIFIED = re.compile(r'("' + _MESSAGE + r'"\)\)?,)4e3\)')
_CONSTANT = re.compile(r"\bCONTROL_COMM_TIMEOUT\s*=\s*4000\b")
# The constant has to be the delay of a timer, or editing it changes
# nothing: `CONTROL_COMM_TIMEOUT` as a bare declaration is not a wait.
_CONSTANT_DELAY = re.compile(r",\s*CONTROL_COMM_TIMEOUT\s*\)")


@dataclass(frozen=True)
class Overlay:
    """What became of the attempt.

    ``directory`` is the overlay to hand the server, or None; ``reason``
    says in one clause why there is none, for the launcher to print. It is
    empty when a directory is given.
    """

    directory: Optional[str]
    reason: str


def patched(text: str, wait_ms: int = WAIT_MS) -> Optional[str]:
    """*text* with the control-comm timeout set to *wait_ms*, or None when
    the bundle does not carry exactly one timeout in a shape this knows.

    The two shapes are alternatives, not fallbacks: the minified literal is
    looked for first, and only when it is absent is the named constant
    considered. A bundle that carries either one more than once is not
    guessed at -- patching the wrong site is a longer or a shorter wait
    somewhere else.
    """
    found = 0

    def _minified(match: "re.Match[str]") -> str:
        nonlocal found
        found += 1
        return f"{match.group(1)}{int(wait_ms)})"

    renamed = _MINIFIED.sub(_minified, text)
    if found:
        return renamed if found == 1 else None
    if len(_CONSTANT.findall(text)) != 1:
        return None
    if len(_CONSTANT_DELAY.findall(text)) != 1:
        return None
    return _CONSTANT.sub(f"CONTROL_COMM_TIMEOUT = {int(wait_ms)}", text, count=1)


def _voila_search(dest: str) -> list[str]:
    """The lab extension directories the server searches, in order, when
    *dest* is added -- Voila's own calculation, with the installed
    packages' version of it (so 0.5.11's order is measured, not assumed)."""
    from voila.utils import get_voila_labextensions_path

    return [str(p) for p in get_voila_labextensions_path([dest])]


def _norm(path: str) -> str:
    return os.path.normcase(os.path.abspath(path))


def _same(one: str, other: str) -> bool:
    return _norm(one) == _norm(other)


def _served(rel: str, ordered: Iterable[str]) -> Optional[Path]:
    """The file the server hands the browser for *rel*: the first one along
    its own path list (its handler is a FileFindHandler)."""
    for base in ordered:
        candidate = Path(base) / rel
        if candidate.is_file():
            return candidate
    return None


def _chunks(paths: Iterable[str]) -> dict[str, Path]:
    """Relative path -> the file the server serves for it, for every widget
    manager chunk along *paths* (which are in the server's own order)."""
    found: dict[str, Path] = {}
    for base in paths:
        for extension in _EXTENSIONS:
            static = Path(base) / extension / "static"
            if not static.is_dir():
                continue
            for js in sorted(static.glob("*.js")):
                found.setdefault(f"{extension}/static/{js.name}", js)
    return found


def _write(target: Path, text: str) -> str:
    """Write *text* to *target* atomically, and return the temporary name
    used. The name comes from ``mkstemp`` in the target's own directory:
    one runtime directory is shared by every server of this user, and two
    starting together must not write the same intermediate file."""
    target.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
    if target.is_file() and not target.is_symlink():
        try:
            if target.read_text(encoding="utf-8") == text:
                return ""
        except (OSError, UnicodeDecodeError):
            pass
    fd, tmp = tempfile.mkstemp(dir=str(target.parent),
                               prefix=target.name + ".", suffix=".tmp")
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            handle.write(text)
        os.replace(tmp, target)
    except BaseException:
        try:
            os.unlink(tmp)
        except OSError:
            pass
        raise
    return tmp


def _prune(dest: Path, keep: set) -> None:
    """Remove everything under *dest* that is not in *keep*.

    Whatever is left there is served to the browser as an extension: a
    package.json somebody else dropped in the shared runtime directory
    would add an extension to the page, and a chunk from an older build
    would shadow the installed one with code this module never read.
    *dest* itself stays, and so does every directory a kept file lives in.
    A symlink under *dest* is removed, never followed.
    """
    if not dest.is_dir() or dest.is_symlink():
        return
    kept = {_norm(str(path)) for path in keep}
    for path in list(kept):
        parent = os.path.dirname(path)
        while _norm(parent) != _norm(str(dest)) and len(parent) > 1:
            kept.add(_norm(parent))
            parent = os.path.dirname(parent)
    for child in sorted(dest.rglob("*"), key=lambda p: len(p.parts),
                        reverse=True):
        try:
            if _norm(str(child)) in kept:
                continue
            if child.is_dir() and not child.is_symlink():
                shutil.rmtree(child, ignore_errors=True)
            else:
                child.unlink()
        except OSError:
            continue


def prepare_overlay(dest: str | os.PathLike,
                    wait_ms: int = WAIT_MS) -> Overlay:
    """Put the patched chunks under *dest* and say whether the server will
    serve them.

    Nothing is reported as built unless the manager chunk was patched AND
    the file the server serves for it is the copy -- otherwise the overlay
    is removed again and ``reason`` says what stopped it.
    """
    dest_path = Path(dest)
    dest_str = str(dest_path)
    if dest_path.is_symlink():
        return Overlay(None, f"{dest_str} is a symlink, so a copy there "
                             "could be replaced by whoever owns the target")
    try:
        ordered = list(_voila_search(dest_str))
    except Exception as exc:                            # noqa: BLE001
        return Overlay(None, "the lab extension search path could not be "
                             f"read ({type(exc).__name__})")
    if not ordered:
        return Overlay(None, "the server searches no lab extension directory")

    # The installed copies only: the overlay is written into *dest*, so
    # reading it back would patch the previous run's copy (already
    # patched, so the number is no longer found) instead of the package.
    installed = [path for path in ordered if not _same(path, dest_str)]
    written: dict[str, Path] = {}
    for rel, source in _chunks(installed).items():
        try:
            text = source.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        if _MESSAGE not in text:
            continue
        new = patched(text, wait_ms)
        if new is None:
            continue
        target = dest_path / rel
        _write(target, new)
        written[rel] = target

    if not written:
        _prune(dest_path, set())
        return Overlay(None, "no installed chunk carries the control-comm "
                             "timeout in a shape this knows")
    if not any(rel.startswith(MANAGER + "/") for rel in written):
        _prune(dest_path, set())
        return Overlay(None, f"the widget manager the page loads ({MANAGER}) "
                             "was not among the patched chunks")
    off = [rel for rel, target in written.items()
           if not _same(str(_served(rel, ordered) or ""), str(target))]
    if off:
        _prune(dest_path, set())
        return Overlay(None, "this Voila searches the extra lab extension "
                             "path after the installed ones, so the copy "
                             "would never be served")
    _prune(dest_path, set(str(target) for target in written.values()))
    return Overlay(dest_str, "")
