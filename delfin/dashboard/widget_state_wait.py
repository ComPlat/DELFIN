"""How long a reopened page waits for the dashboard's widgets.

A page that comes back to a running kernel (a kept session, resume_server)
asks the kernel for the state of every widget in one message over the
``jupyter.widget.control`` comm. The widget manager the page loads (from
the ``@jupyter-widgets/jupyterlab-manager`` lab extension that ipywidgets 8
installs) gives that answer four seconds -- a constant in its JavaScript
bundle -- and then falls back to asking for each model on its own.

Four seconds is not enough here. A freshly started dashboard holds about
16 000 widgets whose state is 15 MB (measured on the Pi, 2026-12-04), and
it grows with use. The kernel needs about a second to build the answer;
the server, the SSH tunnel of a remote dashboard and the browser need the
rest, and a session kept for hours is larger again. The fallback opens one
comm per model, some 16 000 at once, and the page stays at "Loading
widget..." for good: that is what a reopened four-hour session on the Pi
did.

The fix is to wait for the answer that is already on its way. The bundle
is not edited in place (it belongs to the installed packages, which may
be read-only and shared by every account): a copy of the one chunk that holds
the timeout, with the number changed, goes into a private directory that
Voila searches first (``VoilaConfiguration.extra_labextensions_path``;
Voila serves its lab extensions uncached, so the copy is what the browser
gets). Only the chunk is copied, without a package.json, so the extension
list Voila builds is unchanged.

A bundle that does not contain the expected text is left alone and said
so: then the wait is the widget manager's own again, which is a slow
reopen, not a broken page at startup.
"""

from __future__ import annotations

import os
import re
from pathlib import Path
from typing import Iterable, Optional

#: How long a reopened page waits for the widget states, in milliseconds.
#: Long enough for a long session over a slow link; a kernel that is gone
#: still ends in Voila's own fallback, only later.
WAIT_MS = 120_000

# The timeout as it is written in the minified bundles that carry the
# ipywidgets 8 widget manager:
#   jupyterlab_widgets 3.0:  setTimeout(()=>l("Control comm did not respond in time"),4e3)
#   voila widgets-manager8:  setTimeout((()=>i("Control comm did not respond in time")),4e3)
# The page loads the first (measured with Voila 0.5.13, 2026-12-04); the
# second is patched as well, so a Voila that switches is covered.
# widgets-manager7 is for ipywidgets 7, which the dashboard does not use.
_TIMEOUT = re.compile(
    r'(\("Control comm did not respond in time"\)\)?,)4e3\)')

_EXTENSIONS = ("@jupyter-widgets/jupyterlab-manager",
               "@voila-dashboards/widgets-manager8")


def _labextension_paths() -> list[str]:
    from voila.utils import get_voila_labextensions_path

    return list(get_voila_labextensions_path())


def _chunks(paths: Iterable[str]) -> dict[str, Path]:
    """Relative path -> the file Voila would serve for it (the first one
    found, as its FileFindHandler does)."""
    found: dict[str, Path] = {}
    for base in paths:
        for extension in _EXTENSIONS:
            static = Path(base) / extension / "static"
            if not static.is_dir():
                continue
            for js in sorted(static.glob("*.js")):
                found.setdefault(f"{extension}/static/{js.name}", js)
    return found


def patched(text: str, wait_ms: int = WAIT_MS) -> Optional[str]:
    """*text* with the control-comm timeout set to *wait_ms*, or None when
    the timeout is not there exactly once."""
    new, count = _TIMEOUT.subn(lambda m: f"{m.group(1)}{int(wait_ms)})", text)
    return new if count == 1 else None


def build_overlay(dest: str | os.PathLike, *,
                  paths: Optional[Iterable[str]] = None,
                  wait_ms: int = WAIT_MS) -> Optional[str]:
    """Write the patched chunks under *dest* and return *dest*, or None
    when no installed chunk carries the timeout (then nothing is written
    and Voila keeps its own)."""
    if paths is None:
        try:
            paths = _labextension_paths()
        except Exception:                               # noqa: BLE001
            return None
    dest = Path(dest)
    written = 0
    for rel, source in _chunks(paths).items():
        try:
            text = source.read_text(encoding="utf-8")
        except (OSError, UnicodeDecodeError):
            continue
        if "Control comm did not respond in time" not in text:
            continue
        new = patched(text, wait_ms)
        if new is None:
            continue
        target = dest / rel
        target.parent.mkdir(parents=True, exist_ok=True, mode=0o700)
        if not (target.is_file()
                and target.read_text(encoding="utf-8") == new):
            tmp = target.with_name(target.name + ".tmp")
            tmp.write_text(new, encoding="utf-8")
            os.replace(tmp, target)
        written += 1
    return str(dest) if written else None
