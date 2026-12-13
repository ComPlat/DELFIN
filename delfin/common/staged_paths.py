"""Paths remapped from HOME to the node-local staged copy.

``submit_delfin.sh`` copies the orca-mlips venv and the xtb environment to
the job's node-local SSD ($STAGE_BASE) so that every ORCA ExtOpt gradient
stops reading them over network HOME (~31 M opens per job on
``~/mlip-envs/orca-mlips-venv``).  The copies only help if the paths that
reach an ORCA input name the staged trees: ``ProgExt "..."`` and
``--xtb-cmd ...``.

The job exports ``DELFIN_STAGED_PATH_MAP`` with ``src=>dst`` pairs separated
by ``;`` -- one per staged tree -- and every path that enters an INP passes
through :func:`remap_staged` first.  With the variable unset (a job without
staging, a plain local run) nothing changes, which is what keeps ordinary
jobs paying nothing.

The match is on whole path components: ``/a/venv2`` does not match a src of
``/a/venv``.  A prefix match on the raw string would rewrite ``/a/venv2/bin/x``
into ``/a/venv/bin/x`` under ``src=/a/venv dst=/staged/venv`` -- the wrong
tree (or, if only one tree is staged, a path that does not exist).
"""

import os
from typing import Optional

#: The environment variable holding ``src=>dst`` pairs separated by ``;``.
STAGED_PATH_MAP_ENV = "DELFIN_STAGED_PATH_MAP"


def parse_staged_path_map(
    map_text: Optional[str] = None,
) -> "list[tuple[str, str]]":
    """``DELFIN_STAGED_PATH_MAP`` as ``(src, dst)`` pairs, in order.

    Empty pairs and blank entries are skipped, so a trailing ``;`` and an
    empty variable between two ``;`` cost nothing.  A pair without ``=>``
    is skipped rather than raised: the map is written by a job script, and a
    malformed entry must not take down the job -- the path simply stays
    unmapped and runs from HOME as before.
    """
    text = (os.environ.get(STAGED_PATH_MAP_ENV, "") if map_text is None
            else (map_text or ""))
    pairs: list[tuple[str, str]] = []
    for raw in text.split(";"):
        entry = raw.strip()
        if not entry or "=>" not in entry:
            continue
        src, _, dst = entry.partition("=>")
        src = src.strip()
        dst = dst.strip()
        if src and dst:
            pairs.append((src, dst))
    return pairs


def remap_staged(path: Optional[str], map_text: Optional[str] = None) -> str:
    """``path`` under the staged copy of its tree, or unchanged.

    A path that starts with a src prefix on whole path components is
    rewritten to the same tail under dst; the first matching pair wins (the
    job script may stage more than one tree).  Unset variable, empty path or
    no match: ``path`` unchanged.  Never raises -- the caller is on the way
    to writing an input file, and a remap problem must not stop the run.

    ``map_text`` overrides the environment (for tests and callers that hold
    their own map), ``None`` reads ``DELFIN_STAGED_PATH_MAP``.
    """
    if path is None:
        return ""
    text = str(path)
    if not text:
        return text
    for src, dst in parse_staged_path_map(map_text):
        if _under(text, src):
            return dst + text[len(src):]
        # B4: the job script writes the src as given, its realpath spelling
        # (readlink -f resolves a symlinked parent dir), and -- for xtb --
        # the qm_tools symlink form. A path spelled the first way matches a
        # src recorded the second way only through realpath comparison: the
        # tail under dst is what the staged tree holds.
        if _under(os.path.realpath(text), os.path.realpath(src)):
            return dst + os.path.realpath(text)[len(os.path.realpath(src)):]
    return text


def _under(path: str, src: str) -> bool:
    """``path`` starts with ``src`` on whole path components.

    ``os.path.isdir``-style component logic without touching the file
    system: ``/a/venv2`` is not under ``/a/venv`` (``'2'`` is not a ``/``),
    ``/a/venv/bin/x`` is.
    """
    if not src or not path.startswith(src):
        return False
    return len(path) == len(src) or path[len(src)] == os.sep or (
        os.altsep and path[len(src)] == os.altsep
    )
