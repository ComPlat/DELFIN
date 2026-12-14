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

The staged name carries the job id, so it belongs only in what ORCA executes.
Anything that outlives the job -- the smart-recalc fingerprint, the provenance
record -- normalises back through :func:`unmap_staged`, or a finished job would
look changed the next time it ran and would name a directory the job deleted.
"""

import os
import re
from typing import Optional

#: The environment variable holding ``src=>dst`` pairs separated by ``;``.
STAGED_PATH_MAP_ENV = "DELFIN_STAGED_PATH_MAP"

#: The job-id component of a staged tree's name.  Section 7b names every
#: staged copy after the job that unpacked it: ``delfin_mlips_venv_9403825``,
#: ``delfin_xtb_env_9403825``, ``delfin_venv_9403825``.  Two jobs' copies of
#: one tree differ in that component and in nothing else, which is what lets
#: a comparison across jobs treat them as the same tree -- an input written
#: yesterday cannot be un-staged with today's map.
STAGED_JOB_DIR_RE = re.compile(r"^(?P<tree>delfin_.+?)_(?P<job>\d+)$")

#: The tree names Section 7b gives a staged copy.  Only these are folded by
#: :func:`without_job_id`; the shape alone would also match an unrelated
#: directory that ends in digits.
STAGED_TREE_PREFIXES = frozenset({
    "delfin_mlips_venv",
    "delfin_xtb_env",
    "delfin_venv",
})


def without_job_id(path: Optional[str]) -> str:
    """``path`` with the job id of a staged tree name replaced by ``JOBID``.

    Cross-job normalisation, for the question "does this input ask for the
    same run as the one already on disk?".  The map cannot answer it: it
    knows this job's job id only, so the file an earlier job left behind
    carries a staged prefix nothing here maps.  The naming scheme in
    :data:`STAGED_JOB_DIR_RE` can: the job id is the only part of a staged
    tree's name that is not shared between two copies of one tree.

    Only a ``delfin_*_<digits>`` component is touched.  ``delfin_notes_2024``
    matches the shape too, so the tree names Section 7b actually writes are
    listed in :data:`STAGED_TREE_PREFIXES` and nothing else is folded --
    a user directory that happens to end in digits must compare as itself.
    Unset or unrelated path: unchanged.
    """
    if not path:
        return ""
    text = str(path)
    parts = text.split(os.sep)
    for index, part in enumerate(parts):
        match = STAGED_JOB_DIR_RE.match(part)
        if match and match.group("tree") in STAGED_TREE_PREFIXES:
            parts[index] = f"{match.group('tree')}_JOBID"
    return os.sep.join(parts)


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


def unmap_staged(path: Optional[str], map_text: Optional[str] = None) -> str:
    """``path`` as the source it was staged from, or unchanged.

    The reverse of :func:`remap_staged`: a path under a staged dst is
    rewritten back to the same tail under that dst's src.  Two things need
    this -- the smart-recalc fingerprint and the provenance record -- because
    the staged tree is named after the job (``delfin_xtb_env_9403825``), and a
    path with the job id in it is not part of what the input asks for: hashed,
    it made every finished MLIP job look changed; recorded, it named a
    directory that is deleted with the job.

    A dst that several srcs map to (the symlink spelling and its realpath, B4)
    maps back to the FIRST of them -- the spelling DELFIN resolved and the one
    a later job's map knows again.  Whole path components, like the forward
    direction.  Unset variable, empty path, a path under no dst: unchanged.
    Never raises.
    """
    if path is None:
        return ""
    text = str(path)
    if not text:
        return text
    for dst, src in _reverse_pairs(map_text):
        if _under(text, dst):
            return src + text[len(dst):]
        # Same realpath fallback as remap_staged, in the other direction: a
        # staged tree reached through a symlinked parent (a bind-mounted
        # TMPDIR) is the same tree spelled differently.
        if _under(os.path.realpath(text), os.path.realpath(dst)):
            return src + os.path.realpath(text)[len(os.path.realpath(dst)):]
    return text


def is_staged(path: Optional[str], map_text: Optional[str] = None) -> bool:
    """Whether ``path`` names a staged copy (a path under a dst of the map).

    For the provenance record: the path it stores is the source one, and this
    is the separate field that says the run actually read a staged tree.
    Unset map or no match: False.
    """
    if not path:
        return False
    text = str(path)
    for dst, _src in _reverse_pairs(map_text):
        if _under(text, dst) or _under(os.path.realpath(text), os.path.realpath(dst)):
            return True
    return False


def _reverse_pairs(map_text: Optional[str] = None) -> "list[tuple[str, str]]":
    """``(dst, first src)`` for every dst of the map, in the map's order.

    A dst with several srcs keeps only the first src: map entries are written
    src=>dst, so several entries may share one dst, and mapping back to the
    last one would name a spelling DELFIN did not resolve (the realpath of a
    symlink, say) in a folder the dump reads.
    """
    out: "list[tuple[str, str]]" = []
    seen: set[str] = set()
    for src, dst in parse_staged_path_map(map_text):
        if dst in seen:
            continue
        seen.add(dst)
        out.append((dst, src))
    return out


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
