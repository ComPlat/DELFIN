"""Let orca_plot find the densities of a calculation that ran in an isolated folder.

DELFIN runs each ORCA job in a private ``.orca_iso_*`` folder inside the run
folder and copies the results out when ORCA is done; the private folder is then
removed. ORCA writes the base name of the densities into the .gbw with that
folder in it, and orca_plot opens ``<base>.densitiesinfo`` and
``<base>.densities`` from there. Without them it stops with "CANNOT OPEN FILE"
before it reads a menu entry, so the report had no ESP picture and the first MO
picture of every report needed a retry.

``recorded_densities_available`` puts the two files back under the recorded
name for the time of one orca_plot call and removes them afterwards. It only
recreates a missing ``.orca_iso_*`` folder directly inside the folder that holds
the .gbw (the run folder of the job that wrote it); any other recorded path,
and one with ``..`` in it, is left alone. Two plots of one .gbw at the
same time (the report and a dashboard button) share the folder: each registers
itself in it under a lock on the run folder, and the last one to leave removes
it.
"""

from __future__ import annotations

import os
import re
import shutil
import uuid
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, Optional

from delfin.common.logging import get_logger

logger = get_logger(__name__)

_ISO_PREFIX = ".orca_iso_"
_MARK = b"/" + _ISO_PREFIX.encode()
_PRINTABLE = re.compile(rb"[\x21-\x7e]+")
_SUFFIXES = (".densitiesinfo", ".densities")
#: Marks a folder this module made; one ``<_USER>*`` file per call using it.
_MADE_HERE = ".delfin_densities"
_USER = ".delfin_densities_user_"

try:
    import fcntl
except ImportError:  # pragma: no cover - Windows has no flock
    fcntl = None


def recorded_density_base(gbw_path: Path) -> Optional[Path]:
    """The densities base name that ORCA recorded in ``gbw_path``, if it points
    into an isolated DELFIN folder directly inside the folder of ``gbw_path``;
    else None."""
    try:
        data = Path(gbw_path).read_bytes()
        run_dir = Path(gbw_path).resolve().parent
    except OSError:
        return None
    at = data.find(_MARK)
    while at != -1:
        start = at
        while start > 0 and 0x21 <= data[start - 1] <= 0x7E:
            start -= 1
        end = data.find(b"\0", at)
        raw = data[start:end] if end != -1 else b""
        if raw.startswith(b"/") and _PRINTABLE.fullmatch(raw):
            candidate = Path(raw.decode("ascii"))
            if (candidate.parent.name.startswith(_ISO_PREFIX) and not candidate.suffix
                    and ".." not in candidate.parts
                    and _same_dir(candidate.parent.parent, run_dir)):
                return candidate
        at = data.find(_MARK, at + 1)
    return None


def _same_dir(path: Path, run_dir: Path) -> bool:
    try:
        return path.resolve() == run_dir
    except OSError:
        return False


@contextmanager
def _run_folder_locked(run_dir: Path) -> Iterator[None]:
    """Hold an exclusive lock on ``run_dir`` itself (no lock file is left)."""
    fd = os.open(run_dir, os.O_RDONLY)
    try:
        if fcntl is not None:
            fcntl.flock(fd, fcntl.LOCK_EX)
        yield
    finally:
        os.close(fd)  # closing releases the lock


def _enter(base: Path, sources: list[Path], me: str) -> bool:
    """Make ``base``'s folder hold the densities, or join the call that did;
    whether this call is registered in it."""
    folder = base.parent
    if folder.exists():
        if not (folder / _MADE_HERE).is_file():
            return False  # a folder this module did not make: left as it is
    else:
        folder.mkdir()
        try:
            (folder / _MADE_HERE).touch()
            for src, suffix in zip(sources, _SUFFIXES):
                shutil.copy2(src, base.with_name(base.name + suffix))
        except OSError:
            shutil.rmtree(folder, ignore_errors=True)
            raise
    (folder / me).touch()
    return True


def _leave(folder: Path, me: str) -> None:
    (folder / me).unlink(missing_ok=True)
    if not any(p.name.startswith(_USER) for p in folder.iterdir()):
        shutil.rmtree(folder, ignore_errors=True)


@contextmanager
def recorded_densities_available(gbw_path: Path) -> Iterator[None]:
    """Make the densities recorded in ``gbw_path`` readable for the duration of
    the ``with`` block, then remove what was put there."""
    gbw_path = Path(gbw_path)
    folder: Optional[Path] = None
    me = f"{_USER}{os.getpid()}_{uuid.uuid4().hex}"
    try:
        base = recorded_density_base(gbw_path)
        sources = [gbw_path.with_suffix(suffix) for suffix in _SUFFIXES]
        if base is not None and all(src.is_file() for src in sources):
            with _run_folder_locked(base.parent.parent):
                if _enter(base, sources, me):
                    folder = base.parent
    except OSError as exc:
        logger.debug("Could not put the recorded densities of %s back: %s", gbw_path, exc)
    try:
        yield
    finally:
        if folder is not None:
            try:
                with _run_folder_locked(folder.parent):
                    _leave(folder, me)
            except OSError as exc:
                logger.debug("Could not remove %s: %s", folder, exc)
