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
recreates a missing ``.orca_iso_*`` folder whose parent still exists, which is
the run folder of the job that wrote the .gbw; any other recorded path is left
alone.
"""

from __future__ import annotations

import re
import shutil
from contextlib import contextmanager
from pathlib import Path
from typing import Iterator, Optional

from delfin.common.logging import get_logger

logger = get_logger(__name__)

_ISO_PREFIX = ".orca_iso_"
_MARK = b"/" + _ISO_PREFIX.encode()
_PRINTABLE = re.compile(rb"[\x21-\x7e]+")
_SUFFIXES = (".densitiesinfo", ".densities")


def recorded_density_base(gbw_path: Path) -> Optional[Path]:
    """The densities base name that ORCA recorded in ``gbw_path``, if it points
    into an isolated DELFIN folder; else None."""
    try:
        data = Path(gbw_path).read_bytes()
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
            if candidate.parent.name.startswith(_ISO_PREFIX) and not candidate.suffix:
                return candidate
        at = data.find(_MARK, at + 1)
    return None


@contextmanager
def recorded_densities_available(gbw_path: Path) -> Iterator[None]:
    """Make the densities recorded in ``gbw_path`` readable for the duration of
    the ``with`` block, then remove what was put there."""
    gbw_path = Path(gbw_path)
    created: Optional[Path] = None
    try:
        base = recorded_density_base(gbw_path)
        sources = [gbw_path.with_suffix(suffix) for suffix in _SUFFIXES]
        if (
            base is not None
            and not base.parent.exists()
            and base.parent.parent.is_dir()
            and all(src.is_file() for src in sources)
        ):
            base.parent.mkdir()
            created = base.parent
            for src, suffix in zip(sources, _SUFFIXES):
                shutil.copy2(src, base.with_name(base.name + suffix))
    except OSError as exc:
        logger.debug("Could not put the recorded densities of %s back: %s", gbw_path, exc)
    try:
        yield
    finally:
        if created is not None:
            shutil.rmtree(created, ignore_errors=True)
