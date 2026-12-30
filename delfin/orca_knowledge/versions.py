"""ORCA versions in one place.

Three things live here and nowhere else:

* the reader of the version an ORCA states about itself: the
  ``Program Version 6.1.1  -  RELEASE   -`` line of its program header,
  printed by ``orca -v`` and at the top of every ``.out``
  (:func:`banner_version`, :func:`banner_text`, :data:`BANNER_RE`);
* the reader of the version an installation directory is named after
  (``orca_6_1_1_linux_x86-64_...``, ``orca-7.0.0``;
  :func:`install_name_version`). A name is a hint, the header is the fact:
  the default ``/opt/orca`` link names no version at all;
* the table of what DELFIN chooses by ORCA version (:data:`FEATURES`,
  asked through :func:`feature`), and the comparison of a version against
  a range (:func:`in_range`), the same range syntax the knowledge cards
  use in ``applies: {"orca": ">=6.0,<7"}``.

Extension point. A choice that depends on the ORCA version (a keyword
spelled differently, a parser that reads another layout, a default that
moved) is one :class:`Feature` row in :data:`FEATURES`, and the code that
makes the choice asks ``feature(name, version)``. A row states the range
it holds for and where the fact comes from (the manual section, a probe,
a measured output), so a reader can check it. Rows are added with the
evidence for them; this module invents none. The rows present are the
version gates DELFIN's code already applied before this table existed.
"""
from __future__ import annotations

import re
from typing import NamedTuple, Optional, Sequence, Union

#: The version in ORCA's program header. Group 1 is the version as
#: written ("6.1.1"), groups 2-4 its major, minor and patch number; a
#: header without a patch number ("Program Version 6.1") leaves group 4
#: empty. The first header in a text counts: an ORCA output that embeds
#: another program's output carries ORCA's own header first.
BANNER_RE = re.compile(r"Program\s+Version\s+((\d+)\.(\d+)(?:\.(\d+))?)")

#: An ORCA installation named after its version: ``orca_6_1_1_linux...``,
#: ``orca-7.0.0``, ``orca6``. Group 1 is the run of numbers and their
#: separators as written.
INSTALL_NAME_RE = re.compile(r"orca[_-]?(\d+(?:[_.-]\d+)*)", re.IGNORECASE)

Version = Union[Sequence[int], str]


def banner_version(text: Optional[str], *, patch_required: bool = False
                   ) -> Optional[tuple[int, int, int]]:
    """The ORCA version in *text* (``orca -v`` output or an ``.out``),
    e.g. ``(6, 1, 1)``; ``None`` when *text* holds no program header.

    A header without a patch number reads as patch 0, unless
    *patch_required*, where it reads as no version.
    """
    m = BANNER_RE.search(text or "")
    if not m:
        return None
    if m.group(4) is None and patch_required:
        return None
    return (int(m.group(2)), int(m.group(3)), int(m.group(4) or 0))


def banner_text(text: Optional[str], *, patch_required: bool = False) -> str:
    """The ORCA version in *text* as the header writes it (``"6.1.1"``,
    ``"6.1"``); ``""`` when there is none. *patch_required* as in
    :func:`banner_version`."""
    m = BANNER_RE.search(text or "")
    if not m or (m.group(4) is None and patch_required):
        return ""
    return m.group(1)


def install_name_version(name: str) -> str:
    """The version an ORCA directory or file name carries, dotted
    (``"orca_6_1_1_linux_x86-64"`` -> ``"6.1.1"``); ``""`` when it carries
    none. A hint only: ask the binary (:func:`delfin.qm_runtime.orca_version`)
    for the fact."""
    m = INSTALL_NAME_RE.search(str(name or ""))
    return m.group(1).replace("_", ".").replace("-", ".") if m else ""


def version_tuple(version: Version) -> tuple[int, ...]:
    """``"6.1.1"`` or ``(6, 1, 1)`` as a tuple of ints. A piece is read up
    to its first non-digit (``"7.0.0-rc1"`` -> ``(7, 0, 0)``). Raises
    ValueError for a piece that starts with no digit."""
    if not isinstance(version, str):
        return tuple(int(p) for p in version) or (0,)
    parts = []
    for piece in version.strip().split("."):
        m = re.match(r"\d+", piece)
        if not m:
            raise ValueError(f"not a version number: {version!r}")
        parts.append(int(m.group(0)))
    return tuple(parts or [0])


def compare(left: Version, op: str, right: Version) -> bool:
    """``left <op> right`` for two versions, the shorter padded with zeros
    (``"7" >= "7.0.0"`` holds)."""
    a, b = version_tuple(left), version_tuple(right)
    n = max(len(a), len(b))
    a += (0,) * (n - len(a))
    b += (0,) * (n - len(b))
    return {"<": a < b, "<=": a <= b, ">": a > b, ">=": a >= b, "==": a == b}[op]


_BOUND = re.compile(r"^(>=|<=|==|>|<)(.+)$")


def _bounds(range_expr: str) -> list[tuple[str, str]]:
    out = []
    for piece in range_expr.replace(" ", "").split(","):
        m = _BOUND.match(piece)
        if not m:
            raise ValueError(f"not a version bound: {piece!r} in {range_expr!r}")
        out.append((m.group(1), m.group(2)))
    return out


def in_range(version: Version, range_expr: str) -> bool:
    """Whether *version* lies in *range_expr* (``">=6.0"``, ``">=6.0,<7"``)."""
    return all(compare(version, op, rhs) for op, rhs in _bounds(range_expr))


def holds_without_version(range_expr: str) -> bool:
    """Whether *range_expr* may hold for a version nobody stated: true
    only when it has no upper bound (``'>=6.0'``: yes, ``'<6.0'``: no)."""
    return all(op not in ("<", "<=", "==") for op, _rhs in _bounds(range_expr))


class Feature(NamedTuple):
    """One version-dependent choice: *name* holds for the ORCA versions
    in *orca* (the card range syntax); *what* says what is chosen, *source*
    where the boundary is known from."""

    name: str
    orca: str
    what: str
    source: str


#: The version-dependent choices, one row each. See the module docstring
#: for how a row is added.
FEATURES: dict[str, Feature] = {f.name: f for f in (
    Feature(
        "opi_output_reader", ">=6.1.1",
        "DELFIN hands an ORCA output to OPI's typed readers",
        "OPI 2's own output floor (delfin.opi_compat); OPI 3 asks for 7.0.0 "
        "and has its check switched off"),
    Feature(
        "orca7_vocabulary", ">=7.0.0",
        "keywords and block options OPI 3 lists that ORCA 6.1.1's parser "
        "refused (the *_rejected lists of opi_keywords.json) are accepted",
        "probes of ORCA 6.1.1's input parser (orca_parser_version in "
        "opi_keywords.json) against OPI 3's catalog"),
    Feature(
        "orca_plot_menu_7", ">=7.0.0",
        "orca_plot's main menu numbers 'Generate the plot' 12 and 'exit' 13 "
        "(11 and 12 before)",
        "the menus of orca_plot 6.1.1 and 7.0.0 (delfin.orca_plot_menu)"),
)}


def since(name: str) -> tuple[int, ...]:
    """The lower bound of feature *name* as a tuple (``(7, 0, 0)``)."""
    for op, rhs in _bounds(FEATURES[name].orca):
        if op in (">=", "=="):
            return version_tuple(rhs)
    raise ValueError(f"feature {name!r} has no lower bound")


def feature(name: str, version: Version) -> bool:
    """Whether feature *name* holds for ORCA *version* (``(6, 1, 1)`` or
    ``"7.0.0"``). An unknown *name* raises KeyError: a misspelt feature
    must not read as "not available"."""
    return in_range(version, FEATURES[name].orca)
