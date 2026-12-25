"""The few OPI names that moved between orca-pi 2.x and 3.x, in one place.

DELFIN pins one OPI (the ``orca`` extra, ``delfin.doctor.OPI_VERSION``), but
the names below are looked up here so that every OPI writer and reader in
DELFIN uses one spelling, and a host that still carries 2.x keeps working:

* a single simple keyword is ``ORCAKeyword`` in 3.x and ``SimpleKeyword`` in
  2.x (3.x reuses ``SimpleKeyword`` for the collection of all groups);
* keyword groups in 3.x are split into subgroups (``Scf`` inherits
  ``ScfThreshold`` and ``ScfConvergence``, ``Opt`` inherits ``OptThreshold``,
  ``Wft`` inherits ``DLPNOcc``), so a group's ``vars()`` no longer holds all
  of its keywords: ``TIGHTSCF`` lives on ``ScfThreshold``. Members are read
  with ``dir()``/``getattr``, which follows the inheritance in both versions;
* the abstract block base is ``BlockABC`` in 3.x and ``Block`` in 2.x (3.x
  reuses ``Block`` for an arbitrary block);
* the NEB keyword group moved from ``simple_keywords.neb`` to
  ``simple_keywords.reaction_path``;
* OPI 3 refuses every output written by an ORCA older than 7.0.0
  (``ORCA_MINIMAL_VERSION``), OPI 2 every output older than 6.1.1. DELFIN
  runs ORCA 6.1.1, so :func:`output_reader` switches OPI's gate off and
  keeps the 6.1.1 floor of OPI 2 itself (the same floor
  :mod:`delfin.orca_read` applies before it asks OPI);
* OPI 3's energy, thermochemistry, charge, multiplicity and structure
  getters fall back to the ``.out`` text when the property JSON lacks the
  value (``fallback=True`` by default). Where OPI is DELFIN's second
  witness next to its own text parsers, a value copied from the same text
  would confirm nothing, so :func:`json_only` asks for the JSON alone, the
  only source OPI 2 had.

Both versions render a keyword the same way: ``str(kw)`` is the keyword in
lower case, which is what the ``.inp`` carries.
"""

from __future__ import annotations

from collections.abc import Iterator
from pathlib import Path
from typing import Any

#: The oldest ORCA whose output DELFIN hands to OPI's typed readers.
MIN_ORCA_VERSION = (6, 1, 1)


def keyword_type() -> type:
    """The class of one ORCA simple keyword in the installed OPI."""
    try:
        from opi.input.simple_keywords.base import ORCAKeyword
        return ORCAKeyword
    except ImportError:  # orca-pi 2.x
        from opi.input.simple_keywords.base import SimpleKeyword
        return SimpleKeyword


def is_keyword(value: Any) -> bool:
    """Whether *value* is one OPI simple keyword."""
    return isinstance(value, keyword_type())


def make_keyword(name: str) -> Any:
    """An OPI simple keyword for the raw ORCA keyword *name*."""
    return keyword_type()(str(name))


def keyword_members(group: type) -> Iterator[Any]:
    """Every simple keyword of an OPI keyword group, inherited ones included."""
    kw = keyword_type()
    for attr in dir(group):
        if attr.startswith("_"):
            continue
        value = getattr(group, attr, None)
        if isinstance(value, kw):
            yield value


def block_base() -> type:
    """The base class every typed OPI input block derives from."""
    try:
        from opi.input.blocks import BlockABC
        return BlockABC
    except ImportError:  # orca-pi 2.x
        from opi.input.blocks import Block
        return Block


def neb_keywords() -> type:
    """OPI's NEB simple-keyword group."""
    try:
        from opi.input.simple_keywords.reaction_path import Neb
    except ImportError:  # orca-pi 2.x
        from opi.input.simple_keywords.neb import Neb
    return Neb


def output_reader(base_name: str, work_dir: Path | str) -> Any:
    """An unparsed OPI ``Output`` for ``<work_dir>/<base_name>``.

    Raises ``RuntimeError`` when the ``.out`` header names an ORCA older
    than :data:`MIN_ORCA_VERSION`, as OPI 2's own check did; an output with
    no readable header is handed over (OPI 2 only warned there).
    """
    from opi.output.core import Output

    from delfin.orca_read import _head_text, _out_header_version

    work_dir = Path(work_dir)
    version = _out_header_version(_head_text(work_dir / f"{base_name}.out"))
    if version is not None and version < MIN_ORCA_VERSION:
        raise RuntimeError(
            "Calculation was run with unsupported ORCA version: "
            + ".".join(map(str, version)))
    return Output(basename=base_name, working_dir=work_dir, version_check=False)


def json_only(getter: Any) -> Any:
    """Call an OPI ``Output`` getter so that it reads the property JSON only.

    OPI 3 getters with a ``.out`` fallback take ``fallback=False``; OPI 2
    getters have no fallback and no such argument.
    """
    import inspect

    try:
        takes_fallback = "fallback" in inspect.signature(getter).parameters
    except (TypeError, ValueError):
        takes_fallback = False
    return getter(fallback=False) if takes_fallback else getter()
