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
* ``Input.add_blocks`` ignored a second block of a type already added in
  OPI 2 and merges it into the first in OPI 3 (#274), so of two
  per-element ``%basis`` blocks (one ``NewGTO`` each) OPI 2 wrote the
  first element and OPI 3 the last. :func:`add_blocks` writes every
  further block of a type as its own ``%block ... end`` text, which ORCA
  reads like one block holding both (measured on ORCA 6.1.1);
* OPI 3's energy, thermochemistry, charge, multiplicity, gradient and
  structure getters fall back to the ``.out`` text when the property JSON
  lacks the value (``fallback=True`` by default). OPI 2 read the JSON
  alone and answered ``None``. DELFIN keeps that: a value OPI copies from
  the text would "confirm" DELFIN's own text parsers with the same text,
  and an adapter would report a number the structured output does not
  carry. :func:`output_reader` hands out an ``Output`` whose getters that
  take ``fallback`` read the JSON only. ``get_s2`` has no such switch: for
  UHF, OPI 3 still reads S**2 from the ``.out`` when the JSON has none,
  as OPI 2 always did, so nothing regresses there;
* ``get_s2`` answered ``None`` in OPI 2 when the ``.out`` had no S**2 line
  (every RHF/ROHF run). OPI 3 answers the ideal value for RHF/ROHF
  (``(0.0, 0.0)`` for a closed shell) and ``(None, None)`` when nothing is
  known. :func:`s2` gives OPI 2's answer on both.

Both versions render a keyword the same way: ``str(kw)`` is the keyword in
lower case, which is what the ``.inp`` carries.
"""

from __future__ import annotations

import functools
import inspect
from collections.abc import Iterable, Iterator
from pathlib import Path
from typing import Any

#: The oldest ORCA whose output DELFIN hands to OPI's typed readers: the
#: ``opi_output_reader`` row of :data:`delfin.orca_knowledge.versions.FEATURES`.
from delfin.orca_knowledge.versions import since as _since  # noqa: E402

MIN_ORCA_VERSION = _since("opi_output_reader")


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


def add_blocks(inp: Any, blocks: Iterable[Any]) -> None:
    """Add typed OPI blocks to *inp*, each one written.

    The first block of a type goes through ``Input.add_blocks``; a further
    block of the same type is added as its own ``%block ... end`` text
    before the coordinates, so neither OPI 2 (which dropped it) nor OPI 3
    (which merges it field by field into the first) loses it.
    """
    seen: set[type] = set()
    for block in blocks:
        kind = type(block)
        if kind in seen:
            inp.add_arbitrary_string(block.format_orca())
        else:
            inp.add_blocks(block)
            seen.add(kind)


def s2(out: Any) -> tuple[float, float] | None:
    """``(expectation, ideal)`` S**2 of a UHF/UKS run, else ``None`` (OPI 2).

    ``None`` for a restricted run (OPI 3 hands out the ideal value there,
    which ORCA never printed) and when either value is unknown; any OPI
    error also reads as ``None``.
    """
    try:
        value = out.get_s2()
    except Exception:
        return None
    if value is None or any(v is None for v in value):
        return None
    get_hftype = getattr(out, "get_hftype", None)
    if get_hftype is not None:
        try:
            hftype = get_hftype()
        except Exception:
            hftype = None
        name = str(getattr(hftype, "name", hftype) or "").upper()
        if name in ("RHF", "ROHF"):
            return None
    return (float(value[0]), float(value[1]))


def output_reader(base_name: str, work_dir: Path | str, *,
                  min_version: tuple | None = MIN_ORCA_VERSION) -> Any:
    """An unparsed OPI ``Output`` for ``<work_dir>/<base_name>``, strict.

    Raises ``RuntimeError`` when the ``.out`` header names an ORCA older
    than *min_version* (default :data:`MIN_ORCA_VERSION`, OPI 2's own
    check; ``None`` reads any version); an output with no readable header
    is handed over (OPI 2 only warned there). Every getter that takes
    ``fallback`` is bound to ``fallback=False``.
    """
    from opi.output.core import Output

    work_dir = Path(work_dir)
    if min_version is not None:
        from delfin.orca_read import _head_text, _out_header_version

        version = _out_header_version(_head_text(work_dir / f"{base_name}.out"))
        if version is not None and version < tuple(min_version):
            raise RuntimeError(
                "Calculation was run with unsupported ORCA version: "
                + ".".join(map(str, version)))
    out = Output(basename=base_name, working_dir=work_dir, version_check=False)
    for name in _fallback_getters(Output):
        setattr(out, name, functools.partial(getattr(out, name), fallback=False))
    return out


@functools.lru_cache(maxsize=None)
def _fallback_getters(output_cls: type) -> tuple[str, ...]:
    """Names of the ``Output`` getters that take ``fallback`` (none in OPI 2)."""
    names = []
    for name, member in inspect.getmembers(output_cls, inspect.isfunction):
        if name.startswith("get_") and "fallback" in inspect.signature(member).parameters:
            names.append(name)
    return tuple(names)
