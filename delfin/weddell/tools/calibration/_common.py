"""Shared helpers of the calibration-table generators: provenance markers,
corpus listing, checksums.

The provenance marker is the contract between the generators and the
repository licence guard: a table whose ``source`` names the CSD must never be
committed, a table whose ``source`` names the COD may.  Keep the marker
format stable:

* TSV / Python tables: header lines ``# source: <label>`` and
  ``# generator: <script> <args>`` before the first data line;
* JSON tables: top-level keys ``"source"`` and ``"generator"``.
"""
from __future__ import annotations

import hashlib
import json
import os
from collections.abc import Iterable

SOURCE_KEY = "source"
GENERATOR_KEY = "generator"


def source_lines(label: str, generator: str, args: str = "") -> list[str]:
    """The two provenance header lines for a TSV / Python table."""
    g = f"{generator} {args}".strip()
    return [f"# {SOURCE_KEY}: {label}", f"# {GENERATOR_KEY}: {g}"]


def prepend_header(path: str, lines: Iterable[str]) -> None:
    """Insert ``lines`` (without newlines) before the current content of ``path``.

    A shebang stays the first line."""
    with open(path, encoding="utf-8") as fh:
        body = fh.read()
    head = ""
    if body.startswith("#!"):
        nl = body.find("\n")
        head, body = body[: nl + 1], body[nl + 1:]
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(head + "".join(ln + "\n" for ln in lines) + body)


def stamp_json(path: str, label: str, generator: str, args: str = "") -> None:
    """Add the provenance keys to a JSON table, keeping its layout (``indent=0``
    like the detectors write it) and putting the marker first."""
    with open(path, encoding="utf-8") as fh:
        d = json.load(fh)
    if not isinstance(d, dict):
        raise ValueError(f"{path}: not a JSON object")
    out = {SOURCE_KEY: label, GENERATOR_KEY: f"{generator} {args}".strip()}
    for k, v in d.items():
        if k not in (SOURCE_KEY, GENERATOR_KEY):
            out[k] = v
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(out, fh, indent=0)


def read_source(path: str) -> str | None:
    """The ``source`` marker of a generated table, or ``None``."""
    try:
        if path.endswith(".json"):
            with open(path, encoding="utf-8") as fh:
                d = json.load(fh)
            v = d.get(SOURCE_KEY) if isinstance(d, dict) else None
            return str(v) if v else None
        with open(path, encoding="utf-8", errors="replace") as fh:
            for _ in range(40):
                ln = fh.readline()
                if not ln:
                    break
                s = ln.strip().lstrip("#").strip()
                if s.lower().startswith(SOURCE_KEY + ":"):
                    return s[len(SOURCE_KEY) + 1:].strip()
    except (OSError, ValueError):
        return None
    return None


def corpus_ids(folder: str) -> list[str]:
    """Sorted ids of the ``<id>.xyz`` files in ``folder`` (empty files skipped)."""
    out = []
    for f in os.listdir(folder):
        if f.endswith(".xyz"):
            p = os.path.join(folder, f)
            try:
                if os.path.getsize(p) > 0:
                    out.append(f[:-4])
            except OSError:
                continue
    out.sort()
    return out


def read_ids(path: str) -> list[str]:
    """One id per line (plain or ``.gz``); blank lines and ``#`` comments
    skipped; a path or an ``.xyz`` suffix on a line is reduced to the bare id."""
    import gzip

    ids = []
    opener = gzip.open if path.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            s = os.path.basename(s)
            if s.endswith(".xyz"):
                s = s[:-4]
            ids.append(s)
    return ids


def pool_id_set(path: str) -> set[str]:
    """The ids of an ``<id>|<SMILES>`` / ``<id>;<SMILES>`` pool file, with a
    ``COD`` prefix stripped, as a set (one pass over the file)."""
    from delfin.weddell._config import strip_cod_prefix

    out: set[str] = set()
    with open(path, encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            for sep in ("|", ";", "\t"):
                if sep in s:
                    out.add(strip_cod_prefix(s.split(sep, 1)[0].strip()))
                    break
    return out


def sha256_of(path: str) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def chunks(seq: list, n: int) -> list[list]:
    """Split ``seq`` into ``n`` contiguous parts (the last ones may be shorter)."""
    n = max(1, min(n, len(seq)))
    size = (len(seq) + n - 1) // n
    return [seq[i:i + size] for i in range(0, len(seq), size)]
