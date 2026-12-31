#!/usr/bin/env python3
"""Content checksums of calibration tables, and a comparison of two tables
that ignores their provenance markers.

A rebuilt table carries the licensee's own ``source`` label, so its file
checksum differs from the one recorded in ``CHECKSUMS`` even when every
number is identical.  The CONTENT checksum strips the provenance lines
(the provenance markers and the free-text header) of a TSV / Python table and the
``source``/``generator`` keys of a JSON table (re-serialised canonically) and
hashes the rest.  ``CHECKSUMS`` in ``delfin/weddell/calibration`` records
these content checksums.

Usage
-----
    compare_tables.py sum FILE [FILE ...]           content sha256 per file
    compare_tables.py diff FILE_A FILE_B            unified diff of the contents
    compare_tables.py verify CHECKSUMS DIR [--set shipped|csd]   every table in DIR against one set
"""
from __future__ import annotations

import argparse
import difflib
import hashlib
import json
import os
import sys

from delfin.weddell.tools.calibration._common import GENERATOR_KEY, SOURCE_KEY

_MARKER_PREFIXES = (f"# {SOURCE_KEY}:", f"# {GENERATOR_KEY}:")


def _baked_rows(path: str) -> str | None:
    """A baked band module (one with a ``bands()`` decoder) as sorted TSV rows,
    so that the row order inside the blob does not matter; None otherwise."""
    import importlib.util

    with open(path, encoding="utf-8", errors="replace") as fh:
        head = fh.read(20000)
    if "_BLOB" not in head or "def bands" not in head:
        return None
    spec = importlib.util.spec_from_file_location("_baked_table_" + str(abs(hash(path))), path)
    if spec is None or spec.loader is None:
        return None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    rows = []
    for (lvl, key), (n, lo, hi) in mod.bands().items():
        rows.append(f"{lvl}\t{key}\t{n}\t{lo:.4f}\t{hi:.4f}")
    rows.sort()
    return "\n".join(rows) + "\n"


def canonical_text(path: str) -> str:
    """The table without its provenance markers, in a canonical form (a gzipped text table,
    ``*.tsv.gz``, is read decompressed, like the TSV it holds; a file without the gzip magic
    is read as it is)."""
    if path.endswith(".py"):
        baked = _baked_rows(path)
        if baked is not None:
            return baked
    with open(path, "rb") as fh:
        gz = path.endswith(".gz") and fh.read(2) == b"\x1f\x8b"
    if gz:
        import gzip
        with gzip.open(path, "rt", encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    else:
        with open(path, encoding="utf-8", errors="replace") as fh:
            text = fh.read()
    if path.endswith(".json"):
        try:
            d = json.loads(text)
            if isinstance(d, dict):
                d = {k: v for k, v in d.items() if k not in (SOURCE_KEY, GENERATOR_KEY)}
            return json.dumps(d, sort_keys=True, separators=(",", ":")) + "\n"
        except (ValueError, RecursionError):
            # not JSON, or nested too deep to parse (a broken or hostile table): the bytes are the content
            return text
    # every full-line comment goes: the markers, and the free-text header that
    # names the corpus and the generator run (the data rows are the content)
    lines = [ln for ln in text.splitlines() if not ln.lstrip().startswith("#")]
    return "\n".join(lines) + "\n"


def content_sha256(path: str) -> str:
    return hashlib.sha256(canonical_text(path).encode("utf-8")).hexdigest()


def read_checksums(path: str) -> dict[str, str]:
    """``<sha256>  <name>`` lines (comments and blank lines skipped)."""
    out = {}
    with open(path, encoding="utf-8") as fh:
        for ln in fh:
            s = ln.strip()
            if not s or s.startswith("#"):
                continue
            parts = s.split()
            if len(parts) >= 2 and len(parts[0]) == 64:
                out[parts[-1]] = parts[0]
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    s = sub.add_parser("sum")
    s.add_argument("files", nargs="+")
    d = sub.add_parser("diff")
    d.add_argument("a")
    d.add_argument("b")
    v = sub.add_parser("verify")
    v.add_argument("checksums")
    v.add_argument("folder")
    v.add_argument("--set", default="shipped", choices=("shipped", "csd"),
                   help="which checksum set of CHECKSUMS to verify against (csd = the 'csd/' lines)")
    a = ap.parse_args(argv)
    if a.cmd == "sum":
        for f in a.files:
            print(f"{content_sha256(f)}  {os.path.basename(f)}")
        return 0
    if a.cmd == "diff":
        ta = canonical_text(a.a).splitlines(keepends=True)
        tb = canonical_text(a.b).splitlines(keepends=True)
        out = list(difflib.unified_diff(ta, tb, fromfile=a.a, tofile=a.b, n=1))
        sys.stdout.writelines(out)
        print("IDENTICAL (content)" if not out else f"{sum(1 for ln in out if ln[:1] in '+-')} changed lines")
        return 0 if not out else 1
    prefix = "" if a.set == "shipped" else a.set + "/"
    expected = {k[len(prefix):]: v for k, v in read_checksums(a.checksums).items()
                if ("/" not in k) == (prefix == "") and k.startswith(prefix)}
    if not expected:
        print(f"no '{a.set}' entries in {a.checksums}")
        return 2
    rc = 0
    for name, sha in sorted(expected.items()):
        p = os.path.join(a.folder, name)
        if not os.path.isfile(p):
            print(f"MISSING   {name}")
            rc = 1
            continue
        got = content_sha256(p)
        ok = got == sha
        rc = rc if ok else 1
        print(f"{'OK      ' if ok else 'MISMATCH'}  {name}  {got[:16]}{'' if ok else ' != ' + sha[:16]}")
    return rc


if __name__ == "__main__":
    sys.exit(main())
