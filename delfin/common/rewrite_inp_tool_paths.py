#!/usr/bin/env python3
"""Rewrite ProgExt / --xtb-cmd paths of one ORCA input to the staged copy.

Called by submit_delfin.sh Section 7b's rewrite_inp_tool_paths with the
staged path map in DELFIN_STAGED_PATH_MAP: the same remap_staged helper the
in-job resolvers use, so the pre-run INP and every workspace-copied INP are
rewritten by the one mechanism (review point B6) rather than a second,
sed-shaped rule. Only the path tokens of ``ProgExt`` and ``--xtb-cmd`` move;
the rest of the file passes through byte-identical.

The path has to be read out of the line before it can be remapped:
``remap_staged`` matches a whole path, and an input line is
``  ProgExt "/home/x/bin/orca-mlips"`` -- indented, quoted, on a line that
starts with a keyword. Feeding the line to it therefore never matched
anything. Here the token is taken out, remapped, and put back exactly where
it was; both the ``ProgExt "..."`` and the ``--xtb-cmd ...`` spelling are
handled, and a line carrying both moves both.

The file is rewritten only when a token actually changed, and then
atomically (a temporary file next to it, ``os.replace`` over it, original
mode kept), so a reader of the input never sees half a rewrite.

Usage: python3 rewrite_inp_tool_paths.py <input-file>
"""
import os
import re
import sys
import tempfile

from delfin.common.staged_paths import remap_staged

#: ``ProgExt "path"`` -- the path is the quoted argument.
PROGEXT_RE = re.compile(r'(?P<lead>\bProgExt\s+")(?P<path>[^"]*)(?P<tail>")')
#: ``--xtb-cmd path`` -- the path is the next blank-delimited token. It is
#: normally inside ``Ext_Params "--model x --xtb-cmd /p/bin/xtb --solvent
#: water"``, where the token is quoted: ``[^\s"]*`` stops at the closing
#: quote so the quote itself stays where it was.
XTBCMD_RE = re.compile(r'(?P<lead>--xtb-cmd[ \t]+)(?P<path>[^\s"]+)')


def rewrite_line(line: str) -> str:
    """``line`` with every tool path it names remapped, or unchanged."""
    out = line
    for match in reversed(list(PROGEXT_RE.finditer(out))):
        path = match.group("path")
        staged = remap_staged(path)
        if staged != path:
            out = out[: match.start("path")] + staged + out[match.end("path"):]
    # Both patterns run on the line as it stands: a ProgExt line carries no
    # --xtb-cmd, and an Ext_Params line carries no ProgExt, so in practice
    # one of the two matches. The two matches are replaced from the end so
    # the earlier offsets stay valid.
    for match in reversed(list(XTBCMD_RE.finditer(out))):
        path = match.group("path")
        staged = remap_staged(path)
        if staged != path:
            out = out[: match.start("path")] + staged + out[match.end("path"):]
    return out


def rewrite_text(text: str) -> str:
    """The whole input with its two tool paths remapped."""
    return "".join(
        rewrite_line(line) if ("ProgExt" in line or "--xtb-cmd" in line) else line
        for line in text.splitlines(keepends=True)
    )


def _write_atomically(path: str, text: str) -> None:
    """Replace ``path`` with ``text``, keeping its mode; never half-written."""
    directory = os.path.dirname(os.path.abspath(path))
    mode = None
    try:
        mode = os.stat(path).st_mode
    except OSError:
        pass
    handle, tmp_name = tempfile.mkstemp(dir=directory, prefix=".rewrite-", suffix=".tmp")
    try:
        with os.fdopen(handle, "w", encoding="utf-8", newline="") as tmp:
            tmp.write(text)
        if mode is not None:
            os.chmod(tmp_name, mode)
        os.replace(tmp_name, path)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def main() -> int:
    path = sys.argv[1]
    # newline="" keeps the file's own line endings: the rewrite must not
    # turn a CRLF input into an LF one.
    with open(path, encoding="utf-8", errors="replace", newline="") as handle:
        text = handle.read()
    out = rewrite_text(text)
    if out != text:
        _write_atomically(path, out)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
