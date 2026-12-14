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
``  ProgExt "/src/x/bin/orca-mlips"`` -- indented, quoted, on a line that
starts with a keyword. Feeding the line to it therefore never matched
anything. Here the token is taken out, remapped, and put back exactly where
it was; both the ``ProgExt "..."`` and the ``--xtb-cmd ...`` spelling are
handled, and a line carrying both moves both.

The file is rewritten only when a token actually changed, and then
atomically (a temporary file next to it, ``os.replace`` over it, original
mode kept), so a reader of the input never sees half a rewrite.

The same two line shapes are read the other way round by ``unrewrite_text``:
given the text an input holds, it names every staged tool path back to the
tree it was staged from.  The fingerprint and the provenance record use that,
because the staged tree is named after the job and nothing that outlives the
job may carry its name.

Usage: python3 rewrite_inp_tool_paths.py <input-file>
       python3 -m delfin.common.rewrite_inp_tool_paths --unmap FILE [FILE...]
"""
import os
import re
import sys
import tempfile

from delfin.common.staged_paths import remap_staged, unmap_staged

#: ``ProgExt "path"`` -- the path is the quoted argument.
PROGEXT_RE = re.compile(r'(?P<lead>\bProgExt\s+")(?P<path>[^"]*)(?P<tail>")')
#: ``--xtb-cmd path`` -- the path is the next blank-delimited token. It is
#: normally inside ``Ext_Params "--model x --xtb-cmd /p/bin/xtb --solvent
#: water"``, where the token is quoted: ``[^\s"]*`` stops at the closing
#: quote so the quote itself stays where it was.
XTBCMD_RE = re.compile(r'(?P<lead>--xtb-cmd[ \t]+)(?P<path>[^\s"]+)')


def rewrite_line(line: str) -> str:
    """``line`` with every tool path it names remapped, or unchanged."""
    return _map_line(line, remap_staged)


def unrewrite_line(line: str) -> str:
    """``line`` with every tool path it names mapped back to its source."""
    return _map_line(line, unmap_staged)


def _map_line(line: str, mapper) -> str:
    """``line`` with both tool-path shapes passed through ``mapper``.

    One implementation for both directions: the forward rewrite puts the
    staged path into the input ORCA runs, the reverse one takes it out again
    for anything that outlives the job (the fingerprint, the provenance).
    Two copies would drift, and the shape of the line -- indented, quoted,
    possibly inside ``Ext_Params "..."`` -- is the whole difficulty.
    """
    out = line
    for match in reversed(list(PROGEXT_RE.finditer(out))):
        path = match.group("path")
        staged = mapper(path)
        if staged != path:
            out = out[: match.start("path")] + staged + out[match.end("path"):]
    # Both patterns run on the line as it stands: a ProgExt line carries no
    # --xtb-cmd, and an Ext_Params line carries no ProgExt, so in practice
    # one of the two matches. The two matches are replaced from the end so
    # the earlier offsets stay valid.
    for match in reversed(list(XTBCMD_RE.finditer(out))):
        path = match.group("path")
        staged = mapper(path)
        if staged != path:
            out = out[: match.start("path")] + staged + out[match.end("path"):]
    return out


def rewrite_text(text: str) -> str:
    """The whole input with its two tool paths remapped."""
    return _map_text(text, remap_staged)


def unrewrite_text(text: str) -> str:
    """The whole input with its two tool paths mapped back to their source."""
    return _map_text(text, unmap_staged)


def comparable_text(text: str) -> str:
    """``text`` reduced to what it asks for, across jobs.

    Every staged tree name keeps its tree but carries ``JOBID`` where the job
    id was (``without_job_id``).  That is the only normalisation that works
    across jobs: an input written by an earlier job names a staged prefix
    that is in no map this process holds, so the map alone cannot touch it,
    and folding only the map's own entries would leave the two spellings in
    two different forms.

    For the question "is the input on disk the same request as the one I just
    built?".  Not for the fingerprint: that one resolves the paths through the
    map instead, so two jobs that staged different source trees into the same
    job-named directory are told apart.
    """
    from delfin.common.staged_paths import without_job_id

    return _map_text(text, without_job_id)


def _map_text(text: str, mapper) -> str:
    return "".join(
        _map_line(line, mapper) if ("ProgExt" in line or "--xtb-cmd" in line) else line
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


def main(argv=None) -> int:
    """Rewrite each named input in place.

    ``--unmap`` is the direction the empty workspace needs: it takes every
    staged tool path out again, so a file DELFIN wrote during the job comes
    back to the source paths the user typed.  Nothing else about the file
    changes, and a file without a staged path is not written at all -- not
    even touched -- so its mtime survives a sync that had nothing to do.
    A file that is gone is skipped with one line on stderr: the caller is a
    shell sync loop over several candidates, and a missing one is not fatal.
    """
    args = list(sys.argv[1:] if argv is None else argv)
    mapper = rewrite_text
    if args and args[0] == "--unmap":
        mapper = unrewrite_text
        args = args[1:]
    if not args:
        print("usage: rewrite_inp_tool_paths.py [--unmap] FILE [FILE...]",
              file=sys.stderr)
        return 2
    for path in args:
        if not os.path.exists(path):
            print(f"rewrite_inp_tool_paths: no such file, skipped: {path}",
                  file=sys.stderr)
            continue
        # newline="" keeps the file's own line endings: the rewrite must not
        # turn a CRLF input into an LF one.
        try:
            with open(path, encoding="utf-8", errors="replace", newline="") as handle:
                text = handle.read()
            out = mapper(text)
            if out != text:
                _write_atomically(path, out)
        except OSError as exc:
            print(f"rewrite_inp_tool_paths: skipped {path}: {exc}", file=sys.stderr)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
