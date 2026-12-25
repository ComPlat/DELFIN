"""Whether an untrusted calculation input can reach beyond its directory.

The calculation policy (:mod:`delfin.agent.calc_policy`) judges what a
calculation ASKS FOR: cores, memory, wall time, charge and spin. This is
its second question, for a command whose input files came from somewhere
untrusted (a received reproducibility bundle): can the input make the
program start a program of its own, or read a file outside the directory
it runs in? Kept beside calc_policy, not inside it, because calc_policy is
at its size ceiling; it reuses calc_policy's xtb level names.
"""
from __future__ import annotations

import re
from pathlib import Path

from .calc_policy import _XTB_LEVELS


#: xtb flags a self-contained calculation needs, and nothing else. Valued
#: flags take exactly one following word; the value is checked by kind.
_XTB_SAFE_FLAGS = {
    "--sp", "--grad", "--hess", "--scc", "--vip", "--vea", "--vipea",
    "--vfukui", "--vomega", "--gfnff", "--norestart", "--strict",
    "--verbose", "--silent", "--pop", "--molden", "--lmo",
}
_XTB_SAFE_OPTIONAL_LEVEL = {"--opt", "--ohess"}
_XTB_SAFE_VALUED = {
    "-c": "int", "--chrg": "int", "-u": "int", "--uhf": "int",
    "-P": "int", "--parallel": "int", "-T": "int", "--threads": "int",
    "--gfn": "int", "--alpb": "word", "--gbsa": "word", "--acc": "float",
    "--etemp": "float", "--iterations": "int", "--cycles": "int",
}
_SAFE_WORD = re.compile(r"[A-Za-z0-9_.+-]+")
_SAFE_FILE = re.compile(r"[A-Za-z0-9_][A-Za-z0-9_.+-]*")

#: Detailed-input (xcontrol / Turbomole data group) blocks that name a
#: program or a command.
_XTB_PROGRAM_BLOCKS = re.compile(r"^\s*\$(external|cmd|exec)\b", re.I | re.M)

#: ORCA constructs that start a program, run a command or read another
#: input.
_ORCA_PROGRAM_WORDS = re.compile(
    r"\b(ExtOpt|ProgExt|Ext[_ ]?Params|sys_cmd)\b|%\s*(include|compound)\b",
    re.I)
_ORCA_QUOTED = re.compile(r'"([^"]*)"')
_ORCA_FILE_REFS = re.compile(
    r"^[ \t]*\*[ \t]*(?:xyzfile|gzmtfile|pdbfile)[ \t]+-?\d+[ \t]+\d+[ \t]+(\S+)"
    r"|%\s*moinp[ \t]+(\S+)",
    re.I | re.M)


def _value_ok(kind: str, value: str) -> bool:
    if kind == "int":
        return re.fullmatch(r"-?\d+", value) is not None
    if kind == "float":
        return re.fullmatch(r"-?\d+(\.\d*)?([eE]-?\d+)?", value) is not None
    return _SAFE_WORD.fullmatch(value) is not None


def _local_file_name(word: str) -> bool:
    """A plain file name in the run directory: no separator, no ``..``."""
    return bool(_SAFE_FILE.fullmatch(word)) and ".." not in word


def _xtb_input_reaches_out(argv: list, cwd: Path) -> str:
    geometry = None
    i = 0
    while i < len(argv):
        w = argv[i]
        if w in _XTB_SAFE_FLAGS:
            i += 1
            continue
        if w in _XTB_SAFE_OPTIONAL_LEVEL:
            i += 1
            if i < len(argv) and argv[i].lower() in _XTB_LEVELS:
                i += 1
            continue
        if w in _XTB_SAFE_VALUED:
            if i + 1 >= len(argv) or not _value_ok(_XTB_SAFE_VALUED[w],
                                                   argv[i + 1]):
                return f"xtb: {w} needs a plain {_XTB_SAFE_VALUED[w]} value"
            i += 2
            continue
        if w.startswith("-"):
            return (f"xtb: the flag {w} is not on the list of flags a "
                    "self-contained calculation uses")
        if geometry is not None:
            return f"xtb: a second positional argument {w!r}"
        if not _local_file_name(w):
            return f"xtb: {w!r} is not a file name in the run directory"
        geometry = w
        i += 1
    if geometry is None:
        return "xtb: no input file named on the command line"
    for f in sorted(Path(cwd).iterdir()):
        if not f.is_file():
            continue
        try:
            text = f.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return f"xtb: {f.name} cannot be read"
        m = _XTB_PROGRAM_BLOCKS.search(text)
        if m:
            return (f"xtb: {f.name} holds a ${m.group(1)} block, which names "
                    "a program to run")
    return ""


def _orca_input_reaches_out(argv: list, cwd: Path) -> str:
    if len(argv) != 1 or not _local_file_name(argv[0]):
        return "orca: exactly one input file name in the run directory"
    try:
        text = (Path(cwd) / argv[0]).read_text(encoding="utf-8",
                                                errors="replace")
    except OSError:
        return f"orca: input {argv[0]} cannot be read"
    body = "\n".join(line.split("#", 1)[0] for line in text.splitlines())
    m = _ORCA_PROGRAM_WORDS.search(body)
    if m:
        return (f"orca: {argv[0]} uses {m.group(0).strip()}, which starts a "
                "program or reads another input")
    for q in _ORCA_QUOTED.findall(body):
        if "/" in q or ".." in q or q.startswith("~"):
            return f"orca: {argv[0]} names the path {q!r} outside its directory"
    for a, b in _ORCA_FILE_REFS.findall(body):
        ref = (a or b).strip('"')
        if not _local_file_name(ref):
            return f"orca: {argv[0]} reads {ref!r}, not a file in its directory"
    return ""


def input_reaches_out(program: str, argv: list, cwd: Path) -> str:
    """Why this calculation's input could run or read beyond ``cwd``, or "".

    For a command whose input files are untrusted. ``program`` is the bare
    name, ``argv`` its arguments without redirections, ``cwd`` the
    directory it runs in and holds its inputs. xtb gets a flag allow-list
    and its files a ``$external``/``$cmd`` deny; ORCA gets one input name
    and a deny of ExtOpt/ProgExt, compound ``sys_cmd``, ``%include`` and
    any quoted or referenced path leaving ``cwd``. Any other program is
    not judged here and is refused.
    """
    if program == "xtb":
        return _xtb_input_reaches_out(list(argv), Path(cwd))
    if program == "orca":
        return _orca_input_reaches_out(list(argv), Path(cwd))
    return f"{program}: its inputs are not judged here"
