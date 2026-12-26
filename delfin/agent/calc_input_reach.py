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
#: ORCA compound-script hooks: a ``%compound`` block names a script whose
#: ``sys_cmd`` runs a shell command. Searched in every run-directory file,
#: so no other spelling reaches a script. ``compound`` alone is not
#: matched: it is ordinary text in an xyz title line.
_ORCA_COMPOUND = re.compile(r"%\s*compound\b|\bsys_cmd\b", re.I)

#: ORCA ``%`` blocks a self-contained calculation may carry. Everything
#: else -- %xtb (its XTBINPUTSTRING passes flags to xtb), %nbo, %cosmors,
#: %mlip, %compound, %include, %base, %moinp, %coords, any unknown block --
#: is refused: an allow-list, because the list of ORCA's hooks to other
#: programs is not closed.
_ORCA_BLOCKS = {"pal", "maxcore", "scf", "geom", "cpcm", "smd", "method",
                "basis", "output", "freq", "tddft", "cis", "eprnmr",
                "elprop", "rel"}
#: Keys inside an allowed block that name a file or a program.
_ORCA_FILE_KEY = re.compile(r"(name|file|path|inhess|moinp|^prog|^ext"
                            r"|xtb|script|cmd|exe)", re.I)
#: Simple-input keywords that start an external program or driver.
_ORCA_EXTERNAL_KEYWORD = re.compile(
    r"^(extopt|extparam\w*|ext_\w*|nbo\w*|npa|cosmo-?rs|opencosmo\w*|mlip\w*|uma\w*|aimnet\w*"
    r"|crest\w*|docker\w*|moread)$", re.I)
#: Keys that open a nested sub-block closed by its own ``end``.
_ORCA_SUBBLOCKS = {"constraints", "scan", "modify_internal", "hybrid_hess",
                   "newgto", "newauxgto", "newauxjgto", "newauxcgto",
                   "newecp", "addgto", "states", "irrep"}
_ORCA_GEOMETRY = re.compile(
    r"^\*\s*(xyz|int|internal|gzmt|xyzfile|gzmtfile|pdbfile)\s+-?\d+\s+\d+"
    r"\s*(\S*)\s*$", re.I)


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
    return _program_blocks_in(cwd, "xtb")


def _path_word(word: str) -> bool:
    """An absolute, home or parent path. A relative name stays in the
    scratch copy, which holds plain files only."""
    for part in word.split("="):        # key="/abs" is checked as a value
        w = part.strip('"\'')
        if w.startswith(("/", "~")) or ".." in w:
            return True
    return False


def _file_key_in(words: list) -> str:
    """The first unquoted word naming a file or a program, or "". Every
    word is checked: ORCA takes several ``key value`` pairs per line."""
    for w in words:
        if not w.startswith(('"', "'")) and _ORCA_FILE_KEY.search(w):
            return w
    return ""


def _orca_input_reaches_out(argv: list, cwd: Path) -> str:
    if len(argv) != 1 or not _local_file_name(argv[0]):
        return "orca: exactly one input file name in the run directory"
    name = argv[0]
    try:
        text = (Path(cwd) / name).read_text(encoding="utf-8", errors="replace")
    except OSError:
        return f"orca: input {name} cannot be read"
    lines = [line.split("#", 1)[0].strip() for line in text.splitlines()]
    block = None          # name of the open % block
    depth = 0             # nested sub-blocks open inside it
    in_geometry = False
    for line in lines:
        if not line:
            continue
        if "%" in line[1:] or "!" in line[1:]:
            # ORCA tokenises across a line: a second block or keyword set
            # after the first word is not read here, so it is refused.
            return (f"orca: {name}: the line {line[:40]!r} carries % or ! "
                    "after its start")
        low = line.lower()
        if in_geometry:
            if line == "*":
                in_geometry = False
            elif any(_path_word(w) for w in line.split()):
                return f"orca: {name}: a geometry line names a path"
            continue
        if block is not None:
            words = line.split()
            if low == "end":
                if depth:
                    depth -= 1
                else:
                    block = None
                continue
            key = words[0]
            bad = _file_key_in(words)
            if bad:
                return (f"orca: {name}: %{block} key {bad!r} names a file or "
                        "a program")
            if any(_path_word(w) for w in words):
                return f"orca: {name}: %{block} {key} names a path"
            if key.lower() in _ORCA_SUBBLOCKS:
                if words[-1].lower() != "end":
                    depth += 1
            elif words[-1].lower() == "end" and not depth:
                block = None
            continue
        if line.startswith("!"):
            for kw in line[1:].split():
                if _ORCA_EXTERNAL_KEYWORD.match(kw):
                    return (f"orca: {name}: the keyword {kw!r} starts an "
                            "external program")
                if _path_word(kw):
                    return f"orca: {name}: the keyword {kw!r} names a path"
            continue
        if line.startswith("%"):
            words = line[1:].split()
            bname = words[0].lower() if words else ""
            if bname not in _ORCA_BLOCKS:
                return (f"orca: {name}: the %{bname or '?'} block is not on the "
                        "list a self-contained calculation may use")
            rest = words[1:]
            if any(_path_word(w) for w in rest):
                return f"orca: {name}: %{bname} names a path"
            bad = _file_key_in(rest)
            if bad:
                return (f"orca: {name}: %{bname} key {bad!r} names a file "
                        "or a program")
            if bname == "maxcore" or (rest and rest[-1].lower() == "end"):
                continue
            block = bname
            continue
        if line.startswith("*"):
            m = _ORCA_GEOMETRY.match(line)
            if not m:
                return f"orca: {name}: the geometry line {line[:40]!r} is not read here"
            kind, ref = m.group(1).lower(), m.group(2)
            if kind.endswith("file"):
                if not _local_file_name(ref):
                    return f"orca: {name} reads {ref!r}, not a file in its directory"
            elif ref:
                return f"orca: {name}: unexpected text after the geometry line"
            else:
                in_geometry = True
            continue
        return f"orca: {name}: the line {line[:40]!r} is not read here"
    if block is not None:
        return f"orca: {name}: the %{block} block is not closed"
    return _program_blocks_in(cwd, "orca")


def _program_blocks_in(cwd: Path, program: str) -> str:
    """A ``$external``/``$cmd``/``$exec`` block, a ``%compound`` block or a
    ``sys_cmd`` call in any file of ``cwd``."""
    for f in sorted(Path(cwd).iterdir()):
        if not f.is_file():
            continue
        try:
            text = f.read_text(encoding="utf-8", errors="replace")
        except OSError:
            return f"{program}: {f.name} cannot be read"
        m = _XTB_PROGRAM_BLOCKS.search(text)
        if m:
            return (f"{program}: {f.name} holds a ${m.group(1)} block, which "
                    "names a program to run")
        m = _ORCA_COMPOUND.search(text)
        if m:
            return (f"{program}: {f.name} holds {m.group(0)!r}, which runs "
                    "a compound script or a system command")
    return ""


def input_reaches_out(program: str, argv: list, cwd: Path) -> str:
    """Why this calculation's input could run or read beyond ``cwd``, or "".

    For a command whose input files are untrusted. ``program`` is the bare
    name, ``argv`` its arguments without redirections, ``cwd`` the
    directory it runs in and holds its inputs. xtb gets a flag allow-list
    and its files a ``$external``/``$cmd`` deny; ORCA gets one input name,
    an allow-list of ``%`` blocks (no key naming a file or a program, no
    path value), simple-input keywords without external drivers, an inline
    or local-file geometry, and the same ``$external``/``$cmd`` deny over
    every file of ``cwd``. Any other program is
    not judged here and is refused.
    """
    if program == "xtb":
        return _xtb_input_reaches_out(list(argv), Path(cwd))
    if program == "orca":
        return _orca_input_reaches_out(list(argv), Path(cwd))
    return f"{program}: its inputs are not judged here"
