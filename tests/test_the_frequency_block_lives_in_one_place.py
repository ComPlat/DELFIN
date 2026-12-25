"""Selecting the frequency block is done in ONE place: energy_profile.

The mechanism this pins is *finding the frequency block* of an ORCA output:
the ``VIBRATIONAL FREQUENCIES`` header to the next ``NORMAL MODES`` table.
A restarted or repeated frequency run prints one block per pass, so the
selection must take the LAST block; when each reader re-implements the
locator, one of them takes the first block (``api.extract_vibrational_modes``
did, 2026-12-24) or the whole file (``imag._collect_imaginary_modes_text``
and ``api.extract_imaginary_frequencies`` did).

The owner is ``delfin/agent/energy_profile.py::last_frequency_block``. This
test walks ``delfin/`` with ``ast`` and fails when a function positions on
the ``VIBRATIONAL FREQUENCIES`` header (``split`` / ``rfind`` / ``find`` /
``re.*`` with that literal or a module constant holding it) without calling
the owner. ``ALLOW`` names the owner itself and the KEEP sites (a different
mechanism, by ruling in the package brief), each with its reason.

The rotguard test fails when an ALLOW entry names a function or constant the
tree no longer defines; the owner pin proves the scan still sees the tree;
the seeded copy proves the detector can fail.
"""
from __future__ import annotations

import ast
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
DELFIN = REPO / "delfin"

OWNER = "delfin/agent/energy_profile.py::last_frequency_block"

#: Where a header-positioning call is allowed, with the reason. Only the
#: owner and the KEEP sites the package brief names for a different mechanism.
ALLOW: dict[str, str] = {
    OWNER: "the owner: it defines the last VIBRATIONAL FREQUENCIES block",
    "delfin/ts_goat.py::read_ts_status":
        "KEEP: last-block TS status scan by line grouping (a status "
        "machine, not a block locator)",
    "delfin/agent/critic_bench/bases.py::anchor_index":
        "KEEP: places an inserted block before the FIRST header; never "
        "reads a frequency value",
    "delfin/agent/claim_locator.py::_ANCHORS":
        "KEEP: a claim-locator anchor regex; cites the header, never "
        "selects a block",
    "delfin/agent/result_critic.py::_check_ir_imaginary_peaks":
        "KEEP: scans the IR SPECTRUM peak table, not VIBRATIONAL FREQUENCIES",
    "delfin/imag.py::hessian_frequencies":
        "KEEP SEPARATE: .hess $vibrational_frequencies reader, not an .out "
        "frequency block",
    "delfin/ir_spectrum.py::_parse_ir_spectrum_text":
        "KEEP SEPARATE: IR SPECTRUM table reader (different table, own owner)",
    "delfin/dashboard/climb.py::imaginary_among":
        "KEEP SEPARATE: -40 cm-1 imaginary threshold policy over an array of "
        "frequencies, not a block reader",
}

HEADER = "VIBRATIONAL FREQUENCIES"
#: A call that POSITIONS on the header rather than merely counting or
#: comparing it. ``re.finditer`` on the header lines is the block reader.
POSITIONING = {"split", "rsplit", "find", "rfind", "index", "rindex",
               "partition", "rpartition", "search", "match", "finditer",
               "findall", "fullmatch"}
#: The owner's entry point a reader must call instead of positioning itself.
OWNER_CALL = "last_frequency_block"


def _header_names(tree: ast.Module) -> tuple[set[str], set[str]]:
    """Module-level names whose value is the header or a regex on it."""
    names: set[str] = set()
    compiled: set[str] = set()
    for node in ast.walk(tree):
        target = None
        value = None
        if isinstance(node, ast.Assign) and len(node.targets) == 1:
            target, value = node.targets[0], node.value
        elif isinstance(node, ast.AnnAssign) and node.value is not None:
            target, value = node.target, node.value
        if not isinstance(target, ast.Name) or value is None:
            continue
        if isinstance(value, ast.Constant) and isinstance(value.value, str) \
                and HEADER in value.value:
            names.add(target.id)
        if (isinstance(value, ast.Call) and isinstance(value.func, ast.Attribute)
                and value.func.attr == "compile" and value.args
                and isinstance(value.args[0], ast.Constant)
                and isinstance(value.args[0].value, str)
                and HEADER in value.args[0].value):
            compiled.add(target.id)
    return names, compiled


def _strip_docstrings(tree: ast.Module) -> None:
    for node in ast.walk(tree):
        if isinstance(node, (ast.Module, ast.FunctionDef,
                             ast.AsyncFunctionDef, ast.ClassDef)):
            if (node.body and isinstance(node.body[0], ast.Expr)
                    and isinstance(node.body[0].value, ast.Constant)
                    and isinstance(node.body[0].value.value, str)):
                node.body = node.body[1:]


def _positioning_uses(func: ast.AST, names: set[str],
                      compiled: set[str]) -> list[tuple[int, str]]:
    """Every call in *func* that positions on the frequency header."""
    out: list[tuple[int, str]] = []
    for call in ast.walk(func):
        if not isinstance(call, ast.Call):
            continue
        fn = call.func
        attr = fn.attr if isinstance(fn, ast.Attribute) else getattr(fn, "id", "")
        if attr not in POSITIONING:
            continue
        args = list(call.args)
        # obj.split(HEADER) / text.rfind(HEADER) / HEADER_CONST.split(...)
        for a in args:
            if isinstance(a, ast.Constant) and isinstance(a.value, str) \
                    and HEADER in a.value:
                out.append((call.lineno, attr))
            if isinstance(a, ast.Name) and a.id in names:
                out.append((call.lineno, attr))
        receiver = fn.value if isinstance(fn, ast.Attribute) else None
        if isinstance(receiver, ast.Name) and receiver.id in compiled:
            out.append((call.lineno, attr))
        # re.search(HEADER_RE, text) -> first arg is a compiled header regex
        if args and isinstance(args[0], ast.Name) and args[0].id in compiled:
            out.append((call.lineno, attr))
    return out


def _calls_owner(func: ast.AST) -> bool:
    for call in ast.walk(func):
        if not isinstance(call, ast.Call):
            continue
        fn = call.func
        name = fn.attr if isinstance(fn, ast.Attribute) else getattr(fn, "id", "")
        if name == OWNER_CALL:
            return True
    return False


def find_copies(root: Path) -> list[str]:
    """``file::function:line`` for each function that positions on the
    header without calling the owner. *root* is the repository root."""
    found: list[str] = []
    delfin = root / "delfin"
    if not delfin.is_dir():
        return found
    for path in sorted(delfin.rglob("*.py")):
        if "__pycache__" in path.parts:
            continue
        try:
            tree = ast.parse(path.read_text(encoding="utf-8"))
        except (OSError, SyntaxError, UnicodeDecodeError):
            continue
        _strip_docstrings(tree)
        names, compiled = _header_names(tree)
        if not names and not compiled and HEADER not in path.read_text(
                encoding="utf-8"):
            continue
        for func in ast.walk(tree):
            if not isinstance(func, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            if _calls_owner(func):
                continue
            uses = _positioning_uses(func, names, compiled)
            if uses:
                rel = path.relative_to(root).as_posix()
                found.append("%s::%s:%d %s" % (
                    rel, func.name, uses[0][0], uses[0][1]))
    return found


def _key(hit: str) -> str:
    """``file::function`` part of a ``file::function:line attr`` hit."""
    relpath, rest = hit.split("::", 1)
    return "%s::%s" % (relpath, rest.rsplit(":", 1)[0])


def test_the_owner_is_still_the_last_block_owner():
    """The scan is meaningful only if the owner really positions on the
    header itself (otherwise the walk could pass on a blind tree)."""
    src = (REPO / "delfin" / "agent" / "energy_profile.py").read_text(
        encoding="utf-8")
    assert "def last_frequency_block" in src
    tree = ast.parse(src)
    func = next(n for n in ast.walk(tree)
                if isinstance(n, ast.FunctionDef)
                and n.name == "last_frequency_block")
    names, compiled = _header_names(tree)
    assert _positioning_uses(func, names, compiled), (
        "last_frequency_block no longer positions on the header -- the "
        "scan's OWNER_CALL exemption would hide a broken owner")


def test_no_frequency_block_locator_lives_outside_the_owner():
    hits = find_copies(REPO)
    stray = [h for h in hits if _key(h) not in ALLOW]
    assert not stray, (
        "frequency block located outside delfin/agent/energy_profile.py:"
        "last_frequency_block -- call the owner instead:\n"
        + "\n".join(stray))


def test_the_detector_sees_a_seeded_copy(tmp_path):
    """Control: the detector fails on a planted second locator, so a green
    run above means the copies are gone -- not that the scan is blind."""
    (tmp_path / "delfin" / "agent").mkdir(parents=True)
    (tmp_path / "delfin" / "agent" / "copy.py").write_text(
        "HEADER = 'VIBRATIONAL FREQUENCIES'\n"
        "def bad_reader(text):\n"
        "    return text.split(HEADER, 1)[1].split('NORMAL MODES', 1)[0]\n",
        encoding="utf-8")
    hits = find_copies(tmp_path)
    assert any("delfin/agent/copy.py::bad_reader" in h for h in hits), hits


def test_the_detector_accepts_a_reader_that_calls_the_owner(tmp_path):
    """Control the other way: a function that calls the owner is not flagged
    even though it passes the header around."""
    (tmp_path / "delfin" / "agent").mkdir(parents=True)
    (tmp_path / "delfin" / "agent" / "good.py").write_text(
        "from delfin.agent.energy_profile import last_frequency_block\n"
        "def good_reader(text):\n"
        "    block = last_frequency_block(text)\n"
        "    return block.split('NORMAL MODES', 1)[0]\n",
        encoding="utf-8")
    assert find_copies(tmp_path) == []


@pytest.mark.parametrize("entry", sorted(ALLOW))
def test_every_allow_entry_names_a_real_function(entry: str):
    """Rotguard: an ALLOW entry must name a function that still exists, so
    the list cannot decay into stale names that hide a later copy."""
    relpath, func = entry.split("::", 1)
    path = REPO / relpath
    assert path.is_file(), f"ALLOW names missing file {relpath}"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names = {n.name for n in ast.walk(tree)
             if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef))}
    names |= {t.id for n in ast.walk(tree)
              if isinstance(n, ast.Assign)
              for t in n.targets if isinstance(t, ast.Name)}
    assert func in names, f"ALLOW entry {entry} names no function/constant"
