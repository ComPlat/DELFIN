#!/usr/bin/env python3
"""Every symbol docs/ARCHITECTURE_CORE.md names must still exist where it says.

The document is a map of the agent core and it names the symbols a person
will move. What has to stay true is that the name exists in the module the
document puts it in -- NOT that it sits at a particular line.

Why not lines: a line number is wrong the moment anyone inserts a line
above it. Measured on this repository, 118 of 337 commits in one month
touched one of the five core files, so a line pin would turn about a third
of all work red for a reason that means nothing. The previous version of
this check pinned spans and `n_lines`, cost 44 s and 2.1 GB of RSS because
it ran the mapper over 4,852 files to answer a question about five of them,
and still went blind: `str.splitlines()` breaks on the U+2028/U+2029
characters inside api_client.py's strings, so it reported two lines more
than `wc -l` and every citation past them was two lines off.

This check asks the mapper for the five target files only (`--scan-dirs`
with nothing after it), which is ~2 s and ~165 MB, and resolves each
symbol the document names by NAME. Insert a blank line and it stays green;
rename a symbol and it goes red, because the document then names something
that is not there.
"""
from __future__ import annotations

import json
import re
import subprocess
import tempfile
import sys
from pathlib import Path
from conftest import child_env

REPO = Path(__file__).resolve().parents[1]
DOC = REPO / "docs" / "ARCHITECTURE_CORE.md"

#: ``name`` in a backticked module citation: `name` in `path/to/module.py`
#: -- the form the document uses after this package. A symbol is only
#: checkable when the document gives the module it lives in.
IN_MODULE = re.compile(
    r"`(?P<name>[A-Za-z_][A-Za-z0-9_]*)`\s+in\s+`(?P<path>[A-Za-z0-9_/]+\.py)`")

#: A bare `name` in a row whose first cell names the module, as the
#: generated tables write the plan.
ROW_MODULE = re.compile(r"^\|\s*`(?P<path>[A-Za-z0-9_/]+\.py)`\s*\|\s*`(?P<name>[A-Za-z_][A-Za-z0-9_]*)`")

_CACHE: dict = {}
#: The mapper reads the tree and writes nothing, but a DELFIN child still
#: gets a home that is not the person's (tests/conftest.child_env).
_CHILD_HOME = Path(tempfile.mkdtemp(prefix="core-map-home-"))


def mapper_report() -> dict:
    """One `delfin-dev map` run over the five target files, no tree scan."""
    if not _CACHE:
        res = subprocess.run(
            [sys.executable, "-c",
             "from delfin.agent.dev_map import main; raise SystemExit(main("
             "['--no-git', '--scan-dirs', '--json', '-']))"],
            cwd=str(REPO), capture_output=True, text=True, timeout=300,
            env={**child_env(_CHILD_HOME), "PYTHONPATH": str(REPO)})
        if res.returncode != 0:
            raise AssertionError(
                "delfin-dev map would not report the five core files:\n"
                + res.stderr[-2000:])
        _CACHE["report"] = json.loads(res.stdout)
    return _CACHE["report"]


def named_symbols(report: dict) -> dict[str, set]:
    """``path -> every symbol and method name the mapper found there``."""
    out: dict[str, set] = {}
    for f in report["files"]:
        names: set[str] = set()
        for sym in f["symbols"]:
            names.update(sym["name"].split(", "))
            for m in sym.get("methods", ()):
                names.add(m["name"])
        out[f["path"]] = names
    return out


def citations(text: str):
    """``(symbol, path)`` for every citation the document makes."""
    for m in IN_MODULE.finditer(text):
        yield m.group("name"), m.group("path")
    for line in text.splitlines():
        m = ROW_MODULE.match(line)
        if m:
            yield m.group("name"), m.group("path")


def _resolve(path: str, known: dict[str, set]) -> str | None:
    """The document writes bare basenames; map them back to a full path."""
    if path in known:
        return path
    hits = [k for k in known if k.rsplit("/", 1)[-1] == path]
    return hits[0] if len(hits) == 1 else None


def check(repo: Path = REPO, doc: Path = DOC) -> tuple[int, list[str]]:
    """``(checked, stale)`` for the document at *doc* against *repo*'s tree."""
    report = mapper_report() if repo == REPO else _report_for(repo)
    known = named_symbols(report)
    checked, stale = 0, []
    for name, path in citations(doc.read_text()):
        full = _resolve(path, known)
        if full is None:
            stale.append(f"{path}: the document names a module the map does "
                         f"not measure ({name})")
            continue
        checked += 1
        if name not in known[full]:
            stale.append(f"{name} is cited as living in {path}, and it is "
                         f"not there")
    return checked, stale


def _report_for(repo: Path) -> dict:
    """A map of another checkout, for the copy-a-tree control cases."""
    res = subprocess.run(
        [sys.executable, "-c",
         "from delfin.agent.dev_map import main; raise SystemExit(main("
         f"['--no-git', '--scan-dirs', '--repo', {str(repo)!r}, "
         "'--json', '-']))"],
        cwd=str(REPO), capture_output=True, text=True, timeout=300,
        env={"PYTHONPATH": str(REPO), "PATH": "/usr/bin:/bin"})
    if res.returncode != 0:
        raise AssertionError(res.stderr[-2000:])
    return json.loads(res.stdout)


def test_the_document_names_symbols_that_exist():
    checked, stale = check()
    assert checked >= 10, (
        f"only {checked} citations were checkable; the parser went blind")
    assert not stale, (
        "the document names symbols that are not where it says they are:\n  "
        + "\n  ".join(stale))


def test_the_check_is_green_when_a_blank_line_moves_every_symbol(tmp_path):
    """The guarantee: a harmless edit must not turn this red.

    A copy of the tree gets one blank line at the top of api_client.py, so
    every symbol in it shifts down by one. A line pin fails here (measured:
    17 span failures plus the table); a name check does not.
    """
    copied = _copy_core(tmp_path)
    with open(copied / "delfin/agent/api_client.py", "a+", encoding="utf-8") as fh:
        fh.seek(0)
        body = fh.read()
    (copied / "delfin/agent/api_client.py").write_text("\n" + body, encoding="utf-8")

    checked, stale = check(copied, DOC)
    assert checked >= 10, "the parser went blind on the copy"
    assert not stale, (
        "one blank line at the top of api_client.py turned the document "
        "check red; the check is still pinning lines:\n  " + "\n  ".join(stale))


def test_the_check_goes_red_when_a_cited_symbol_is_renamed(tmp_path):
    """The control that proves the check can fail at all."""
    copied = _copy_core(tmp_path)
    path = copied / "delfin/agent/api_client.py"
    source = path.read_text(encoding="utf-8")
    renamed = source.replace("class KitToolPermissions", "class _KitToolPermissions", 1)
    assert renamed != source, "the fixture did not rename anything"
    path.write_text(renamed, encoding="utf-8")

    _checked, stale = check(copied, DOC)
    assert any("KitToolPermissions" in s for s in stale), (
        "renaming a cited symbol did not make the check red")


def _copy_core(tmp_path: Path) -> Path:
    """A tree with just the five core files: the check needs nothing else."""
    dest = tmp_path / "tree"
    for rel in ("delfin/agent/api_client.py", "delfin/agent/engine.py",
                "delfin/agent/cli.py", "delfin/agent/repl.py",
                "delfin/agent/subagents.py"):
        target = dest / rel
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_text((REPO / rel).read_text(encoding="utf-8"),
                          encoding="utf-8")
    return dest
