"""Freeze what every switched shell reader answered BEFORE the one scanner.

Run against a tree of the base (the commit the scanner PR started from),
never against the tree under test, so the golden file holds the OLD
implementation's answers::

    git archive <base> delfin | tar -x -C BASE
    PYTHONPATH=BASE python tests/fixtures/shell_scanner_differential_gen.py \
        tests/fixtures/shell_scanner_differential_golden.json <base sha>

The script refuses to write when the imported ``delfin`` lives in the tree
that holds this script (an editable install would otherwise win).

The corpus is built here and stored in the golden file, so the test reads
only the JSON. :func:`answers` is imported by the test, which runs the same
readers on the tree under test; keeping both in one function is what makes
the comparison like for like.
"""
from __future__ import annotations

import json
import os
import shlex
import sys
import tempfile
from pathlib import Path

#: Lustre is mounted, so a walking batch script would be refused.
MOUNTS = "mgmt@o2ib:fs /pfs lustre rw 0 0\n"

ATOMS = [
    "ls -la",
    "cat f.txt",
    "grep 'a|b' f",
    'grep "a;b" f',
    'grep -E "x\\|y" f',
    "echo $'a\\'b'",
    "echo $'a\\\\\\'b'",
    "echo $'x\\\\'",
    "echo $'\\''",
    "echo 'a\\'",
    'echo "a\\"b"',
    'echo "$\'"',
    "echo \\$'a\\'",
    "rm -rf x",
    "git checkout main",
    "git -C repo switch dev",
    "git reset --hard HEAD~1",
    "git push --force origin main",
    "sbatch run.sh",
    "sbatch --wrap='du -sh /pfs/data6'",
    "sbatch <<EOF\nls\nEOF",
    "sbatch <<< 'du /pfs'",
    "sbatch <<$TAG\nls\nTAG",
    "cat <<EOF\nhello; rm x\nEOF",
    "cat <<'EOF'\na | b && c\nEOF",
    "python3 - <<'PY'\nimport os\nos.system('rm -rf /')\nPY",
    "cat <<-\"T\"\n\tx|y\n\tT",
    "cat <<EOF > out.txt\nbody $'a\\'b\nEOF",
    "cat <<<\"hi\"",
    "make 2>&1",
    "cmd >& out.log",
    ">& rm -rf x",
    "ls &> f",
    "ls &>f",
    "make &>> build.log",
    "ls 2>/dev/null",
    "git apply a.diff 2>&1",
    "patch -p1 < fix.patch",
    "git apply <<'D'\n--- a/x\n+++ b/x\nD",
    "echo $(rm -rf x)",
    "echo `whoami`",
    "ls # a comment; rm x",
    "echo a\\\nb",
    "find . -name '*.py' -exec rm {} \\;",
    "cat < in.txt",
    "tee >(sh)",
    "VAR=1 env sudo rm -f y",
    "cd repo && git checkout -b x",
    "kill -9 123",
    "curl -X POST http://x -d @f",
    "echo ''",
    "printf '%s\\n' a b",
    "case $x in a) ls;; b) pwd;; esac",
    "&ls",
    "sort -o out f",
    "awk '{print $1}' f",
]

OPS = [" ; ", " && ", " || ", " | ", " & ", "\n", ";", " |& ", "\r\n"]


def corpus() -> list[str]:
    """Each atom alone, each atom joined to a second by every operator, and
    a few three-part lines -- a deterministic spread over the shapes."""
    out = list(ATOMS)
    n = len(ATOMS)
    for i, a in enumerate(ATOMS):
        for j, op in enumerate(OPS):
            out.append(a + op + ATOMS[(i * 7 + j * 3 + 1) % n])
    for i in range(0, n, 3):
        out.append(ATOMS[i] + " ; " + ATOMS[(i + 5) % n] + " && "
                   + ATOMS[(i + 11) % n])
    seen: set[str] = set()
    return [c for c in out if not (c in seen or seen.add(c))]


def _jsonable(value):
    if isinstance(value, (list, tuple)):
        return [_jsonable(v) for v in value]
    return value


def answers(cmd: str, perms) -> dict:
    """Every switched reader's answer for *cmd*, as JSON values."""
    from delfin import hpc_io_check
    from delfin.agent import irreversible, patch_targets, readonly_pipeline
    from delfin.agent import shared_checkout, shell_words

    try:
        argv = shlex.split(cmd)
    except ValueError:
        argv = None
    verdict, _text, may_run = hpc_io_check.sbatch_gate(cmd, env={"HOME": "/home/x"})
    return {
        "readonly_split": readonly_pipeline._split_segments(cmd),
        "readonly_safe": readonly_pipeline.is_safe(cmd),
        "patch_redirections": (None if argv is None else
                               _jsonable(patch_targets._drop_redirections(argv))),
        "irreversible": _jsonable(irreversible._segments(cmd)),
        "shared_checkout": _jsonable(shared_checkout._segments(cmd)),
        "gate_split": hpc_io_check._split_gate_segments(cmd),
        "sbatch_gate": [verdict, may_run],
        "auto_split": shell_words._split_shell_segments(cmd),
        "argv_ops": _jsonable(shell_words._shell_segments_ops(cmd)),
        "auto_allow": bool(perms.matches_bash_auto_allow(cmd)),
    }


def environment(tmp: Path):
    """A private HOME and workspace, an empty cwd, and a Lustre mount table:
    every reader answers from the text alone."""
    home = tmp / "home"
    ws = tmp / "ws"
    home.mkdir()
    ws.mkdir()
    os.environ["HOME"] = str(home)
    os.chdir(ws)
    from delfin import hpc_io_check
    from delfin.agent import api_client as A
    hpc_io_check.MountsSource.read = lambda self: MOUNTS
    return A.KitToolPermissions(workspace=ws, mode="default")


def main(argv: list[str]) -> int:
    out = Path(argv[1]).resolve()
    here = Path(__file__).resolve().parents[2]
    with tempfile.TemporaryDirectory() as tmp:
        os.environ["HOME"] = str(Path(tmp) / "home")   # before any import
        import delfin
        if Path(delfin.__file__).resolve().is_relative_to(here):
            print(f"refused: delfin imports from {here}, not from a base "
                  "tree", file=sys.stderr)
            return 2
        perms = environment(Path(tmp))
        rows = [{"cmd": c, "answers": answers(c, perms)} for c in corpus()]
    out.write_text(json.dumps({"base": argv[2] if len(argv) > 2 else "",
                               "rows": rows}, indent=1, ensure_ascii=False)
                   + "\n", encoding="utf-8")
    print(f"{len(rows)} commands -> {out}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
