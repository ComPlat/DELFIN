"""Prove scratch/approval_guard.py.patch is good, without touching delfin/.

The module is on the self-modification guard, so this session may not write
``delfin/agent/approval_guard.py`` -- not by hand and not through ``git apply``
either. What CAN be measured here is the code the patch contains: a copy of the
committed module with the patch applied in a scratch directory, imported as a
module, and exercised on every spelling the test file names. A person applies
the real patch in review.

Run: ``PYTHONPATH=. python3 scratch/prove_guard_patch.py``
"""
from __future__ import annotations

import importlib.util
import pathlib
import sys

ROOT = pathlib.Path(__file__).resolve().parents[1]
TARGET = "delfin/agent/approval_guard.py"
PATCH = ROOT / "scratch" / "approval_guard.py.patch"
STAGE = ROOT / "scratch" / "_patched"

RUN = "run-1"
SPELLINGS = {
    "plain": f"delfin-agent lab upload {RUN} --settle absent",
    "env -u": f"env -u DELFIN_AGENT_SESSION delfin-agent lab upload {RUN} --settle absent",
    "env -i": f"env -i delfin-agent lab upload {RUN} --settle absent",
    "bash -c": f"bash -c 'delfin-agent lab upload {RUN} --settle absent'",
    "sh -c": f"sh -c 'delfin-agent lab upload {RUN} --settle absent'",
    "python -m": f"python -m delfin.agent.cli lab upload {RUN} --settle absent",
    "path prefix": f"/usr/local/bin/delfin-agent lab upload {RUN} --settle 42",
    "quoted verb": f'delfin-agent "lab" upload {RUN} "--settle" absent',
    "backslash-quoted": f"del'fin'-agent lab upload {RUN} --sett\\le absent",
    "flag between": f"delfin-agent lab upload {RUN} --collection 2 --settle 42",
}
ALLOWED = [
    f"delfin-agent lab upload {RUN}",
    f"delfin-agent lab upload {RUN} --send",
    f"delfin-agent lab upload {RUN} --approval eln-abc",
    "delfin-agent approvals ls",
    "delfin-agent lab runs",
    "grep -n --settle delfin/lab/cli.py",
    "git log --oneline -- settle",
]


def load(path: pathlib.Path):
    spec = importlib.util.spec_from_file_location("staged_guard", path)
    mod = importlib.util.module_from_spec(spec)
    sys.modules["staged_guard"] = mod
    spec.loader.exec_module(mod)
    return mod


def main() -> int:
    stage = STAGE / "delfin" / "agent"
    stage.mkdir(parents=True, exist_ok=True)
    src = ROOT / TARGET
    (stage / "approval_guard.py").write_text(src.read_text())
    import subprocess
    r = subprocess.run(["patch", "-p1", "--no-backup-if-mismatch", "-i", str(PATCH)],
                       cwd=STAGE, capture_output=True, text=True)
    if r.returncode != 0:
        print("PATCH DID NOT APPLY:", r.stdout, r.stderr)
        return 2
    print("stage:", STAGE)
    mod = load(stage / "approval_guard.py")
    print("loaded:", mod.__file__)

    bad = 0
    for label, cmd in SPELLINGS.items():
        got = mod.answer_command(cmd)
        ok = got == "the command settles a lost ELN upload"
        bad += 0 if ok else 1
        print(f"  {'OK  ' if ok else 'FAIL'} {label:18} -> {got!r}")
    for cmd in ALLOWED:
        got = mod.answer_command(cmd)
        ok = got is None
        bad += 0 if ok else 1
        print(f"  {'OK  ' if ok else 'FAIL'} {'allowed':18} -> {got!r}  ({cmd})")
    print("\nfailures:", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
