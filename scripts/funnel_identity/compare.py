"""Compare two run_cases.py output folders file by file.

Every file must exist in both and be byte-identical once the run's own root
folder (which the logs name) is replaced by a placeholder.  Prints one line per
difference and a summary; exit status 0 only when the folders are identical.

    python -B scripts/funnel_identity/compare.py A_DIR B_DIR
"""

from __future__ import annotations

import sys
from pathlib import Path


def _tree_files(root: Path):
    return {p.relative_to(root).as_posix() for p in root.rglob("*") if p.is_file()}


def _normalised(path: Path, root: Path) -> bytes:
    data = path.read_bytes()
    return data.replace(str(root.resolve()).encode("utf-8"), b"<ROOT>")


def main(argv) -> int:
    a, b = Path(argv[0]).resolve(), Path(argv[1]).resolve()
    fa, fb = _tree_files(a), _tree_files(b)
    problems = 0
    for rel in sorted(fa - fb):
        print(f"only in {a.name}: {rel}")
        problems += 1
    for rel in sorted(fb - fa):
        print(f"only in {b.name}: {rel}")
        problems += 1
    same = 0
    for rel in sorted(fa & fb):
        if _normalised(a / rel, a) == _normalised(b / rel, b):
            same += 1
        else:
            print(f"differs: {rel}")
            problems += 1
    print(f"{same} identical file(s), {problems} difference(s), "
          f"{len({r.split('/')[0] for r in fa | fb})} case(s)")
    return 0 if problems == 0 else 1


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
