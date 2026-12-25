"""Mutation proof on the moved code (run in a throwaway copy under scratch/).

Three mutants:
  M1 drop a re-export from prompt_loader (identity test must kill it)
  M2 swap a constant in memory_selection (_RELATIVE_RELEVANCE_FLOOR 0.30 -> 0.31,
     the golden bytes must change)
  M3 change a returned value in memory_selection (_supersede_note wording,
     the golden bytes must change)
"""
import os, pathlib, shutil, subprocess, sys, tempfile

SRC = pathlib.Path(".").resolve()
TEST = "tests/test_the_memory_recall_split_keeps_the_old_path_live.py"

MUTANTS = [
    ("M1 drop re-export of _filter_memory_index",
     "delfin/agent/prompt_loader.py",
     "    _filter_memory_index,\n", ""),
    ("M2 swap _RELATIVE_RELEVANCE_FLOOR",
     "delfin/agent/memory_selection.py",
     "_RELATIVE_RELEVANCE_FLOOR = 0.1", "_RELATIVE_RELEVANCE_FLOOR = 0.9"),
    ("M3 change _supersede_note returned value",
     "delfin/agent/memory_selection.py",
     '"superseded by the wording above.', '"superseded by the newer note above.'),
]

def run(test_path: str, cwd: pathlib.Path) -> tuple[int, str]:
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["PYTHONPATH"] = str(cwd)
    p = subprocess.run([sys.executable, "-m", "pytest", test_path, "-q", "-x"],
                       cwd=str(cwd), env=env, capture_output=True, text=True)
    return p.returncode, p.stdout[-500:] + p.stderr[-500:]

if __name__ == "__main__":
    work = pathlib.Path(tempfile.mkdtemp(dir="scratch"))
    base = work / "tree"
    shutil.copytree(SRC, base, ignore=shutil.ignore_patterns(".git", "scratch", "__pycache__", ".venv"))
    # control: unmutated copy must pass
    rc, out = run(TEST, base)
    print("control rc:", rc, "(0 = baseline green)")
    for name, rel, old, new in MUTANTS:
        f = base / rel
        text = f.read_text()
        if old not in text:
            print(f"{name}: PATTERN NOT FOUND"); continue
        f.write_text(text.replace(old, new, 1))
        rc, out = run(TEST, base)
        print(f"{name}: rc={rc} {'KILLED' if rc != 0 else 'SURVIVED'}")
        if rc != 0:
            print("   ", [l for l in out.splitlines() if "FAILED" in l][:2])
        f.write_text(text)
    shutil.copy(TEST, work / "kept-test.txt")
