"""Compare dir(delfin.agent.prompt_loader) between origin/main and this checkout.

Each tree is imported from its OWN path in a fresh interpreter with that
tree first on sys.path (never python -I), and the interpreter prints the
module's own __file__ so the tree that was imported is visible.
"""
import json, os, subprocess, sys, pathlib

CODE = r'''
import sys, json
import delfin.agent.prompt_loader as m
print(json.dumps({"file": m.__file__, "names": sorted(n for n in dir(m) if not n.startswith("__"))}))
'''

def surface(tree: str) -> dict:
    tree = str(pathlib.Path(tree).resolve())
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["PYTHONPATH"] = tree
    p = subprocess.run([sys.executable, "-c", CODE], cwd=tree, env=env,
                       capture_output=True, text=True)
    assert p.returncode == 0, p.stderr[-1500:]
    return json.loads(p.stdout)

if __name__ == "__main__":
    a = surface("scratch/base_main")
    b = surface(".")
    print("main  file:", a["file"])
    print("branch file:", b["file"])
    sa, sb = set(a["names"]), set(b["names"])
    print("main names:", len(sa), "branch names:", len(sb))
    print("only in main:", sorted(sa - sb))
    print("only in branch:", sorted(sb - sa))
    print("same name set:", sa == sb)
