"""Render the memory-recall prompt surface from a given tree (generator + checker)."""
import os, sys, pathlib, tempfile, subprocess

CHILD = r'''
import os, sys, pathlib
state = pathlib.Path(sys.argv[1])
state.mkdir(parents=True, exist_ok=True)
from delfin.agent import prompt_surface as PS
from delfin.agent import memory_store as ms
PS._pin_fake_environment()
ws = "prompt-surface-memory-workspace"
store = ms._delfin_memory_dir(pathlib.Path(ws).resolve())
store.mkdir(parents=True, exist_ok=True)
(store / "feedback_test-repeats.md").write_text(
    "---\nname: test-repeats\ndescription: run the tests three times\n"
    "created_at: 1700000200\nupdated_at: 1700000200\nuse_count: 1\n"
    "domain: code\nsource: user\nmetadata:\n  type: feedback\n---\n\n"
    "run the tests three times before you believe a timing.\n", encoding="utf-8")
(store / "feedback_test-repeats-old.md").write_text(
    "---\nname: test-repeats-old\ndescription: run the tests twice\n"
    "created_at: 1700000100\nupdated_at: 1700000100\nuse_count: 1\n"
    "domain: code\nsource: user\nmetadata:\n  type: feedback\n---\n\n"
    "run the tests twice before you believe a timing.\n", encoding="utf-8")
(store / "MEMORY.md").write_text(
    "# Project Memory\n\n## feedback\n"
    "- [Test repeats rule](feedback_test-repeats.md) — run the tests three times\n"
    "- [Test repeats rule old](feedback_test-repeats-old.md) — run the tests twice\n",
    encoding="utf-8")
loader = PS.make_loader()
loader.workspace_root = pathlib.Path(ws)
surface = next(s for s in PS.surface_specs() if s.name == "repl")
mode_data = loader.load_mode(surface.mode_id)
text = loader.build_system_prompt(
    role_id=surface.role_id, mode_id=surface.mode_id,
    mode_description=mode_data.get("description", ""),
    route=mode_data.get("route", []), role_index=0, prior_outputs=None,
    memory_context="", task_text="how often should I repeat the tests?",
    session_key=PS.FAKE_SESSION, live_state="", model=PS.FAKE_MODEL,
    permission_mode=surface.permission_mode, conversation_text="",
    session_language="", session_id=PS.FAKE_SESSION)
sys.stdout.write(text)
'''

def render(tree: str) -> str:
    tree = str(pathlib.Path(tree).resolve())
    tmp = pathlib.Path(tempfile.mkdtemp(dir="scratch"))
    env = {k: v for k, v in os.environ.items() if not k.startswith("PYTHON")}
    env["HOME"] = str(tmp / "home"); env["DELFIN_STATE"] = str(tmp / "state")
    env["TZ"] = "UTC"; env["PYTHONPATH"] = tree
    (tmp / "home").mkdir()
    p = subprocess.run([sys.executable, "-c", CHILD, str(tmp / "state")],
                       cwd=tree, env=env, capture_output=True, text=True)
    if p.returncode != 0:
        raise SystemExit(p.stderr[-2000:])
    return p.stdout

if __name__ == "__main__":
    a = render(sys.argv[1]); b = render(sys.argv[2])
    print("main len", len(a), "branch len", len(b), "identical:", a == b)
    if a != b:
        import difflib
        for l in list(difflib.unified_diff(a.splitlines(), b.splitlines(), "main", "branch"))[:40]:
            print(l)
    else:
        pathlib.Path("scratch/mem_surface_main.txt").write_text(a)
        print("wrote scratch/mem_surface_main.txt")
