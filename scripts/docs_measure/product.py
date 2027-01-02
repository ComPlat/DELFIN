"""The product's names, read from the code (never from a document).

Six families, the ones MEASURE M1 counts:

* ``cli`` -- every ``[project.scripts]`` program, its subcommands and long
  flags, by an argparse walk: each entry point is called with the parser's
  ``parse_known_args`` replaced by a capture, so no command body runs;
* ``control`` -- the keys of the CONTROL.txt template (``delfin.define``);
* ``tabs`` -- dashboard tab titles (the built-in ``tab_specs`` and every
  ``register_tab`` call of the registry's modules), by AST;
* ``settings`` -- leaf keys of ``delfin.user_settings.DEFAULT_SETTINGS``;
* ``env`` -- ``DELFIN_*`` variables the package reads from the environment;
* ``slash`` -- the terminal's ``BUILTINS`` and the dashboard's palette.
"""
from __future__ import annotations

import ast
import json
import os
import re
import subprocess
import sys
import tempfile
from pathlib import Path


def control_keys(root: Path) -> list[str]:
    """Every CONTROL key the product accepts with a meaning.

    With NEW_TEMPLATE_READY the new head is what a new file shows, and the old
    head stays the source of the defaults for every key a file does not write
    (delfin.config.CONTROL_TEMPLATE = define.OLD_TEMPLATE): a key only the old
    head names is still read with its old default, so it is still a product key.
    """
    src = (root / "delfin" / "define.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    consts = {t.id: n.value.value for n in tree.body if isinstance(n, ast.Assign)
              for t in n.targets if isinstance(t, ast.Name)
              and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str)}
    ready = next((n.value.value for n in tree.body if isinstance(n, ast.Assign)
                  and any(getattr(t, "id", "") == "NEW_TEMPLATE_READY" for t in n.targets)
                  and isinstance(n.value, ast.Constant)), False)
    heads = [consts["NEW_TEMPLATE"], consts["TEMPLATE"]] if ready else [consts["TEMPLATE"]]
    return sorted({k for head in heads for k in re.findall(r"^([A-Za-z_][\w\-]*)\s*=", head, re.M)})


def _str_consts(tree: ast.Module) -> dict[str, str]:
    return {t.id: n.value.value for n in tree.body if isinstance(n, ast.Assign)
            for t in n.targets if isinstance(t, ast.Name)
            and isinstance(n.value, ast.Constant) and isinstance(n.value.value, str)}


def tab_titles(root: Path) -> list[str]:
    dash = root / "delfin" / "dashboard"
    titles: set[str] = set()
    tree = ast.parse((dash / "__init__.py").read_text(encoding="utf-8"))
    for node in ast.walk(tree):
        if isinstance(node, ast.Dict):
            keys = [getattr(k, "value", None) for k in node.keys]
            if "id" in keys and "title" in keys and "default_order" in keys:
                v = node.values[keys.index("title")]
                if isinstance(v, ast.Constant):
                    titles.add(v.value)
    reg = ast.parse((dash / "tab_registry.py").read_text(encoding="utf-8"))
    mods = next(ast.literal_eval(n.value) for n in reg.body if isinstance(n, ast.Assign)
                and any(getattr(t, "id", "") == "_BUILTIN_DYNAMIC_TABS" for t in n.targets))
    for mod in mods:
        path = root / (mod.replace(".", "/") + ".py")
        t = ast.parse(path.read_text(encoding="utf-8"))
        consts = _str_consts(t)
        for node in ast.walk(t):
            if (isinstance(node, ast.Call) and getattr(node.func, "id", "") == "register_tab"
                    and len(node.args) >= 2):
                a = node.args[1]
                title = a.value if isinstance(a, ast.Constant) else consts.get(getattr(a, "id", ""))
                if title:
                    titles.add(title)
    return sorted(titles)


def settings_keys(root: Path) -> list[str]:
    code = ("import json,sys; sys.path.insert(0, sys.argv[1]);"
            "from delfin.user_settings import DEFAULT_SETTINGS as D;"
            "print(json.dumps(D, default=str))")
    res = subprocess.run([sys.executable, "-c", code, str(root)], capture_output=True,
                         text=True, timeout=120, cwd=tempfile.gettempdir())
    if res.returncode != 0:
        # A child that cannot import delfin.user_settings must name the
        # reason (same rule as the argparse walk below): a raw
        # CalledProcessError leaves M1 with no clue which import failed.
        raise RuntimeError(
            "settings_keys child failed (exit %d) importing "
            "delfin.user_settings from %s: %s"
            % (res.returncode, root, (res.stderr or "").strip()[-500:]))
    data = json.loads(res.stdout)
    keys: list[str] = []

    def walk(d: dict, prefix: str) -> None:
        for k, v in d.items():
            if isinstance(v, dict) and v:
                walk(v, f"{prefix}{k}.")
            else:
                keys.append(prefix + k)
    walk(data, "")
    return sorted(keys)


def env_vars(root: Path) -> list[str]:
    names: set[str] = set()
    for path in (root / "delfin").rglob("*.py"):
        try:
            tree = ast.parse(path.read_text(encoding="utf-8", errors="replace"))
        except SyntaxError:
            continue
        for node in ast.walk(tree):
            arg = None
            if isinstance(node, ast.Call):
                f = node.func
                name = getattr(f, "attr", "") or getattr(f, "id", "")
                owner = ast.unparse(getattr(f, "value", f)) if isinstance(f, ast.Attribute) else ""
                if (name == "getenv" or (name in ("get", "pop", "setdefault")
                                         and owner.endswith("environ"))) and node.args:
                    arg = node.args[0]
            elif isinstance(node, ast.Subscript) and ast.unparse(node.value).endswith("environ"):
                arg = node.slice
            if isinstance(arg, ast.Constant) and isinstance(arg.value, str) \
                    and re.fullmatch(r"DELFIN_[A-Z0-9_]+", arg.value):
                names.add(arg.value)
    return sorted(names)


def slash_commands(root: Path) -> list[str]:
    src = (root / "delfin" / "agent" / "repl_commands.py").read_text(encoding="utf-8")
    tree = ast.parse(src)
    names: set[str] = set()
    for node in tree.body:
        target = node.target if isinstance(node, ast.AnnAssign) else (
            node.targets[0] if isinstance(node, ast.Assign) else None)
        if getattr(target, "id", "") == "BUILTINS" and isinstance(node.value, ast.Dict):
            names |= {k.value for k in node.value.keys if isinstance(k, ast.Constant)}
    tab = (root / "delfin" / "dashboard" / "tab_agent.py").read_text(encoding="utf-8")
    m = re.search(r"^_SLASH_COMMANDS[^=\n]*= ", tab, re.M)
    if m:
        block = tab[m.start(): tab.index("\n)", m.start())]
        names |= set(re.findall(r"/[a-z][a-z0-9_-]{1,20}", block))
    return sorted("/" + n.lstrip("/") for n in names)


_WALK = r'''
import argparse, ast, importlib, json, signal, sys
root, progs = sys.argv[1], json.loads(sys.argv[2])
sys.path.insert(0, root)
class Got(BaseException):
    pass
def fake(self, args=None, namespace=None):
    raise Got(self)
argparse.ArgumentParser.parse_known_args = fake
def walk(p, path, out):
    flags = sorted({o for a in p._actions for o in a.option_strings
                    if o.startswith("--") and o != "--help"})
    out[path] = flags
    for a in p._actions:
        if isinstance(a, argparse._SubParsersAction):
            for name, sub in a.choices.items():
                walk(sub, path + " " + name, out)
def alarm(*_):
    raise TimeoutError()
signal.signal(signal.SIGALRM, alarm)
out = {}
failed = {}
for prog, target, argv in progs:
    mod, func = target.split(":")
    key = prog + (" " + argv[0] if argv and argv[0] != "--help" else "")
    try:
        signal.alarm(20)
        fn = getattr(importlib.import_module(mod), func)
        sys.argv = [prog] + argv
        try:
            fn(argv)
        except TypeError:
            fn()
        out.setdefault(key, [])
    except Got as g:
        walk(g.args[0], key, out)
    except BaseException as exc:
        # Never a silent []: M1 would shrink its own denominator.
        failed[key] = type(exc).__name__ + ": " + str(exc)[:200]
        out.setdefault(key, [])
    finally:
        signal.alarm(0)
print("@@CLI@@" + json.dumps(out))
print("@@FAIL@@" + json.dumps(failed))
'''


def _delfin_subcommands(root: Path) -> list[str]:
    tree = ast.parse((root / "delfin" / "cli.py").read_text(encoding="utf-8"))
    subs: list[str] = []
    for fn in tree.body:
        if isinstance(fn, ast.FunctionDef) and fn.name == "main":
            for node in ast.walk(fn):
                if (isinstance(node, ast.Compare) and isinstance(node.left, ast.Subscript)
                        and ast.unparse(node.left) == "arg_list[0]"
                        and isinstance(node.comparators[0], ast.Constant)):
                    subs.append(node.comparators[0].value)
    return list(dict.fromkeys(subs))


def cli_names(root: Path) -> dict[str, list[str]]:
    """``{"prog [sub ...]": [--flags]}`` for every program and subcommand."""
    import tomllib
    scripts = tomllib.loads((root / "pyproject.toml").read_text(encoding="utf-8"))[
        "project"]["scripts"]
    progs = [[p, t, ["--help"]] for p, t in sorted(scripts.items())]
    progs += [["delfin", scripts["delfin"], [s, "--help"]] for s in _delfin_subcommands(root)]
    with tempfile.TemporaryDirectory() as tmp:
        env = {k: v for k, v in os.environ.items() if not k.endswith("_API_KEY")}
        env.update(HOME=tmp, MPLBACKEND="Agg", PYTHONDONTWRITEBYTECODE="1")
        res = subprocess.run([sys.executable, "-c", _WALK, str(root.resolve()), json.dumps(progs)],
                             capture_output=True, text=True, timeout=900, cwd=tmp, env=env)
    line = next((ln for ln in res.stdout.splitlines() if ln.startswith("@@CLI@@")), None)
    if line is None:
        raise RuntimeError("argparse walk printed no result: " + res.stderr[-2000:])
    fline = next((ln for ln in res.stdout.splitlines() if ln.startswith("@@FAIL@@")), None)
    if fline is None:
        raise RuntimeError("argparse walk printed no failure report: "
                           + res.stderr[-2000:])
    failed = json.loads(fline[len("@@FAIL@@"):])
    if failed:
        # A program whose parser could not be walked contributes no flags; that
        # is an error, never a zero, or M1 shrinks its own denominator.
        raise RuntimeError("argparse walk failed for " + ", ".join(
            f"{k!r} ({v})" for k, v in sorted(failed.items())))
    return json.loads(line[len("@@CLI@@"):])


def families(root: Path) -> dict[str, list[str]]:
    """Every name per family; a CLI item is ``prog [sub]`` or ``prog [sub] --flag``."""
    cli: list[str] = []
    for path, flags in sorted(cli_names(root).items()):
        cli.append(path)
        cli += [f"{path} {f}" for f in flags]
    return {"cli": cli, "control": control_keys(root), "tabs": tab_titles(root),
            "settings": settings_keys(root), "env": env_vars(root),
            "slash": slash_commands(root)}
