"""Cluster map of delfin/agent/prompt_loader.py (3607 lines) and its proof of tiling.
Every line 1..3607 lies in exactly one cluster (see CLUSTERS)."""
from __future__ import annotations
import ast, builtins, json, pathlib

import subprocess
FILE = pathlib.Path('delfin/agent/prompt_loader.py')
# The map was taken on origin/main (the base this split starts from); prove it
# against that revision's text, not the already-split working tree.
src = subprocess.run(["git", "show", "origin/main:delfin/agent/prompt_loader.py"],
                     capture_output=True, text=True, check=True).stdout
lines = src.splitlines()
tree = ast.parse(src)

# Clusters tile 1..3607 exactly, no overlap, no gap. Boundaries chosen at
# top-level node boundaries and PromptLoader method boundaries.
CLUSTERS = [
    ("C01", 1, 36, "header, imports, TYPE_CHECKING, PromptSection", "stays"),
    ("C02", 37, 79, "critical rules + role-category tables", "stays"),
    ("C03", 80, 92, "AVAILABLE_ON_DEMAND + yaml import", "stays"),
    ("C04", 93, 160, "pack IO + fence helpers + memory_entry re-export", "stays"),
    ("C05", 161, 571, "memory recall selection + index helpers", "memory_selection.py (LEAF)"),
    ("C06", 572, 579, "_has_body", "stays"),
    ("C07", 580, 765, "PromptLoader __init__ + session toolsets + user model + profile/playbook", "stays"),
    ("C08", 766, 1313, "_gather_memory_entries + _load_external_memory_context + knowledge/episode loaders", "stays"),
    ("C09", 1314, 1529, "commit attribution + session env + withheld config", "stays"),
    ("C10", 1530, 1659, "repo-map/chemistry/decomposition/briefing/lessons loaders", "stays"),
    ("C11", 1660, 1787, "injection predicates + _should_skip_section", "stays"),
    ("C12", 1788, 1875, "language rule + critical anchor + disclosure note", "stays"),
    ("C13", 1876, 2034, "pack file loaders (shared/role/spec/preset)", "stays"),
    ("C14", 2035, 2176, "generated blocks + workspace region blocks", "stays"),
    ("C15", 2177, 2579, "lazy-module triggers + detect/compact/strip", "stays"),
    ("C16", 2580, 2711, "template/routing/mode loaders", "stays"),
    ("C17", 2712, 3452, "layer constants + compose_sections", "stays"),
    ("C18", 3453, 3570, "build_system_prompt + prompt_size_report + stable_prefix", "stays"),
    ("C19", 3571, 3607, "estimate_tokens + format_prompt_size_report", "stays"),
]

# ---- tiling proof ---------------------------------------------------------
covered = [0] * (len(lines) + 1)
problems = []
for cid, a, b, what, tgt in CLUSTERS:
    if a > b or a < 1 or b > len(lines):
        problems.append(f"{cid}: bad range {a}-{b}")
    for i in range(a, b + 1):
        covered[i] += 1
missing = [i for i in range(1, len(lines) + 1) if covered[i] != 1]
print(f"total lines: {len(lines)}")
print(f"tiling: every line in exactly one cluster: {not missing and not problems}")
if missing:
    print("bad lines (coverage != 1):", missing[:40], "...", len(missing))
if problems:
    print("problems:", problems)

pl = [n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'PromptLoader']
pl_cls = pl[0] if pl else None

def names_of(a, b):
    out = []
    for n in tree.body:
        if isinstance(n, ast.ClassDef):
            # class name itself (PromptLoader spans many clusters; assign to C07)
            if n.name == 'PromptLoader':
                if a <= n.lineno <= b:
                    out.append((n.name, n.lineno, n.lineno, "ClassDef"))
                for m in n.body:
                    if not (m.lineno >= a and m.end_lineno <= b):
                        continue
                    if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        out.append(("PromptLoader." + m.name, m.lineno, m.end_lineno, "method"))
                    elif isinstance(m, ast.Assign):
                        for t in m.targets:
                            if isinstance(t, ast.Name):
                                out.append(("PromptLoader." + t.id, m.lineno, m.end_lineno, "classattr"))
                    elif isinstance(m, ast.AnnAssign) and isinstance(m.target, ast.Name):
                        out.append(("PromptLoader." + m.target.id, m.lineno, m.end_lineno, "classattr"))
            elif n.lineno >= a and n.end_lineno <= b:
                out.append((n.name, n.lineno, n.end_lineno, "ClassDef"))
            continue
        if not (n.lineno >= a and n.end_lineno <= b):
            continue
        if isinstance(n, ast.FunctionDef):
            out.append((n.name, n.lineno, n.end_lineno, "FunctionDef"))
        elif isinstance(n, ast.Assign):
            for t in n.targets:
                if isinstance(t, ast.Name):
                    out.append((t.id, n.lineno, n.end_lineno, "Assign"))
        elif isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name):
            out.append((n.target.id, n.lineno, n.end_lineno, "AnnAssign"))
    return out

cluster_names = {}
cluster_of_name = {}
for cid, a, b, what, tgt in CLUSTERS:
    ns = names_of(a, b)
    cluster_names[cid] = ns
    for nm, *_ in ns:
        cluster_of_name[nm] = cid
        if nm.startswith("PromptLoader."):
            cluster_of_name[nm.split('.', 1)[1]] = cid

# count unassigned top-level names and class members (sanity)
all_top = []
for n in tree.body:
    if isinstance(n, (ast.FunctionDef, ast.ClassDef)):
        all_top.append(n.name)
    elif isinstance(n, ast.Assign):
        for t in n.targets:
            if isinstance(t, ast.Name): all_top.append(t.id)
    elif isinstance(n, ast.AnnAssign) and isinstance(n.target, ast.Name):
        all_top.append(n.target.id)
all_nodes = set(all_top)
for n in tree.body:
    if isinstance(n, ast.ClassDef) and n.name == 'PromptLoader':
        for m in n.body:
            if isinstance(m, ast.FunctionDef): all_nodes.add("PromptLoader." + m.name)
            elif isinstance(m, ast.Assign):
                for t in m.targets:
                    if isinstance(t, ast.Name): all_nodes.add("PromptLoader." + t.id)
            elif isinstance(m, ast.AnnAssign) and isinstance(m.target, ast.Name):
                all_nodes.add("PromptLoader." + m.target.id)
placed = set()
for cid in cluster_names:
    for nm, *_ in cluster_names[cid]:
        placed.add(nm)
print("unplaced top-level/class names:", sorted(all_nodes - placed))

print("\nPer cluster names:")
for cid, a, b, what, tgt in CLUSTERS:
    ns = cluster_names[cid]
    print(f"{cid} {a:4d}-{b:4d} ({b-a+1:4d}L) {what} -> {tgt}")
    print("     names:", ", ".join(n for n, *_ in ns) or "(none)")

# ---- cross-cluster references ---------------------------------------------
def walk_fn(fn, names):
    loc = set()
    a0 = fn.args
    for arg in list(a0.args) + list(a0.posonlyargs) + list(a0.kwonlyargs):
        loc.add(arg.arg)
    if a0.vararg: loc.add(a0.vararg.arg)
    if a0.kwarg: loc.add(a0.kwarg.arg)
    for x in ast.walk(fn):
        if isinstance(x, ast.Name) and isinstance(x.ctx, (ast.Store, ast.Del)):
            loc.add(x.id)
        elif isinstance(x, (ast.FunctionDef, ast.AsyncFunctionDef, ast.ClassDef)) and x is not fn:
            loc.add(x.name)
        elif isinstance(x, ast.Import):
            for al in x.names: loc.add(al.asname or al.name.split('.')[0])
        elif isinstance(x, ast.ImportFrom):
            for al in x.names: loc.add(al.asname or al.name)
        elif isinstance(x, ast.ExceptHandler) and x.name:
            loc.add(x.name)
        elif isinstance(x, ast.comprehension):
            for t in ast.walk(x.target):
                if isinstance(t, ast.Name): loc.add(t.id)
    for x in ast.walk(fn):
        if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Load):
            if x.id not in loc:
                names.add(x.id)

def free_refs(a, b):
    names = set()
    for n in tree.body:
        if isinstance(n, ast.ClassDef):
            if not (n.lineno >= a and n.end_lineno <= b):
                # partially overlapped class: take the methods whose span lies in [a,b]
                for m in n.body:
                    if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)) and m.lineno >= a and m.end_lineno <= b:
                        walk_fn(m, names)
                    elif isinstance(m, ast.Assign) and m.lineno >= a and m.end_lineno <= b:
                        for x in ast.walk(m):
                            if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Load):
                                names.add(x.id)
                continue
            if n.name == 'PromptLoader':
                for m in n.body:
                    if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)):
                        walk_fn(m, names)
                continue
            for m in n.body:
                if isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)):
                    walk_fn(m, names)
            continue
        if not (n.lineno >= a and n.end_lineno <= b):
            continue
        if isinstance(n, (ast.FunctionDef, ast.AsyncFunctionDef)):
            walk_fn(n, names)
        else:
            for x in ast.walk(n):
                if isinstance(x, ast.Name) and isinstance(x.ctx, ast.Load):
                    names.add(x.id)
    return names

builtin = set(dir(builtins))
imported = set()
for n in tree.body:
    if isinstance(n, ast.Import):
        for al in n.names: imported.add(al.asname or al.name.split('.')[0])
    elif isinstance(n, ast.ImportFrom):
        for al in n.names: imported.add(al.asname or al.name)

deps = {}
print("\nCluster module-level dependencies (to OTHER clusters):")
for cid, a, b, what, tgt in CLUSTERS:
    refs = free_refs(a, b)
    d = {}
    for r in sorted(refs):
        c2 = cluster_of_name.get(r)
        if c2 and c2 != cid:
            d.setdefault(c2, []).append(r)
    deps[cid] = d
    print(f"{cid}: " + (", ".join(f"{k}[{','.join(v)}]" for k, v in sorted(d.items())) or "none"))

print("\nC05 refs to imported names:", sorted(n for n in free_refs(161, 571) if n in imported))
print("C05 refs to module-level names outside:", sorted(n for n in free_refs(161, 571) if n not in cluster_of_name and n not in imported and n not in builtin and n != 'self'))
for cid, a, b, what, tgt in CLUSTERS:
    r = free_refs(a, b)
    imp = sorted(n for n in r if n in imported)
    print(f"{cid} imported refs: {imp}")

# ---- patches / rebinds found by the AST scan -------------------------------
patch_hits = []
for p in sorted(pathlib.Path('tests').rglob('*.py')):
    txt = p.read_text(errors='ignore')
    if 'prompt_loader' not in txt:
        continue
    try:
        t = ast.parse(txt)
    except Exception:
        continue
    for n in ast.walk(t):
        if isinstance(n, ast.Call):
            fn = n.func
            fname = fn.attr if isinstance(fn, ast.Attribute) else (fn.id if isinstance(fn, ast.Name) else '')
            if fname in ('setattr', 'delattr', 'patch'):
                for arg in n.args:
                    if isinstance(arg, ast.Constant) and isinstance(arg.value, str) and 'prompt_loader' in arg.value:
                        patch_hits.append((str(p), n.lineno, arg.value))
print("\nPatch/rebind hits on prompt_loader names in tests:")
for h in patch_hits:
    print("  ", h)
patched_clusters = {}
for f, ln, target in patch_hits:
    sym = target.split('prompt_loader.', 1)[-1].split('.')[0]
    cid = cluster_of_name.get(sym)
    patched_clusters.setdefault(cid, []).append((f, ln, target))
print("patched by cluster:", patched_clusters)

moved = [nm for nm, *_ in cluster_names["C05"]]
print("\nC05 moved names:", moved)
print("test importers of moved names:")
for p in sorted(pathlib.Path('tests').rglob('*.py')):
    txt = p.read_text(errors='ignore')
    if 'prompt_loader' not in txt: continue
    for i, l in enumerate(txt.splitlines(), 1):
        if 'prompt_loader' in l and any(m in l for m in moved):
            print(f"  {p}:{i}: {l.strip()[:150]}")

out = []
for cid, a, b, what, tgt in CLUSTERS:
    out.append({
        "id": cid, "start": a, "end": b, "lines": b - a + 1, "what": what,
        "target": tgt,
        "names": [n for n, *_ in cluster_names[cid]],
        "deps": deps[cid], "patched": patched_clusters.get(cid, []),
    })
pathlib.Path('scratch/clusters.json').write_text(json.dumps(out, indent=1))
print("\nwrote scratch/clusters.json")

# ---- intra-class dependency graph via self.<method>() ----------------------
print("\nPromptLoader method dependencies on other clusters (self.<name>):")
pl_cls = next((n for n in tree.body if isinstance(n, ast.ClassDef) and n.name == 'PromptLoader'), None)
selfdeps = {}
if pl_cls:
    for m in pl_cls.body:
        if not isinstance(m, (ast.FunctionDef, ast.AsyncFunctionDef)):
            continue
        cid = cluster_of_name.get("PromptLoader." + m.name)
        refs = set()
        for x in ast.walk(m):
            if isinstance(x, ast.Attribute) and isinstance(x.value, ast.Name) and x.value.id == "self":
                refs.add(x.attr)
        d = {}
        for r in sorted(refs):
            c2 = cluster_of_name.get("PromptLoader." + r) or cluster_of_name.get(r)
            if c2 and c2 != cid:
                d.setdefault(c2, []).append(r)
        selfdeps["PromptLoader." + m.name] = (cid, d)
        if d:
            print(f"  {m.name} [{cid}] -> " + ", ".join(f"{k}[{','.join(v)}]" for k, v in sorted(d.items())))
# cluster-level self-dep summary
cs = {}
for meth, (cid, d) in selfdeps.items():
    for k, v in d.items():
        cs.setdefault(cid, {}).setdefault(k, set()).update(v)
print("\nCluster-level PromptLoader self-dependencies:")
for cid in sorted(cs):
    print(f"  {cid}: " + ", ".join(f"{k}[{','.join(sorted(v))}]" for k, v in sorted(cs[cid].items())))

# which clusters are leaves (no other cluster depends ON them? or they depend on nothing?)
incoming = {}
for cid, d in deps.items():
    for k in d:
        incoming.setdefault(k, set()).add(cid)
for cid, d in cs.items():
    for k in d:
        incoming.setdefault(k, set()).add(cid)
print("\nLeaf test: clusters no OTHER cluster references (incoming edges):")
allc = [c[0] for c in CLUSTERS]
reachable_from_others = set(incoming)
print("  not referenced by any other cluster:", [c for c in allc if c not in reachable_from_others])
print("\nOutgoing dependency count per cluster:")
for c in allc:
    out_n = len(deps.get(c, {})) + len(cs.get(c, {}))
    print(f"  {c}: outgoing={out_n} incoming={sorted(incoming.get(c, []))}")


# ---- tests importing a name of each cluster from prompt_loader -------------
print("\nTests importing a cluster name from prompt_loader (by cluster):")
consumer = {c[0]: [] for c in CLUSTERS}
for p in sorted(pathlib.Path('tests').rglob('*.py')):
    txt = p.read_text(errors='ignore')
    if 'prompt_loader' not in txt:
        continue
    try:
        t = ast.parse(txt)
    except Exception:
        continue
    for n in ast.walk(t):
        if isinstance(n, ast.ImportFrom) and (n.module or '').endswith('prompt_loader'):
            for al in n.names:
                cid = cluster_of_name.get(al.name)
                if cid:
                    consumer[cid].append((str(p), al.name))
for cid in consumer:
    names = sorted({nm for _, nm in consumer[cid]})
    files = sorted({f for f, _ in consumer[cid]})
    print(f"  {cid}: {len(files)} file(s), names={names}")
    for f in files:
        print(f"      {f}")
pathlib.Path('scratch/test_consumers.json').write_text(json.dumps(
    {k: sorted(set(v)) for k, v in consumer.items()}, indent=1))
