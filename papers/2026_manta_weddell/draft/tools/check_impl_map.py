#!/usr/bin/env python3
"""Check the Implementation map (si_implementation.tex; Supplementary Data SD_implementation_map.*) against the code.

    python3 tools/check_impl_map.py                   # DELFIN at origin/main
    python3 tools/check_impl_map.py --ref <commit>    # re-check at the frozen commit

What is checked
---------------
Every code name of si_implementation.tex -- \\path{...}, \\RepoFile{...} (a linked file)
or \\RepoSym{file}{...} (a symbol linked to its line; the symbol is then searched in
THAT file only, and the file must lie in the public repository: delfin/ or weddell/) --
belongs to a *unit*: one table row (rows end with \\\\) or, outside tables, one
paragraph.  The line numbers behind the links are resolved by tools/impl_map_links.py
(make links), never typed.  A name is either

* a FILE (ends in .py/.csv/.json/.tsv/.yaml/.sh/.toml or in "/"), resolved as
    delfin/...            -> DELFIN repository at --ref (read with git; nothing is
                             checked out)
    weddell/..., harness/..., bench_competitors/...
                          -> the private tree --manta (read only)
    data/, figures/, theory/, tools/
                          -> this paper repository
    anything else         -> relative to a directory \\path of the same unit, else
                             relative to delfin/ (the map's convention), else a
                             Supplementary Data file of this repository by basename
* a SYMBOL (function, class, constant, switch, field, option).  It must occur as a
  whole word in one of the files of its unit ("defined" = def NAME / class NAME /
  NAME = / "NAME" / 'NAME'; "mentioned" = any other whole-word occurrence; both
  count as found).  Symbols in a column whose header names a switch, and units
  without any file, are searched in all trees.  Switch names may be given without
  their family prefix; DELFIN_FFFREE_, DELFIN_FFREE_, DELFIN_EYE_, DELFIN_GATE_,
  DELFIN_ and LOOP_ are tried.

Per-unit annotations, in a LaTeX comment on the same line as (or inside) the row:
    % check: absent   the named switches/functions are stated NOT to be on the main
                      branch; the checker verifies that they are absent from DELFIN
    % check: dev      Weddell development branch (--manta-dev) instead of the main tree
    % covers: <key>; <key>   inventory items this unit covers (equation, table and
                      figure labels are also recognised from \\eqref/\\ref)

Coverage: the inventory is built from the paper itself: every equation, table and
figure label of manuscript.tex, theory/theory_*.tex and the other Supplementary
Notes, every \\paragraph of theory/theory_*.tex, every \\subsection* of the Methods,
every \\item \\emph{...} of si_eye.tex and si_methods.tex, the defect labels W1-W17,
the switch rows S1-S74 and the 36 forbidden terms of the landing gate (read from the
harness).  An item is covered if the map references it (\\eqref/\\ref, row label,
term name as \\path) or names it in a "% covers:" comment.

The shipped switch rows S1-S46 and S51-S72 and the master, construction, mirror and setting rows
of Supplementary Data 1 (data/supplementary/shipped_configuration.csv) are additionally checked
name by name and value by value, with one row per name/value pair, against the definition in
delfin/cli_manta.py (_CHAMPION_FLAGS, _CHAMPION_EXTRA_ENV, construction_env).

Output: a Markdown report (default tools/impl_map_report.md).  Exit code 1 if any
entry is wrong or any inventory item is uncovered.
"""
from __future__ import annotations

# Paths of the paper's working tree: PAPER_WORKSPACE (default ~/agent_workspace) and PAPER_HOME
# (default ~) replace the absolute locations of the original runs (see papers/2026_manta_weddell/README.md).
def _paper_path(rel, workspace=False):
    import os as _os
    if workspace:
        base = _os.environ.get('PAPER_WORKSPACE') or _os.path.expanduser('~/agent_workspace')
    else:
        base = _os.environ.get('PAPER_HOME') or _os.path.expanduser('~')
    return _os.path.join(base, rel)


import argparse
import csv
import ast
import datetime as _dt
import os
import re
import subprocess
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
DEF_DELFIN = _paper_path("ComPlat/DELFIN")
DEF_MANTA = _paper_path("MANTA2", workspace=True)
DEF_MANTA_DEV = _paper_path("agent_workspace_eyedev/MANTA2")

FILE_EXT = (".py", ".csv", ".json", ".tsv", ".yaml", ".yml", ".sh", ".toml", ".md", ".txt", ".tex")
PRIVATE_ROOTS = ("weddell", "harness", "bench_competitors")
PAPER_ROOTS = ("data", "figures", "theory", "tools")
SWITCH_PREFIXES = ("", "DELFIN_FFFREE_", "DELFIN_FFREE_", "DELFIN_EYE_", "DELFIN_GATE_", "DELFIN_", "LOOP_")
IDENT = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
SKIP_DIRS = {"__pycache__", ".git", "results", "trash", "pools", "queue", "assets", "img", "pilot", "scratch",
             "selection", "main", "new"}


# --------------------------------------------------------------------------- trees
class Tree:
    """A set of text files with a token index (identifier -> files)."""
    name = ""

    def _token_index(self):
        if getattr(self, "_idx", None) is None:
            idx = defaultdict(set)
            for f in self.searchable():
                for tok in set(IDENT.findall(self.read(f))):
                    idx[tok].add(f)
            self._idx = idx
        return self._idx

    def files_with_word(self, word):
        if IDENT.fullmatch(word):
            return sorted(self._token_index().get(word, ()))
        pat = re.compile(r"(?<![A-Za-z0-9_])" + re.escape(word) + r"(?![A-Za-z0-9_])")
        return sorted(f for f in self.searchable() if pat.search(self.read(f)))

    def files_with_substring(self, s):
        return sorted(f for f in self.searchable() if s in self.read(f))


class Delfin(Tree):
    """DELFIN at one git ref, read with git."""
    name = "DELFIN"

    def __init__(self, repo, ref):
        self.repo, self.ref = repo, ref
        self.sha = self._git("rev-parse", "--short=10", ref).strip()
        self.files = set(self._git("ls-tree", "-r", "--name-only", ref).split("\n")) - {""}
        self._cache = {}
        self._idx = None
        self._load_package()

    def _git(self, *args):
        r = subprocess.run(["git", "-C", self.repo, *args], capture_output=True, text=True)
        if r.returncode:
            raise SystemExit(f"git {' '.join(args)}: {r.stderr.strip()}")
        return r.stdout

    def _load_package(self):
        want = sorted(f for f in self.files if (f.startswith("delfin/") and f.endswith(".py"))
                      or f in ("pyproject.toml", "setup.cfg", "setup.py"))
        inp = "".join(f"{self.ref}:{f}\n" for f in want)
        r = subprocess.run(["git", "-C", self.repo, "cat-file", "--batch"], input=inp.encode(), capture_output=True)
        data, pos = r.stdout, 0
        for f in want:
            nl = data.index(b"\n", pos)
            hdr = data[pos:nl].split()
            pos = nl + 1
            if len(hdr) < 3 or hdr[1] == b"missing":
                continue
            size = int(hdr[2])
            self._cache[f] = data[pos:pos + size].decode("utf-8", errors="replace")
            pos += size + 1
        self._searchable = sorted(self._cache)

    def searchable(self):
        return self._searchable

    def exists(self, path):
        path = path.rstrip("/")
        return path in self.files or any(f.startswith(path + "/") for f in self.files)

    def read(self, path):
        if path not in self._cache:
            self._cache[path] = self._git("show", f"{self.ref}:{path}") if path in self.files else ""
        return self._cache[path]


class FsTree(Tree):
    """Directories on disk (read only)."""

    def __init__(self, name, root, subdirs, exts=(".py",)):
        self.name, self.root, self.subdirs, self.exts = name, root, subdirs, exts
        self._cache, self._idx, self._all = {}, None, None

    def exists(self, rel):
        return os.path.exists(os.path.join(self.root, rel.rstrip("/")))

    def read(self, rel):
        if rel not in self._cache:
            try:
                with open(os.path.join(self.root, rel), encoding="utf-8", errors="replace") as fh:
                    self._cache[rel] = fh.read()
            except OSError:
                self._cache[rel] = ""
        return self._cache[rel]

    def searchable(self):
        if self._all is None:
            out = []
            for sub in self.subdirs:
                for dp, dn, fn in os.walk(os.path.join(self.root, sub)):
                    dn[:] = [d for d in dn if d not in SKIP_DIRS and not d.startswith("archive")]
                    out += [os.path.relpath(os.path.join(dp, f), self.root) for f in fn if f.endswith(self.exts)]
            self._all = sorted(out)
        return self._all

    def find_basename(self, base):
        for sub in self.subdirs:
            for dp, dn, fn in os.walk(os.path.join(self.root, sub)):
                dn[:] = [d for d in dn if d not in SKIP_DIRS]
                if base in fn:
                    return os.path.relpath(os.path.join(dp, base), self.root)
        return None


# --------------------------------------------------------------------------- parsing
PATH_RE = re.compile(r"\\path\{([^{}]*)\}")
# code links (si_setup.tex; lines resolved by tools/impl_map_links.py):
#   \RepoFile{path}          a file or directory of the public repository (weddell/ = future path)
#   \RepoSym{path}{symbol}   a symbol linked to its line in that file -- checked in THAT file only
LINK_FILE_RE = re.compile(r"\\RepoFile\{([^{}]*)\}")
LINK_SYM_RE = re.compile(r"\\RepoSym\{([^{}]*)\}\{([^{}]*)\}")
TABLE_NOISE = ("\\toprule", "\\midrule", "\\endfirsthead", "\\endhead", "\\bottomrule", "\\endfoot")


def code_tokens(text):
    """All code names of a cell in source order: [(token, linked_file or None)].
    \\path{x} -> (x, None); \\RepoFile{f} -> (f, None); \\RepoSym{f}{s} -> (s, f)."""
    out = []
    for m in re.finditer(r"\\path\{([^{}]*)\}|\\RepoFile\{([^{}]*)\}|\\RepoSym\{([^{}]*)\}\{([^{}]*)\}", text):
        if m.group(1) is not None:
            out.append((m.group(1), None))
        elif m.group(2) is not None:
            out.append((m.group(2), None))
        else:
            out.append((m.group(4), m.group(3)))
    return out


def strip_comment(line):
    m = re.search(r"(?<!\\)%", line)
    return (line, "") if not m else (line[:m.start()], line[m.start() + 1:])


def is_file(tok):
    t = tok.strip()
    return t.endswith("/") or t.lower().endswith(FILE_EXT)


def symbol_of(tok):
    """(kind, text); kind: word | prefix | option | module | command."""
    t = tok.strip()
    if " " in t:
        return ("command", t.split()[0].strip('"'))
    if t.startswith("--"):
        return ("option", t.split("=")[0])
    if "<" in t or "*" in t:
        return ("prefix", re.split(r"[<*]", t, maxsplit=1)[0])
    if t.startswith("delfin.") and re.fullmatch(r"[A-Za-z_]\w*(\.[A-Za-z_]\w*)+", t):
        return ("module", t.replace(".", "/"))
    m = re.match(r"[A-Za-z_][\w\-]*", t)
    return ("word", m.group(0) if m else t)


def units(tex):
    """Table rows and paragraphs: dict(kind, section, header, cells, comment, lineno)."""
    section, in_tab, header = "", False, None
    buf, cbuf, start = [], [], None
    for i, raw in enumerate(tex.split("\n"), 1):
        code, com = strip_comment(raw)
        m = re.search(r"\\SIpart\{(.*)\}", code)
        if m:
            section = m.group(1)
        if "\\begin{longtable}" in code:
            if buf:
                yield dict(kind="para", section=section, header=None, cells=[" ".join(buf)],
                           comment=" ".join(cbuf), lineno=start)
            in_tab, header, buf, cbuf, start = True, None, [], [], None
            continue
        if "\\end{longtable}" in code:
            in_tab, buf, cbuf, start = False, [], [], None
            continue
        if in_tab:
            if start is None:
                start = i
            buf.append(code)
            cbuf.append(com)
            if "\\\\" not in code:
                continue
            row = " ".join(buf)
            buf, cbuf_now, cbuf, st = [], cbuf, [], start
            start = None
            if "\\caption" in row:
                continue
            for n in TABLE_NOISE:
                row = row.replace(n, " ")
            row = row.split("\\\\")[0]
            if "&" not in row:
                continue
            cells = [c.strip() for c in re.split(r"(?<!\\)&", row)]
            hdr_like = [re.sub(r"[^a-z ]", "", c.lower()).strip() for c in cells]
            if header is None or hdr_like == header:
                header = hdr_like
                continue
            yield dict(kind="row", section=section, header=header, cells=cells,
                       comment=" ".join(cbuf_now), lineno=st)
            continue
        if code.strip() == "":
            if buf:
                yield dict(kind="para", section=section, header=None, cells=[" ".join(buf)],
                           comment=" ".join(cbuf), lineno=start)
            buf, cbuf, start = [], [], None
            continue
        if start is None:
            start = i
        buf.append(code)
        cbuf.append(com)
    if buf:
        yield dict(kind="para", section=section, header=None, cells=[" ".join(buf)],
                   comment=" ".join(cbuf), lineno=start)


# --------------------------------------------------------------------------- checker
class Checker:
    def __init__(self, a):
        self.delfin = Delfin(a.delfin, a.ref)
        self.manta = FsTree("private", a.manta, PRIVATE_ROOTS)
        self.manta_dev = FsTree("private-dev", a.manta_dev, ("weddell",))
        self.paper = FsTree("paper", PAPER, PAPER_ROOTS, exts=(".py", ".csv", ".yaml"))
        # WEDDELL as it will be public: the prepared release branch (or, once pinned, its merge commit)
        wref = getattr(a, "weddell_ref", None)
        self.weddell = Delfin(a.delfin, wref) if wref else None
        if self.weddell is not None:
            self.weddell.name = "WEDDELL"
        self.results = []

    def resolve_path(self, tok, dirs, dev):
        """-> (tree, relpath) or (None, tok)."""
        t = tok.strip()
        head = t.split("/", 1)[0]
        if t == "delfin/weddell" or t.startswith("delfin/weddell/"):   # WEDDELL inside the package (like delfin/manta)
            if not dev and self.weddell is not None and self.weddell.exists(t):
                return (self.weddell, t)                                # the public tree of the release
            w = "weddell" + t[len("delfin/weddell"):]
            tree = self.manta_dev if dev else self.manta
            if tree.exists(w):
                return (tree, w)                                        # private only: not linkable
            return (self.delfin, t) if self.delfin.exists(t) else (None, t)
        if head == "delfin":
            return (self.delfin, t) if self.delfin.exists(t) else (None, t)
        if head in PRIVATE_ROOTS:
            tree = self.manta_dev if dev and head == "weddell" else self.manta
            return (tree, t) if tree.exists(t) else (None, t)
        if head in PAPER_ROOTS and self.paper.exists(t):
            return (self.paper, t)
        for d in dirs:
            r = self.resolve_path(d.rstrip("/") + "/" + t, [], dev)
            if r[0]:
                return r
        if self.delfin.exists("delfin/" + t):
            return (self.delfin, "delfin/" + t)
        if head in ("tests", "pyproject.toml") and self.delfin.exists(t):
            return (self.delfin, t)
        if "/" not in t:
            f = self.paper.find_basename(t)
            if f:
                return (self.paper, f)
        return (None, t)

    @staticmethod
    def linkable(tree, rel):
        """A code link may point to a file that is public or has a prepared public home: DELFIN at the
        pinned commit, WEDDELL on its release branch (linked once the merge commit is pinned), and the
        private code of the paper -- harness/, bench_competitors/ and this repository's data layer --
        whose links stay unprinted until its home is set (tools/impl_map_links.py).  A WEDDELL file
        that exists only in the private tree (not shipped) is not linkable."""
        if tree.name in ("DELFIN", "WEDDELL", "paper"):
            return True
        return tree.name == "private" and rel.split("/", 1)[0] in ("harness", "bench_competitors")

    @staticmethod
    def _strength(text, word):
        w = re.escape(word)
        if re.search(rf"^\s*(async\s+)?def\s+{w}\b|^\s*class\s+{w}\b|^\s*{w}\s*[:=]|[\"']{w}[\"']", text, re.M):
            return "defined"
        if re.search(rf"(?<![A-Za-z0-9_]){w}(?![A-Za-z0-9_])", text):
            return "mentioned"
        return None

    def all_trees(self, dev, scope="all"):
        if scope == "delfin":
            return [self.delfin]
        if scope == "private":
            return [self.manta] + ([self.manta_dev] if dev else [])
        return [self.delfin, self.manta] + ([self.manta_dev] if dev else [])

    @staticmethod
    def unit_scope(u, files, mode):
        """Which trees a tree search may use: the construction code for construction rows,
        the private trees for Weddell/gate rows (a switch must live where it acts)."""
        if mode in ("delfin", "private", "all"):
            return mode
        kinds = {tree.name for tree, _ in files}
        if kinds == {"DELFIN"}:
            return "delfin"
        if kinds and kinds <= {"private", "private-dev"}:
            return "private"
        if kinds:
            return "all"
        sec = u["section"].lower()
        if "weddell" in sec or "gate" in sec or "harness" in sec:
            return "private"
        if "paper" in sec or "number" in sec or "figure" in sec:
            return "all"
        return "delfin"

    def name_variants(self, kind, s, switch):
        if kind != "word":
            return [s]
        if switch or re.fullmatch(r"[A-Z][A-Z0-9_]*", s):
            return [p + s for p in SWITCH_PREFIXES]
        return [s]

    def find_in_files(self, files, kind, s, switch):
        best = (None, None)
        for tree, rel in files:
            if rel.endswith("/"):
                continue
            text = tree.read(rel)
            if kind in ("prefix", "option", "command"):
                if s in text:
                    return ("mentioned", f"{tree.name}:{rel}")
                continue
            for v in self.name_variants(kind, s, switch):
                st = self._strength(text, v)
                if st == "defined":
                    return (st, f"{tree.name}:{rel}")
                if st and not best[0]:
                    best = (st, f"{tree.name}:{rel}")
        return best

    def find_anywhere(self, kind, s, switch, dev, only=None, scope="all"):
        trees = only or self.all_trees(dev, scope)
        if kind == "module":
            for p in (s + ".py", s + "/__init__.py"):
                if self.delfin.exists(p):
                    return ("defined", "DELFIN:" + p)
            return (None, None)
        for tree in trees:
            if kind in ("prefix", "option", "command"):
                h = tree.files_with_substring(s)
            else:
                h = []
                for v in self.name_variants(kind, s, switch):
                    h = tree.files_with_word(v)
                    if h:
                        break
            if h:
                h = sorted(h, key=lambda f: (not f.startswith(("delfin/", "weddell/")), f))
                return ("mentioned", f"{tree.name}:{h[0]}")
        return (None, None)

    def check_unit(self, u):
        m = re.search(r"check:\s*(\w+)", u["comment"])
        mode = m.group(1) if m else ""
        dev = mode == "dev"
        toks = [(ci, p, lf) for ci, cell in enumerate(u["cells"]) for p, lf in code_tokens(cell)]
        if not toks:
            return
        linked = [t for ci, cell in enumerate(u["cells"]) for t in LINK_FILE_RE.findall(cell)] + \
                 [lf for _, _, lf in toks if lf]
        if linked and mode in ("dev", "absent"):
            self.results.append(dict(unit=u, token=linked[0], type="file", ok=False, where="-",
                                     status=f"LINK IN A ROW MARKED check: {mode}"))
        dirs = [t for _, t, lf in toks if lf is None and t.strip().endswith("/")]
        files = []
        for ci, t, lf in toks:
            if lf is not None or not is_file(t):
                continue
            tree, rel = self.resolve_path(t, dirs, dev)
            if tree is not None:
                files.append((tree, rel))
                self.results.append(dict(unit=u, token=t, type="file", ok=True, status="file OK",
                                         where=f"{tree.name}:{rel}"))
                if t in linked and not self.linkable(tree, rel):
                    self.results.append(dict(unit=u, token=t, type="file", ok=False, where=f"{tree.name}:{rel}",
                                             status="LINK OUTSIDE THE PUBLIC REPOSITORY (use \\path)"))
            elif mode == "absent":
                self.results.append(dict(unit=u, token=t, type="file", ok=True,
                                         status="absent (as stated)", where="-"))
            else:
                self.results.append(dict(unit=u, token=t, type="file", ok=False, status="MISSING FILE", where="-"))
        scope = self.unit_scope(u, files, mode)
        for ci, t, lf in toks:
            if lf is not None:                      # \RepoSym{file}{symbol}: the symbol must be in THAT file
                kind, s = symbol_of(t)
                tree, rel = self.resolve_path(lf, dirs, dev)
                st = self._strength(tree.read(rel), s) if tree is not None and kind == "word" else \
                    ("mentioned" if tree is not None and s in tree.read(rel) else None)
                if not st and tree is not None and kind == "word":   # switch written without its family prefix
                    for v in self.name_variants(kind, s, True)[1:]:
                        st = self._strength(tree.read(rel), v)
                        if st:
                            break
                if not st and tree is self.delfin and rel == "delfin/cli_manta.py" \
                        and t in self.champion_definition()[0]:
                    st = "defined (shipped configuration)"   # DELFIN_FFFREE_<entry of _CHAMPION_FLAGS>
                if tree is None:
                    status, ok = "MISSING FILE (linked)", False
                elif not self.linkable(tree, rel):
                    status, ok = "LINK OUTSIDE THE PUBLIC REPOSITORY (use \\path)", False
                elif st:
                    status, ok = st + ", linked", True
                else:
                    status, ok = "MISSING SYMBOL in linked file", False
                self.results.append(dict(unit=u, token=t, type="symbol", ok=ok, status=status,
                                         where=f"{tree.name}:{rel}" if tree is not None else "-"))
                continue
            if is_file(t):
                continue
            kind, s = symbol_of(t)
            hdr = u["header"][ci] if u["header"] and ci < len(u["header"]) else ""
            switch = "switch" in hdr or hdr == "name"
            if mode == "absent":
                st, where = self.find_anywhere(kind, s, switch, False, only=[self.delfin])
                self.results.append(dict(unit=u, token=t, type="symbol", ok=st is None, where=where or "-",
                                         status="absent (as stated)" if st is None
                                         else "PRESENT ON MAIN although stated absent"))
                continue
            if files and not switch and kind != "module":
                st, where = self.find_in_files(files, kind, s, switch)
                if st:
                    self.results.append(dict(unit=u, token=t, type="symbol", ok=True, status=st, where=where))
                    continue
                st2, where2 = self.find_anywhere(kind, s, switch, dev)
                self.results.append(dict(unit=u, token=t, type="symbol", ok=False, where=where2 or "-",
                                         status="MISSING SYMBOL in named file" if st2 else "MISSING SYMBOL"))
                continue
            st, where = self.find_anywhere(kind, s, switch, dev, scope=scope)
            if not st and not dev:
                st_d, where_d = self.find_anywhere(kind, s, switch, True, only=[self.manta_dev])
                if st_d:
                    self.results.append(dict(unit=u, token=t, type="symbol", ok=False, where=where_d,
                                             status="ONLY ON DEVELOPMENT BRANCH (row lacks % check: dev)"))
                    continue
            self.results.append(dict(unit=u, token=t, type="symbol", ok=bool(st), where=where or "-",
                                     status=(st + ", tree search") if st else "MISSING SYMBOL"))

    def champion_definition(self):
        """The shipped configuration as {name: value}, read from delfin/cli_manta.py at the pinned commit:
        the master switches set in construction_env, DELFIN_FFFREE_<f> = "1" for every entry f of
        _CHAMPION_FLAGS, and the key/value pairs of _CHAMPION_EXTRA_ENV.  Returns (definition, origin of
        each name, number of _CHAMPION_FLAGS entries, number of _CHAMPION_EXTRA_ENV entries)."""
        if getattr(self, "_champ_cache", None) is not None:
            return self._champ_cache
        src = self.delfin.read("delfin/cli_manta.py")
        tree = ast.parse(src)
        flags, extra, master = [], {}, {}
        not_config = ("DELFIN_GFNFF_CHARGE", "DELFIN_FFFREE_GFNFF_RANK", "DELFIN_CONF_RANK_METHOD")  # --rank options
        for node in ast.walk(tree):
            if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
                if node.targets[0].id == "_CHAMPION_FLAGS" and isinstance(node.value, ast.Tuple):
                    flags = [e.value for e in node.value.elts if isinstance(e, ast.Constant) and isinstance(e.value, str)]
                elif node.targets[0].id == "_CHAMPION_EXTRA_ENV" and isinstance(node.value, ast.Dict):
                    extra = {k.value: v.value for k, v in zip(node.value.keys, node.value.values)
                             if isinstance(k, ast.Constant) and isinstance(v, ast.Constant)}
            if isinstance(node, ast.FunctionDef) and node.name == "construction_env":
                for st in ast.walk(node):
                    tg = st.targets[0] if isinstance(st, ast.Assign) else None
                    if isinstance(tg, ast.Subscript) and isinstance(tg.value, ast.Name) and tg.value.id == "env" \
                            and isinstance(tg.slice, ast.Constant) and isinstance(st.value, ast.Constant) \
                            and tg.slice.value not in not_config:
                        master[tg.slice.value] = str(st.value.value)
        D, origin = {}, {}
        for k, v in master.items():
            D[k], origin[k] = v, "construction_env"
        for f in flags:
            D["DELFIN_FFFREE_" + f], origin["DELFIN_FFFREE_" + f] = "1", "_CHAMPION_FLAGS"
        for k, v in extra.items():
            D[k], origin[k] = str(v), "_CHAMPION_EXTRA_ENV"
        self._champ_cache = (D, origin, len(flags), len(extra))
        return self._champ_cache

    def check_champion(self, ulist, csv_path):
        """Rows S1-S46 and S51-S72 of the map and the master/construction/mirror/setting rows of
        Supplementary Data 1 against the definition: each row's name must be a key of the definition with
        the same value, and the set of row names must equal the set of keys (no key without a row, no row
        twice).  Returns (list of (source, row, name, problem or None), n_flags, n_extra, n_keys)."""
        D, origin, n_flags, n_extra = self.champion_definition()
        out = []

        def _row_against_definition(src, label, nm, val, seen):
            if nm not in D:
                prob = "not in the definition"
            elif val != D[nm]:
                prob = f"value {val!r}, definition {D[nm]!r} ({origin[nm]})"
            elif nm in seen:
                prob = "row twice"
            else:
                prob = None
            seen.add(nm)
            out.append((src, label, nm, prob))

        seen = set()
        for u in ulist:
            if u["kind"] != "row" or not re.fullmatch(r"S\d+", u["cells"][0]):
                continue
            n = int(u["cells"][0][1:])
            if not (1 <= n <= 46 or 51 <= n <= 72):
                continue
            names = [t for t, _ in code_tokens(u["cells"][1])] if len(u["cells"]) > 1 else []
            val = re.sub(r"\\path\{([^}]*)\}", r"\1", u["cells"][2]).strip() if len(u["cells"]) > 2 else ""
            _row_against_definition("map", u["cells"][0], names[0] if names else "", val, seen)
        for k in sorted(set(D) - seen):
            out.append(("map", "-", k, f"no row ({origin[k]})"))
        seen = set()
        if not os.path.exists(csv_path):
            out.append(("Supplementary Data 1", "-", csv_path, "file missing"))
        else:
            with open(csv_path, encoding="utf-8") as fh:
                for r in csv.DictReader(fh):
                    if r["category"] in ("master", "construction", "mirror", "setting"):
                        _row_against_definition("Supplementary Data 1", r["id"], r["name"], r["value"], seen)
            for k in sorted(set(D) - seen):
                out.append(("Supplementary Data 1", "-", k, f"no row ({origin[k]})"))
        return out, n_flags, n_extra, len(D)


# --------------------------------------------------------------------------- inventory
def read_text(p):
    with open(p, encoding="utf-8") as fh:
        return fh.read()


def uncommented(p):
    return "\n".join(strip_comment(l)[0] for l in read_text(p).split("\n"))


def paper_inventory(manta_root):
    items = []
    srcs = ["manuscript.tex"]
    srcs += sorted("theory/" + f for f in os.listdir(os.path.join(PAPER, "theory"))
                   if f.startswith("theory_") and f.endswith(".tex") and "preview" not in f)
    srcs += sorted(f for f in os.listdir(PAPER) if f.lower().startswith("si_") and f.endswith(".tex")
                   and f not in ("si_implementation.tex", "si_setup.tex", "si_main.tex", "si_preview.tex"))
    for s in srcs:
        txt = uncommented(os.path.join(PAPER, s))
        for lab in re.findall(r"\\label\{((?:eq|m|tab|fig):[^}]*)\}", txt):
            items.append(({"eq": "equation", "m": "equation", "tab": "table", "fig": "figure"}[lab.split(":")[0]], lab, s))
        if s.startswith("theory/"):
            for t in re.findall(r"\\paragraph\{([^}]*)\}", txt):
                items.append(("mechanism", t.strip().rstrip("."), s))
        if s == "manuscript.tex":
            meth = txt.split("\\section{Methods}", 1)[-1].split("\\section*{Figures}", 1)[0]
            for t in re.findall(r"\\subsection\*\{([^}]*)\}", meth):
                items.append(("mechanism", t.strip(), "manuscript.tex (Methods)"))
        if s in ("si_eye.tex", "si_methods.tex"):
            for t in re.findall(r"\\item\s+\\emph\{((?:[^{}]|\{[^{}]*\})*)\}", txt):
                items.append(("mechanism", t.strip().rstrip("."), s))
    items += [("defect", f"W{w}", "theory/theory_eye_gate.tex") for w in range(1, 18)]
    items += [("switch row", f"S{n}", "si_methods.tex") for n in range(1, 75)]
    try:
        tr = ast.parse(read_text(os.path.join(manta_root, "harness", "loop.py")))
        for node in tr.body:
            if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) and \
                    node.targets[0].id in ("_LG_FORBID_TERMS", "_LG_FORBID_LOSS_TERMS"):
                items += [("gate term", c.value, "harness/loop.py") for c in ast.walk(node.value)
                          if isinstance(c, ast.Constant) and isinstance(c.value, str)]
    except (OSError, SyntaxError):
        items.append(("gate term", "<harness/loop.py unreadable>", "harness/loop.py"))
    seen, out = set(), []
    for it in items:
        if (it[0], it[1]) not in seen:
            seen.add((it[0], it[1]))
            out.append(it)
    return out


def norm_key(s):
    s = re.sub(r"\\cite\w*\{[^}]*\}", " ", s)
    s = re.sub(r"\\[a-zA-Z]+\*?", " ", s)
    s = re.sub(r"[^a-z0-9]+", " ", s.lower())
    return " ".join(s.split())


def map_coverage(items, map_tex):
    refs = set(re.findall(r"\\(?:(?:eq|auto)?ref|ImplEq)\{([^}]*)\}", map_tex))
    lines = [strip_comment(l) for l in map_tex.split("\n")]
    covers = set()
    for _, com in lines:
        m = re.search(r"covers:\s*(.*)", com)
        if m:
            covers |= {norm_key(k) for k in m.group(1).split(";") if k.strip()}
    code = "\n".join(c for c, _ in lines)
    paths = {t for t, _ in code_tokens(code)}
    rowlabels = set(re.findall(r"^\s*([SW]\d+)(?=[\s$&])", code, re.M))
    res = []
    for kind, key, where in items:
        if kind in ("equation", "table", "figure"):
            ok = key in refs or norm_key(key) in covers
        elif kind == "mechanism":
            ok = norm_key(key) in covers
        elif kind in ("defect", "switch row"):
            ok = key in rowlabels
        else:
            ok = key in paths
        res.append((kind, key, where, ok))
    return res


# --------------------------------------------------------------------------- report
def run_check():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ref", default="origin/main", help="DELFIN git ref (default origin/main; the freeze commit later)")
    ap.add_argument("--delfin", default=DEF_DELFIN, help="DELFIN repository")
    ap.add_argument("--manta", default=DEF_MANTA, help="private tree with weddell/, harness/ (read only)")
    ap.add_argument("--manta-dev", default=DEF_MANTA_DEV, help="Weddell development tree (rows marked % check: dev)")
    ap.add_argument("--weddell-ref", default=None,
                    help="DELFIN ref holding WEDDELL as released (merge commit, or the prepared release branch)")
    ap.add_argument("--map", default=os.path.join(PAPER, "si_implementation.tex"))
    ap.add_argument("--out", default=os.path.join(HERE, "impl_map_report.md"))
    a = ap.parse_args()

    tex = read_text(a.map)
    ch = Checker(a)
    ulist = list(units(tex))
    for u in ulist:
        ch.check_unit(u)
    champ, n_flags, n_extra, n_keys = ch.check_champion(
        ulist, os.path.join(PAPER, "data", "supplementary", "shipped_configuration.csv"))
    cov = map_coverage(paper_inventory(a.manta), tex)

    R = ch.results
    bad = [r for r in R if not r["ok"]]
    miss_file = [r for r in bad if r["status"] == "MISSING FILE"]
    miss_sym = [r for r in bad if r["status"].startswith("MISSING SYMBOL")]
    other = [r for r in bad if r not in miss_file and r not in miss_sym]
    champ_bad = [c for c in champ if c[3]]
    n_map = sum(1 for c in champ if c[0] == "map" and c[1] != "-")
    n_csv = sum(1 for c in champ if c[0] != "map" and c[1] != "-")
    unc = [c for c in cov if not c[3]]
    n_units = len({r["unit"]["lineno"] for r in R})

    L = ["# Implementation map check\n",
         f"Generated {_dt.datetime.now().strftime('%Y-%m-%d %H:%M')} by `tools/check_impl_map.py`.\n",
         f"- map: `{os.path.relpath(a.map, PAPER)}` ({n_units} rows/paragraphs with code names)",
         f"- DELFIN: `{a.delfin}` at `{a.ref}` = `{ch.delfin.sha}`",
         f"- private trees (read only): `{a.manta}` (weddell/, harness/, bench_competitors/), "
         f"`{a.manta_dev}` (Weddell development branch, rows marked `% check: dev`)\n",
         "## Entries\n", "| | count |", "|---|---:|",
         f"| `\\path` entries checked | {len(R)} |",
         f"| OK | {len(R) - len(bad)} |",
         f"| — files found | {sum(1 for r in R if r['ok'] and r['status'] == 'file OK')} |",
         f"| — symbols defined in the named file (def/class/assignment/string) | {sum(1 for r in R if r['ok'] and r['status'] == 'defined')} |",
         f"| — symbols mentioned in the named file | {sum(1 for r in R if r['ok'] and r['status'] == 'mentioned')} |",
         f"| — symbols linked to their line (`\\RepoSym`, checked in the linked file; lines: `tools/impl_map_links.py`) | {sum(1 for r in R if r['ok'] and r['status'].endswith(', linked'))} |",
         f"| — switches/symbols found by tree search (switch columns, rows without file) | {sum(1 for r in R if r['ok'] and r['status'].endswith('tree search'))} |",
         f"| — stated absent from the main branch and absent | {sum(1 for r in R if r['ok'] and r['status'].startswith('absent'))} |",
         f"| missing file | {len(miss_file)} |",
         f"| missing symbol | {len(miss_sym)} |",
         f"| other (development branch only; present although stated absent) | {len(other)} |",
         f"| shipped configuration in `delfin/cli_manta.py` (master switches, `_CHAMPION_FLAGS` {n_flags}, `_CHAMPION_EXTRA_ENV` {n_extra}) | {n_keys} name/value pairs |",
         f"| map rows S1–S46, S51–S72 and Supplementary Data 1 rows against it (name, value, one row per pair) | {n_map} map rows, {n_csv} Supplementary Data 1 rows, {len(champ_bad)} problems |",
         ""]
    if bad:
        L += ["### Wrong entries\n", "| line | entry | status | found at |", "|---:|---|---|---|"]
        L += [f"| {r['unit']['lineno']} | `{r['token']}` | {r['status']} | `{r['where']}` |" for r in bad]
        L.append("")
    if champ_bad:
        L += ["### Shipped configuration: rows that do not match the definition\n"]
        L += [f"- {c[0]} {c[1]} `{c[2]}`: {c[3]}" for c in champ_bad]
        L.append("")
    L += ["## Coverage of the paper's inventory\n", "| kind | items | covered |", "|---|---:|---:|"]
    by = defaultdict(lambda: [0, 0])
    for kind, _, _, ok in cov:
        by[kind][0] += 1
        by[kind][1] += ok
    for k in ("equation", "mechanism", "table", "figure", "defect", "switch row", "gate term"):
        if k in by:
            L.append(f"| {k} | {by[k][0]} | {by[k][1]} |")
    L += [f"| **total** | {len(cov)} | {sum(c[3] for c in cov)} |", ""]
    if unc:
        L += ["### Items without a map entry\n", "| kind | item | source |", "|---|---|---|"]
        L += [f"| {k} | {key} | {w} |" for k, key, w, _ in unc]
        L.append("")
    else:
        L.append("Every inventory item has a map entry.\n")
    L += ["## All entries\n", "| line | entry | status | resolved / found at |", "|---:|---|---|---|"]
    L += [f"| {r['unit']['lineno']} | `{r['token']}` | {r['status']} | `{r['where']}` |" for r in R]
    L.append("")
    with open(a.out, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L))
    print(f"entries {len(R)}: OK {len(R) - len(bad)}, missing file {len(miss_file)}, missing symbol {len(miss_sym)}, "
          f"other {len(other)}; shipped configuration {n_keys} pairs: {n_map} map rows, {n_csv} Supplementary Data 1 rows, "
          f"{len(champ_bad)} problems; "
          f"inventory {len(cov)}, uncovered {len(unc)} -> {a.out}")
    flag = pending_links(tex)
    if flag:
        print("check-impl-map: FLAGGED " + flag)
        with open(a.out, "a", encoding="utf-8") as fh:
            fh.write("\n## FLAGGED: links not yet printed\n\n" + flag + "\n")
    return 1 if (bad or champ_bad or unc) else 0


def pending_links(map_tex):
    """Code names that print without a link: release entries while \\WeddellCommit is unset,
    paper-code placeholders (target 'pending'), and file names of the map still written as \\path."""
    try:
        repo = read_text(os.path.join(PAPER, "data", "repo.tex"))
        lines = read_text(os.path.join(PAPER, "data", "impl_map_lines.tex"))
    except OSError:
        return "data/repo.tex or data/impl_map_lines.tex missing (run make links)"
    m = re.search(r"\\WeddellCommitSet\{([0-9a-f]*)\}", repo)
    wset = bool(m and m.group(1))
    ents = re.findall(r"\\ImplFile\{([^{}]*)\}\{[^{}]*\}\{([^{}]*)\}\{([^{}]*)\}", lines)
    wait = [p for _, p, t in ents if t == "weddell" and not wset]
    hold = [p for _, p, t in ents if t == "pending"]
    # code files still written as \path, outside rows that state the code is not public
    # (% check: dev / absent); data files (.csv, .json, ...) are in Zenodo and stay \path
    plain = sorted({t for u in units(map_tex) if not re.search(r"check:\s*(dev|absent)", u["comment"])
                    for c in u["cells"] for t, lf in code_tokens(c)
                    if lf is None and t.endswith((".py", ".sh")) and f"\\path{{{t}}}" in c})
    out = []
    if wait:
        out.append(f"{len(wait)} files (WEDDELL and paper code) wait for the release merge commit: "
                   "make links WEDDELL_COMMIT=<merge sha> && make all")
    if hold:
        out.append(f"{len(hold)} paper-code PLACEHOLDERS not yet in the release: " + ", ".join(hold))
    if plain:
        out.append(f"{len(plain)} file names still written as \\path (no link entry): " + ", ".join(plain))
    return "; ".join(out)


if __name__ == "__main__":
    sys.exit(run_check())
