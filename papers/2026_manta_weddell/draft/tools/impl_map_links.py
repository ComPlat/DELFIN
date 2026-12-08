#!/usr/bin/env python3
"""impl_map_links.py -- resolve every code link of the paper (make links).

    python3 tools/impl_map_links.py                          # everything pinned in data/repo.tex
    python3 tools/impl_map_links.py --commit <hash|ref>      # pin a new MANTA/DELFIN commit (code freeze)
    python3 tools/impl_map_links.py --weddell-commit <sha>   # release merged: pin its merge commit (once)
    python3 tools/impl_map_links.py --weddell-commit none    # back to "not yet public" (names unlinked)
    python3 tools/impl_map_links.py --verify 10              # + curl 10 random links from GitHub raw
    python3 tools/impl_map_links.py --pdf manuscript.pdf     # + compare with the URIs in the PDF

Every \\RepoFile{path} and \\RepoSym{path}{symbol} of the printed paper (manuscript.tex,
figures_main.tex, the si_*.tex notes, SI_reproducibility.tex and theory/theory_*.tex; the
Implementation map si_implementation.tex, also exported as Supplementary Data, holds almost all of
them) is a code location.  Each
belongs to one CLASS, chosen from the printed path:

    delfin    delfin/..., tests/..., pyproject.toml, bare names relative to delfin/
              -> public ComPlat/DELFIN at the frozen MANTA commit \\RepoCommit
    weddell   delfin/weddell/...
    harness   harness/...                 (private today: agent_workspace/MANTA2/harness)
    analysis  bench_competitors/...       (private today: agent_workspace/MANTA2/bench_competitors)
    paper     data/, figures/, theory/, tools/ and Supplementary Data files by basename
              (private today: this draft repository)

WEDDELL and the paper code (harness, analysis, paper) become public on preprint day in ONE
squash merge of the prepared release branch into ComPlat/DELFIN: WEDDELL at delfin/weddell/,
the paper code under <paper dir>/<printed path> (default paper/, pinned in data/repo.tex).
All of them link to that merge commit, \\WeddellCommit, which is unknown until the merge.
Until then they are resolved against the prepared branch (git show <branch>:path in the
local DELFIN checkout; the squash merge keeps the tree, so the lines stay valid) and printed
WITHOUT a link.  A paper-code file not yet on the branch is a PLACEHOLDER: its line is read
from the private source (harness/analysis at the pinned agent_workspace commit, paper at the
working tree) and it stays unlinked even after the merge until the file is on the merge commit.
tools/paper_code_manifest.tsv lists every cited paper-code file with its source and git blob,
for the release agent to copy byte-identically.

After the merge, ONE command:   make links WEDDELL_COMMIT=<merge sha> && make all

Generated (never edit): data/repo.tex (all pins: the ONE place), data/impl_map_lines.tex
(\\ImplFile{printed}{blob|tree}{published path}{target}, \\ImplLine{printed}{symbol}{line};
target = '' delfin, 'weddell' = linked at \\WeddellCommit, 'pending' = never linked) and
tools/paper_code_manifest.tsv.  Line numbers are never typed.  A symbol's line is the first
of: def/class line, assignment, quoted string, any whole-word occurrence (switch names also
with their family prefixes); a switch of the shipped configuration linked in
delfin/cli_manta.py resolves to its entry in construction_env / _CHAMPION_FLAGS /
_CHAMPION_EXTRA_ENV.  \\RepoCommitRef{<hash prefix>} must be a prefix of the pinned commit.

Fails (exit 1) when a path or symbol is not found, a link sits in a row marked
% check: dev / absent, or a cited paper file is not tracked by git.  FLAGGED, not a failure
(report and stdout; --strict makes it fail): links unprinted while \\WeddellCommit is unset,
and paper-code placeholders.

Report: tools/impl_map_links_report.md; the post-merge command is at its top.
Standard library only; needs git and, for --verify, curl.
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
import ast
import datetime as _dt
import glob
import os
import random
import re
import subprocess
import sys
import zlib

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
sys.path.insert(0, HERE)
import check_impl_map as cim  # noqa: E402  (trees, token parsing, unit annotations)

REPO_URL = "https://github.com/ComPlat/DELFIN"
RAW_URL = "https://raw.githubusercontent.com/ComPlat/DELFIN"
PUBLIC_REF = "origin/main"
REPO_TEX = os.path.join(PAPER, "data", "repo.tex")
LINES_TEX = os.path.join(PAPER, "data", "impl_map_lines.tex")
REPORT = os.path.join(HERE, "impl_map_links_report.md")
MANIFEST = os.path.join(HERE, "paper_code_manifest.tsv")
MAP = os.path.join(PAPER, "si_implementation.tex")   # the full map (printed, Note 14; also Supplementary Data 3)
WEDDELL_REPO = "delfin/weddell"                       # public path of WEDDELL (inside the package)
WEDDELL_BRANCH = "release/weddell-public-2026-11-24"   # prepared release branch (local DELFIN checkout)
PAPER_DIR = "paper"                                    # public folder of the paper code (same release)
AGENT_WS = _paper_path("", workspace=True)          # private repository of harness and evaluation code
MANTA_IN_WS = "MANTA2"                                 # MANTA2/ inside it
CODE_CLASSES = ("harness", "analysis", "paper")        # the paper code
# Layout of the paper code in the release (paper/README.md of the release branch, 24.11.2026):
# printed folder -> folder below <paper dir>/.  A file not found there is looked up by its unique
# basename below <paper dir>/ (flagged "basename match: confirm"), else it is a PLACEHOLDER.
PAPER_LAYOUT = (("harness/", "harness/"), ("bench_competitors/", "tool_runners/cluster/"),
                ("data/", "draft/data/"), ("figures/", "draft/figures/"), ("tools/", "draft/tools/"),
                ("theory/", "draft/theory/"))
CODE_EXT = (".py", ".sh", ".slurm")                    # only code goes to the release; data is in Zenodo

FILE_RE = re.compile(r"\\RepoFile\{([^{}]*)\}")
SYM_RE = re.compile(r"\\RepoSym\{([^{}]*)\}\{([^{}]*)\}")
CREF_RE = re.compile(r"\\RepoCommitRef\{([0-9a-f]*)\}")
COMMIT_RE = re.compile(r"\\RepoCommitSet\{([0-9a-f]{40})\}")
WCOMMIT_RE = re.compile(r"\\WeddellCommitSet\{([0-9a-f]{40}|)\}\{[0-9a-f]*\}\{([0-9a-f]{40}|)\}\{([^{}]*)\}")
PDIR_RE = re.compile(r"\\PaperCodeSet\{([^{}]*)\}")
SRC_RE = re.compile(r"\\CodeSourceSet\{agent_workspace\}\{([0-9a-f]{40})\}")


def printed_sources():
    """The .tex files that are printed: the map first, then the rest of the paper."""
    fs = [MAP, os.path.join(PAPER, "manuscript.tex"), os.path.join(PAPER, "figures_main.tex"),
          os.path.join(PAPER, "SI_reproducibility.tex")]
    fs += sorted(f for f in glob.glob(os.path.join(PAPER, "si_*.tex"))
                 if os.path.basename(f) not in ("si_implementation.tex", "si_setup.tex", "si_preview.tex"))
    fs += sorted(glob.glob(os.path.join(PAPER, "theory", "theory_*.tex")))
    return [f for f in fs if os.path.exists(f) and "preview" not in os.path.basename(f)]


def git(repo, *args, check=True):
    r = subprocess.run(["git", "-C", repo, *args], capture_output=True, text=True)
    if check and r.returncode:
        raise SystemExit(f"git -C {repo} {' '.join(args)}: {r.stderr.strip()}")
    return r.stdout if not r.returncode else None


# --------------------------------------------------------------------------- sources
class GitSource:
    """One commit of a git repository, read with git show (nothing is checked out).
    prefix = folder inside the repository that the printed/published paths are relative to."""

    def __init__(self, repo, commit, prefix=""):
        self.repo, self.commit, self.prefix = repo, commit, prefix
        self.files = set((git(repo, "ls-tree", "-r", "--name-only", commit) or "").split("\n")) - {""}
        self._cache = {}

    def is_dir(self, p):
        p = (self.prefix + p).rstrip("/")
        return any(f.startswith(p + "/") for f in self.files)

    def read(self, p):
        q = self.prefix + p
        if q not in self._cache:
            self._cache[q] = git(self.repo, "show", f"{self.commit}:{q}") if q in self.files else None
        return self._cache[q]

    def blob(self, p):
        return (git(self.repo, "rev-parse", f"{self.commit}:{self.prefix + p}", check=False) or "").strip()

    def where(self, p):
        return f"{os.path.basename(self.repo)}@{self.commit[:10]}:{self.prefix + p}"


class PaperSource:
    """This repository's working tree (the tex and its data layer are committed together)."""

    def __init__(self):
        self.tracked = set((git(PAPER, "ls-files") or "").split("\n")) - {""}
        self.untracked = []

    def is_dir(self, p):
        return os.path.isdir(os.path.join(PAPER, p.rstrip("/")))

    def read(self, p):
        try:
            with open(os.path.join(PAPER, p), encoding="utf-8", errors="replace") as fh:
                text = fh.read()
        except (OSError, IsADirectoryError):
            return None
        if p not in self.tracked and p not in self.untracked:
            self.untracked.append(p)
        return text

    def blob(self, p):
        return (git(PAPER, "hash-object", p, check=False) or "").strip()

    def where(self, p):
        return f"draft_SMILES2xyz:{p}"

    def find_basename(self, base):
        hits = sorted(f for f in self.tracked if os.path.basename(f) == base
                      and f.split("/", 1)[0] in cim.PAPER_ROOTS)
        return hits[0] if len(hits) == 1 else None


# --------------------------------------------------------------------------- resolution
def code_class_of(printed):
    """printed path -> (class, path within the class) ; bare names -> (None, printed)."""
    p = printed.strip()
    head = p.split("/", 1)[0]
    if p.rstrip("/") == WEDDELL_REPO or p.startswith(WEDDELL_REPO + "/"):
        return "weddell", p
    if head == "weddell":                                  # old convention weddell/... = delfin/weddell/...
        return "weddell", WEDDELL_REPO + p[len("weddell"):]
    if head in ("delfin", "tests") or p == "pyproject.toml":
        return "delfin", p
    if head == "harness":
        return "harness", p
    if head == "bench_competitors":
        return "analysis", p
    if head in cim.PAPER_ROOTS and "/" in p:
        return "paper", p
    return None, p


def config_lines(text):
    """Lines of the shipped configuration in delfin/cli_manta.py: {full switch name: line}."""
    out = {}
    tree = ast.parse(text)
    for node in ast.walk(tree):
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name):
            nm = node.targets[0].id
            if nm == "_CHAMPION_FLAGS" and isinstance(node.value, ast.Tuple):
                for e in node.value.elts:
                    if isinstance(e, ast.Constant) and isinstance(e.value, str):
                        out.setdefault("DELFIN_FFFREE_" + e.value, e.lineno)
            elif nm == "_CHAMPION_EXTRA_ENV" and isinstance(node.value, ast.Dict):
                for k in node.value.keys:
                    if isinstance(k, ast.Constant) and isinstance(k.value, str):
                        out.setdefault(k.value, k.lineno)
        if isinstance(node, ast.FunctionDef) and node.name == "construction_env":
            for st in ast.walk(node):
                tg = st.targets[0] if isinstance(st, ast.Assign) else None
                if isinstance(tg, ast.Subscript) and isinstance(tg.value, ast.Name) and tg.value.id == "env" \
                        and isinstance(tg.slice, ast.Constant) and isinstance(tg.slice.value, str):
                    out.setdefault(tg.slice.value, st.lineno)
    return out


def gate_term_lines(text):
    """Lines of the landing-gate terms in harness/loop.py: {term: line of its entry in the term lists}."""
    out = {}
    for node in ast.parse(text).body:
        if isinstance(node, ast.Assign) and isinstance(node.targets[0], ast.Name) and \
                node.targets[0].id in ("_LG_FORBID_TERMS", "_LG_FORBID_LOSS_TERMS", "_LG_HIST_FORBID_TERMS"):
            for c in ast.walk(node.value):
                if isinstance(c, ast.Constant) and isinstance(c.value, str):
                    out.setdefault(c.value, c.lineno)
    return out


def symbol_line(text, tok, cfg=None):
    """-> (line number, how) or (None, None)."""
    if cfg:
        for v in [tok] + [p + tok for p in cim.SWITCH_PREFIXES if p]:
            if v in cfg:
                return cfg[v], "configuration entry"
    kind, s = cim.symbol_of(tok)
    if kind in ("prefix", "option", "command"):
        i = text.find(s)
        return (text.count("\n", 0, i) + 1, "substring") if i >= 0 else (None, None)
    if kind == "word" and re.fullmatch(r"[A-Z][A-Z0-9_]*", s):
        # a switch written without its family prefix: its read site is the quoted full name, unless
        # the name itself is defined (def/class/assignment) in the file
        w = re.escape(s)
        if not re.search(rf"^[ \t]*(?:(?:async[ \t]+)?def[ \t]+{w}\b|class[ \t]+{w}\b|{w}[ \t]*[:=])", text, re.M):
            for p in cim.SWITCH_PREFIXES:
                if p:
                    m = re.search(rf"[\"']{re.escape(p + s)}[\"']", text)
                    if m:
                        return text.count("\n", 0, m.start()) + 1, "read site"
    variants = cim.Checker.name_variants(None, kind, s, False)
    for v in variants:
        w = re.escape(v)
        for pat, how in ((rf"^[ \t]*(?:async[ \t]+)?def[ \t]+{w}\b", "def"),
                         (rf"^[ \t]*class[ \t]+{w}\b", "class"),
                         (rf"^[ \t]*{w}[ \t]*[:=]", "assignment"),
                         (rf"[\"']{w}[\"']", "string"),
                         (rf"(?<![A-Za-z0-9_]){w}(?![A-Za-z0-9_])", "mention")):
            m = re.search(pat, text, re.M)
            if m:
                return text.count("\n", 0, m.start()) + 1, how
    return None, None


def unit_modes(tex):
    """line -> (mode 'dev' | 'absent' | '', directory links of the row/paragraph) for the map."""
    us = list(cim.units(tex))
    n = tex.count("\n") + 2
    modes = {}
    for i, u in enumerate(us):
        end = us[i + 1]["lineno"] - 1 if i + 1 < len(us) else n
        m = re.search(r"check:\s*(\w+)", u["comment"])
        dirs = [d for c in u["cells"] for d in FILE_RE.findall(c) if d.endswith("/")]
        for ln in range(u["lineno"], end + 1):
            modes[ln] = (m.group(1) if m else "", dirs)
    return modes


def collect_links(tex):
    """-> files [(line, printed)], symbols [(line, printed, symbol)], commit refs [(line, hash)]."""
    files, syms, crefs = [], [], []
    for i, raw in enumerate(tex.split("\n"), 1):
        code, _ = cim.strip_comment(raw)
        files += [(i, p) for p in FILE_RE.findall(code)]
        syms += [(i, p, s) for p, s in SYM_RE.findall(code)]
        crefs += [(i, h) for h in CREF_RE.findall(code)]
    return files, syms, crefs


def pinned():
    """-> dict of everything data/repo.tex pins (missing keys absent)."""
    out = {}
    try:
        t = open(REPO_TEX, encoding="utf-8").read()
    except OSError:
        return out
    m = COMMIT_RE.search(t)
    if m:
        out["commit"] = m.group(1)
    m = WCOMMIT_RE.search(t)
    if m:
        out["weddell_commit"], out["weddell_branch"] = m.group(1), m.group(3)
    m = PDIR_RE.search(t)
    if m:
        out["paper_dir"] = m.group(1)
    m = SRC_RE.search(t)
    if m:
        out["private_src"] = m.group(1)
    return out


def pinned_commit():                      # kept for tools/impl_map_linkify.py and the Makefile
    return pinned().get("commit")


# --------------------------------------------------------------------------- verification
def pdf_uris(path):
    data = open(path, "rb").read()
    chunks = [data]
    for m in re.finditer(rb"stream\r?\n(.*?)\r?\nendstream", data, re.S):
        try:
            chunks.append(zlib.decompress(m.group(1)))
        except zlib.error:
            pass
    out = set()
    for c in chunks:
        out |= {m.group(1).decode("latin1") for m in re.finditer(rb"/URI\s*\((.*?)\)", c)}
    return out


def curl_line(url, line):
    r = subprocess.run(["curl", "-sfL", "--max-time", "30", url], capture_output=True, text=True)
    if r.returncode:
        return None
    ls = r.stdout.split("\n")
    return ls[line - 1] if 0 < line <= len(ls) else None


# --------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--commit", help="MANTA/DELFIN commit or ref to pin (default: data/repo.tex)")
    ap.add_argument("--weddell-commit", help="merge commit of the release (sha), or 'none' (default: data/repo.tex)")
    ap.add_argument("--weddell-branch", help=f"prepared release branch (default: data/repo.tex, else {WEDDELL_BRANCH})")
    ap.add_argument("--paper-dir", help=f"public folder of the paper code in the release (default: data/repo.tex, else {PAPER_DIR})")
    ap.add_argument("--private-src", help="agent_workspace commit the harness/analysis files are taken from "
                                          "(default: data/repo.tex, else HEAD)")
    ap.add_argument("--delfin", default=cim.DEF_DELFIN, help="local DELFIN checkout")
    ap.add_argument("--agent-ws", default=AGENT_WS, help="private agent_workspace repository (read only)")
    ap.add_argument("--out-report", default=REPORT)
    ap.add_argument("--strict", action="store_true", help="fail while links are unprinted or placeholders remain")
    ap.add_argument("--verify", type=int, default=0, metavar="N",
                    help="curl N random symbol links from raw.githubusercontent.com and check the line")
    ap.add_argument("--seed", type=int, default=20261001, help="seed of the random sample of --verify")
    ap.add_argument("--pdf", help="compare the generated URLs with the /URI entries of this PDF")
    a = ap.parse_args(argv)
    pin = pinned()

    # ---- MANTA/DELFIN commit
    spec = a.commit or pin.get("commit")
    if not spec:
        print("impl_map_links: no commit: pass --commit <hash> once (make links REPO_COMMIT=<hash>)")
        return 1
    commit = git(a.delfin, "rev-parse", "--verify", spec + "^{commit}").strip()
    date = git(a.delfin, "show", "-s", "--format=%cs", commit).strip()
    public_head = (git(a.delfin, "rev-parse", PUBLIC_REF, check=False) or "?").strip()

    def on_public(c):
        return subprocess.run(["git", "-C", a.delfin, "merge-base", "--is-ancestor", c, PUBLIC_REF],
                              capture_output=True).returncode == 0
    public = on_public(commit)

    # ---- release (WEDDELL + paper code): pinned merge commit, else the prepared branch (resolved, unlinked)
    wbranch = a.weddell_branch or pin.get("weddell_branch") or WEDDELL_BRANCH
    wspec = a.weddell_commit if a.weddell_commit is not None else pin.get("weddell_commit", "")
    wspec = "" if wspec in ("none", "None", "") else wspec
    wcommit = ""
    if wspec:
        got = git(a.delfin, "rev-parse", "--verify", "--quiet", wspec + "^{commit}", check=False)
        if not got:
            print(f"impl_map_links: release commit {wspec} not in {a.delfin}; fetching origin main (read only)")
            git(a.delfin, "fetch", "-q", "origin", "main", check=False)
            got = git(a.delfin, "rev-parse", "--verify", "--quiet", wspec + "^{commit}", check=False)
        if not got:
            print(f"impl_map_links: release commit {wspec} unknown (git -C {a.delfin} fetch origin, then retry)")
            return 1
        wcommit = got.strip()
    wbranch_sha = (git(a.delfin, "rev-parse", "--verify", "--quiet", wbranch + "^{commit}", check=False) or "").strip()
    wresolve = wcommit or wbranch_sha
    if not wresolve:
        print(f"impl_map_links: neither a release commit nor the branch {wbranch} in {a.delfin}")
        return 1
    wpublic = bool(wcommit) and on_public(wcommit)
    pdir = (a.paper_dir or pin.get("paper_dir") or PAPER_DIR).strip("/")
    psrc = git(a.agent_ws, "rev-parse", "--verify",
               (a.private_src or pin.get("private_src") or "HEAD") + "^{commit}").strip()
    psrc_date = git(a.agent_ws, "show", "-s", "--format=%cs", psrc).strip()

    release = GitSource(a.delfin, wresolve)
    src = {"delfin": GitSource(a.delfin, commit),
           "weddell": release,
           "harness": GitSource(a.agent_ws, psrc, MANTA_IN_WS + "/"),
           "analysis": GitSource(a.agent_ws, psrc, MANTA_IN_WS + "/"),
           "paper": PaperSource()}
    wbranch_src = GitSource(a.delfin, wbranch_sha) if (wcommit and wbranch_sha) else None
    cli_cfg = config_lines(src["delfin"].read("delfin/cli_manta.py") or "")

    rows, errors = [], []   # rows: dict(kind, tex, tex_line, printed, symbol, cls, target, repo, line, how)
    file_defs = {}          # printed -> (class, kind, published path, target, path within the class)
    line_defs = {}
    crefs_all = []
    printed_files = set()   # paths printed as \\RepoFile (a symbol link alone prints no file link)
    basename_hits = []      # paper-code files found in the release only by their basename (confirm)
    rel_by_base = {}
    for f in release.files:
        if f.startswith(pdir + "/"):
            rel_by_base.setdefault(os.path.basename(f), []).append(f)

    def paper_public(cp):
        """path within the paper code -> (public path in the release, 'layout' | 'basename' | 'placeholder')."""
        mapped = f"{pdir}/{cp}"
        for a_, b_ in PAPER_LAYOUT:
            if cp.startswith(a_):
                mapped = f"{pdir}/{b_}{cp[len(a_):]}"
                break
        if release.read(mapped) is not None or release.is_dir(mapped):
            return mapped, "layout"
        hits = rel_by_base.get(os.path.basename(cp), [])
        if not cp.endswith("/") and len(hits) == 1:
            return hits[0], "basename"
        return mapped, "placeholder"

    def resolve_printed(printed, dirs):
        """-> (class, path within the class)."""
        c, p = code_class_of(printed)
        if c is not None:
            return c, p
        if "/" not in printed.rstrip("/"):                  # bare name: the directory links of the row
            for d in dirs:
                c2, p2 = code_class_of(d + printed)
                if c2 and src[c2].read(p2) is not None:
                    return c2, p2
        if src["delfin"].read("delfin/" + printed) is not None or src["delfin"].is_dir("delfin/" + printed):
            return "delfin", "delfin/" + printed
        if "/" not in printed:
            f = src["paper"].find_basename(printed)
            if f:
                return "paper", f
        return "delfin", "delfin/" + printed

    for texf in printed_sources():
        tex = open(texf, encoding="utf-8").read()
        rel_tex = os.path.relpath(texf, PAPER)
        modes = unit_modes(tex) if texf == MAP else {}
        files, syms, crefs = collect_links(tex)
        crefs_all += [(rel_tex, ln, h) for ln, h in crefs]

        def file_entry(ln, printed):
            mode, dirs = modes.get(ln, ("", []))
            if mode in ("dev", "absent"):
                errors.append((rel_tex, ln, printed, "", f"row marked % check: {mode} must not carry a link"))
                return None
            cls, cp = resolve_printed(printed, dirs)
            if printed in file_defs:
                if file_defs[printed][4] != cp.rstrip("/"):
                    errors.append((rel_tex, ln, printed, "", f"ambiguous: also resolved to {file_defs[printed][4]}"))
                    return None
                return file_defs[printed]
            # where the lines are read, and the target the link will carry
            if cls in CODE_CLASSES and not printed.endswith("/") and not cp.endswith(CODE_EXT):
                errors.append((rel_tex, ln, printed, "", "data file of the paper (data are in Zenodo, not in the "
                                                          "release): write \\path"))
                return None
            if cls in CODE_CLASSES:
                pub, how_found = paper_public(cp)
                on_release = how_found != "placeholder"
                s, rp, target = (release, pub, "weddell") if on_release else (src[cls], cp, "pending")
                if how_found == "basename":
                    basename_hits.append((cp, pub))
            else:
                pub = cp
                s, rp, target = src[cls], cp, ("" if cls == "delfin" else "weddell")
            if printed.endswith("/") or (s.read(rp) is None and s.is_dir(rp)):
                if not s.is_dir(rp):
                    errors.append((rel_tex, ln, printed, "", f"directory not found ({cls})"))
                    return None
                kind = "tree"
            else:
                if s.read(rp) is None:
                    where = {"delfin": f"at {commit[:10]}", "weddell": f"at the release {wresolve[:10]}"}.get(
                        cls, f"in the private {cls} source")
                    errors.append((rel_tex, ln, printed, "", f"file not found {where}"))
                    return None
                kind = "blob"
            ent = (cls, kind, pub.rstrip("/"), target, cp.rstrip("/"))
            file_defs[printed] = ent
            rows.append(dict(kind="file", tex=rel_tex, tex_line=ln, printed=printed, symbol="", cls=cls,
                             target=target, repo=ent[2], line="", how=kind))
            return ent

        printed_files.update(p for _, p in files)
        for ln, p in files:
            file_entry(ln, p)
        for ln, p, sym in syms:
            ent = file_entry(ln, p)
            if ent is None:
                continue
            cls, kind, pub, target, cp = ent
            if kind != "blob":
                errors.append((rel_tex, ln, p, sym, "symbol in a directory link"))
                continue
            if (p, sym) in line_defs:
                continue
            on_rel = target == "weddell"
            s, rp = (release, pub) if on_rel else (src[cls], cp)
            text = s.read(rp)
            cfg = cli_cfg if rp == "delfin/cli_manta.py" else (gate_term_lines(text) if rp.endswith("harness/loop.py")
                                                                 else None)
            line, how = symbol_line(text, sym, cfg)
            if line is None:
                errors.append((rel_tex, ln, p, sym, f"symbol not found in {rp} ({cls})"))
                continue
            line_defs[(p, sym)] = line
            rows.append(dict(kind="symbol", tex=rel_tex, tex_line=ln, printed=p, symbol=sym, cls=cls, target=target,
                             repo=pub, line=line, how=how))

    for rel_tex, ln, h in crefs_all:
        if len(h) < 7 or not commit.startswith(h):
            errors.append((rel_tex, ln, h, "", f"\\RepoCommitRef is not a prefix (>= 7) of the pinned commit {commit[:10]}"))
    for p in src["paper"].untracked:
        errors.append(("-", 0, p, "", "cited paper file not tracked by git (commit it)"))

    # paper code: manifest of the files the release must carry, byte-identical to the source
    manifest, placeholders, mismatched = [], [], []
    for printed, (cls, kind, pub, target, cp) in sorted(file_defs.items(), key=lambda kv: kv[1][2]):
        if cls not in CODE_CLASSES or kind != "blob":
            continue
        if any(m[0] == pub for m in manifest):
            continue
        s = src[cls]
        sblob = s.blob(cp)
        state = "on release" if target == "weddell" else "PLACEHOLDER (not on the release yet)"
        if (cp, pub) in basename_hits:
            state += " (found by basename only: confirm the path)"
        if target == "weddell" and release.blob(pub) != sblob:
            state += ", differs from the private source (lines read on the release copy)"
            mismatched.append(pub)
        if target == "pending":
            placeholders.append(pub)
        manifest.append((pub, cls, s.where(cp), sblob, state))
    with open(MANIFEST, "w", encoding="utf-8") as fh:
        fh.write("# tools/paper_code_manifest.tsv -- GENERATED by tools/impl_map_links.py (make links); do not edit.\n"
                 f"# Paper code cited in the paper; public path = {pdir}/<printed path> in the release of WEDDELL\n"
                 f"# (branch {wbranch}).  The line numbers of the paper are resolved against the source blob below:\n"
                 "# the release must carry each file byte-identical (same git blob), else make links re-resolves the\n"
                 "# lines on the release copy and reports the difference.\n"
                 "# public path\tclass\tsource (repo@commit:path)\tgit blob of the source\tstate\n")
        fh.writelines("\t".join(r) + "\n" for r in manifest)

    # release pinned: the cited files must be the ones prepared on the branch (squash merge keeps the tree)
    wdrift = []
    if wbranch_src is not None:
        for printed, (cls, kind, pub, target, cp) in file_defs.items():
            if target == "weddell" and kind == "blob" and release.blob(pub) != wbranch_src.blob(pub):
                wdrift.append(pub)

    # ---- generated LaTeX (no timestamps: identical input -> identical files)
    L = ["% data/repo.tex -- GENERATED by tools/impl_map_links.py (make links); do not edit.",
         "% The ONE place that pins every code link of the paper (macros: si_setup.tex).",
         "% MANTA/DELFIN: \\RepoCommitSet{full hash}{short}{commit date}{public|notpublic};",
         "%   move it with  make links REPO_COMMIT=<hash>  (every line is resolved again).",
         f"\\RepoCommitSet{{{commit}}}{{{commit[:8]}}}{{{date}}}{{{'public' if public else 'notpublic'}}}",
         "% Release of WEDDELL and the paper code (one squash merge into ComPlat/DELFIN on preprint day):",
         "%   \\WeddellCommitSet{merge commit, empty until the release}{short}{commit the lines were",
         "%   resolved at}{prepared release branch}.  Empty first field = these names print without a link.",
         "%   After the squash merge:  make links WEDDELL_COMMIT=<merge sha> && make all",
         f"\\WeddellCommitSet{{{wcommit}}}{{{wcommit[:8]}}}{{{wresolve}}}{{{wbranch}}}",
         "% Folder of the paper code (harness/, bench_competitors/, data/, figures/, theory/, tools/) in that",
         "%   release (make links PAPERCODE_DIR=<dir>):",
         f"\\PaperCodeSet{{{pdir}}}",
         "% agent_workspace commit the harness and analysis files are taken from (make links PRIVATE_SRC=<ref>):",
         f"\\CodeSourceSet{{agent_workspace}}{{{psrc}}}{{{psrc_date}}}", ""]
    with open(REPO_TEX, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L))
    L = ["% data/impl_map_lines.tex -- GENERATED by tools/impl_map_links.py (make links); do not edit.",
         f"% Code locations of the printed paper. delfin: ComPlat/DELFIN at {commit};",
         f"% weddell (WEDDELL and {pdir}/): "
         + (f"merge commit {wcommit};" if wcommit else f"prepared branch {wbranch} at {wresolve};"),
         f"% pending (placeholder, never linked): harness/analysis at agent_workspace {psrc}, paper at this repository.",
         "% \\ImplFile{printed path}{blob|tree}{published path}{target}; \\ImplLine{printed path}{symbol}{line}.", ""]
    for printed in sorted(file_defs):
        cls, kind, pub, target, cp = file_defs[printed]
        L.append(f"\\ImplFile{{{printed}}}{{{kind}}}{{{pub}}}{{{target}}}")
    for (p, s), line in sorted(line_defs.items()):
        L.append(f"\\ImplLine{{{p}}}{{{s}}}{{{line}}}")
    with open(LINES_TEX, "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")

    # ---- URLs as the PDF will carry them (None = printed without a link)
    def url_of(r):
        kind = "tree" if r["how"] == "tree" else "blob"
        anchor = f"#L{r['line']}" if r["kind"] == "symbol" else ""
        if r["target"] == "":
            return f"{REPO_URL}/{kind}/{commit}/{r['repo']}{anchor}"
        if r["target"] == "weddell" and wcommit:
            return f"{REPO_URL}/{kind}/{wcommit}/{r['repo']}{anchor}"
        return None
    for r in rows:
        r["url"] = url_of(r)

    # ---- optional checks
    verify, pdf_note = [], []
    if a.verify:
        pool = [r for r in rows if r["kind"] == "symbol" and (r["target"] == "" or (r["target"] == "weddell" and wpublic))]
        for r in random.Random(a.seed).sample(pool, min(a.verify, len(pool))):
            c = commit if r["target"] == "" else wcommit
            text = curl_line(f"{RAW_URL}/{c}/{r['repo']}", r["line"])
            word = cim.symbol_of(r["symbol"])[1]
            ok = text is not None and (word in text or r["how"] == "configuration entry"
                                       and word.split("DELFIN_FFFREE_")[-1] in text)
            verify.append((r, text, ok))
    if a.pdf:
        uris = pdf_uris(a.pdf)
        gen = {r["url"] for r in rows if r["url"] and (r["kind"] == "symbol" or r["printed"] in printed_files)}
        missing = sorted(gen - uris)
        pdf_note = [f"- PDF `{os.path.relpath(a.pdf, PAPER)}`: {len(uris)} distinct URIs; {len(gen & uris)} of the "
                    f"{len(gen)} generated URLs present, {len(missing)} missing"]
        pdf_note += [f"  - missing: `{u}`" for u in missing[:30]]

    # ---- report
    classes = ("delfin", "weddell") + CODE_CLASSES

    def n_of(c, k):
        return sum(1 for r in rows if r["cls"] == c and r["kind"] == k)

    def n_linked(c):
        return sum(1 for r in rows if r["cls"] == c and r["url"])
    unlinked = sum(1 for r in rows if not r["url"])
    R = ["# Code links of the paper\n",
         f"Generated {_dt.datetime.now().strftime('%Y-%m-%d %H:%M')} by `tools/impl_map_links.py`.\n",
         "## After the release squash merge (WEDDELL + paper code): ONE command\n",
         "```", "make links WEDDELL_COMMIT=<merge sha> && make all", "```\n",
         "It fetches origin/main if the commit is missing locally, re-resolves every WEDDELL and paper-code path",
         "and line at the merge commit, warns if a cited file differs from the prepared branch, switches those",
         "links on (and \\WEDDELLlink in the abstract), and rebuilds.  Then `make check-impl-map` and",
         "`make links VERIFY=10` (curls lines from GitHub).\n",
         "## Pins\n",
         f"- MANTA/DELFIN commit: `{commit}` ({date}); "
         + ("on " + PUBLIC_REF if public else f"**NOT on {PUBLIC_REF}**") + f" (local `{PUBLIC_REF}` = `{public_head[:10]}`)",
         (f"- release commit (\\WeddellCommit): `{wcommit}`" + (" (on origin/main)" if wpublic else " (**not on origin/main**)")
          if wcommit else f"- release commit (\\WeddellCommit): **not set** -- lines resolved against the prepared branch "
                          f"`{wbranch}` at `{wbranch_sha[:12]}`; WEDDELL and paper-code names print without a link"),
         f"- paper code folder in the release (\\PaperCodeDir): `{pdir}/`; manifest of the cited files: "
         "`tools/paper_code_manifest.tsv`",
         f"- harness/analysis source: agent_workspace `{psrc[:12]}` ({psrc_date}); paper source: this repository",
         "- generated: `data/repo.tex`, `data/impl_map_lines.tex`, `tools/paper_code_manifest.tsv`; sources: "
         + ", ".join(f"`{os.path.relpath(f, PAPER)}`" for f in printed_sources()) + "\n",
         "| class | file links | symbol links | printed as link now |", "|---|---:|---:|---:|"]
    for c in classes:
        R.append(f"| {c} | {n_of(c, 'file')} | {n_of(c, 'symbol')} | {n_linked(c)} |")
    R += [f"| unresolved / misplaced | {len(errors)} | | |", ""]
    if unlinked:
        R += [f"**FLAGGED (not an error):** {unlinked} names print without a link"
              + ("" if wcommit else " until WEDDELL_COMMIT is set")
              + (f"; {len(placeholders)} paper-code files are PLACEHOLDERS (not yet on the release branch under "
                 f"`{pdir}/`; lines read from the private source): " + ", ".join(f"`{p}`" for p in placeholders)
                 if placeholders else "") + "\n"]
    if basename_hits:
        R += ["**FLAGGED: paper-code files found in the release only by their basename** (confirm the path with "
              "the release): " + ", ".join(f"`{c}` -> `{p}`" for c, p in basename_hits), ""]
    if mismatched:
        R += ["Note: paper-code files on the release that differ from the private source (the release made private "
              "paths configurable; lines are resolved on the release copy): " + ", ".join(f"`{p}`" for p in mismatched), ""]
    if wdrift:
        R += ["**Files that differ between the merge commit and the prepared branch** (lines resolved at the "
              "merge commit): " + ", ".join(f"`{p}`" for p in wdrift), ""]
    if errors:
        R += ["## Unresolved or misplaced (build fails)\n", "| tex | line | path | symbol | problem |", "|---|---:|---|---|---|"]
        R += [f"| {t} | {ln} | `{p}` | `{s}` | {msg} |" for t, ln, p, s, msg in errors]
        R.append("")
    if verify:
        n_ok = sum(1 for _, _, ok in verify if ok)
        R += [f"## Verification against raw.githubusercontent.com ({n_ok}/{len(verify)} OK, seed {a.seed})\n",
              "| path | symbol | line | fetched line | ok |", "|---|---|---:|---|---|"]
        for r, text, ok in verify:
            t = (text or "<fetch failed>").strip().replace("|", "\\|")
            R.append(f"| `{r['repo']}` | `{r['symbol']}` | {r['line']} | `{t[:90]}` | {'OK' if ok else 'FAIL'} |")
        R.append("")
    if pdf_note:
        R += ["## URIs in the PDF\n"] + pdf_note + [""]
    if crefs_all:
        R += ["## Printed commit hashes (\\RepoCommitRef)\n"] + [f"- {t}:{ln} `{h}`" for t, ln, h in crefs_all] + [""]
    for c, title in (("weddell", "WEDDELL rows"), ("harness", "Harness rows"), ("analysis", "Analysis rows"),
                     ("paper", "Paper data-layer rows"), ("delfin", "MANTA/DELFIN rows")):
        rs = [r for r in rows if r["cls"] == c]
        if not rs:
            continue
        R += [f"## {title}\n", "| tex | line | printed | symbol | published path | line | found as | target |",
              "|---|---:|---|---|---|---:|---|---|"]
        R += [f"| {r['tex']} | {r['tex_line']} | `{r['printed']}` | `{r['symbol']}` | `{r['repo']}` | {r['line']} | "
              f"{r['how']} | {r['target'] or 'delfin'} |"
              for r in sorted(rs, key=lambda r: (r["kind"] != "file", r["tex"] != "si_implementation.tex",
                                                 r["tex"], r["tex_line"]))]
        R.append("")
    with open(a.out_report, "w", encoding="utf-8") as fh:
        fh.write("\n".join(R))

    bad_verify = sum(1 for _, _, ok in verify if not ok)
    print("links: " + "; ".join(f"{c} {n_of(c, 'file')}/{n_of(c, 'symbol')} ({n_linked(c)} linked)" for c in classes)
          + f"; DELFIN {commit[:10]} {'public' if public else 'NOT PUBLIC'}; release "
          + (f"commit {wcommit[:10]}" if wcommit else f"PENDING (branch {wbranch_sha[:10]})")
          + f"; unresolved {len(errors)}"
          + (f"; verify {len(verify) - bad_verify}/{len(verify)} OK" if verify else "")
          + (f"; PDF: {pdf_note[0].split(': ', 1)[1]}" if pdf_note else "") + f" -> {os.path.relpath(a.out_report, PAPER)}")
    if unlinked:
        print(f"links: FLAGGED {unlinked} names unlinked"
              + ("" if wcommit else " (after the merge: make links WEDDELL_COMMIT=<merge sha> && make all)")
              + (f"; {len(placeholders)} paper-code PLACEHOLDERS not yet under {pdir}/ on the release" if placeholders else ""))
    if basename_hits:
        print(f"links: FLAGGED {len(basename_hits)} paper-code files found in the release by basename only (confirm): "
              + ", ".join(f"{c} -> {p}" for c, p in basename_hits))
    if wdrift:
        print(f"links: WARNING {len(wdrift)} cited files differ between the merge commit and the prepared branch")
    return 1 if (errors or bad_verify or (a.strict and unlinked)) else 0


if __name__ == "__main__":
    sys.exit(main())
