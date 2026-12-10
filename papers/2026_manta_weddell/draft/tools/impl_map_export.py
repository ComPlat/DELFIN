#!/usr/bin/env python3
"""impl_map_export.py -- write the Implementation map as Supplementary Data (HTML + CSV).

    python3 tools/impl_map_export.py            # write both files (make links / make all)
    python3 tools/impl_map_export.py --check    # exit 1 if a file on disk differs from a fresh export

The full map lives in si_implementation.tex (LaTeX source, not printed; Supplementary Note 14 of
the PDF explains it in one page).  It is the source that tools/check_impl_map.py checks against the
code and that tools/impl_map_links.py resolves (make links).  This script turns it into

    data/supplementary/SD_implementation_map.html   the map with every code name a link
    data/supplementary/SD_implementation_map.csv    one row per table row or paragraph, cells as
                                                    plain text, plus every code name with its URL

The URLs are built exactly as the LaTeX macros \\RepoFile / \\RepoSym of si_setup.tex build them,
from the two generated files data/repo.tex (pinned commits) and data/impl_map_lines.tex (published
path, target and line of every name): DELFIN names link to the pinned DELFIN commit; WEDDELL and
paper-code names link to \\WeddellCommit once it is set (make links WEDDELL_COMMIT=<sha>) and stay
without a URL until then; placeholders never link.  Labels (equations, tables, figures, notes) are
resolved from manuscript.aux of the last build; items that left the PDF for Supplementary Data are
named by their file.  Numbers \\PN{key} come from data/numbers.tex.  The output carries no time
stamp, so it changes only when the map, a pin, a line, a label number or a number changes.
Standard library only.
"""
from __future__ import annotations

import argparse
import csv
import html
import io
import os
import re
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
PAPER = os.path.dirname(HERE)
SRC = os.path.join(PAPER, "si_implementation.tex")
AUX = os.path.join(PAPER, "manuscript.aux")
NUMBERS = os.path.join(PAPER, "data", "numbers.tex")
REPO_TEX = os.path.join(PAPER, "data", "repo.tex")
LINES_TEX = os.path.join(PAPER, "data", "impl_map_lines.tex")
OUT_DIR = os.path.join(PAPER, "data", "supplementary")
OUT_HTML = os.path.join(OUT_DIR, "SD_implementation_map.html")
OUT_CSV = os.path.join(OUT_DIR, "SD_implementation_map.csv")
REPO_URL = "https://github.com/ComPlat/DELFIN"

# Items of the paper that are no longer printed but live in a Supplementary Data file.
MOVED = {
}
GREEK = {"alpha": "α", "beta": "β", "gamma": "γ", "delta": "δ", "varepsilon": "ε", "epsilon": "ε",
         "theta": "θ", "kappa": "κ", "lambda": "λ", "mu": "μ", "pi": "π", "sigma": "σ", "tau": "τ",
         "phi": "φ", "varphi": "φ", "chi": "χ", "omega": "ω", "eta": "η", "xi": "ξ", "rho": "ρ",
         "Delta": "Δ", "Lambda": "Λ", "Phi": "Φ", "Omega": "Ω", "Sigma": "Σ", "Gamma": "Γ"}
SYMBOLS = {"AA": "Å", "circ": "°", "times": "×", "le": "≤", "leq": "≤", "ge": "≥", "geq": "≥", "pm": "±",
           "to": "→", "leftrightarrow": "↔", "rightarrow": "→", "cdot": "·", "dots": "…", "ldots": "…",
           "infty": "∞", "approx": "≈", "neq": "≠", "in": "∈", "cap": "∩", "cup": "∪", "emptyset": "∅",
           "dag": "†", "S": "§", "LaTeX": "LaTeX", "cos": "cos", "max": "max", "min": "min", "log": "log",
           "%": "%", "&": "&", "_": "_", "#": "#", "{": "{", "}": "}", "$": "$", ",": "\u2009", ";": " ",
           " ": " ", "quad": " ", "qquad": "  ", "\\": " ", "-": ""}


# --------------------------------------------------------------------------- inputs
def imx_read(p):
    with open(p, encoding="utf-8") as fh:
        return fh.read()


def imx_strip_comments(tex):
    return "\n".join(re.split(r"(?<!\\)%", line, maxsplit=1)[0] for line in tex.split("\n"))


def imx_braced(s, i):
    """s[i] == '{' -> (content, index after the closing brace)."""
    depth, j = 0, i
    while j < len(s):
        c = s[j]
        if c == "\\":
            j += 2
            continue
        if c == "{":
            depth += 1
        elif c == "}":
            depth -= 1
            if depth == 0:
                return s[i + 1:j], j + 1
        j += 1
    return s[i + 1:], len(s)


def imx_aux_labels():
    """label -> printed number, from the .aux of the last LaTeX build."""
    out = {}
    if not os.path.exists(AUX):
        return out
    aux = imx_read(AUX)
    for m in re.finditer(r"\\newlabel\{([^{}]*)\}\{\{", aux):
        out[m.group(1)] = imx_braced(aux, m.end() - 1)[0]
    return out


def imx_registry_numbers():
    """key -> {precision: printed value}, from data/numbers.tex."""
    out, txt = {}, imx_read(NUMBERS)
    for m in re.finditer(r"^\\PNset\{([^{}]*)\}", txt, re.M):
        vals, j = [], m.end()
        for _ in range(6):
            v, j = imx_braced(txt, j)
            vals.append(v)
        out[m.group(1)] = dict(zip(["d", "0", "1", "2", "3", "4"], vals))
    return out


def imx_link_tables():
    repo = imx_read(REPO_TEX)
    m = re.search(r"\\RepoCommitSet\{([0-9a-f]{40})\}\{([0-9a-f]*)\}\{([^{}]*)\}\{([^{}]*)\}", repo)
    commit, short, date = (m.group(1), m.group(2), m.group(3)) if m else ("", "", "")
    m = re.search(r"\\WeddellCommitSet\{([0-9a-f]*)\}\{([0-9a-f]*)\}\{([0-9a-f]*)\}\{([^{}]*)\}", repo)
    wcommit, wresolved, wbranch = (m.group(1), m.group(3), m.group(4)) if m else ("", "", "")
    lines = imx_read(LINES_TEX)
    files = {p: (k, pub, t) for p, k, pub, t in
             re.findall(r"\\ImplFile\{([^{}]*)\}\{([^{}]*)\}\{([^{}]*)\}\{([^{}]*)\}", lines)}
    syms = {(p, s): ln for p, s, ln in re.findall(r"\\ImplLine\{([^{}]*)\}\{([^{}]*)\}\{([^{}]*)\}", lines)}
    return dict(commit=commit, short=short, date=date, wcommit=wcommit, wresolved=wresolved,
                wbranch=wbranch, files=files, syms=syms)


# --------------------------------------------------------------------------- LaTeX -> text / HTML
class ImxTexToText:
    def __init__(self, labels, nums, links, tabnames):
        self.labels, self.nums, self.links, self.tabnames = labels, nums, links, tabnames
        self.found = []          # (code name, url) of the cell being converted

    def url(self, printed, sym=None):
        L = self.links
        if printed not in L["files"]:
            return ""
        kind, pub, target = L["files"][printed]
        if target == "":
            base = f"{REPO_URL}/{kind}/{L['commit']}/{pub}"
        elif target == "weddell" and L["wcommit"]:
            base = f"{REPO_URL}/{kind}/{L['wcommit']}/{pub}"
        else:
            return ""
        if sym is None:
            return base
        line = L["syms"].get((printed, sym))
        return f"{base}#L{line}" if line else ""

    def ref(self, lab):
        if lab in self.tabnames:
            return self.tabnames[lab]
        if lab in MOVED:
            return MOVED[lab]
        return self.labels.get(lab, lab)

    def code(self, text, url, h):
        self.found.append((text, url))
        if not h:
            return text
        t = f"<code>{html.escape(text)}</code>"
        return f'<a href="{html.escape(url)}">{t}</a>' if url else t

    def conv(self, s, h, math=False):
        out, i, n = [], 0, len(s)
        esc = (lambda x: html.escape(x, quote=False)) if h else (lambda x: x)
        while i < n:
            c = s[i]
            if c == "$":
                j = s.find("$", i + 1)
                j = n if j < 0 else j
                out.append(self.conv(s[i + 1:j], h, math=True))
                i = j + 1
                continue
            if c in "_^" and math:
                if i + 1 < n and s[i + 1] == "{":
                    a, i = imx_braced(s, i + 1)
                elif i + 1 < n and s[i + 1] == "\\":
                    m = re.match(r"\\[A-Za-z]+", s[i + 1:])
                    a, i = m.group(0), i + 1 + len(m.group(0))
                else:
                    a, i = s[i + 1:i + 2], i + 2
                inner = self.conv(a, h, math=True)
                tag = "sub" if c == "_" else "sup"
                if inner == "°":
                    out.append(inner)
                elif h:
                    out.append(f"<{tag}>{inner}</{tag}>")
                else:
                    out.append(c + inner)
                continue
            if c in "{}":
                i += 1
                continue
            if c == "~":
                out.append("\u00a0")
                i += 1
                continue
            if s.startswith("---", i):
                out.append("—")
                i += 3
                continue
            if s.startswith("--", i):
                out.append("–")
                i += 2
                continue
            if s.startswith("``", i) or s.startswith("''", i):
                out.append("“" if c == "`" else "”")
                i += 2
                continue
            if c != "\\":
                out.append(esc(c))
                i += 1
                continue
            m = re.match(r"\\([A-Za-z]+\*?|.)", s[i:])
            name, i = m.group(1), i + len(m.group(0))
            opt = None
            if i < n and s[i] == "[" and name in ("PN", "hyperref"):
                k = s.index("]", i)
                opt, i = s[i + 1:k], k + 1

            def arg():
                nonlocal i
                while i < n and s[i] == " ":
                    i += 1
                if i < n and s[i] == "{":
                    a2, i = imx_braced(s, i)
                    return a2
                return ""
            if name == "RepoFile":
                p = arg()
                out.append(self.code(p, self.url(p), h))
            elif name == "RepoSym":
                p, sym = arg(), arg()
                out.append(self.code(sym, self.url(p, sym), h))
            elif name == "path":
                t = arg()
                out.append(f"<code>{html.escape(t)}</code>" if h else t)
            elif name == "url":
                t = arg()
                out.append(f'<a href="{html.escape(t)}">{html.escape(t)}</a>' if h else t)
            elif name == "texttt":
                t = self.conv(arg(), h)
                out.append(f"<code>{t}</code>" if h else t)
            elif name == "PN":
                key = arg()
                v = self.nums.get(key, {}).get(opt or "d", key)
                out.append(self.conv(v.replace("\\ensuremath{-}", "−"), h))
            elif name in ("ImplEq", "eqref"):
                out.append(f"({self.ref(arg())})")
            elif name == "Eqref":
                out.append(f"Eq.\u00a0({self.ref(arg())})")
            elif name in ("ref", "ref*"):
                out.append(self.ref(arg()))
            elif name in ("SIref", "Noteref", "SItabref", "SIfigref", "Tabref", "Figref", "Secref"):
                lab = arg()
                pre = {"SIref": "ESI Section ", "Noteref": "Section ", "SItabref": "Table ",
                       "SIfigref": "Fig. ", "Tabref": "Table ", "Figref": "Fig. ",
                       "Secref": "Sec. "}[name]
                r = self.ref(lab)
                out.append(r if (lab in MOVED or lab in self.tabnames) else pre + r)
            elif name in ("SIrefs", "SIrefrange"):
                a, b = arg(), arg()
                out.append(f"ESI Sections {self.ref(a)}{' and ' if name == 'SIrefs' else '–'}{self.ref(b)}")
            elif name == "SIrefthree":
                a, b, c3 = arg(), arg(), arg()
                out.append(f"ESI Sections {self.ref(a)}, {self.ref(b)} and {self.ref(c3)}")
            elif name == "hyperref":
                out.append(self.conv(arg(), h))
            elif name == "RepoCommitRef":
                out.append(self.code(arg(), f"{REPO_URL}/tree/{self.links['commit']}", h))
            elif name == "RepoCommitShort":
                out.append(self.links["short"])
            elif name == "RepoCommitDate":
                out.append(self.links["date"])
            elif name == "label":
                arg()
            elif name in ("RepoFreezeLegend", "RepoPublicNote", "SIwidetab", "SImaptab", "footnotesize", "small",
                          "centering", "noindent", "par", "toprule", "midrule", "bottomrule"):
                pass
            elif name in ("citep", "citet", "cite"):
                out.append(f"[{arg()}]")
            elif name in ("emph", "textit"):
                t = self.conv(arg(), h, math)
                out.append(f"<em>{t}</em>" if h else t)
            elif name in ("textbf", "mathbf"):
                t = self.conv(arg(), h, math)
                out.append(f"<strong>{t}</strong>" if h and name == "textbf" else t)
            elif name == "textsuperscript":
                t = self.conv(arg(), h, math)
                out.append(f"<sup>{t}</sup>" if h else t)
            elif name in ("mathrm", "mathcal", "text", "operatorname", "mbox"):
                out.append(self.conv(arg(), h, math))
            elif name in GREEK:
                out.append(GREEK[name])
            elif name in SYMBOLS:
                out.append(esc(SYMBOLS[name]))
            else:
                a = arg()
                out.append(self.conv(a, h, math) if a else "")
        return re.sub(r"[ \t\n]+", " ", "".join(out))


# --------------------------------------------------------------------------- structure of the map
def imx_parse_map_source(tex):
    """-> blocks: ('part', title) | ('para', text) | ('table', label, caption, header, rows)."""
    body = imx_strip_comments(tex)
    tag = "\\label{si:note-implementation}"
    k = body.find(tag)
    body = body[k + len(tag):] if k >= 0 else body
    blocks = []
    for piece in re.split(r"(\\begin\{longtable\}.*?\\end\{longtable\})", body, flags=re.S):
        if piece.startswith("\\begin{longtable}"):
            inner = piece[len("\\begin{longtable}"):-len("\\end{longtable}")]
            inner = inner[imx_braced(inner, inner.index("{"))[1]:]          # column spec
            cap, lab = "", ""
            mc = inner.find("\\caption")
            if mc >= 0:
                cap = imx_braced(inner, inner.index("{", mc))[0]
                ml = re.search(r"\\label\{([^{}]*)\}", inner)
                lab = ml.group(1) if ml else ""
            header, rows = None, []
            for seg in re.split(r"\\\\\*?", inner):
                if "\\caption" in seg:
                    continue
                for tok in ("\\toprule", "\\midrule", "\\endfirsthead", "\\endhead", "\\bottomrule", "\\endfoot"):
                    seg = seg.replace(tok, " ")
                if "&" not in seg:
                    continue
                cells = [c.strip() for c in re.split(r"(?<!\\)&", seg)]
                if header is None:
                    header = cells
                elif cells != header:
                    rows.append(cells)
            blocks.append(("table", lab, cap, header or [], rows))
            continue
        text = re.sub(r"\{\\footnotesize|\{\\SImaptab|\\SIwidetab|^\s*\}\s*$", " ", piece, flags=re.M)
        for para in re.split(r"\n\s*\n", text):
            for sub in re.split(r"(\\SIpart\{[^{}]*\})", para):
                mp = re.match(r"\\SIpart\{([^{}]*)\}", sub)
                if mp:
                    blocks.append(("part", mp.group(1)))
                elif sub.strip() and sub.strip() not in ("}", "{"):
                    blocks.append(("para", sub.strip()))
    return blocks


# --------------------------------------------------------------------------- output
CSS = """
:root{--bg:#fff;--fg:#1d1d1f;--muted:#5f6368;--rule:#d0d4da;--head:#f3f5f7;--link:#0b57d0}
@media (prefers-color-scheme:dark){:root{--bg:#121417;--fg:#e8eaed;--muted:#a0a6ad;--rule:#3a3f45;--head:#1e2226;--link:#8ab4f8}}
body{background:var(--bg);color:var(--fg);font:15px/1.5 system-ui,-apple-system,Segoe UI,sans-serif;margin:0 auto;max-width:1200px;padding:16px}
h1{font-size:1.5em;margin:.4em 0}h2{font-size:1.15em;margin:1.6em 0 .4em;border-bottom:1px solid var(--rule);padding-bottom:.2em}
p{max-width:75em}.muted{color:var(--muted)}a{color:var(--link)}code{font-family:ui-monospace,SFMono-Regular,Menlo,monospace;font-size:.88em;word-break:break-all}
.tw{overflow-x:auto}table{border-collapse:collapse;width:100%;margin:.4em 0 1.2em;font-size:.9em}
caption{text-align:left;caption-side:top;padding:.3em 0;color:var(--muted)}
th,td{border-bottom:1px solid var(--rule);padding:.3em .5em;text-align:left;vertical-align:top}th{background:var(--head)}
"""


def imx_build_sd_map():
    links = imx_link_tables()
    blocks = imx_parse_map_source(imx_read(SRC))
    tables = [b for b in blocks if b[0] == "table"]
    tabnames = {b[1]: f"Table M{i} of this file" for i, b in enumerate(tables, 1)}
    cv = ImxTexToText(imx_aux_labels(), imx_registry_numbers(), links, tabnames)

    def both(tex):
        cv.found = []
        h = cv.conv(tex, True)
        found = cv.found
        cv.found = []
        t = cv.conv(tex, False).strip()
        cv.found = []
        return h, t, found

    pin = (f"DELFIN names link to commit {links['commit']} ({links['date']}). "
           + (f"WEDDELL and paper-code names link to the release commit {links['wcommit']}."
              if links["wcommit"] else
              "WEDDELL and paper-code names (delfin/weddell/, harness/, bench_competitors/, data/, figures/, "
              f"theory/, tools/) are resolved against the prepared release branch {links['wbranch']} at "
              f"{links['wresolved'][:12]} and carry no URL until the release commit is pinned "
              "(make links WEDDELL_COMMIT=<sha>)."))
    H = ["<!doctype html>", '<html lang="en"><head><meta charset="utf-8">',
         '<meta name="viewport" content="width=device-width,initial-scale=1">',
         "<title>Implementation map</title>", f"<style>{CSS}</style></head><body>",
         "<h1>Implementation map</h1>",
         '<p class="muted">ESI data file (Data S3) to ESI Section S15 of “From Lewis structures to 3D '
         "transition-metal complexes”. Generated from <code>si_implementation.tex</code> by "
         "<code>tools/impl_map_export.py</code> (make links); checked against the code by "
         "<code>tools/check_impl_map.py</code> (make check-impl-map). Every code name is a link to the file "
         f"and line at one pinned commit. {html.escape(pin)} Companion file: "
         "<code>SD_implementation_map.csv</code> (same rows, same URLs).</p>",
         "<nav><strong>Tables</strong><ol>"]
    H += [f'<li><a href="#m{i}">Table M{i}</a>: {cv.conv(b[2].split(". ")[0], True)}</li>'
          for i, b in enumerate(tables, 1)]
    H.append("</ol></nav>")
    cv.found = []
    rows_csv, part, tno, pno = [], "", 0, 0
    for b in blocks:
        if b[0] == "part":
            part = cv.conv(b[1], False).strip()
            H.append(f"<h2>{cv.conv(b[1], True)}</h2>")
        elif b[0] == "para":
            pno += 1
            h, t, found = both(b[1])
            H.append(f"<p>{h}</p>")
            rows_csv.append(["", "", part, f"P{pno}", "", [t], found])
        else:
            tno += 1
            _, lab, cap, header, rows = b
            H.append(f'<div class="tw"><table id="m{tno}"><caption><strong>Table M{tno}.</strong> '
                     f"{cv.conv(cap, True)}</caption>")
            H.append("<thead><tr>" + "".join(f"<th>{cv.conv(c, True)}</th>" for c in header) + "</tr></thead><tbody>")
            title = cv.conv(cap.split(". ")[0], False).strip()
            hdr = " | ".join(cv.conv(c, False).strip() for c in header)
            cv.found = []
            for r_i, cells in enumerate(rows, 1):
                conv = [both(c) for c in cells]
                H.append("<tr>" + "".join(f"<td>{h}</td>" for h, _, _ in conv) + "</tr>")
                rows_csv.append([f"M{tno}", title, part, str(r_i), hdr, [t for _, t, _ in conv],
                                 [f for _, _, fs in conv for f in fs]])
            H.append("</tbody></table></div>")
    H.append("</body></html>")

    buf = io.StringIO()
    w = csv.writer(buf, lineterminator="\n")
    w.writerow(["table", "table_title", "section", "row", "columns", "cell_1", "cell_2", "cell_3", "cell_4",
                "code_names", "urls"])
    n_names = n_urls = 0
    for table, title, sec, row, hdr, cells, found in rows_csv:
        cells = (cells + ["", "", "", ""])[:4]
        n_names += len(found)
        n_urls += sum(1 for _, u in found if u)
        w.writerow([table, title, sec, row, hdr] + cells
                   + [" ; ".join(t for t, _ in found), " ; ".join(u or "-" for _, u in found)])
    return "\n".join(H) + "\n", buf.getvalue(), len(rows_csv), n_names, n_urls


def imx_main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--check", action="store_true", help="compare with the files on disk; write nothing")
    a = ap.parse_args(argv)
    out_html, out_csv, n_rows, n_names, n_urls = imx_build_sd_map()
    if a.check:
        bad = [p for p, t in ((OUT_HTML, out_html), (OUT_CSV, out_csv))
               if not os.path.exists(p) or imx_read(p) != t]
        if bad:
            print("impl_map_export: OUT OF DATE " + ", ".join(os.path.relpath(p, PAPER) for p in bad)
                  + " (run make links)")
            return 1
        print(f"impl_map_export: up to date ({n_rows} rows, {n_names} code names, {n_urls} with URL)")
        return 0
    os.makedirs(OUT_DIR, exist_ok=True)
    for p, t in ((OUT_HTML, out_html), (OUT_CSV, out_csv)):
        with open(p, "w", encoding="utf-8") as fh:
            fh.write(t)
    print(f"impl_map_export: {n_rows} rows, {n_names} code names ({n_urls} with URL) -> "
          f"{os.path.relpath(OUT_HTML, PAPER)}, {os.path.relpath(OUT_CSV, PAPER)}")
    return 0


if __name__ == "__main__":
    sys.exit(imx_main())
