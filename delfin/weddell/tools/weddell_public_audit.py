#!/usr/bin/env python3
"""Audit a Weddell folder for content that must not enter a public repository.

The checks are deliberately simple pattern scans, so that they are cheap to
run (pre-commit, CI) and easy to extend.  Every hit is printed as
``path:line: <category>: <excerpt>``; the exit status is non-zero when any
hit remains.

Categories
----------
path        absolute home paths, workspace folder names, host names
refcode     a six-letter upper-case token that is not an English word or a
            known acronym (CSD refcodes look like that: ABCDEF, ABCDEF01)
register    an issue-register reference such as ``#473``
run_label   an internal run label such as ``abcde6k`` or ``EYE17``
german      a comment or string literal containing German function words
            or umlauts
crystal     a file that could carry crystal coordinates (.cif, .mol2, .res,
            .pdb, an .xyz named like a refcode, a JSON with ``pos`` arrays)
private     file names that point at the private workspace
csd_table   a calibration table (tsv/json/csv, or a ``_*.py`` band module)
            whose provenance marker or header names the CSD
            (``# source: CSD``, ``"source": "CSD ..."``, ``clean_v2``,
            ``CCDC-derived``)
refcode_list an id list (``*.ids``, ``*.ids.gz``, ``*.txt``, also gzipped)
            whose lines are mostly refcode-shaped: a list of CSD
            identifiers is never shipped (the CSD corpus is rebuilt with
            tools/calibration/export_csd_corpus.py and checked against the
            sha256 in calibration/CHECKSUMS); numeric COD id lists pass

Usage
-----
    weddell_public_audit.py [FOLDER ...] [--dict WORDS] [--allow FILE]
                            [--summary] [--max-hits N] [--only CAT]

With no folder the script audits the ``weddell`` package next to it.
``--summary`` prints per-file counts only.  ``--allow`` names a file with one
token per line that is accepted as a refcode-looking English/acronym token.
"""
from __future__ import annotations

import argparse
import io
import json
import os
import re
import sys
import tokenize

HERE = os.path.dirname(os.path.abspath(__file__))

TEXT_EXT = {".py", ".md", ".txt", ".tsv", ".csv", ".json", ".sh", ".toml", ".cfg", ".yaml", ".yml", ".rst"}
CRYSTAL_EXT = {".cif", ".mol2", ".res", ".pdb", ".sdf", ".mol"}

PATH_RE = re.compile(
    r"(/home/|/Users/|/scratch/|/pfs/|/tmp/claude|agent_workspace|MANTA2|q[m]chem|justus|JUSTUS|"
    r"bwUniCluster|e[w]7404|private-backup|delfin-backup|hmaximilian|quality_framework|clean_v2|"
    r"clean_org|CCDC_all|(?<![A-Za-z_])xyz_archive|Batch\.txt|Batch_org|KANDIDATEN|BAUSTELLEN|BEFUND_|cifix|"
    r"DELFIN_totgewicht|smiles_master|best_50k|SMILES_POOLS)"
)
REFCODE_RE = re.compile(r"(?<![A-Za-z0-9_])([A-Z]{6}[0-9]{0,2})(?![A-Za-z0-9_])")
# "#473" style references; SMARTS atom numbers such as "[#15;X3]" are excluded
# by the look-behind (they follow "[", ";", "," or "!").
REGISTER_RE = re.compile(r"(?<![\w&#\[;,!~])#(\d{2,3})(?![\d\w;:,\]])")
RUN_LABEL_RE = re.compile(
    r"(?<![A-Za-z0-9])("
    r"[a-z]{3,}\d{1,2}k[a-z0-9]*"            # pcmbid6k, unioniso10k, hplace6k4
    r"|EYE\d{1,2}"                            # EYE17, EYE21
    r"|RV\d{1,2}_[a-z0-9]+"                   # RV3_mirr
    r"|[a-z]+_mini\d*"                        # koordfb_mini2
    r")(?![A-Za-z0-9_])"
)
# A calibration table derived from the CSD, by its provenance marker or a legacy header.
CSD_TABLE_RE = re.compile(
    r"(^\s*#\s*source\s*:\s*.*\b(CSD|CCDC|Cambridge Structural Database)\b"
    r'|^\s*\{?\s*"source"\s*:\s*"[^"]*\b(CSD|CCDC)\b'
    r"|clean_v2|clean[- ]ccdc|ccdc[- ]?(derived|abgeleitet|calibrated)|abgeleitet aus)",
    re.IGNORECASE,
)
# An id list (one id per line) is a refcode list when at least half of its first 200 non-empty lines are
# refcode-shaped; such a file is never shipped (no exemption anywhere in the package).
ID_LIST_EXT = (".ids", ".ids.gz", ".txt.gz", ".lst", ".list")
REFCODE_LIST_SAMPLE = 200


def _is_refcode_list(path: str) -> bool:
    import gzip
    try:
        opener = gzip.open if path.endswith(".gz") else open
        with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
            lines = []
            for ln in fh:
                if ln.strip():
                    lines.append(ln.strip())
                if len(lines) >= REFCODE_LIST_SAMPLE:
                    break
    except (OSError, EOFError):
        return False
    if len(lines) < 3:
        return False
    hits = sum(1 for ln in lines if REFCODE_RE.fullmatch(ln.split()[0].split(";")[0]))
    return hits * 2 >= len(lines)

# Files whose own content is the list of forbidden patterns.
SELF_EXEMPT = {"weddell_public_audit.py", "audit_allowlist.txt"}
GERMAN_WORDS = {
    "und", "nicht", "ist", "das", "mit", "fuer", "für", "ueber", "über", "wird", "werden", "auch",
    "eine", "einen", "einem", "einer", "wenn", "dann", "noch", "schon", "nur", "oder", "bei",
    "aus", "nach", "vom", "zum", "zur", "kein", "keine", "keinen", "sind", "wie", "hier", "jetzt",
    "aber", "sehr", "mehr", "muss", "soll", "kann", "koennen", "können", "nutzer", "sich", "ohne",
    "durch", "gegen", "unter", "zwischen", "dass", "daß", "wurde", "wurden", "haben", "hat",
    "sein", "seine", "seiner", "ihre", "ihrer", "dieser", "diese", "dieses", "jede", "jeder",
    "jedes", "alle", "beim", "weil", "sondern", "bereits", "immer", "nie", "niemals", "bleibt",
    "bleiben", "gibt", "gleich", "gleiche", "falsch", "richtig", "echt", "echte", "echter",
    "zaehlt", "zählt", "liest", "baut", "gebaut", "kaputt", "sauber", "saubere",
    "achse", "auge", "bauer", "kristall", "kristalle", "lehre", "regel", "landung", "schalter",
    "hebel", "sperrer", "befund", "messung", "verdikt", "ergebnis", "zeile",
    "wert", "werte", "anzahl", "beispiel", "nutzerregel", "sollte", "koennte", "waere", "wäre",
    "schlecht", "gut", "besser", "schlechter", "neu", "neue", "neuen", "alt", "alte", "alten",
}
UMLAUT_RE = re.compile(r"[äöüÄÖÜß]")
WORD_RE = re.compile(r"[A-Za-zäöüÄÖÜß]+")

# Tokens that look like refcodes but are acronyms used in this code base.
# English words come from the system dictionary; extend via --allow.
BUILTIN_ALLOW = {
    "DELFIN", "WEDDELL", "MOLBAR", "SMILES", "SMARTS", "LGPLV3", "CHEMENV", "PYMATGEN", "SPYRMSD",
    "RDKIT", "OPENBABEL", "NUMPY", "SCIPY", "JSONL", "README", "ASCII", "UTF8", "PYTHON",
    "ORCA", "CREST", "GOAT", "GFN2", "GFNFF", "XTB", "PYMOL", "CSHM", "CSHMS", "VSEPR", "MOGUL",
    "CCDC", "COD", "CSD", "SOAP", "DSCRIBE", "GRIP", "GUPPY", "UFF", "MMFF", "ETKDG", "FFFREE",
    "MANTA", "TOPOLOGY", "VERDICT", "PYRAMID", "POLYA", "BURNSIDE", "NOQA", "E402", "F401",
    "F821", "F811", "W605", "LOWDIN", "HIRSHFELD", "POLYHEDRON", "GEOMETRY", "ELEMENT", "GITHUB",
    "ZENODO", "ARXIV", "CHEMRXIV", "LGPL", "ANGSTROM", "TETRAHEDRAL", "TRIGONAL", "SP3", "SP2",
    "SPY", "TBP", "SP4", "OC6", "TPR6", "SAPR8", "ISOMERS", "ACHIRAL", "BIPY", "BIPYRIDINE",
    "TERPY", "ACAC", "EDTA", "DMSO", "THF", "DMF", "MECN", "MEOH", "ETOH", "DCM", "KABSCH",
    "HUNGARIAN", "PYTEST", "CAPPED", "HOWTO", "TODO", "FIXME", "XXX", "ESD", "NMR", "NBO",
    "PHTHALOCYANINE", "SALEN", "PORPHYRIN", "OXIDATION", "REDUCTION", "AVOGADRO", "SIGMA",
    "LAMBDA", "ALIPHATIC", "AROMATIC", "ISOMER", "ACHIRAL", "CHIRAL", "ISOMERS", "MOLSIMPLIFY",
    "ARCHITECTOR", "MACE", "ATOMS", "FRAMES", "VALUES", "ANGLES", "BONDS", "RINGS", "AXES",
    "DIFFS", "LEVELS", "SHAPES", "FLAGS", "LIMITS", "POINTS", "ORDERS", "DIFF", "HETERO",
    "HOMOLEPTIC", "HETEROLEPTIC", "JSON", "YAML", "TOML", "CSV", "TSV", "XYZ", "MOL2", "CIF",
    "ADVISORY", "STDERR", "STDOUT", "STDIN", "ARGV", "ENVVAR", "PYPI", "NUMBA", "MOLSIM",
    "NONISOMER", "CONFORMER", "CONFORMERS", "DEDUPE", "DEDUP", "MULTIMETAL", "HEXAAQUA",
    "HETEROATOM", "HETEROATOMS", "MOLECULAR", "COVALENT", "VSEPRS", "CHELATE", "CHELATES",
    "HAPTIC", "HAPTO", "DIATOMIC", "METALLOID", "CARBENE", "CARBENES", "HYDRIDE", "HYDRIDES",
    "NITRATE", "SULFATE", "NITRILE", "ALKYNE", "ALLENE", "AMIDE", "IMINE", "OXIME", "CYANO",
    "ALKOXIDE", "PHENOXIDE", "THIOLATE", "SELENOLATE", "PHOSPHINE", "ARSINE", "STIBINE",
    "AMINE", "IMIDO", "NITRIDO", "OXO", "PEROXO", "SUPEROXO", "DINITROGEN",
    "DIHYDROGEN", "DIOXYGEN", "CARBONYL", "CARBONYLS", "CYCLOPENTADIENYL", "ARENE", "ARENES",
    "FERROCENE", "CUBANE", "CRYPTAND", "CROWN", "MACROCYCLE", "MACROCYCLES", "CLUSTER",
}


def _words_from_file(path):
    words = set()
    if path and os.path.exists(path):
        with open(path, encoding="utf-8", errors="ignore") as fh:
            for line in fh:
                w = line.strip()
                if w:
                    words.add(w.upper())
    return words


def _walk_text_files(folder):
    for root, dirs, files in os.walk(folder):
        dirs[:] = [d for d in dirs if d not in ("__pycache__", ".git", ".pytest_cache")]
        for f in sorted(files):
            yield os.path.join(root, f)


def _comment_and_string_lines(src):
    """Yield (line_no, text) for every comment and string literal in a Python source."""
    try:
        for tok in tokenize.generate_tokens(io.StringIO(src).readline):
            if tok.type == tokenize.COMMENT:
                yield tok.start[0], tok.string
            elif tok.type == tokenize.STRING:
                for i, ln in enumerate(tok.string.splitlines()):
                    yield tok.start[0] + i, ln
    except (tokenize.TokenError, SyntaxError, IndentationError):
        for i, ln in enumerate(src.splitlines(), 1):
            yield i, ln


def _looks_german(text):
    # proper names with an umlaut are not German prose
    if UMLAUT_RE.search(text.replace("Pyykkö", "").replace("Schrödinger", "").replace("Hückel", "")):
        return True
    words = [w.lower() for w in WORD_RE.findall(text)]
    n = sum(1 for w in words if w in GERMAN_WORDS)
    return n >= 2 or (n == 1 and len(words) <= 3)


def _json_has_positions(path):
    try:
        with open(path, encoding="utf-8") as fh:
            data = json.load(fh)
    except Exception:
        return False
    stack = [data]
    seen = 0
    while stack and seen < 200000:
        seen += 1
        obj = stack.pop()
        if isinstance(obj, dict):
            for k, v in obj.items():
                if k in ("pos", "positions", "coords", "coordinates", "xyz", "cart") and isinstance(v, list) and v:
                    first = v[0]
                    if isinstance(first, list) and len(first) == 3 and all(isinstance(x, (int, float)) for x in first):
                        return True
                stack.append(v)
        elif isinstance(obj, list):
            stack.extend(obj)
    return False


def scan_folder(folder, allow, max_hits=0, summary=False, extra_patterns=None, only=None):
    hits = []
    per_file = {}

    def add(path, line, cat, excerpt):
        if only and cat not in only:
            return
        hits.append((path, line, cat, excerpt.strip()[:160]))
        per_file.setdefault(path, {}).setdefault(cat, 0)
        per_file[path][cat] += 1

    for path in _walk_text_files(folder):
        rel = os.path.relpath(path, folder)
        base = os.path.basename(path)
        if base in SELF_EXEMPT:
            continue
        ext = os.path.splitext(base)[1].lower()
        if ext in CRYSTAL_EXT:
            add(rel, 0, "crystal", "crystal structure file type")
            continue
        if ext == ".xyz" and REFCODE_RE.fullmatch(os.path.splitext(base)[0] or ""):
            add(rel, 0, "crystal", "xyz file named like a refcode")
            continue
        if ext == ".json" and _json_has_positions(path):
            add(rel, 0, "crystal", "json carries coordinate arrays")
        if PATH_RE.search(rel):
            add(rel, 0, "private", "file name points at the private workspace")
        if base.lower().endswith(ID_LIST_EXT) or (ext == ".txt" and _is_refcode_list(path)):
            if _is_refcode_list(path):
                add(rel, 0, "refcode_list", "a list of refcode-shaped ids (CSD identifiers are never shipped)")
                continue
        if ext not in TEXT_EXT:
            continue
        try:
            with open(path, encoding="utf-8", errors="replace") as fh:
                src = fh.read()
        except OSError:
            continue
        lines = src.splitlines()
        is_table = ext in (".tsv", ".json", ".csv") or (ext == ".py" and base.startswith("_"))
        for i, ln in enumerate(lines, 1):
            if PATH_RE.search(ln):
                add(rel, i, "path", ln)
            if REGISTER_RE.search(ln):
                add(rel, i, "register", ln)
            if RUN_LABEL_RE.search(ln):
                add(rel, i, "run_label", ln)
            if is_table and i <= 60 and CSD_TABLE_RE.search(ln):
                add(rel, i, "csd_table", ln)
            for m in REFCODE_RE.finditer(ln):
                tok = m.group(1)
                if tok.rstrip("0123456789") in allow or tok in allow:
                    continue
                add(rel, i, "refcode", ln)
                break
            if extra_patterns:
                for pat in extra_patterns:
                    if pat.search(ln):
                        add(rel, i, "extra", ln)
                        break
        segs = _comment_and_string_lines(src) if ext == ".py" else ((i, ln) for i, ln in enumerate(lines, 1))
        for ln_no, text in segs:
            if _looks_german(text):
                add(rel, ln_no, "german", text)

    if summary:
        for path in sorted(per_file):
            cats = per_file[path]
            print(f"{path}: " + ", ".join(f"{k}={v}" for k, v in sorted(cats.items())))
    else:
        for n, (path, line, cat, excerpt) in enumerate(hits):
            if max_hits and n >= max_hits:
                print(f"... {len(hits) - n} more hits")
                break
            print(f"{path}:{line}: {cat}: {excerpt}")
    totals = {}
    for _p, _l, cat, _e in hits:
        totals[cat] = totals.get(cat, 0) + 1
    print(f"TOTAL hits: {len(hits)}  ({', '.join(f'{k}={v}' for k, v in sorted(totals.items()))})")
    return len(hits)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("folders", nargs="*", default=[os.path.dirname(HERE)])
    ap.add_argument("--dict", default="", help="optional word list (one word per line) accepted as English tokens")
    ap.add_argument("--allow", action="append", default=[os.path.join(HERE, "audit_allowlist.txt")],
                    help="file with allowed six-letter tokens, one per line (repeatable)")
    ap.add_argument("--summary", action="store_true", help="per-file counts only")
    ap.add_argument("--max-hits", type=int, default=0, help="print at most N hits (0 = all)")
    ap.add_argument("--only", action="append", default=[], help="restrict to a category (repeatable)")
    ap.add_argument("--pattern", action="append", default=[], help="extra regex to flag")
    args = ap.parse_args(argv)

    allow = set(BUILTIN_ALLOW) | _words_from_file(args.dict)
    for f in args.allow:
        allow |= _words_from_file(f)
    extra = [re.compile(p) for p in args.pattern]
    total = 0
    for folder in args.folders:
        if not os.path.isdir(folder):
            print(f"not a folder: {folder}", file=sys.stderr)
            return 2
        total += scan_folder(folder, allow, max_hits=args.max_hits, summary=args.summary,
                             extra_patterns=extra, only=set(args.only) or None)
    return 1 if total else 0


if __name__ == "__main__":
    sys.exit(main())
