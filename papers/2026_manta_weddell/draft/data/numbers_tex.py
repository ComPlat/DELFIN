#!/usr/bin/env python3
"""numbers_tex.py -- turn the number registry into LaTeX macros (data/numbers.tex).

Reads data/paper_numbers.json (written by build_paper_data.py from one eye reading) and
data/curated_numbers.json (hand-curated numbers with source), flattens every scalar into one
key and writes data/numbers.tex, which the manuscript reads through pn_macros.tex:

    \\PN{all.n_frames}          -> 147\\,024    (default: the stored value as written)
    \\PN[1]{all.hard_frame_pct} -> 57.0        (fixed number of decimals, round half up)

Key scheme
    top-level key of paper_numbers.json, then one dot-separated slug per nesting level;
    list elements are named by their 'label', 'cls' or 'operation' field when that is unique
    in the list, otherwise by their index.  Slug = lower case, '<=' -> 'le', '>=' -> 'ge',
    '+' -> 'plus', every other non-alphanumeric run -> '_'.
    Curated numbers are read from curated_numbers.json directly (prefix 'curated.'), so a new
    curated key reaches the manuscript without re-running the eye reading.
    A few DERIVED keys (percentages of fractions, differences, (1-p)^n, row counts of the
    shipped configuration) are computed here from registry values; each carries its formula
    as definition in numbers.tex.

Formatting
    integer part >= 10000 gets thin-space groups ('\\,'), as in the draft; negative values are
    set with a math minus.  Booleans and nulls are not exported.

Used by build_paper_data.py (end of every run, and `--numbers-only`).  Standard library only.
"""
from __future__ import annotations

import csv
import json
import os
import re
import sys
from decimal import Decimal, ROUND_HALF_UP

HERE = os.path.dirname(os.path.abspath(__file__))
PN_JSON = os.path.join(HERE, "paper_numbers.json")
CUR_JSON = os.path.join(HERE, "curated_numbers.json")
SI_JSON = os.path.join(HERE, "si_analysis_numbers.json")   # written by si_analyses.py
CONFIG_CSV = os.path.join(HERE, "supplementary", "shipped_configuration.csv")
OUT_TEX = os.path.join(HERE, "numbers.tex")
MAX_PREC = 4
NAME_FIELDS = ("label", "cls", "operation")


def pn_slug(s) -> str:
    s = str(s).lower().replace("<=", " le ").replace(">=", " ge ").replace("+", " plus ")
    s = re.sub(r"[^a-z0-9]+", "_", s).strip("_")
    return s or "x"


def pn_flatten(prefix, v, out, meta):
    """Collect scalar leaves as out[key] = (value, definition, source)."""
    if isinstance(v, bool) or v is None:
        return
    if isinstance(v, dict):
        for k, x in v.items():
            pn_flatten(f"{prefix}.{pn_slug(k)}", x, out, meta)
        return
    if isinstance(v, list):
        names = None
        for f in NAME_FIELDS:
            vals = [x.get(f) for x in v if isinstance(x, dict)]
            if len(vals) == len(v) and all(vals) and len(set(vals)) == len(vals):
                names = [pn_slug(x) for x in vals]
                break
        for i, x in enumerate(v):
            pn_flatten(f"{prefix}.{names[i] if names else i}", x, out, meta)
        return
    out[prefix] = (v,) + meta


def pn_collect():
    pn = json.load(open(PN_JSON))
    cur = json.load(open(CUR_JSON)) if os.path.exists(CUR_JSON) else {}
    out = {}
    for k, e in pn.items():
        if k.startswith("curated.") or k == "meta.outputs":
            continue  # curated numbers are read from their own file below
        if not isinstance(e, dict) or "value" not in e:
            continue
        pn_flatten(pn_slug_key(k), e["value"], out, (e.get("definition", ""), e.get("source", "")))
    for k, e in cur.items():
        if k.startswith("_"):
            continue
        pn_flatten(f"curated.{pn_slug(k)}", e["value"], out, (e.get("definition", ""), e.get("source", "")))
    # numbers of the supplementary analyses (data/si_analyses.py), keys 'si.<analysis>.*'
    if os.path.exists(SI_JSON):
        for k, e in json.load(open(SI_JSON)).items():
            if isinstance(e, dict) and "value" in e:
                pn_flatten(pn_slug_key(k), e["value"], out, (e.get("definition", ""), e.get("source", "")))
    pn_derive(out)
    return out


def pn_slug_key(k):
    return ".".join(pn_slug(p) for p in k.split("."))


def pn_derive(out):
    """Derived keys; each is a pure function of registry values (formula in its definition)."""
    def val(k):
        return out[k][0] if k in out else None

    def put(k, v, d, s):
        if v is not None:
            out[k] = (v, d, s)

    v = val("builder.probe_agreement_frames")
    if v is not None:
        put("builder.probe_agreement_pct", 100.0 * v, "100 * builder.probe_agreement_frames", "derived")
    v = val("curated.crystal_hard_pct.metal_crystals_pct")
    if v is not None:
        put("curated.crystal_hard_pct.metal_crystals_clean_pct", round(100.0 - v, 6),
            "100 - curated.crystal_hard_pct.metal_crystals_pct (own metal crystals without a hard finding)", "derived")
    p = val("curated.and_gate.p_block_per_system")
    if p is not None:
        ns = {val(k) for k in list(out) if re.fullmatch(r"curated\.and_gate\.observations\.\d+\.n", k)}
        ns.add(val("curated.and_gate.landing_pool"))
        for n in sorted(x for x in ns if x is not None):
            put(f"curated.and_gate.pass_pct_n{n}", 100.0 * (1.0 - p) ** n,
                f"100 * (1 - curated.and_gate.p_block_per_system)^{n}", "derived")
    for tool in ("manta", "architector", "molsimplify"):
        a, b = val(f"comparison.bench.{tool}.n_set"), val(f"comparison.bench.{tool}.n_admissible")
        if a is not None and b is not None:
            put(f"comparison.bench.{tool}.n_not_admissible", a - b,
                f"comparison.bench.{tool}.n_set - n_admissible (inputs without a valid ligand specification)", "derived")
    # A/B pairs in the landing trajectory: same reading, rows_<RV>_<run>_off/on.json
    traj = {}
    for k in list(out):
        m = re.fullmatch(r"trajectory_preliminary_mixed_eye\.(\d+)\.rows", k)
        if m:
            r = re.fullmatch(r"rows_(RV\w+?)_(.+)_(off|on)\.json", str(val(k)))
            if r:
                traj[(r.group(1).lower(), pn_slug(r.group(2)), r.group(3))] = m.group(1)
    for (rv, run, arm), i in sorted(traj.items()):
        if arm != "off" or (rv, run, "on") not in traj:
            continue
        j = traj[(rv, run, "on")]
        for f in ("n_hard_frames", "n_frames", "n_clean", "n_valid"):
            a = val(f"trajectory_preliminary_mixed_eye.{i}.{f}")
            b = val(f"trajectory_preliminary_mixed_eye.{j}.{f}")
            if a is None or b is None:
                continue
            src = "derived from trajectory_PRELIMINARY_mixed_eye"
            put(f"ab.{run}.{rv}.delta_{f}", b - a, f"{f}(on arm) - {f}(off arm), both arms read by {rv.upper()}", src)
            put(f"ab.{run}.{rv}.absdelta_{f}", abs(b - a),
                f"|{f}(on arm) - {f}(off arm)|, both arms read by {rv.upper()}", src)
    if os.path.exists(CONFIG_CSV):
        cats = [r["category"] for r in csv.DictReader(open(CONFIG_CSV))]
        for c in sorted(set(cats)):
            put(f"config.n_{pn_slug(c)}_switches", cats.count(c),
                f"rows of category '{c}' in supplementary/shipped_configuration.csv", "shipped_configuration.csv")


# ----------------------------------------------------------------------------- formatting
def pn_group(intpart: str) -> str:
    if len(intpart) <= 4:  # 4-digit numbers stay ungrouped, as in the draft
        return intpart
    s = []
    while len(intpart) > 3:
        s.insert(0, intpart[-3:])
        intpart = intpart[:-3]
    s.insert(0, intpart)
    return "\\,".join(s)


def pn_fmt_decimal(d: Decimal) -> str:
    neg = d < 0
    t = format(abs(d), "f")
    ip, _, fp = t.partition(".")
    s = pn_group(ip) + ("." + fp if fp else "")
    return ("\\ensuremath{-}" if neg else "") + s


def pn_fmt_default(v) -> str:
    if isinstance(v, int):
        return pn_fmt_decimal(Decimal(v))
    if isinstance(v, float):
        return pn_fmt_decimal(Decimal(repr(round(v, 6))))
    return pn_tex_escape(str(v))


def pn_fmt_precision(v, n: int) -> str:
    d = Decimal(repr(v)) if isinstance(v, float) else Decimal(v)
    return pn_fmt_decimal(d.quantize(Decimal(1).scaleb(-n), rounding=ROUND_HALF_UP))


def pn_tex_escape(s: str) -> str:
    for a, b in (("\\", r"\textbackslash{}"), ("_", r"\_"), ("%", r"\%"), ("&", r"\&"), ("#", r"\#"),
                 ("$", r"\$"), ("{", r"\{"), ("}", r"\}"), ("~", r"\textasciitilde{}"), ("^", r"\^{}")):
        s = s.replace(a, b)
    return s


def pn_oneline(s) -> str:
    return re.sub(r"\s+", " ", str(s)).strip()


def pn_write_tex(out, path=OUT_TEX):
    pn = json.load(open(PN_JSON))
    gen = pn.get("meta.generated", {}).get("value", "?")
    eye = pn.get("meta.eye_version", {}).get("value", "?")
    rows = pn.get("meta.rows_file", {}).get("value", "?")
    L = ["% data/numbers.tex -- GENERATED by data/numbers_tex.py (via build_paper_data.py); do not edit.",
         f"% registry: paper_numbers.json (generated {gen}, eye {eye}, rows {rows}) + curated_numbers.json",
         "% \\PNset{key}{default}{0 dec}{1 dec}{2 dec}{3 dec}{4 dec}; strings carry only the default.",
         "% In the text: \\PN{key} or \\PN[n]{key} (n = 0..4 decimals); see pn_macros.tex.", ""]
    for k in sorted(out):
        v, d, s = out[k]
        L.append(f"% {pn_oneline(d)} [{pn_oneline(s)}]")
        if isinstance(v, (int, float)):
            precs = "".join("{" + pn_fmt_precision(v, n) + "}" for n in range(MAX_PREC + 1))
        else:
            precs = "{}" * (MAX_PREC + 1)
        L.append(f"\\PNset{{{k}}}{{{pn_fmt_default(v)}}}{precs}")
    tmp = path + ".tmp"
    with open(tmp, "w") as fh:
        fh.write("\n".join(L) + "\n")
    os.replace(tmp, path)
    return len(out)


def pn_lookup(key, prec=None):
    """Formatted text of one key (used by the conversion/check tools)."""
    out = pn_collect()
    if key not in out:
        return None
    v = out[key][0]
    if prec is None or not isinstance(v, (int, float)):
        return pn_fmt_default(v)
    return pn_fmt_precision(v, prec)


def main(argv=None):
    n = pn_write_tex(pn_collect())
    print(f"ok: {n} number keys -> {OUT_TEX}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
