"""Pick the frames of an ensemble that have asked-for properties (the product query).

``describe`` reads one frame into a record, ``pick`` returns the frames of an
ensemble whose records satisfy every condition.  Nothing new is measured here:
each field is read by a reader WEDDELL already has.

    field             reader
    CN, shape, tau    detectors/metric_coord_shape.coord_shape (best-fit polyhedron, CShM)
    donors, ML        the donor list of the same module (the eye's M-D criterion)
    hapto             its eta-face reading (a face counts as ONE donor in CN)
    n_hard, clean     delfin.common.weddell_judge.judge_xyz (the judge as shipped)
    F, F_met, F_lig   bench/fine_order.fine_score (COD coordinate surprise, mean)

Conditions (``where``): terms joined by ``;`` -- all must hold.

    clean | hard                  no hard finding | at least one
    n_hard, nat   = != < <= > >=  integer
    F, F_met, F_lig, Z, max_s  < <= > >=  number
    CN            = != < <= > >=  integer
    M             = !=            element of the centre
    shape         = !=            polyhedron label of the eye, e.g. OC-6, SP-4, T-4, TBP-5
    tau           < <= > >=       tau4 (CN4) / tau5 (CN5) of the centre; see the Rules below
    donors        = !=            donor set as a formula, e.g. N4Cl2 (sigma donors, order free)
    n(E)          = != < <= > >=  number of donor atoms of element E
    ML(E)         < <= > >=       EVERY M-E distance of the centre, in Angstrom; ML alone: every donor
    hapto         = != < <= > >=  hapticity of an eta face of the centre (0 = the centre has none)

example:  "CN=6; ML(N)<2.10; clean; F<1.3"

Rules.  Conditions on a centre (CN, M, shape, donors, n, ML, hapto, tau) must all
hold at the SAME metal centre; a frame with several centres matches when one
of them does.  A condition that cannot be judged (no table for F, no reading
for clean, no metal, a coordination number without a reference polyhedron)
is "cannot judge" and never a hit.  The shape field is the best-fit label of
``metric_coord_shape.coord_shape``, whose CShM is computed with the metal NOT
as a vertex (a switch is coming); for CN4 a ``tau4`` condition is more reliable
than the shape label.  ``tau`` is tau4 for CN4 and tau5 for CN5 (None for any
other CN, which a condition reads as "cannot judge").  A query without a hit
returns nothing and says which condition excluded every frame; it never returns
the next best frame.  Isomer labels (cis/trans, fac/mer, Delta/Lambda) are not
offered: every field here is the same for a frame and its mirror image.

One frame per isomer (switch WEDDELL2_ISOKEY2, off by default).  With the
switch on, ``pick(..., one_per_isomer=True)`` and ``--one-per-isomer`` keep,
of the frames that satisfy the conditions, the first of each isomer in the
order of the pick (best fine order first): the isomer is the noise-tolerant
group of ``bench/isomer_key2`` at the level ``isomer_level`` (strict: a
chiral frame and its mirror image are two isomers; mirror: they are one;
coord, coord_mirror: only the configuration at the metal counts).  With the
switch off the option is refused and nothing reads isomer_key2.

Command lines:  delfin weddell pick ENSEMBLE.xyz --where "CN=6; clean"
                python -m delfin.weddell.bench.frame_query ENSEMBLE.xyz --where "CN=6; clean"
                [--one-per-isomer [--isomer-level strict|mirror|coord|coord_mirror]]
"""
from __future__ import annotations

import operator
import os
import re
from collections import Counter
from typing import Any, Dict, List, Optional, Sequence, Tuple, Union

import numpy as np

from delfin.weddell.bench import fine_order as _fine
from delfin.weddell.detectors import metric_coord_shape as _shape
from delfin.common.control_chars import strip_terminal_controls as strip_control

try:                                   # the member may not be installed yet: F then cannot judge
    from delfin.weddell.detectors import cod_coord_likelihood as _ccl
except ImportError:                    # pragma: no cover - depends on the installed detectors
    _ccl = None

#: C-C limit of the eye's eta-face reader (metric_coord_shape._hapto_donors, cc_max): without the
#: likelihood member's distance graph the claimed ring atoms are grouped into faces by this limit,
#: which is the rule that claimed them.
FACE_CC_MAX = 1.75
#: Levels of the isomer grouping (bench/isomer_key2, switch WEDDELL2_ISOKEY2).
ISOMER_LEVELS = ("strict", "mirror", "coord", "coord_mirror")
ISOKEY2_OFF = ("one frame per isomer needs the isomer key of bench/isomer_key2: "
               "set WEDDELL2_ISOKEY2=1 (bench switch, off by default)")

_OPS = {"=": operator.eq, "!=": operator.ne, "<": operator.lt, "<=": operator.le,
        ">": operator.gt, ">=": operator.ge}
_ALL = ("=", "!=", "<", "<=", ">", ">=")
_WINDOW = ("<", "<=", ">", ">=")
_SAME = ("=", "!=")
#: field -> (level, value kind, allowed operators, takes an element argument: never / may / must)
FIELDS = {
    "n_hard": ("frame", "int", _ALL, "never"), "nat": ("frame", "int", _ALL, "never"),
    "F": ("frame", "float", _WINDOW, "never"), "F_met": ("frame", "float", _WINDOW, "never"),
    "F_lig": ("frame", "float", _WINDOW, "never"), "Z": ("frame", "float", _WINDOW, "never"),
    "max_s": ("frame", "float", _WINDOW, "never"),
    "CN": ("centre", "int", _ALL, "never"), "M": ("centre", "element", _SAME, "never"),
    "shape": ("centre", "label", _SAME, "never"), "donors": ("centre", "formula", _SAME, "never"),
    "n": ("centre", "int", _ALL, "must"), "ML": ("centre", "float", _WINDOW, "may"),
    "hapto": ("centre", "int", _ALL, "never"), "tau": ("centre", "float", _WINDOW, "never"),
}
_VERDICT_FIELDS = ("n_hard", "clean", "hard")
_FINE_FIELDS = ("F", "F_met", "F_lig", "Z", "max_s")
_TERM = re.compile(r"^([A-Za-z_]+)(?:\(([A-Za-z]*)\))?\s*(<=|>=|!=|=|<|>)\s*(\S.*)$")
_FORMULA = re.compile(r"([A-Z][a-z]?)(\d*)")
NOT_JUDGED = "no reading of the judge"
NO_CENTRE = "no metal centre"

Frame = Tuple[Sequence[str], Any]


# ------------------------------------------------------------------ the record
def _fq_formula(counts: Dict[str, int]) -> str:
    return "".join(f"{e}{counts[e] if counts[e] > 1 else ''}" for e in sorted(counts))


def _fq_faces(syms: Sequence[str], pts: np.ndarray, claimed) -> List[int]:
    """Sizes of the eta faces: the claimed ring atoms grouped by the distance graph."""
    left = set(claimed)
    if not left:
        return []
    if _ccl is not None:
        adj, _mm = _ccl.rx_graph(list(syms), pts)
    else:
        ring = sorted(left)
        adj = {a: {b for b in ring if b != a and float(np.linalg.norm(pts[a] - pts[b])) < FACE_CC_MAX}
               for a in ring}
    sizes = []
    while left:
        stack, face = [left.pop()], 1
        while stack:
            for b in adj[stack.pop()]:
                if b in left:
                    left.discard(b)
                    stack.append(b)
                    face += 1
        sizes.append(face)
    return sorted(sizes, reverse=True)


def _fq_centres(syms: List[str], pts: np.ndarray, shape: bool) -> List[Dict[str, Any]]:
    shapes = {r["metal"]: r for r in _shape.coord_shape(syms, pts)} if shape else {}
    out = []
    for m, sym in enumerate(syms):
        if not _shape.bd._is_metal(sym):
            continue
        donors = _shape._donors(syms, pts, m)
        reps, claimed = _shape._hapto_donors(syms, pts, m)
        faces = _fq_faces(syms, pts, claimed)
        sigma = donors[:len(donors) - len(reps)] if reps else donors
        counts = dict(Counter(syms[d] for d in sigma))
        dist: Dict[str, List[float]] = {}
        for d in sigma:
            dist.setdefault(syms[d], []).append(float(np.linalg.norm(pts[d] - pts[m])))
        rec = shapes.get(m, {})
        name = rec.get("shape")
        out.append({
            "M": sym, "CN": len(donors),
            "shape": name.split()[0] if name else None, "shape_name": name,
            "cshm": rec.get("cshm"), "tau": rec.get("tau"),
            "donors": _fq_formula(counts), "donor_counts": counts,
            "ML": {e: sorted(v) for e, v in sorted(dist.items())},
            "hapto": faces,
        })
    out.sort(key=lambda c: (c["M"], c["CN"], c["donors"], c["hapto"],
                            [round(x, 3) for v in c["ML"].values() for x in v]))
    return out


def describe(symbols: Sequence[str], coords: Any, smiles: Optional[str] = None, *,
             table: Any = None, reading: Optional[Dict[str, Any]] = None,
             judge: bool = False, config: str = "best", shape: bool = True,
             fine: bool = True) -> Dict[str, Any]:
    """The property record of one frame.

    ``{nat, n_centers, centers, n_hard, n_findings, clean, F, F_met, F_lig, Z,
    max_s, fine_reason}``.  ``centers`` lists every metal centre as ``{M, CN,
    shape, shape_name, cshm, tau, donors, donor_counts, ML, hapto}`` in an
    order that does not depend on the atom numbering; no field carries an
    atom index.  The verdict fields come from *reading* (a frame record of the
    judge) or, with *judge*, from ``judge_xyz`` under *config*; otherwise they
    are None, which a condition reads as "cannot judge".  The F fields are
    None when there is no COD table (``fine_reason`` says so).
    """
    syms = [_fine._fine_symbol(s) for s in symbols]
    pts = np.asarray(coords, float).reshape(-1, 3)
    centres = _fq_centres(syms, pts, shape)
    if reading is None and judge:
        reading = judge_frames([(syms, pts)], smiles, config)[0]
    reading = reading or {}
    n_hard = reading.get("n_hard")
    if reading.get("error") or not isinstance(n_hard, int):
        n_hard = None
    score = _fine.fine_score(syms, pts, table) if fine else {"judged": False, "reason": "not asked"}
    judged = bool(score.get("judged"))
    return {
        "nat": len(syms), "n_centers": len(centres), "centers": centres,
        "shape_asked": bool(shape),
        "n_hard": n_hard,
        "n_findings": reading.get("n_findings") if n_hard is not None else None,
        "clean": (n_hard == 0) if n_hard is not None else None,
        "F": score["F"] if judged else None,
        "F_met": score["F_met"] if judged else None,
        "F_lig": score["F_lig"] if judged else None,
        "Z": score["Z"] if judged else None,
        "max_s": score["max"]["s"] if judged else None,
        "fine_reason": None if judged else score.get("reason"),
    }


#: the record of one frame under its historical name (bench/frame_query.py and
#: earlier callers of describe_frame); describe is the public name.
describe_frame = describe


def judge_frames(frames: Sequence[Frame], smiles: Optional[str] = None,
                 config: str = "best") -> List[Dict[str, Any]]:
    """The judge's frame records for *frames* (``judge_xyz``, every frame, one call)."""
    from delfin.common.weddell_judge import judge_xyz
    blocks = []
    for syms, pts in frames:
        pts = np.asarray(pts, float).reshape(-1, 3)
        rows = [f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}" for s, p in zip(syms, pts)]
        blocks.append("\n".join([str(len(rows)), ""] + rows))
    record = judge_xyz("\n".join(blocks) + "\n", smiles, mode="full", frames="all", config=config)
    out: List[Dict[str, Any]] = [{"error": record.get("error") or "not judged"} for _ in frames]
    for fr in record.get("frames") or []:
        k = fr.get("index")
        if isinstance(k, int) and 0 <= k < len(out):
            out[k] = fr
    return out


# ------------------------------------------------------------------ the conditions
def _fq_parse_formula(text: str) -> Dict[str, int]:
    counts: Dict[str, int] = {}
    pos = 0
    for mt in _FORMULA.finditer(text):
        if mt.start() != pos:
            break
        counts[mt.group(1)] = counts.get(mt.group(1), 0) + int(mt.group(2) or 1)
        pos = mt.end()
    if pos != len(text) or not counts:
        raise ValueError(f"not a donor formula: {text!r} (write it like N4Cl2)")
    return counts


def _fq_parse_term(text: str) -> Dict[str, Any]:
    raw = text.strip()
    if raw in ("clean", "hard"):
        return {"text": strip_control(raw), "field": raw, "level": "frame", "arg": None, "op": None, "value": None}
    mt = _TERM.match(raw)
    if not mt:
        raise ValueError(f"cannot read the condition {strip_control(raw)!r}: write FIELD OP VALUE, e.g. CN=6 or ML(N)<2.10")
    field, arg, op, value = mt.group(1), mt.group(2), mt.group(3), mt.group(4).strip()
    if field not in FIELDS:
        raise ValueError(f"unknown field {field!r} in {strip_control(raw)!r}; known: clean, hard, {', '.join(FIELDS)}")
    level, kind, ops, takes = FIELDS[field]
    if op not in ops:
        raise ValueError(f"{field} cannot be compared with {op!r} in {raw!r}; allowed: {' '.join(ops)}")
    if (takes == "never" and arg is not None) or (takes == "must" and not arg) or (arg is not None and not arg):
        raise ValueError(f"{raw!r}: {field} " + ("takes no element in brackets" if takes == "never"
                                                  else "needs an element in brackets, e.g. n(N)"))
    try:
        if kind == "int":
            parsed: Any = int(value)
        elif kind == "float":
            parsed = float(value)
        elif kind == "formula":
            parsed = _fq_parse_formula(value)
        elif kind == "element":
            parsed = _fine._fine_symbol(value)
            if not parsed or parsed != value.strip():
                raise ValueError(value)
        else:
            parsed = value
    except ValueError:
        raise ValueError(f"{raw!r}: {value!r} is not a valid value for {field}") from None
    return {"text": strip_control(raw), "field": field, "level": level,
            "arg": _fine._fine_symbol(arg) if arg else None, "op": op, "value": parsed}


def parse_where(where: Union[str, Sequence[str]]) -> List[Dict[str, Any]]:
    """The conditions of *where* (a string or several; terms joined by ``;``).

    Raises ``ValueError`` naming the term for anything outside the documented
    syntax, and for an empty query.
    """
    parts = [where] if isinstance(where, str) else list(where)
    texts = [t for part in parts for t in str(part).split(";") if t.strip()]
    if not texts:
        raise ValueError("empty query: give at least one condition, e.g. CN=6")
    return [_fq_parse_term(t) for t in texts]


def _fq_frame_term(term: Dict[str, Any], rec: Dict[str, Any]) -> Tuple[Optional[bool], str]:
    """(True / False / None = cannot judge, why) of a frame-level term."""
    field = term["field"]
    if field in ("clean", "hard", "n_hard"):
        if rec.get("verdict_geometry_only"):
            return None, "cannot judge (no SMILES: geometry-only judge)"
        if rec["n_hard"] is None:
            return None, NOT_JUDGED
        if field == "n_hard":
            return bool(_OPS[term["op"]](rec["n_hard"], term["value"])), f"n_hard {rec['n_hard']}"
        return (rec["n_hard"] == 0) == (field == "clean"), f"n_hard {rec['n_hard']}"
    value = rec.get(field)
    if value is None:
        if field in _FINE_FIELDS:
            return None, str(rec.get("fine_reason") or "no fine number").replace("cannot judge: ", "")
        return None, NOT_JUDGED
    return bool(_OPS[term["op"]](value, term["value"])), f"{field} {value:.4g}"


def _fq_centre_term(term: Dict[str, Any], centre: Dict[str, Any]) -> Tuple[Optional[bool], str]:
    """(True / False / None = cannot judge, why) of a centre-level term at one centre."""
    field, op, want = term["field"], _OPS[term["op"]], term["value"]
    if field == "CN":
        return bool(op(centre["CN"], want)), f"CN {centre['CN']}"
    if field == "M":
        return bool(op(centre["M"], want)), f"M {centre['M']}"
    if field == "shape":
        if centre["shape"] is None:
            return None, f"no reference polyhedron for CN {centre['CN']}"
        same = want.lower() in (centre["shape"].lower(), centre["shape_name"].lower())
        return (same if term["op"] == "=" else not same), f"shape {centre['shape']}"
    if field == "donors":
        return bool(op(centre["donor_counts"], want)), f"donors {centre['donors'] or '-'}"
    if field == "n":
        got = centre["donor_counts"].get(term["arg"], 0)
        return bool(op(got, want)), f"n({term['arg']}) {got}"
    if field == "ML":
        dist = (centre["ML"].get(term["arg"], []) if term["arg"]
                else [x for v in centre["ML"].values() for x in v])
        if not dist:
            return False, f"no {term['arg'] or 'sigma'} donor"
        return all(op(x, want) for x in dist), "ML " + " ".join(f"{x:.3f}" for x in dist)
    if field == "tau":
        # tau is tau4 for CN4, tau5 for CN5 (metric_coord_shape.coord_shape); None
        # for any other CN, which a condition reads as "cannot judge".
        if centre["tau"] is None:
            return None, f"no tau for CN {centre['CN']} (tau4 is CN4, tau5 is CN5)"
        return bool(op(centre["tau"], want)), f"tau {centre['tau']:.3f}"
    faces = centre["hapto"] or [0]                                   # hapto
    if term["op"] == "!=":
        return want not in faces, f"hapto {faces}"
    return any(op(h, want) for h in faces), f"hapto {faces}"


def _fq_judge_frame(terms: List[Dict[str, Any]],
                    rec: Dict[str, Any]) -> Tuple[bool, Optional[str], List[Optional[bool]]]:
    """(all hold?, first excluding reason, per-term results) of one record."""
    alone: List[Optional[bool]] = []
    reason: Optional[str] = None
    alive = list(rec["centers"])
    for term in terms:
        ok: Optional[bool]
        if term["level"] == "frame":
            ok, why = _fq_frame_term(term, rec)
            alone.append(ok)
        elif not rec["centers"]:
            ok, why = None, NO_CENTRE
            alone.append(None)
        else:
            every = [_fq_centre_term(term, c)[0] for c in rec["centers"]]
            alone.append(True if any(every) else (None if all(r is None for r in every) else False))
            here = [(c, _fq_centre_term(term, c)) for c in alive]
            passed = [c for c, r in here if r[0]]
            if passed:
                ok, why, alive = True, "", passed
            else:
                ok = None if here and all(r[0] is None for _c, r in here) else False
                why = "; ".join(sorted({r[1] for _c, r in here}))
        if reason is None and not ok:
            reason = f"cannot judge: {term['text']} ({why})" if ok is None else f"{term['text']}: {why}"
            alive = []
    return reason is None, reason, alone


def pick(frames: Sequence[Frame], where: Union[str, Sequence[str]], smiles: Optional[str] = None, *,
         table: Any = None, readings: Optional[Sequence[Dict[str, Any]]] = None,
         judge: Optional[bool] = None, config: str = "best", sort: str = "fine",
         top: Optional[int] = None, one_per_isomer: bool = False,
         isomer_level: str = "strict") -> Dict[str, Any]:
    """The frames of an ensemble that satisfy every condition of *where*.

    *frames* are ``(symbols, coords)`` pairs.  Returns ``{picked, records,
    rejected, conditions, note}``: ``picked`` the frame indices (best fine
    order first with ``sort="fine"``, input order with ``"input"``; *top* keeps
    that many), ``records`` the record of every frame, ``rejected`` the first
    excluding condition of every frame not matched, ``conditions`` how many
    frames satisfy each condition alone, and ``note`` -- None when something
    was picked, else which condition excluded every frame.

    The judge runs only when a condition needs the verdict and no *readings*
    are given (*judge* None), always (True) or never (False: such a condition
    is then "cannot judge").  The fine number is read only when a condition or
    the sort needs it.

    *one_per_isomer* (switch WEDDELL2_ISOKEY2 only; refused when it is off)
    keeps the first picked frame of each isomer group of
    :func:`isomer_groups` at *isomer_level*, before *top*; the result then
    also carries ``isomer_groups`` (group number per picked frame, None for a
    frame without an isomer record, which is kept), ``isomer_keys`` and
    ``isomer_level``.
    """
    if sort not in ("fine", "input"):
        raise ValueError("sort must be 'fine' or 'input'")
    if one_per_isomer:
        if not isokey2_on():
            raise ValueError(ISOKEY2_OFF)
        if isomer_level not in ISOMER_LEVELS:
            raise ValueError(f"isomer_level must be one of {', '.join(ISOMER_LEVELS)}")
    terms = parse_where(where)
    fields = {t["field"] for t in terms}
    need_verdict = bool(fields & set(_VERDICT_FIELDS))
    ran_judge = readings is None and (judge or (judge is None and need_verdict)) and len(frames)
    if ran_judge:
        readings = judge_frames(frames, smiles, config)
    # P1: a judge without SMILES is geometry-only -- it cannot see graph-dependent
    # problems, so its verdict must never certify a frame as clean (or hard).
    geometry_only = ran_judge and not (smiles or "").strip()
    tab = _fine.resolve_table(table) if (sort == "fine" or fields & set(_FINE_FIELDS)) else None
    records = [describe(s, p, smiles, table=tab,
                        reading=(readings[k] if readings is not None else None),
                        shape=("shape" in fields or "tau" in fields), fine=tab is not None)
               for k, (s, p) in enumerate(frames)]
    # P1: the flag is always present so a consumer never has to guess whether the
    # verdict was geometry-only: True when pick() itself ran the judge without a
    # SMILES, False otherwise (a SMILES was given, or readings were supplied, or
    # the judge was off -- then clean/hard/n_hard are judged as usual).
    for rec in records:
        rec["verdict_geometry_only"] = geometry_only
    for rec in records:
        if rec["fine_reason"] == "not asked":
            rec["fine_reason"] = _fine.no_table_reason()
    matched, rejected = [], {}
    passes = [0] * len(terms)
    cannot = [0] * len(terms)
    for k, rec in enumerate(records):
        ok, reason, alone = _fq_judge_frame(terms, rec)
        for i, a in enumerate(alone):
            passes[i] += a is True
            cannot[i] += a is None
        if ok:
            matched.append(k)
        else:
            rejected[k] = reason
    if sort == "fine" and matched:
        scores = [{"judged": r["F"] is not None, "F": r["F"], "F_met": r["F_met"], "max": {"s": r["max_s"]}}
                  for r in records]
        order = _fine.order_frames_fine(list(frames), scores=scores)
        keep = set(matched)
        matched = [k for k in order if k in keep]
    extra: Dict[str, Any] = {}
    if one_per_isomer:
        groups, keys = isomer_groups([frames[k] for k in matched], isomer_level)
        first, kept = set(), []
        for k, g in zip(matched, groups):
            if g is None or g not in first:       # a frame without an isomer record is never merged
                kept.append(k)
                if g is not None:
                    first.add(g)
        extra = {"isomer_groups": dict(zip(matched, groups)), "isomer_keys": dict(zip(matched, keys)),
                 "isomer_level": isomer_level}
        matched = kept
    if top is not None:
        matched = matched[:max(0, int(top))]
    conditions = [{"text": t["text"], "n_pass": passes[i], "n_cannot_judge": cannot[i]}
                  for i, t in enumerate(terms)]
    note = None
    if not matched:
        n = len(records)
        dead = [c for c in conditions if c["n_pass"] == 0]
        if dead:
            note = "; ".join(
                f"{c['text']} excludes every frame (0 of {n} satisfy it"
                + (f", cannot judge in {c['n_cannot_judge']}" if c["n_cannot_judge"] else "") + ")"
                for c in dead)
        else:
            note = ("no single condition excludes every frame, together they do: "
                    + ", ".join(f"{c['text']} ({c['n_pass']} of {n})" for c in conditions))
    out = {"picked": matched, "records": records, "rejected": rejected,
           "conditions": conditions, "note": note}
    out.update(extra)
    return out


# ------------------------------------------------------------------ one frame per isomer (switch)
def isokey2_on() -> bool:
    """The switch of bench/isomer_key2, read here so that nothing imports it while it is off."""
    return os.environ.get("WEDDELL2_ISOKEY2", "0") == "1"


def isomer_groups(frames: Sequence[Frame],
                  level: str = "strict") -> Tuple[List[Optional[int]], List[Optional[str]]]:
    """(group number, key at *level*) of each frame by bench/isomer_key2 (switch on only).

    The groups are ``isomer_key2.group_frames`` (equal keys, or the key of one
    among the alternatives of the other), numbered in the order of *frames*;
    a frame the key cannot read has group and key None.
    """
    if not isokey2_on():
        raise ValueError(ISOKEY2_OFF)
    if level not in ISOMER_LEVELS:
        raise ValueError(f"isomer level must be one of {', '.join(ISOMER_LEVELS)}")
    from delfin.weddell.bench import isomer_key2 as _iso
    records: List[Optional[Dict[str, Any]]] = []
    for syms, pts in frames:
        try:
            records.append(_iso.read_frame([_fine._fine_symbol(s) for s in syms],
                                           np.asarray(pts, float).reshape(-1, 3)))
        except Exception:                               # noqa: BLE001 - unreadable = no record
            records.append(None)
    groups = _iso.group_frames(records, mirror=level in ("mirror", "coord_mirror"),
                               coord=level.startswith("coord"))
    return groups, [rec[level] if rec else None for rec in records]


# ------------------------------------------------------------------ command line
def format_record(index: int, rec: Dict[str, Any]) -> str:
    """One printed line of a frame record."""
    parts = [str(index)]
    asked = rec.get("shape_asked", True)
    for c in rec["centers"]:
        ml = ",".join(f"{e}:" + "/".join(f"{x:.3f}" for x in v) for e, v in c["ML"].items())
        shape = c["shape"] or ("-" if asked else "?")
        parts.append(f"[{c['M']} CN={c['CN']} shape={shape} donors={c['donors'] or '-'} "
                     f"ML={ml or '-'} hapto={'+'.join(str(h) for h in c['hapto']) or '0'}]")
    if not rec["centers"]:
        parts.append("[no metal centre]")
    parts.append("n_hard=" + ("not-judged" if rec["n_hard"] is None else str(rec["n_hard"])))
    parts.append("F=" + ("cannot-judge" if rec["F"] is None else f"{rec['F']:.3f}"))
    return " ".join(parts)


def main(argv: Optional[Sequence[str]] = None) -> int:
    """The bench command line: ``python -m delfin.weddell.bench.frame_query``."""
    import argparse

    from delfin.weddell.bench import fine_order as _fine

    ap = argparse.ArgumentParser(
        prog="python -m delfin.weddell.bench.frame_query",
        description="Pick the frames of an xyz ensemble by geometric properties "
                    "(see the module text for the conditions). Without --where every frame is described.")
    ap.add_argument("ensemble", help="xyz file with one or more frames")
    ap.add_argument("--where", action="append", default=[], help='conditions, e.g. "CN=6; ML(N)<2.10; clean"')
    ap.add_argument("--smiles", help="SMILES for the judge (optional)")
    ap.add_argument("--table", help="COD coordinate table for F (default: the likelihood member's lookup)")
    ap.add_argument("--config", default="best", help="judge configuration for clean / hard / n_hard")
    ap.add_argument("--sort", default="fine", choices=("fine", "input"))
    ap.add_argument("--top", type=int)
    ap.add_argument("--no-judge", action="store_true", help="never start the judge")
    ap.add_argument("--one-per-isomer", action="store_true",
                    help="keep the first picked frame of each isomer (needs WEDDELL2_ISOKEY2=1)")
    ap.add_argument("--isomer-level", default="strict", choices=ISOMER_LEVELS,
                    help="isomer level of --one-per-isomer (strict: mirror images are two isomers)")
    a = ap.parse_args(argv)
    with open(a.ensemble, encoding="utf-8", errors="replace") as fh:
        frames = [(s, p) for _c, s, p in _fine.frames_of_xyz(fh.read())]
    if a.one_per_isomer and not a.where:
        print("# --one-per-isomer works on picked frames: give --where too, e.g. --where clean")
        return 2
    if not a.where:
        print("# frame [M CN shape donors ML hapto] n_hard F")
        for k, (s, p) in enumerate(frames):
            print(format_record(k, describe(s, p, a.smiles, table=a.table)))
        return 0
    iso = {"one_per_isomer": True, "isomer_level": a.isomer_level} if a.one_per_isomer else {}
    try:
        got = pick(frames, a.where, a.smiles, table=a.table, config=a.config, sort=a.sort, top=a.top,
                   judge=False if a.no_judge else None, **iso)
    except ValueError as exc:
        print(f"# {exc}")
        return 2
    print(f"# {len(got['picked'])} of {len(frames)} frames; "
          + "; ".join(f"{c['text']}: {c['n_pass']}" for c in got["conditions"]))
    if got["note"]:
        print(f"# nothing picked: {got['note']}")
        return 1
    if iso:
        n_iso = len({g for g in got["isomer_groups"].values() if g is not None})
        print(f"# one frame per isomer ({got['isomer_level']}): {n_iso} isomer(s) among "
              f"{len(got['isomer_groups'])} frame(s) that satisfy the conditions")
    for k in got["picked"]:
        line = format_record(k, got["records"][k])
        if iso:
            g, key = got["isomer_groups"][k], got["isomer_keys"][k]
            line += f" isomer={'-' if g is None else g + 1} key={(key or '-')[:12]}"
        print(line)
    return 0