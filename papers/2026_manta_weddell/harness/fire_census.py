#!/usr/bin/env python
"""fire_census -- on WHICH systems does this builder condition really fire?

WHY THIS EXISTS.  On 06.-09.08.2026 NINE measurements died at the reach probe before
they said anything about chemistry.  Not a single failure lay with the mechanism;
all nine lay with the SCOPE -- and in six cases with the pool being derived from EYE
fields (coordination number per the eye, defect class per the eye), while the lever
hangs on a BUILDER condition.  The two sets are not the same set.  The eye sees the
FINISHED frame; the builder decides on intermediate states that no longer stand in
the frame.

Two tools already existed for this, and both answer a DIFFERENT question:

    scope_census        "is the code path reachable at all?"  statically, over all systems
    reach probe         "does any byte change?"               after building BOTH arms

Between them sat exactly what had been missing nine times: the SET.  This one:

    python harness/fire_census.py DELFIN_FFFREE_TPR6 --pool results/pool_full_1000.txt
    python harness/fire_census.py TPR6,HIGHCN,CN3_PYRAMIDAL --nsystems 300   (ONE build, N answers)

    1. resolves the switch to LINE NUMBERS -- not the reading line (which runs even
       when the switch is off), but the first line of the block it GUARDS,
    2. builds ONE arm with LOOP_FIRE_TRACE and the switch ON (loop.py --build-only),
    3. writes out the systems on which the block actually ran as the POOL.

Afterwards an A/B on this pool can no longer be reach-less by construction, and "has
no effect" is separated from "did not run" -- which was impossible all this week.

⚠ WHAT IT IS NOT.  The fire pool is a DIAGNOSTIC tool, not a landing basis.  A pool
enriched toward the target condition can by construction only show that the lever
helps where it fires -- never that it does nothing to the rest.  That is exactly how
TPR6 failed on 08.08. (n=17).  Landing follows the rule of 09.08. on >= 5000 systems,
and the gate in loop.py enforces that itself (landing_gate.sample).  The fire census
tells you BEFOREHAND whether these two hours are worth it at all.

    <F1,F2,...>       several switches in ONE build.  ⚠ all of them are ON at the same
                      time and can shadow each other -- good for triage, not for a verdict.
    --solo            one build PER switch (more expensive, but without shadowing)
    --lines           only show the resolved lines, build nothing (seconds)
    --line F.py:1234  set one line by hand (repeatable); overrides the resolution
    --nsystems N      build only the first N systems
    --label L         archive/output name (default: fire_<short switch form>)
    --reuse           evaluate an existing results/fire_<label>.json, do not rebuild
"""
from __future__ import annotations

import ast
import json
import os
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
MANTA2 = HERE.parent
RESULTS = Path(os.environ.get("MANTA2_RESULTS", str(MANTA2 / "results")))
POOLS = HERE / "pools"

sys.path.insert(0, str(HERE))
import scope_census as sc                                                  # noqa: E402


def _known_env_names() -> set[str]:
    out: set[str] = set()
    for f in sc._files():
        try:
            for m in sc._ENV_RE.finditer(f.read_text()):
                out.add(m.group(1))
        except OSError:
            pass
    return out


def _flagname(f: str) -> str:
    """Short form -> name actually read in the source text.

    ⚠ Do not blindly prefix DELFIN_FFFREE_.  The repo knows three prefixes -- DELFIN_,
    DELFIN_FFFREE_ and the 32 switches with the typo DELFIN_FFREE_ (two F), which for
    that reason never stood in the champion.  Whoever types the wrong name gets "fires
    nowhere" and takes it as a statement about the mechanism.  So look it up.
    """
    if f.startswith("DELFIN_"):
        return f
    known = _known_env_names()
    for cand in ("DELFIN_FFFREE_" + f, "DELFIN_" + f, "DELFIN_FFREE_" + f):
        if cand in known:
            if not cand.startswith("DELFIN_FFFREE_"):
                print(f"[fire] {f} is called {cand} in the source text, not DELFIN_FFFREE_{f}.")
            return cand
    return "DELFIN_FFFREE_" + f


def _short(f: str) -> str:
    for p in ("DELFIN_FFFREE_", "DELFIN_FFREE_", "DELFIN_"):
        if f.startswith(p):
            return f[len(p):].lower()
    return f.lower()


def _first_exec(body: list) -> int | None:
    """First line of a block onto which a LINE event actually falls when executing.

    A DOCSTRING is not such a line.  CPython puts it into ``co_consts`` when compiling;
    no bytecode stands for it in the body, so the tracer can never see it.  Whoever
    takes ``body[0].lineno`` gets, for every documented function, a line that runs 0
    times by construction -- and then reads it as "0 % reach the code".  That is exactly
    how the DENOMINATOR 0/990 for ``assemble_from_config`` came about on 14.08., which
    converter_backend calls at six places.
    """
    for st in body:
        if isinstance(st, ast.Expr) and isinstance(st.value, ast.Constant) \
                and isinstance(st.value.value, str):
            continue                      # docstring / bare string -> no bytecode
        return st.lineno
    return None


def _flag_predicates(flag: str) -> dict[str, str]:
    """THIRD SHAPE: the switch is read in a PREDICATE FUNCTION.

        joint_declash.py:110   def _enabled() -> bool:
                                   return os.environ.get("...JOINT_DECLASH", "0") == "1"
        assemble_complex.py    if _enabled():          <- the guarded block hangs on the CALL
                                   <block>

    This shape was invisible to the census, and doubly so: it knows only if-tests and
    assignments, AND it skips every file in which the flag name does not stand verbatim
    next to an `os.environ` -- that is exactly the file holding the guarded blocks.
    The report said "⛔ NO guarded block resolvable", which looks like a finding about
    the CODE and is one about the TOOL.

    ⚠ MODULE-EXACT ONLY, NEVER JUST BY NAME.  The predicate name is NOT unique in the
    repo: `_enabled` exists in joint_declash.py (reads JOINT_DECLASH) and in
    sphere_flex.py (reads SPHERE_FLEX), plus `_is_enabled`, `_orbit_enum_enabled`,
    `recalc_enabled`.  Whoever compares only the name assigns the block of
    sphere_flex.py:263 to the switch JOINT_DECLASH and measures the wrong switch --
    exactly the class of mistake where the verdicts were once named after the LABEL
    instead of the ARM.  A call therefore counts only if it
      * stands in the DEFINING file itself, or
      * comes via an import of exactly that module (`from x import NAME`,
        `import x as A` + `A.NAME()`).
    Return: name -> (rel, line, module stem).
    """
    preds: dict[str, tuple[str, int, str]] = {}
    for f in sc._files():
        lines, tree = sc._parsed(f)
        if tree is None:
            continue
        hits = {k for k, ln in enumerate(lines, 1)
                if flag in ln and sc._ENV_RE.search(ln)}
        if not hits:
            continue
        rel = str(f.relative_to(sc.SRC.parent))
        for node in ast.walk(tree):
            if not isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
                continue
            for st in ast.walk(node):
                if isinstance(st, ast.Return) and st.value is not None and st.lineno in hits:
                    preds[node.name] = (rel, node.lineno, f.stem)
                    break
    return preds


def _import_scope(tree) -> tuple[dict[str, str], set[tuple[str, str]]]:
    """(alias -> module stem, {(module stem, directly imported name)}) of a file."""
    alias2stem: dict[str, str] = {}
    direct: set[tuple[str, str]] = set()
    for n in ast.walk(tree):
        if isinstance(n, ast.Import):
            for al in n.names:
                stem = al.name.rsplit(".", 1)[-1]
                alias2stem[al.asname or stem] = stem
        elif isinstance(n, ast.ImportFrom):
            mod_stem = (n.module or "").rsplit(".", 1)[-1]
            for al in n.names:
                # `from .manta import joint_declash [as JD]` -> module alias
                alias2stem[al.asname or al.name] = al.name
                # `from .joint_declash import _enabled` -> direct name from mod_stem
                if mod_stem:
                    direct.add((mod_stem, al.name))
    return alias2stem, direct


def _parent_body(tree) -> dict[int, tuple[list, int]]:
    """id(statement) -> (body list, index).  Needed for the NEGATED case."""
    m: dict[int, tuple[list, int]] = {}
    for p in ast.walk(tree):
        for fld in ("body", "orelse", "finalbody"):
            b = getattr(p, fld, None)
            if isinstance(b, list):
                for i, st in enumerate(b):
                    m[id(st)] = (b, i)
    return m


def _negated(test) -> bool:
    """`if not <switch>:` -- the block is then the SWITCHED-OFF path.

    The most common guard shape in the repo is the early return (joint_declash.py:470):

        if not _enabled():
            return P                <- runs when the switch is OFF

    Whoever traces this line measures the systems on which the switch did NOT act and
    reads them as "fires".  That is the inversion of the finding and the same class of
    mistake as 'removal_never_worse' for an activation run: the arithmetic is right,
    the WORD is not.  The target is therefore the first statement AFTER the if-block.
    """
    return isinstance(test, ast.UnaryOp) and isinstance(test.op, ast.Not)


def _pred_calls(test, preds: dict, this_stem: str, alias2stem: dict,
                direct: set) -> list[str]:
    """Predicate names this if-test CALLS -- checked module-exact."""
    found: list[str] = []
    for n in ast.walk(test):
        if not isinstance(n, ast.Call):
            continue
        if isinstance(n.func, ast.Name):
            nm = n.func.id
            if nm in preds and (preds[nm][2] == this_stem or (preds[nm][2], nm) in direct):
                found.append(nm)                     # own file or directly imported
        elif isinstance(n.func, ast.Attribute):
            nm = n.func.attr
            if nm in preds and isinstance(n.func.value, ast.Name):
                if alias2stem.get(n.func.value.id) == preds[nm][2]:
                    found.append(nm)                 # A.NAME() with A == defining module
    return sorted(set(found))


def resolve_lines(flag: str, verbose: bool = True) -> list[tuple[str, int, str]]:
    """(file, line, why) for every block GUARDed by the switch.

    Three shapes occur in the repo, all are recognized:

        if os.environ.get("FLAG","0") == "1":      <- the read STANDS in the if-test
            <block>
        _on = os.environ.get("FLAG","0") == "1"    <- read in an assignment,
        ...                                           the if tests the variable
        if _on and ...:
            <block>

    3. the read sits in a PREDICATE FUNCTION that the if CALLS -- and that one may
       stand in ANOTHER file than the guarded block (see _flag_predicates).
       This third shape was invisible, and with it JOINT_DECLASH.

    The READING LINE itself is deliberately NOT the target: `os.environ.get` runs even
    when the switch is off.  Tracing it would report "fires on all systems" -- exactly
    the class of answer that cost nine hours of machine time this week.
    """
    out: list[tuple[str, int, str]] = []
    preds = _flag_predicates(flag)
    for f in sc._files():
        lines, tree = sc._parsed(f)
        if tree is None:
            continue
        hits = [k for k, ln in enumerate(lines, 1)
                if flag in ln and sc._ENV_RE.search(ln)]
        # A file without a reading line can still hold GUARDed BLOCKS if it imports the
        # predicate.  It used to be skipped here -- that is why the census reported for
        # JOINT_DECLASH "no block resolvable", although assemble_complex.py has two.
        # The text comparison before it is the BRAKE: without it three additional AST
        # walks run over every file of the repo (smiles_converter.py has 32k lines), and
        # the call ran into the time limit.  An `in` on raw lines costs nothing and
        # excludes >90 % of the files before any tree is walked.
        if not hits:
            if not preds or not any(p in ln for ln in lines for p in preds):
                continue
        rel = str(f.relative_to(sc.SRC.parent))
        alias2stem, direct_imports = _import_scope(tree) if preds else ({}, set())
        pmap = None                       # built only when a negated guard appears
        _blocks: list[int] = []
        # Collect the assignment targets of the reading lines:  _on = ...FLAG...
        assigned: dict[str, int] = {}
        for node in ast.walk(tree):
            if isinstance(node, (ast.Assign, ast.AnnAssign)) and node.lineno in hits:
                tgts = node.targets if isinstance(node, ast.Assign) else [node.target]
                for t in tgts:
                    if isinstance(t, ast.Name):
                        assigned[t.id] = node.lineno
        for node in ast.walk(tree):
            if not isinstance(node, ast.If) or not node.body:
                continue
            t0, t1 = node.test.lineno, getattr(node.test, "end_lineno", node.test.lineno)
            names = {n.id for n in ast.walk(node.test) if isinstance(n, ast.Name)}
            direct = any(t0 <= h <= t1 for h in hits)
            viavar = sorted(n for n in names if n in assigned)
            # The target is the first EXECUTABLE line of the block: the LINE event
            # arises there as soon as the block is entered.  EXCEPT with `if not <flag>:`
            # -- then the block is the OFF path and the target lies AFTER it.
            _pol = ""
            if _negated(node.test):
                if pmap is None:
                    pmap = _parent_body(tree)
                _pb = pmap.get(id(node))
                _nx = _first_exec(_pb[0][_pb[1] + 1:]) if _pb and _pb[1] + 1 < len(_pb[0]) else None
                if _nx is None:
                    continue          # negated guard without continuation -> nothing measurable
                _bl, _pol = _nx, "  [negiert -> Ziel ist der EINGESCHALTETE Pfad dahinter]"
            else:
                _bl = _first_exec(node.body)
            if _bl is None:
                continue
            viapred = _pred_calls(node.test, preds, f.stem, alias2stem, direct_imports)
            if direct:
                out.append((rel, _bl, f"if-Test liest {flag} direkt{_pol}")); _blocks.append(_bl)
            elif viavar:
                out.append((rel, _bl,
                            f"if-Test prueft {'/'.join(viavar)}, gesetzt in Zeile "
                            f"{assigned[viavar[0]]} aus {flag}{_pol}")); _blocks.append(_bl)
            elif viapred:
                _p = preds[viapred[0]]
                out.append((rel, _bl,
                            f"if-Test ruft {viapred[0]}(), das {flag} liest "
                            f"({_p[0]}:{_p[1]}){_pol}")); _blocks.append(_bl)
        # ===== THE DENOMINATOR: HOW MANY SYSTEMS REACH THE CODE AT ALL? =====
        # Without it "fires on 7 of 27" is not interpretable.  Measured on TPR6: the 7 were
        # NOT the TPR-6-capable systems, but simply those that enter the FF-free builder
        # at all (_fffree_isomers runs only under has_metal + FFFREE_BUILDER).
        # I would have taken that for a statement about TPR6; it is one about the
        # coverage of the builder, and it caps EVERY FF-free switch equally.
        #
        # ⛔ 14.08.2026 -- WHY `node.body[0]` DOES NOT STAND HERE.  `assemble_from_config`
        # reported DENOMINATOR 0/990: "0 % enter the code at all", while converter_backend
        # calls the function at 6 places.  The reason is no chemistry and no scope, but
        # CPython: `body[0]` is, for every DOCUMENTED function, the
        # DOCSTRING, and that one is never executed -- it sits in co_consts.  So no line
        # event can fall on it at all.  The DENOMINATOR was thus, for EVERY function with
        # a docstring, structurally null; only `_fffree_isomers` (has none) ever measured.
        # A zero that the measurement itself produces is the most expensive finding of all.
        # Anchor for the DENOMINATOR: the reading lines AND the found blocks.
        #
        # Taking only the reading lines fails in two cases, and both occur:
        #   * the read stands at MODULE LEVEL (`_PLANAR_TOL = ...` in refine.py:53) --
        #     then it wraps no function and no DENOMINATOR arises at all.
        #     That is exactly PLANAR_KEEP, whose "reach 0" since 12.08. stands as
        #     undiagnosed in §4.1: without a denominator it was not interpretable at all.
        #   * the read stands in ANOTHER file than the guarded block (predicate).
        # Purely additive: the DENOMINATOR is never an effect line, it cannot flip a
        # verdict -- it only makes "fires on 0" distinguishable from "was never reached".
        _anchor = list(hits) + _blocks
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
                if any(node.lineno <= h <= (node.end_lineno or node.lineno) for h in _anchor):
                    _ln = _first_exec(node.body)
                    if _ln is not None:
                        out.append((rel, _ln, f"NENNER: Eintritt in {node.name}()"))
    seen, uniq = set(), []
    for rel, ln, why in out:                    # the same line can come via two paths
        if (rel, ln) in seen:
            continue
        seen.add((rel, ln))
        uniq.append((rel, ln, why))
    if verbose:
        print(f"SWITCH  {flag}")
        if not uniq:
            print("  ⛔ NO guarded block resolvable.")
            print("     Either the switch is read nowhere (then ask scope_census),")
            print("     or it does not act via an `if`, but e.g. as a numeric parameter in")
            print("     a comparison.  Then set --line by hand; the trace itself")
            print("     works on EVERY line.")
        for rel, ln, why in uniq:
            print(f"  guards {rel}:{ln}   ({why})")
    return uniq


def report_fire(label: str, targets: list[tuple[str, int, str]], pool: str,
                owner: dict[str, list[str]] | None = None) -> int:
    p = RESULTS / f"fire_{label}.json"
    if not p.exists():
        print(f"[fire] {p} missing -- the build wrote no trace.")
        print("       That does NOT mean 'fires nowhere': it means nothing was measured.")
        return 2
    fires = json.loads(p.read_text())
    # (cold = built, but none of the asked lines hit -- readable below from the sets)
    per: dict[str, int] = {}
    for h in fires.values():
        for k, n in (h or {}).items():
            per[k] = per.get(k, 0) + (1 if n else 0)
    # MEASURED means: the key stands in the trace, with value 0 or greater.  If it is
    # MISSING entirely, the line was not traced (older trace) -- that is UNKNOWN, not 0 %.
    measured = {k for h in fires.values() for k in (h or {})}
    reach_keys = {f"{Path(rel).name}:{ln}" for rel, ln, why in targets if why.startswith("NENNER")}
    eff_keys = {f"{Path(rel).name}:{ln}" for rel, ln, why in targets if not why.startswith("NENNER")}
    reach_measured = reach_keys & measured
    eff_measured = eff_keys & measured
    # ===== ⛔ 14.08.2026: HERE STOOD THE BLINDNESS THIS TOOL WAS BUILT AGAINST =====
    # The tracer PRE-FILLS every asked line with 0 (loop.py:250) -- explicitly, so that
    # "measured and never ran" stays distinguishable from "not measured at all".  The
    # reader here then checked `if h`: the truth value of the DICT.  {"a": 0, "b": 0} is
    # not empty, so true.  With that, EVERY built system counted as a hit as soon as the
    # trace ran at all, and a trailing `... or hit` silently replaced the real zero with
    # exactly that number.  Result on 14.08. in the same report: "reached: 0" AND
    # "fires: 990" -- and the protective gate below (`if not hit`) could by construction
    # never trigger, so the only lock that prevents a reach-less 19-h run was off.
    # A ZERO VALUE IS A MEASURED VALUE.  It is counted like one, on both axes.
    def _fired(h, keys):
        h = h or {}
        return any(h.get(k) for k in keys)
    reached = sorted(r for r, h in fires.items() if _fired(h, reach_measured))
    if eff_measured:
        hit, hit_state = sorted(r for r, h in fires.items() if _fired(h, eff_measured)), "gemessen"
    elif eff_keys:
        hit, hit_state = [], "nicht gemessen"      # older trace: UNKNOWN, not zero
    else:
        # no guarded block resolvable (e.g. --line set by hand): then every asked line
        # is the effect line -- but again via the VALUES, never via the dict.
        hit, hit_state = sorted(r for r, h in fires.items() if any((h or {}).values())), "roh"
    print()
    print(f"FIRE CENSUS  {label}")
    print(f"  built:     {len(fires)} systems")
    if reach_keys and not reach_measured:
        print("  reached:  NOT MEASURED -- the trace is older than the denominator line.")
        print("            That is unknown, not zero.  Run again without --reuse.")
    elif reach_measured:
        print(f"  reached: {len(reached)}  ({100.0 * len(reached) / max(1, len(fires)):.1f} % "
              f"enter the code at all -- the DENOMINATOR, without which the next number "
              f"is not interpretable)")
    if hit_state == "nicht gemessen":
        print("  fires:    NOT MEASURED -- the trace does not know the guarded line.")
        print("            Unknown, not zero.  Run again without --reuse.")
    else:
        print(f"  fires:    {len(hit)}  ({100.0 * len(hit) / max(1, len(fires)):.1f} % of all built"
              + (f", {100.0 * len(hit) / len(reached):.1f} % of the reached)" if reached else ")")
              + ("   [raw: any asked line, no block resolved]"
                 if hit_state == "roh" else ""))
    # SELF-CONTRADICTION IS A TOOL ERROR, NOT A FINDING.  A guarded line cannot run
    # without the function it stands in being entered.  Exactly this combination was
    # printed on 14.08. and looked like chemistry.  A report that contradicts itself
    # must not deliver a number from which anyone derives a pool.
    if reach_measured and eff_measured and hit and not reached:
        print()
        print("  ⛔ TOOL ERROR: fires > 0, but reached = 0.  That is impossible --")
        print("     the guarded line stands IN the function whose entry the DENOMINATOR measures.")
        print("     Do not believe this report and do not derive a pool from it.")
        return 3
    print("  per line (count of SYSTEMS, not of hits):")
    for rel, ln, why in targets:
        k = f"{Path(rel).name}:{ln}"
        tag = "NENNER " if k in reach_keys else "       "
        print(f"      {tag}{k}   " + (str(per.get(k, 0)) if k in measured else "not measured"))
    dead = [f"{Path(rel).name}:{ln}" for rel, ln, why in targets
            if not why.startswith("NENNER")
            and f"{Path(rel).name}:{ln}" in measured and not per.get(f"{Path(rel).name}:{ln}")]
    if dead:
        print(f"  ⛔ {len(dead)} guarded line(s) ran on NO system:")
        for d in dead:
            print(f"      {d}")
        print("     A finding about the SCOPE, not about the chemistry -- and exactly")
        print("     the one that only became visible after hours of machine time, nine times.")
    if hit_state == "nicht gemessen":
        print()
        print("  ⇒ NO verdict possible: the guarded line did not stand in the trace.")
        print("     That is UNKNOWN and must not be booked as 'does not fire'.")
        return 2
    if not hit:
        print()
        print("  ⇒ NO A/B on this pool.  It could only report 'no effect',")
        print("     and that would be a statement about the POOL, not about the lever.")
        return 1
    POOLS.mkdir(parents=True, exist_ok=True)
    src = {}
    for line in open(pool):
        line = line.strip()
        if not line:
            continue
        rid = line.split("|", 1)[0] if "|" in line else line.split()[0]
        src[rid] = line

    def _write_pool(name: str, rids: list[str]) -> str:
        outp = POOLS / f"pool_fire_{name}.txt"
        kept = [src[r] for r in rids if r in src]
        outp.write_text("\n".join(kept) + "\n")
        return f"{outp}  ({len(kept)} Systeme)"

    print()
    if owner and len(owner) > 1:
        # PER SWITCH one set -- the real win: ONE build, N answers.
        print("  per SWITCH (from the same build):")
        for fl in sorted(owner):
            keys = set(owner[fl])
            rids = sorted(r for r, h in fires.items() if any(h.get(k) for k in keys))
            print(f"    {'  ' if rids else '⛔'} {fl:<44} {len(rids):>5}")
            if rids:
                print(f"         {_write_pool(_short(fl), rids)}")
    print(f"  ⇒ total: {_write_pool(label, hit)}, occupied from the BUILD, not guessed from the eye")
    print("     ⚠ diagnosis yes, landing no: landing happens on >= 5000 systems (rule of 09.08.),")
    print("       and the landing gate checks the width itself.")
    return 0


def main() -> int:
    argv = sys.argv[1:]
    if not argv:
        print(__doc__, file=sys.stderr)
        return 2
    if argv[0] in ("-h", "--help"):
        print(__doc__)
        return 0
    if argv[0].startswith("-"):
        print(__doc__, file=sys.stderr)
        return 2
    # SEVERAL SWITCHES IN ONE BUILD.  The build is the expensive part, the trace is
    # almost free -- so there is no reason to build each candidate separately.  One pass
    # over 300 systems answers "where does it fire?" for the whole queue at once.
    #
    # ⚠ HONEST LIMITATION: all named switches are ON in this build AT THE SAME TIME.
    # Switches can shadow each other -- one changes the control flow so that the block
    # of another is never reached.  The census then reports "does not fire", although
    # alone it would.  For triage that is far better than nothing; for a verdict not
    # good enough: --solo builds one pass per switch.
    flags = [_flagname(x) for x in argv[0].split(",") if x]
    rest = argv[1:]

    def opt(name: str, default=None):
        return rest[rest.index(name) + 1] if name in rest else default

    label = opt("--label") or (f"fire_{_short(flags[0])}" if len(flags) == 1
                               else f"fire_multi{len(flags)}")
    pool = opt("--pool") or str(RESULTS / "pool_full_1000.txt")
    nsys = opt("--nsystems", "0")
    manual = [rest[i + 1] for i, a in enumerate(rest) if a == "--line"]

    if "--solo" in rest and len(flags) > 1:
        rc = 0
        for f in flags:
            print("=" * 78)
            sys.argv = [sys.argv[0], f] + [x for x in rest if x != "--solo"] \
                + (["--label", f"fire_{_short(f)}"] if "--label" not in rest else [])
            rc |= main()
        return rc

    owner: dict[str, list[str]] = {}
    targets: list[tuple[str, int, str]] = []
    if manual:
        targets = [(m.rsplit(":", 1)[0], int(m.rsplit(":", 1)[1]), "von Hand gesetzt")
                   for m in manual]
        print(f"SWITCH  {','.join(flags)}  (lines by hand)")
        for rel, ln, why in targets:
            print(f"  guards {rel}:{ln}   ({why})")
        owner[flags[0]] = [f"{Path(rel).name}:{ln}" for rel, ln, w in targets if not w.startswith("NENNER")]
    else:
        for f in flags:
            t = resolve_lines(f)
            owner[f] = [f"{Path(rel).name}:{ln}" for rel, ln, w in t if not w.startswith("NENNER")]
            targets += t
        seen, uniq = set(), []
        for rel, ln, why in targets:
            if (rel, ln) in seen:
                continue
            seen.add((rel, ln))
            uniq.append((rel, ln, why))
        targets = uniq
        if len(flags) > 1:
            _dead = [f for f in flags if not owner[f]]
            print()
            print(f"RESOLVED: {len(targets)} guarded lines for {len(flags)} switches"
                  + (f";  ⛔ {len(_dead)} without a resolvable block: {', '.join(_dead)}"
                     if _dead else ""))
    if not targets:
        return 2
    if "--lines" in rest:
        return 0
    if "--reuse" in rest:
        return report_fire(label, targets, pool, owner)

    if not Path(pool).exists():
        print(f"[fire] pool {pool} does not exist")
        return 2
    spec = ",".join(f"{Path(rel).name}:{ln}" for rel, ln, _ in targets)
    env = {**os.environ, "LOOP_FIRE_TRACE": spec}
    # ⛔ ALWAYS through capped.sh.  A build without a cgroup cap can take down the session
    # instead of only the job -- standing rule, and the reason the loop is never started
    # directly.
    # ⚠ ONLY side<number> is a tier of its own.  For ANY other name capped.sh silently
    # falls back to `main` (the `*)` case branch), and `main` is the exclusive
    # large-job lock -- a fire census would thereby block a 50k run.  First seen when the
    # test run wrote `tier=main` into its own head.
    cmd = ["bash", str(MANTA2 / "EYE" / "capped.sh"),
           # ⚠ 14.08.2026: this stood at 80G.  The loop divides the cgroup ceiling by 1.5 G
           # per build (by intent ~5x the measured p90, because of the real OOM on
           # 06.08.), so the setting gave 80 * 0.8 / 1.5 = 42 builders -- on a
           # 376-core machine 11 % utilisation.  Every census with settings ran about
           # 9-fold too slow, and nobody saw it, because the number stands in the start
           # banner and not in the result.  DO NOT lower the divisor: it is the
           # OOM reserve.  Raising the CAP is free as long as RAM is free.
           # 450G -> 240 builders, and two simultaneous side runs still fit
           # (900G of 1105G free); capped.sh checks MemAvailable beforehand anyway.
           "--tier", opt("--tier") or "side170", opt("--mem") or "450G", "--",
           "python", str(HERE / "loop.py"), "--pool", pool, "--label", label,
           "--config", "champion", "--on", ",".join(flags), "--off", "", "--build-only"]
    if nsys and nsys != "0":
        cmd += ["--nsystems", str(nsys)]
    print()
    print(f"[fire] LOOP_FIRE_TRACE={spec}")
    print(f"[fire] {' '.join(cmd)}")
    r = subprocess.run(cmd, cwd=str(MANTA2), env=env)
    if r.returncode != 0:
        print(f"[fire] build ended with rc={r.returncode}")
    return report_fire(label, targets, pool, owner)


if __name__ == "__main__":
    raise SystemExit(main())
