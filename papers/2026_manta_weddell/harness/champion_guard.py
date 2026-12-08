#!/usr/bin/env python3
"""CHAMPION GUARD -- the two rules that would have made 2026-07-04 impossible.

f8141ce3 ("DE-BLOAT champion config: 31 -> 11 flags") removed twenty mechanisms from
_CHAMPION_FLAGS in a single commit, on one aggregate number, with no A/B at all.  It went
unnoticed for five weeks and cost half the FF-free coverage (35 % -> 14 %).  Two properties of
that commit made it possible, and both are still possible today:

  RULE 1  EVIDENCE.  A champion flag's landing note is prose.  Nothing checks that the run it
          cites still exists.  ENUM_FEAS_PREFERRED carries 22 lines of numbers citing a run
          labelled `feas4` -- and there is no feas4 anywhere in the result tree.  A claim whose
          archive is gone is not evidence, it is a memory of evidence.

  RULE 2  SUBTRACTION.  Every gate term in loop.py (capability_lost, build_lost, poly_type_lost,
          ...) judges a RUN.  A commit that shrinks the champion never runs one, so the gate is
          not weakened -- it is simply never asked.  Addition is measured; subtraction is free.
          That asymmetry IS the 2026-07-04 accident.

Two modes:

  (no args)            AUDIT.  Print, for every champion flag, whether the run its landing note
                       cites can still be found in results/.  Read-only, touches nothing.

  --commit-msg FILE    git commit-msg hook.  Compares the STAGED _CHAMPION_FLAGS against HEAD's.
                       A pure addition passes silently.  A REMOVAL is refused unless the message
                       carries `AB:<label>` naming a run whose verdict exists, or an explicit
                       `CHAMPION-SUBTRACT-ACK: <reason>`.

Design notes, per the project's hook principles (warn rather than forbid; be fast; scope
precisely; test both directions):
  * Only SUBTRACTION blocks.  Addition is the normal path and loop.py's gate already covers it.
  * The ACK escape hatch exists on purpose -- a deliberate removal must be possible, it must
    just be WRITTEN DOWN.  What is forbidden is removing mechanisms silently.
  * The audit mode never blocks anything; UNKNOWN is reported as UNKNOWN, not as failure,
    because the landing notes predate any tagging convention.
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


import os
import re
import subprocess
import sys

DELFIN = os.environ.get("DELFIN_SRC", _paper_path("ComPlat/DELFIN"))
RESULTS = os.environ.get("MANTA2_RESULTS", _paper_path("MANTA2/results", workspace=True))
CLI_REL = "delfin/cli_manta.py"


# --------------------------------------------------------------------------- parsing ----
def champion_from_text(text: str) -> list[str]:
    """Extract the _CHAMPION_FLAGS names from a cli_manta.py source string.

    Deliberately parses the BLOCK, not the file: CONF_ENERGY_RANK lives in _BUILDER_FLAGS a few
    lines below and was once mistaken for a champion member by a file-wide grep (2026-08-04, an
    expensive mistake -- it made a four-flag candidate look like a three-flag one)."""
    m = re.search(r"^_CHAMPION_FLAGS\s*=\s*\((.*?)^\)", text, re.S | re.M)
    if not m:
        return []
    body = "\n".join(ln.split("#", 1)[0] for ln in m.group(1).splitlines())
    return re.findall(r'"([A-Z][A-Z0-9_]+)"', body)


def champion_entries(text: str) -> list[tuple[str, str]]:
    """(flag, comment-text) pairs.  A flag's note runs from its own line to the next flag line,
    which is how the block is actually written."""
    m = re.search(r"^_CHAMPION_FLAGS\s*=\s*\((.*?)^\)", text, re.S | re.M)
    if not m:
        return []
    out: list[tuple[str, str]] = []
    cur: list[str] = []
    names: list[str] = []
    for ln in m.group(1).splitlines():
        code = ln.split("#", 1)[0]
        found = re.findall(r'"([A-Z][A-Z0-9_]+)"', code)
        if found:
            if names:
                out.extend((n, "\n".join(cur)) for n in names)
            names, cur = found, [ln]
        elif names:
            cur.append(ln)
    if names:
        out.extend((n, "\n".join(cur)) for n in names)
    return out


# ------------------------------------------------------------------------- evidence ----
# A run label is lowercase, contains a digit, and is at least 4 chars.  These are the shapes the
# landing notes actually use: (feas4), (lpsib1k), (sigmaens1k), (betastr1k), (reseat_land5k6),
# (ffpuck2rt/ffpuck3rt/ffpuck5rt).  Excluded are the things that LOOK like labels but are pool
# specs or dates -- checking those would produce false alarms, and a guard that cries wolf is
# worse than no guard.
_LABEL_RE = re.compile(r"[a-z][a-z0-9_]{3,}")
_NOT_A_LABEL = re.compile(
    r"^(pool_\w*|full\w*|class\w*|smiles\w*|delfin\w*|env\w*|impl\w*|sp\d\w*|d\d\w*|cn\d\w*|"
    r"iso\w*|rmsd\w*|per_timeout\w*|byte\w*|mean\w*|n_\w*|cap_\w*|best_valid\w*|tier\d)$"
)


def candidate_labels(comment: str) -> list[str]:
    """Labels the landing note cites.  An explicit `AB:<label>` tag wins outright; otherwise fall
    back to parenthesised run names, which is the convention the notes grew organically."""
    explicit = re.findall(r"\bAB:\s*([a-z0-9_]+)", comment)
    if explicit:
        return explicit
    out: list[str] = []
    for group in re.findall(r"\(([^()]*)\)", comment):
        for tok in _LABEL_RE.findall(group):
            if any(ch.isdigit() for ch in tok) and not _NOT_A_LABEL.match(tok):
                out.append(tok)
    # de-duplicate, keep order
    return list(dict.fromkeys(out))


def has_archive(label: str) -> bool:
    """Does anything in the result tree still carry this label?  A verdict is the strongest
    witness; rows/archives count too, because an OOM-killed or superseded run can lose its
    verdict while its data survives."""
    if not os.path.isdir(RESULTS):
        return False
    for name in (f"verdict_{label}.json", f"rows_{label}.json",
                 f"rows_{label}_on.json", f"rows_{label}_off.json"):
        if os.path.exists(os.path.join(RESULTS, name)):
            return True
    prefixes = (f"archive_{label}", f"verdict_{label}", f"rows_{label}")
    try:
        for entry in os.listdir(RESULTS):
            if entry.startswith(prefixes):
                return True
    except OSError:
        pass
    return False


def audit() -> int:
    path = os.path.join(DELFIN, CLI_REL)
    try:
        text = open(path, encoding="utf-8").read()
    except OSError as exc:
        print(f"champion_guard: cannot read {path}: {exc}", file=sys.stderr)
        return 2
    entries = champion_entries(text)
    if not entries:
        print(f"champion_guard: no _CHAMPION_FLAGS block in {path}", file=sys.stderr)
        return 2

    ok, missing, unknown = [], [], []
    for flag, comment in entries:
        labels = candidate_labels(comment)
        if not labels:
            unknown.append((flag, ""))
        elif any(has_archive(l) for l in labels):
            ok.append((flag, ",".join(l for l in labels if has_archive(l))))
        else:
            missing.append((flag, ",".join(labels)))

    print(f"CHAMPION EVIDENCE AUDIT -- {len(entries)} flags in {path}")
    print(f"  results tree: {RESULTS}\n")
    for tag, rows, note in (
        ("REPRODUCIBLE", ok, "landing run still in the result tree"),
        ("ARCHIVE GONE", missing, "a run IS cited, but nothing by that name survives"),
        ("NO RUN CITED", unknown, "the note names no run at all -- cannot be checked"),
    ):
        print(f"{tag}  ({len(rows)})  -- {note}")
        for flag, labels in rows:
            print(f"    {flag:<28} {labels}")
        print()
    print(f"summary: {len(ok)} reproducible, {len(missing)} archive gone, "
          f"{len(unknown)} no run cited, of {len(entries)}")
    return 0


# ---------------------------------------------------------------------- flag ledger ----
# WHY THIS EXISTS.  A flag that is dropped from _CHAMPION_FLAGS does not acquire a state -- it
# simply goes quiet.  It stays in the code as an env var defaulting to "0" and nothing ever asks
# about it again.  That is not an oversight, it is the exact mechanism that cost five weeks: of the
# twenty mechanisms f8141ce3 removed on 2026-07-04, seventeen are STILL off today and eleven have
# never been measured individually at all.  One of them, CONFORMER_SEATING, turned out to govern
# the heavy-atom cap that gates 45.7 % of the pool.
#
# So the question "what happened to flag X" must be answerable from data, not from prose.  Three
# sources exist and were never joined:
#   * the code            -- which flags exist, what they default to, where they are read
#   * _CHAMPION_FLAGS     -- which are shipped
#   * results/axis_*.json -- loop.py records the AXIS of every run it ever made (`on`/`off`), so
#                            "was this flag ever deliberately put under test, and in which run"
#                            is already written down 960 times over.  Nobody has read it.
# Joining the three turns 251 scattered switches into a table with an outcome per row.

_ENV_DEFAULT_RE = re.compile(
    r"""os\.(?:environ\.get|getenv)\(\s*["'](DELFIN_[A-Z0-9_]+)["']\s*,\s*["']([^"']*)["']""")
# The project's own reader, easy to miss with a bare os.environ grep:
#   _delfin_env_int("DELFIN_FFFREE_UNION", 0)
_ENV_INT_RE = re.compile(r"""_delfin_env_\w+\(\s*["'](DELFIN_[A-Z0-9_]+)["']\s*,\s*(-?\d+)""")
_ENV_ANY_RE = re.compile(r"""["'](DELFIN_[A-Z0-9_]+)["']""")

# SWITCH vs KNOB.  A ledger that lists DELFIN_FFFREE_TORN_FACTOR=1.4 next to
# DELFIN_FFFREE_HAPTO_DECLASH under "never measured" is worse than no ledger: the first is a
# tuning constant that is only meaningful once its mechanism is on, the second is an unlifted
# lever.  Split them, or every reader mistakes the noise for the work list.
_KNOB_NAME_RE = re.compile(
    r"_(CAP|TOL|MAX|MIN|DEG|NFRAMES|FACTOR|PASSES|GRID|RMSD|FRAC|NROT|NCONF|DOFS|RESID|DISP|"
    r"SYMW|AMBIG|MAXPERM|MINRMSD|MAXFRAMES|MAXROT|AXISSPIN|K|K_CONFS|LEG_DEG|LEG_TILT|EXCL|"
    r"MIN_DEG|ANGLE_DEV|CLASH_F|BB_TOL|MD_TOL|HIGHCN|TILT)$")


def _is_knob(name: str, default) -> bool:
    """True for a numeric tuning constant, False for an on/off switch.

    Decided on the DEFAULT first (a value that is neither 0 nor 1 cannot be a switch) and only
    then on the name, because a name heuristic alone would misfile DELFIN_FFFREE_KAPPA4."""
    if default is not None and str(default) not in ("0", "1", ""):
        return True
    return bool(_KNOB_NAME_RE.search(name))

# THE FF-FREE HORIZON.  smiles_to_xyz_isomers' FF-free branch returns at `return _ff, None`; a read
# site BELOW that line in smiles_converter.py cannot run for a system the FF-free builder accepted.
#
# ⚠ 2026-08-09: DER SATZ, DER FRUEHER HIER STAND, WAR FALSCH.  Er lautete "'Only below the
# horizon' PROVES the flag never fires on an FF-free build" -- und das beweist eine Zeilennummer
# nicht.  Python kennt keine Reihenfolge zwischen Definition und Aufruf: eine Funktion, die unter
# dem Return DEFINIERT ist, wird munter von darueber gerufen.  METALLOID_MD_CLAMP wurde deswegen
# als beweisbar tot gemeldet, obwohl seine lesende Funktion aus acht Stellen weit oberhalb
# aufgerufen wird -- und waere auf diese Meldung hin fast aus dem Champion geflogen.
# Z4 verlangt jetzt zusaetzlich, dass JEDER Aufrufer der lesenden Funktion unter dem Horizont
# liegt (_callers_all_below, im Zweifel FALSE).  Ein Ledger darf ein lebendes Flag nie fuer tot
# erklaeren; der umgekehrte Fehler kostet nur eine Messung.
#
# ⚠ THIS TEST IS ONE-SIDED, AND SAYING SO IS THE POINT.  The converse does NOT follow: a read site above the horizon
# may sit in a helper that only the legacy pipeline ever calls (ISOLATED_SEAT is read at line 1779,
# nowhere near the FF-free branch).  So this column reports "beweisbar NICHT erreichbar" and
# "nicht widerlegt" -- never "reachable".  Deciding it properly needs a call-graph, not a line
# number, and a ledger that pretended otherwise would be the same class of error as reading a
# summary line as if it were the gate.
_FFREE_RETURN_MARK = "return _ff, None"


_CALLERS_CACHE: dict = {}


def _callers_all_below(root: str, lineno: int, horizon: int) -> bool:
    """Liegt die lesende Funktion UND jeder ihrer Aufrufer unter dem FF-freien Horizont?

    Ohne diese Frage ist "unter dem Horizont" keine Aussage ueber Erreichbarkeit, sondern nur
    ueber die Reihenfolge im Editor.  Konservativ: im Zweifel FALSE, also "nicht widerlegt" --
    ein Ledger darf ein lebendes Flag nie fuer tot erklaeren, der umgekehrte Fehler kostet nur
    eine Messung.
    """
    import ast as _ast
    p = os.path.join(root, "delfin", "smiles_converter.py")
    key = (p, horizon)
    if key not in _CALLERS_CACHE:
        try:
            src = open(p, encoding="utf-8", errors="replace").read()
            tree = _ast.parse(src)
        except Exception:
            _CALLERS_CACHE[key] = None
            return False
        funcs = [(n.lineno, n.end_lineno or n.lineno, n.name)
                 for n in _ast.walk(tree)
                 if isinstance(n, (_ast.FunctionDef, _ast.AsyncFunctionDef))]
        calls: dict[str, list[int]] = {}
        for n in _ast.walk(tree):
            if isinstance(n, _ast.Call) and isinstance(n.func, _ast.Name):
                calls.setdefault(n.func.id, []).append(n.lineno)
            elif isinstance(n, _ast.Call) and isinstance(n.func, _ast.Attribute):
                calls.setdefault(n.func.attr, []).append(n.lineno)
        _CALLERS_CACHE[key] = (funcs, calls)
    cached = _CALLERS_CACHE[key]
    if not cached:
        return False
    funcs, calls = cached
    enclosing = [(a, b, nm) for a, b, nm in funcs if a <= lineno <= b]
    if not enclosing:
        return True                    # Modulebene unter dem Horizont: laeuft beim Import, egal
    a, b, name = max(enclosing, key=lambda t: t[0])      # innerste Funktion
    sites = calls.get(name, [])
    if not sites:
        return False                   # kein Aufrufer gefunden -> nicht beweisbar tot
    return all(s > horizon for s in sites)


def _ffree_horizon(root: str) -> int:
    """Line number of the FF-free early return, or 0 if the marker moved (then: don't judge)."""
    p = os.path.join(root, "delfin", "smiles_converter.py")
    try:
        with open(p, encoding="utf-8", errors="replace") as fh:
            for i, ln in enumerate(fh, 1):
                if _FFREE_RETURN_MARK in ln and not ln.lstrip().startswith("#"):
                    return i
    except OSError:
        pass
    return 0


def discover_flags(root: str) -> dict:
    """Every DELFIN_* env switch the source reads: DEFAULT, read sites, and FF-free reachability.

    The default matters more than it looks: a flag can be absent from _CHAMPION_FLAGS and still be
    live, because its own read site defaults to "1" (INTERLIG_VDW_GATE and SELFGATE both do).
    Reading "not in the champion" as "off" is wrong for those, and that mistake has been made."""
    horizon = _ffree_horizon(root)
    conv = os.path.join("delfin", "smiles_converter.py")
    flags: dict[str, dict] = {}
    for base, dirs, files in os.walk(os.path.join(root, "delfin")):
        dirs[:] = [d for d in dirs if d != "__pycache__"]
        for fn in sorted(files):
            if not fn.endswith(".py"):
                continue
            p = os.path.join(base, fn)
            try:
                lines = open(p, encoding="utf-8", errors="replace").read().splitlines()
            except OSError:
                continue
            rel = os.path.relpath(p, root)
            in_manta = rel.startswith(os.path.join("delfin", "manta"))
            for lineno, ln in enumerate(lines, 1):
                # A NAME IN A COMMENT IS NOT A READ SITE.  This file's champion block documents
                # each flag in prose right where it is listed, and smiles_converter.py carries
                # long design notes naming flags implemented elsewhere.  Counting those as reads
                # makes a Z4-only flag look reachable -- the exact claim this column exists to
                # settle, so it must not be decided by a comment.
                if ln.lstrip().startswith("#"):
                    continue
                for name in _ENV_ANY_RE.findall(ln):
                    e = flags.setdefault(name, {"default": None, "files": set(),
                                                "reach": set()})
                    e["files"].add(rel)
                    # Z1 = the FF-free builder itself; Z2/Z3 = wrapper + impl body ABOVE the
                    # horizon (both run on an FF-free result); Z4 = below it = legacy only.
                    if in_manta:
                        e["reach"].add("Z1")
                    elif rel == conv and horizon:
                        # ⚠ 2026-08-09 KORRIGIERT -- DIESER TEST WAR UNSAUBER.
                        # Er verglich nur ZEILENNUMMERN.  Eine Funktion, die UNTER dem
                        # FF-freien Return DEFINIERT ist, kann von ueberall DARUEBER gerufen
                        # werden -- Python kennt keine Reihenfolge zwischen Definition und
                        # Aufruf.  Der Kommentar oben behauptete trotzdem, "nur unter dem
                        # Horizont" BEWEISE, dass der Schalter FF-frei nie feuert.
                        #
                        # Belegt an DELFIN_FFFREE_METALLOID_MD_CLAMP: gelesen in Zeile 38849
                        # (Horizont 31992, also "Z4"), aber die lesende Funktion
                        # _optimize_xyz_openbabel_safe wird aus 4640, 4641, 4643, 4687, 20240,
                        # 25823, 26512 und 27628 gerufen -- allesamt WEIT DARUEBER.  Der Ledger
                        # meldete das Flag als beweisbar tot, und auf diese Meldung hin waere
                        # es fast aus dem Champion geflogen.
                        #
                        # Jetzt gilt Z4 nur, wenn AUCH jeder Aufrufer der lesenden Funktion
                        # unter dem Horizont liegt.  Sonst: nicht widerlegt (Z23).  Der
                        # Kommentar oben ist entsprechend berichtigt.
                        e["reach"].add("Z4" if (lineno > horizon
                                                and _callers_all_below(root, lineno, horizon))
                                       else "Z23")
                    else:
                        e["reach"].add("other")
                for name, dflt in _ENV_DEFAULT_RE.findall(ln):
                    e = flags.setdefault(name, {"default": None, "files": set(), "reach": set()})
                    if e["default"] is None:
                        e["default"] = dflt
                    elif e["default"] != dflt:
                        e["default"] = f"{e['default']}|{dflt}"
                for name, dflt in _ENV_INT_RE.findall(ln):
                    e = flags.setdefault(name, {"default": None, "files": set(), "reach": set()})
                    if e["default"] is None:
                        e["default"] = dflt
    return flags


def measurement_history(results: str) -> dict:
    """flag -> {label: role} from every axis_<label>.json loop.py ever wrote.

    `on`/`off` is the AXIS UNDER TEST -- the flag the run was actually about.  config_flags is just
    the champion of the day and is deliberately NOT counted as evidence: carrying a flag is not
    measuring it.  That distinction is the whole point; the 2026-07-04 de-bloat removed twenty
    flags that had been CARRIED for weeks and MEASURED never."""
    hist: dict[str, dict] = {}
    try:
        entries = sorted(os.listdir(results))
    except OSError:
        return hist
    import json as _json
    for fn in entries:
        if not (fn.startswith("axis_") and fn.endswith(".json")):
            continue
        label = fn[len("axis_"):-len(".json")]
        try:
            with open(os.path.join(results, fn), encoding="utf-8") as fh:
                ax = _json.load(fh)
        except Exception:
            continue
        # AXIS WIDTH DECIDES WHAT THE RUN CAN SAY.  A verdict on a run whose axis was eighteen
        # flags wide says nothing about any ONE of them -- that is loop.py's own AXIS CONFOUND, and
        # reading such a run as "this flag passed" is the 2026-07-04 error in a new costume.  Only a
        # SOLO axis (exactly one flag under test, nothing else moved) attributes to the flag.
        per_role = {}
        for role in ("on", "off"):
            v = ax.get(role) or ""
            names = v if isinstance(v, list) else [x.strip() for x in str(v).split(",")]
            per_role[role] = [(n if n.startswith("DELFIN_") else f"DELFIN_FFFREE_{n}")
                              for n in names if n]
        width = len(per_role["on"]) + len(per_role["off"])
        # THE POOL IS PART OF THE VERDICT.  "landing_allowed" on a three-system probe is not a
        # landing; the project's own bar is 100 for a class, 1000 for a landing, 50k for a ship.
        # A ledger that prints "2x zugelassen" without saying on what would invite exactly the
        # over-reading it exists to prevent.
        pool = os.path.basename(str(ax.get("pool") or "")) or "?"
        for role, names in per_role.items():
            for nm in names:
                hist.setdefault(nm, {})[label] = {"role": role, "width": width,
                                                  "solo": width == 1, "pool": pool}
    return hist


def _verdict_of(results: str, label: str):
    """(passed, never_worse_ok) for a label, or (None, None) if the verdict is gone.

    ⚠ TWO VERDICT SHAPES, AND READING ONLY ONE IS A SILENT UNDERCOUNT.  A whole-pool run writes
    GATE_eye_topology_first.landing_allowed; an --ab run writes never_worse_ok at the top level
    and inside a never_worse block, and has NO landing_allowed at all.  Reading only the former
    made the ledger report "0 refused" for dsigma1k on the very day it was refused -- and --ab is
    the majority of runs, so it would have silently under-reported almost everything.  Found by
    holding the ledger against a fresh verdict instead of trusting it."""
    import json as _json
    # ⚠ ARM LABEL vs RUN LABEL.  An --ab run writes ONE axis record per ARM (axis_<label>_on.json,
    # axis_<label>_off.json) but only ONE verdict, under the bare run label.  Looking the verdict
    # up under the arm label finds nothing and reports "0 refused" for every A/B ever run --
    # which is how a landed flag like RING_PUCKER showed up with no outcome at all.
    cands = [label]
    for suf in ("_on", "_off"):
        if label.endswith(suf):
            cands.append(label[: -len(suf)])
    p = next((q for q in (os.path.join(results, f"verdict_{c}.json") for c in cands)
              if os.path.exists(q)), None)
    if p is None:
        return (None, None)
    try:
        with open(p, encoding="utf-8") as fh:
            v = _json.load(fh)
    except Exception:
        return (None, None)
    g = v.get("GATE_eye_topology_first") or {}
    nw_block = v.get("never_worse") or {}
    for cand in (v.get("never_worse_ok"), nw_block.get("never_worse_ok"),
                 g.get("never_worse_ok"), g.get("landing_allowed")):
        if isinstance(cand, bool):
            return (cand, cand)
    return (None, None)


def ledger() -> int:
    path = os.path.join(DELFIN, CLI_REL)
    try:
        champ = set(champion_from_text(open(path, encoding="utf-8").read()))
    except OSError as exc:
        print(f"champion_guard: cannot read {path}: {exc}", file=sys.stderr)
        return 2
    champ_env = {f"DELFIN_FFFREE_{c}" for c in champ}

    flags = discover_flags(DELFIN)
    hist = measurement_history(RESULTS)

    rows = []
    for name, meta in sorted(flags.items()):
        labels = hist.get(name, {})
        # a run whose verdict survives is the only kind that can still be re-read
        verdicts = {l: _verdict_of(RESULTS, l) for l in labels}
        alive = [l for l, (la, _) in verdicts.items() if la is not None]
        in_champ = name in champ_env
        default_on = str(meta["default"]) in ("1", "True")
        # FF-free reachability, measured against the actual horizon -- NOT guessed from the
        # directory.  Reachable iff at least one read site is in the FF-free builder (Z1) or above
        # the early return (Z23).  A flag whose ONLY sites are Z4 is shipped and never fires on an
        # FF-free build; that is the ten-flag finding of the 2026-08-05 census, now machine-checked.
        reach = meta.get("reach") or set()
        ffree = bool(reach & {"Z1", "Z23"})
        z4_only = bool(reach) and reach.issubset({"Z4"})

        if in_champ:
            state = "LANDED"
        elif default_on:
            state = "LIVE-BY-DEFAULT"      # not in the champion, but its own read site says "1"
        elif alive:
            state = "MEASURED-NOT-LANDED"  # was under test, the run survives -> re-readable
        elif labels:
            state = "MEASURED-ARCHIVE-GONE"
        else:
            state = "NEVER-MEASURED"
        # THE OUTCOME IS ALREADY ON DISK -- but only a SOLO axis attributes it to this flag.
        # For a flag that was measured alone and did not land, the verdict that decided it usually
        # still exists and nobody has ever read it back: that turns "the flag went quiet" into
        # "run X refused it", at zero CPU.  Runs with a wider axis are counted separately and
        # explicitly NOT called evidence.
        solo = {l: v for l, v in labels.items() if v.get("solo")}
        allowed = sum(1 for l in solo if verdicts.get(l, (None, None))[0] is True)
        refused = sum(1 for l in solo if verdicts.get(l, (None, None))[0] is False)
        n_solo = len(solo)
        rows.append({"flag": name, "state": state, "default": meta["default"],
                     "n_runs": len(labels), "n_verdicts": len(alive),
                     "n_solo": n_solo, "allowed": allowed, "refused": refused,
                     "solo_pools": sorted({v.get("pool", "?") for v in solo.values()})[:3],
                     "ffree_reachable": ffree, "z4_only": z4_only,
                     "knob": _is_knob(name, meta["default"]),
                     "labels": sorted(labels)[:5], "files": sorted(meta["files"])[:4]})

    order = ["LANDED", "LIVE-BY-DEFAULT", "MEASURED-NOT-LANDED",
             "MEASURED-ARCHIVE-GONE", "NEVER-MEASURED"]
    naxis = len([f for f in os.listdir(RESULTS) if f.startswith("axis_")]) if os.path.isdir(RESULTS) else 0
    print(f"FLAG LEDGER -- {len(rows)} DELFIN_* switches in {DELFIN}/delfin")
    print(f"  champion: {len(champ)} | axis records scanned: {naxis} | "
          f"FF-free horizon: smiles_converter.py:{_ffree_horizon(DELFIN)}\n")
    print("  Zustaende:  LANDED = im Champion | LIVE-BY-DEFAULT = nicht im Champion, aber die")
    print("  Lesestelle sagt selbst \"1\" | MEASURED-NOT-LANDED = stand als Achse unter Test, Lauf")
    print("  existiert noch | MEASURED-ARCHIVE-GONE = getestet, Archiv weg | NEVER-MEASURED = nie")
    print("  als Achse gefahren.")
    print("  [Z4] = JEDE Lesestelle liegt unter dem FF-freien Return -> feuert dort BEWEISBAR nie.")
    print("  Kein [Z4] heisst NICHT 'erreichbar', sondern nur 'nicht widerlegt': eine Lesestelle")
    print("  ueber dem Horizont kann in einem Helfer liegen, den nur legacy ruft.\n")
    for st in order:
        sel = [r for r in rows if r["state"] == st]
        nz4 = sum(1 for r in sel if r["z4_only"])
        print(f"{st}  ({len(sel)}{f', davon {nz4} nur Z4' if nz4 else ''})")
        for r in sel:
            mark = "  [Z4]" if r["z4_only"] else ""
            if r["n_solo"]:
                out = (f"  ALLEIN {r['n_solo']}x -> {r['allowed']} zugelassen / "
                       f"{r['refused']} abgelehnt  auf [{','.join(r['solo_pools'])}]")
            elif r["n_runs"]:
                out = f"  nur in BREITER Achse ({r['n_runs']}x) -> nicht zuordenbar"
            else:
                out = ""
            lbl = ""
            print(f"    {r['flag']:<44} default={str(r['default']):<5} "
                  f"n_runs={r['n_runs']:<3}{mark}{out}{lbl}")
        print()

    print("=" * 78)
    blind = [r for r in rows if r["state"] == "LANDED" and r["n_runs"] == 0]
    print(f"⚠ IM CHAMPION, ABER NIE ALS ACHSE GEMESSEN ({len(blind)}) "
          f"-- ausgeliefert ohne je einzeln geprueft worden zu sein:")
    for r in blind:
        print(f"    {r['flag']}")
    z4champ = [r for r in rows if r["state"] == "LANDED" and r["z4_only"]]
    print(f"\n⚠ IM CHAMPION, ABER NUR UNTER DEM FF-FREIEN RETURN ({len(z4champ)}) "
          f"-- feuert nur fuer Systeme, die FF-frei ABLEHNT:")
    for r in z4champ:
        print(f"    {r['flag']}")
    ffree_never = [r for r in rows if r["state"] == "NEVER-MEASURED"
                   and r["ffree_reachable"] and r["flag"].startswith("DELFIN_FFFREE_")
                   and not r["knob"]]
    print(f"\n🎯 SCHALTER, FF-FREI NICHT WIDERLEGT, NIE ALS ACHSE GEMESSEN "
          f"({len(ffree_never)}) -- das ungehobene Inventar, maschinell statt aus dem Gedaechtnis:")
    for r in ffree_never:
        print(f"    {r['flag']:<44} default={r['default']}")
    knobs = [r for r in rows if r["knob"] and r["flag"].startswith("DELFIN_FFFREE_")]
    print(f"\n(zur Abgrenzung: {len(knobs)} numerische Stellschrauben sind hier bewusst NICHT "
          f"gelistet -- eine Konstante ist erst messbar, wenn ihr Mechanismus an ist)")
    return 0


# --------------------------------------------------------------------- verdict reader ----
# THE SUMMARY LINE IS NOT THE GATE.  loop.py prints a headline with three numbers; never_worse_ok
# is built from ~38 veto terms, and reading the headline as the verdict is a documented, repeated
# mistake here.  So print EVERY term that is non-zero -- and DERIVE the term list from loop.py's
# own `never_worse_ok` expression instead of copying it.  A copied list drifts, and a drifted
# gate-reader is worse than none: that is exactly what the eight tools carrying a stale champion
# were.  (Not to be confused with measure_historical_baseline.verdict(), which computes an eye
# verdict FROM FRAMES; this one only READS a verdict file loop.py already wrote.)
#
# A few code-local names differ from the JSON keys the verdict carries; that mapping is the only
# hand-maintained part, and a term that resolves to no key is REPORTED, never silently dropped.
_VETO_ALIAS = {"cap_lost": "capability_lost", "rt_lost": "roundtrip_lost",
               "good_regressions": "n_good_regressions"}
# Fragments the regex picks out of multi-line boolean expressions -- not terms.
_VETO_NOISE = {"be", "go", "lost", "torn", "distorted", "and", "or", "not", "bool"}


def veto_terms(loop_py: str) -> list[str]:
    """Every term never_worse_ok is built from, as JSON keys.

    Parsed by paren-balance out of the `"never_worse_ok": bool(...)` expression, so this reader
    can never fall behind a term somebody adds to the gate."""
    try:
        src = open(loop_py, encoding="utf-8", errors="replace").read()
    except OSError:
        return []
    i = src.find('"never_worse_ok": bool(')
    if i < 0:
        return []
    j = src.index("(", i + len('"never_worse_ok": bool'))
    depth, end = 0, len(src)
    for k in range(j, len(src)):
        if src[k] == "(":
            depth += 1
        elif src[k] == ")":
            depth -= 1
            if depth == 0:
                end = k
                break
    expr = "\n".join(ln.split("#", 1)[0] for ln in src[j:end].splitlines())
    names = set(re.findall(r"len\(([a-z_0-9]+)\)\s*==\s*0", expr))
    names |= set(re.findall(r"\bnot\s+([a-z_0-9]+)", expr))
    names -= _VETO_NOISE
    return sorted({_VETO_ALIAS.get(n, n) for n in names})


def read_verdict(label: str) -> int:
    import json as _json
    p = os.path.join(RESULTS, f"verdict_{label}.json")
    if not os.path.exists(p):
        print(f"champion_guard: {p} existiert nicht", file=sys.stderr)
        return 2
    with open(p, encoding="utf-8") as fh:
        v = _json.load(fh)
    nw = v.get("never_worse") or {}
    if not nw:
        print(f"champion_guard: verdict_{label}.json traegt keinen never_worse-Block "
              f"(altes Format, oder der Lauf starb vor dem Tor).", file=sys.stderr)
        return 2
    keys = veto_terms(os.path.join(os.path.dirname(os.path.abspath(__file__)), "loop.py"))
    present = [k for k in keys if k in nw]
    missing = [k for k in keys if k not in nw]

    print(f"VERDICT {label}")
    print(f"  never_worse_ok = {nw.get('never_worse_ok')}   n_intersection = {nw.get('n_intersection')}")
    print(f"  capability  lost {nw.get('capability_lost')}  gained {nw.get('capability_gained')}"
          f"   |  build lost {nw.get('build_lost')}  gained {nw.get('build_gained')}")
    print(f"  mean_delta = {nw.get('mean_delta')}   besser {nw.get('n_improved')} / "
          f"gleich {nw.get('n_equal')} / schlechter {nw.get('n_worse')}")
    print(f"  Verbotsterme geprueft: {len(present)} von {len(keys)}, aus loop.py abgeleitet")

    # ⚠ ZWEI TERME, DIE veto_terms() NICHT SEHEN KANN, weil sie nicht die Form len(x)==0 haben.
    # Ohne sie meldet dieser Leser "BLOCKER (0)" bei never_worse_ok=False -- eine Ablehnung ohne
    # nennbaren Grund, und die ist genauso teuer wie eine Zulassung ohne Grund.
    #   * roundtrip: `and bool(_rt["base"] and _rt["cand"])` -- die Achse ist seit 2026-07-30
    #     default AUS, also ist never_worse_ok fuer solche Laeufe STRUKTURELL unerfuellbar.
    #   * isomers_lost: `and (len(isomers_lost) == 0 or _quality_weighted)` -- _quality_weighted
    #     ist default "1", der Term ist also IMMER erfuellt und blockiert nie, obwohl er unten
    #     als Blocker erscheint.
    _rt_meas = nw.get("roundtrip_axis_measured")
    if _rt_meas is False:
        print("  ⚠ roundtrip_axis_measured = FALSE -> never_worse_ok kann gar nicht wahr werden.")
        print("    Ein `ok=False` bei null Blockern heisst hier NICHT 'schlecht', sondern")
        print("    'die Achse wurde nie gemessen'. Vor jeder Deutung diesen Wert lesen.")
    if nw.get("isomers_lost"):
        print("  ⚠ isomers_lost erscheint unten als Blocker, ist aber im Tor per")
        print("    `or _quality_weighted` (default 1) abgeschaltet -- es blockiert NICHT.")
    print()

    blockers = []
    for k in present:
        val = nw.get(k)
        hit = ((isinstance(val, list) and val) or (isinstance(val, bool) and val)
               or (isinstance(val, (int, float)) and not isinstance(val, bool) and val > 0))
        if hit:
            refs = nw.get(f"{k}_refs")
            extra = f"   {refs[:8]}" if isinstance(refs, list) and refs else ""
            blockers.append(f"    ⛔ {k} = {val}{extra}")
    if blockers:
        print(f"BLOCKER ({len(blockers)}):")
        print("\n".join(blockers))
    else:
        print("BLOCKER (0) -- jeder abgeleitete Verbotsterm ist null.")
    if missing:
        print(f"\n⚠ {len(missing)} Term(e) aus loop.py haben KEINEN Schluessel im Urteil "
              f"-- nicht stillschweigend uebergangen: {', '.join(missing)}")

    # ===== DAS ANDERE TOR (2026-08-06) =====
    # never_worse_ok ist NICHT die Landungsentscheidung, und das ist keine Feinheit:
    # loop.py:1707 haengt `and bool(_rt["base"] and _rt["cand"])` -- die Roundtrip-Achse --
    # als harten Konjunkt hinein.  Der Roundtrip-Pfeiler ist seit dem 15.07. per Opt-in
    # abgeschaltet (der User hat ihn nach 935 GB Leck und 1,7 Tagen ohne Ausgabe gestoppt),
    # LOOP_ENABLE_ROUNDTRIP default 0.  Also ist never_worse_ok seit dem 30.07. fuer JEDEN
    # Lauf mechanisch False, unabhaengig von jeder Qualitaet.
    #
    # `landing_gate` (loop.py:2833) laesst die Roundtrip-Terme BEWUSST aus und sagt in
    # seinem eigenen Kommentar warum: "genau sie in ein Tor zu haengen hat never_worse_ok
    # schon einmal fuer Wochen UNERFUELLBAR gemacht, ohne dass es jemand merkte."
    # Das hier ist also das Tor, das man liest.  Wer nur never_worse_ok liest, liest eine
    # Konstante.
    lg = v.get("landing_gate")
    print("")
    if not isinstance(lg, dict):
        # ABLATIONSURTEIL: kein Landungstor, die Richtung ist umgekehrt (Kandidat = Champion
        # MINUS Flag).  Es hat aber eine BREITE, und die ist seit dem 09.08. die erste Frage.
        if v.get("mode") in ("removal", "addition") and isinstance(v.get("sample"), dict):
            _s = v["sample"]
            print(f"ABLATION  {v.get('flag')}   removal_never_worse = "
                  f"{v.get('removal_never_worse')}   affected = {v.get('affected')}")
            print(f"  BREITE: {_s.get('n_compared')} verglichene Systeme (Pool {_s.get('n_pool')}), "
                  f"verlangt {_s.get('min_required')} -> "
                  + ("belegt" if _s.get("ok") else "NUR DIAGNOSE"))
            print("  Lies es richtig herum: removal_never_worse=True heisst, das Flag verdient "
                  "seinen Platz NICHT mehr.")
            return 0
        print("LANDUNGSTOR: nicht im Urteil (Lauf aelter als der Term).  Damit ist die "
              "Landungsfrage fuer dieses Label UNBEANTWORTET, nicht beantwortet.")
        return 0
    blocked = list(lg.get("blocked_by") or [])
    print(f"LANDUNGSTOR  ok = {lg.get('ok')}   blockiert von {len(blocked)}")
    # DIE BREITE ZUERST.  Wer dieses Urteil liest, will landen -- und die erste Frage ist seit
    # dem 09.08. nicht "wie gut", sondern "auf wie vielen".  Ein glaenzendes Urteil auf n=17
    # ist keine Landegrundlage, und genau das war am 08.08. nicht sichtbar, weil die Zahl
    # nirgends stand.
    _s = lg.get("sample") or {}
    if _s:
        print(f"  BREITE: {_s.get('n_compared')} verglichene Systeme (Pool {_s.get('n_pool')}), "
              f"verlangt {_s.get('min_required')} -> "
              + ("landefaehig" if _s.get("ok") else "NUR DIAGNOSE, keine Landung")
              + ("   ⚠ Schranke per LOOP_MIN_LANDING_SAMPLE gesenkt" if _s.get("env_override") else ""))
    else:
        print("  BREITE: nicht im Urteil (Lauf vor dem 09.08.).  Wie breit gemessen wurde, ist "
              "damit UNBEKANNT -- und Unbekanntes zaehlt nicht als bestanden.")
    _ad = ((v.get("absolute_on_affected") or {}).get("added") or {})
    if _ad.get("n_frames_added"):
        _hf, _bl = _ad.get("hard_frac_added"), _ad.get("baseline_hard_frac")
        _pi = _ad.get("existing_frames_proven_intact")
        print(f"  ERGAENZUNGEN: {_ad['n_frames_added']} Frames dazu, {_ad.get('n_hard_added')} hart"
              + (f" = {100*_hf:.1f} % gegen Bestand {100*_bl:.1f} %" if isinstance(_hf, float) else "")
              + ("  -- Bestand BEWEISBAR unangetastet (hard_frames_regressed = 0)"
                 if _pi is True else
                 "  -- ob der Bestand intakt ist, wurde NICHT gemessen" if _pi is None else
                 "  -- ⛔ ein bestehendes Frame ist degradiert"))
    # Struktur- von Qualitaetsblockern trennen: die zwei Strukturterme sagen NICHTS ueber den
    # Hebel, nur dass eine Vorbedingung des Messaufbaus fehlt -- und beide sind ohne Neubau
    # nachholbar.  Sie mit Qualitaetsschaden in eine Zahl zu werfen, verwischt genau das.
    _struct = {
        # 2026-08-06: hier stand frueher rows_fx_lastgood als Beispiel -- das ist die FALSCHE
        # Referenz.  Sie steht auf pool_forensik_100 und hat mit pool_full_1000 NULL gemeinsame
        # Refcodes, der Vergleich waere also 'historic_unmeasurable', nicht 'bestanden'.
        # Brauchbar ist HIST1K (970 von pool_full_1000, DELFIN_SRC=bisect_wt/268f120a, 31 Flags).
        "historic_ref_not_set":
            "LOOP_HISTORIC_REF war nicht gesetzt.  Kein Qualitaetsbefund.  Nachholbar OHNE "
            "Neubau:\n      python harness/loop.py --compare HIST1K <LABEL>_on\n"
            "    HIST1K deckt 970 von pool_full_1000 (01.07.-Stand).  NICHT fx_lastgood oder "
            "HIST_268f120a nehmen -- die stehen auf pool_forensik_100, Schnittmenge 0.",
        "absolute_not_improved":
            "Der Hebel hat nichts VERBESSERT (_abs_out.cleaner falsch).  Das ist ein echter "
            "Befund -- aber 'wirkungslos', nicht 'schaedlich'.",
    }
    _struct_hit = [k for k in blocked if k in _struct]
    _qual = [k for k in blocked if k not in _struct and not k.startswith("historic_")]
    _hist = [k for k in blocked if k.startswith("historic_") and k not in _struct]
    if _qual:
        vals = lg.get("blocked_by_values") or {}
        print(f"  QUALITAETSSCHADEN ({len(_qual)}):")
        for k in _qual:
            print(f"    ⛔ {k}" + (f" = {vals[k]}" if k in vals else ""))
    if _hist:
        print(f"  HISTORISCHER BODEN ({len(_hist)}): {', '.join(_hist)}")
    for k in _struct_hit:
        print(f"  ⚠ {k}: {_struct[k]}")
    if not _qual and not _hist:
        print("  KEIN QUALITAETSSCHADEN. Was blockiert, ist Messaufbau -- nachholbar.")
    return 0


# ------------------------------------------------------------------ subtraction guard ----
def _git_show(ref: str) -> str | None:
    try:
        r = subprocess.run(["git", "-C", DELFIN, "show", f"{ref}:{CLI_REL}"],
                           capture_output=True, text=True, timeout=30)
        return r.stdout if r.returncode == 0 else None
    except Exception:
        return None


MIN_LANDING_SAMPLE = int(os.environ.get("LOOP_MIN_LANDING_SAMPLE", "5000"))


def verdict_sample(label: str):
    """(n_compared, min_required) aus verdict_<label>.json, oder None wenn nicht ablesbar.

    None heisst NICHT "in Ordnung".  Urteile von vor dem 09.08.2026 tragen den Block
    `landing_gate.sample` nicht -- ihre Breite ist damit UNBEKANNT, und die stehende Regel
    des Repos (loop.py:1626, "absence of a measurement is not evidence of no regression")
    verlangt, Unbekanntes nicht als bestanden zu lesen."""
    import json as _json
    p = os.path.join(RESULTS, f"verdict_{label}.json")
    try:
        with open(p, encoding="utf-8") as fh:
            v = _json.load(fh)
    except (OSError, ValueError):
        return None
    # Zwei Orte, weil es zwei Instrumente gibt: --ab legt die Breite unter landing_gate ab,
    # --ablate auf oberster Ebene (dort gibt es kein Landungstor, die Richtung ist umgekehrt).
    # Seit ein bereits gelandetes Flag NUR noch per --ablate messbar ist, muessen beide zaehlen.
    s = ((v.get("landing_gate") or {}).get("sample") or v.get("sample") or {})
    n = s.get("n_compared")
    if not isinstance(n, int):
        return None
    return n, int(s.get("min_required") or MIN_LANDING_SAMPLE)


def commit_msg_guard(msg_path: str) -> int:
    head = _git_show("HEAD")
    staged = _git_show("")          # "":path == the staged (index) version
    if head is None or staged is None:
        # cli_manta.py not in HEAD or not staged -> nothing to compare.  Fail OPEN: this guard
        # must never be the reason an unrelated commit cannot be made.
        return 0
    before, after = set(champion_from_text(head)), set(champion_from_text(staged))
    if not before:
        return 0
    removed = sorted(before - after)

    try:
        msg = open(msg_path, encoding="utf-8").read()
    except OSError:
        msg = ""

    # ===== ADDITIONSWAECHTER: KEINE LANDUNG UNTER EINEM 5000er-A/B (User 2026-08-09) =====
    #   "unter einem 5000 AB darf nicht gelandet werden, also zum Schluss fuer das Landen
    #    immer ein 5000 AB" -- "muss fest in die Loop, im Memory vergisst du es irgendwann"
    #
    # Dieser Hook hat bis heute NUR Subtraktion bewacht.  Der Kommentar oben nennt die
    # Asymmetrie von f8141ce3 ("Addition war gemessen, Subtraktion war frei") -- richtig, aber
    # die Gegenrichtung blieb offen: Addition war gemessen WORAUF AUCH IMMER.  Am 08.08. ging
    # TPR6+TPR6_EARLY_TM auf n=17 (69er-Pool, auf die Zielbedingung angereichert) still durch
    # diesen Hook.  Ein angereicherter Kleinpool zeigt nur, dass der Hebel hilft, wo er feuert;
    # dass er dem Rest nichts tut -- die eigentliche never-worse-Zusage -- zeigt er nie.
    #
    # Das Tor in loop.py schreibt die Breite jetzt als `landing_gate.sample.n_compared` ins
    # Urteil.  Hier wird sie GELESEN.  Zwei Waechter, zwei Orte: das Tor kann man ueberstimmen
    # (der User hat das am 08.08. bewusst getan), der Hook macht die Ueberstimmung SICHTBAR --
    # sie steht dann als ACK dauerhaft in der Git-Historie statt nirgends.
    added = sorted(after - before)
    if added and re.search(r"^LANDING-UNDER-5000-ACK:\s*\S", msg, re.M):
        # LAUT sagen, nicht still durchwinken -- der Sinn des ACK ist die Spur, nicht die Tuer.
        print(f"champion_guard: {len(added)} Flag(s) gelandet UNTER der 5000er-Schranke, mit "
              f"ausdruecklichem ACK: {', '.join(added)}", file=sys.stderr)
    elif added:
        cited_a = re.findall(r"\bAB:\s*([a-z0-9_]+)", msg)
        widths = [(l, verdict_sample(l)) for l in cited_a]
        best = max((w[0] for _, w in widths if w), default=None)
        if best is not None and best >= MIN_LANDING_SAMPLE:
            print(f"champion_guard: {len(added)} Flag(s) gelandet, breitestes zitiertes A/B "
                  f"n={best} >= {MIN_LANDING_SAMPLE} -- erlaubt.", file=sys.stderr)
        else:
            print("", file=sys.stderr)
            print("BLOCKED by champion_guard: LANDUNG OHNE 5000er-A/B.", file=sys.stderr)
            print(f"  hinzugefuegt ({len(added)}): {', '.join(added)}", file=sys.stderr)
            if not cited_a:
                print("  kein AB:<label> in der Nachricht.", file=sys.stderr)
            for l, w in widths:
                print(f"  AB:{l} -> " + (f"n_compared={w[0]} (verlangt {w[1]})" if w else
                                         "keine Breite im Urteil -- altes Format oder Lauf "
                                         "starb vor dem Tor. UNBEKANNT heisst nicht bestanden."),
                      file=sys.stderr)
            print("", file=sys.stderr)
            print("  Warum: am 08.08. landete TPR6 auf n=17, gemessen auf einem 69er-Pool, der", file=sys.stderr)
            print("  genau auf die Zielbedingung angereichert war.  Der Mechanismus war", file=sys.stderr)
            print("  universell, die Evidenz nicht -- 'fast SMILES-spezifisch' (User).  Die", file=sys.stderr)
            print("  Nachpruefung meldete REACH 0/40: weder bestaetigt noch widerlegt.", file=sys.stderr)
            print("  Ein angereicherter Kleinpool kann nur zeigen, dass der Hebel hilft, wo er", file=sys.stderr)
            print("  feuert -- nie, dass er dem Rest nichts tut.  Das ist die never-worse-Zusage.", file=sys.stderr)
            print("", file=sys.stderr)
            print(f"  Kosten, gemessen: 1000 Systeme = 140 CPU-h -> 5000 ~ 2 h bei 340 parallel.", file=sys.stderr)
            print("", file=sys.stderr)
            print("  Do ONE of:", file=sys.stderr)
            print(f"    * A/B ueber >= {MIN_LANDING_SAMPLE} Systeme fahren und AB:<label> in die", file=sys.stderr)
            print("      Nachricht schreiben (pool_full_50000 oder daraus angereichert)", file=sys.stderr)
            print("    * bewusst ueberstimmen -- dann auf eigener Zeile:", file=sys.stderr)
            print("      LANDING-UNDER-5000-ACK: <Grund>", file=sys.stderr)
            print("", file=sys.stderr)
            return 1

    if not removed:
        return 0

    # SUBTRAKTION BRAUCHT DIESELBE BREITE.  Ein Flag auf 69 Systemen wieder herauszunehmen ist
    # genauso wenig belegt, wie es dort hineinzunehmen -- und seit heute ist --ablate der
    # normale Weg dafuer.  Der ACK bleibt die Tuer, aber sie ist jetzt beschriftet.
    _sub_cited = re.findall(r"\bAB:\s*([a-z0-9_]+)", msg)
    _sub_w = max((w[0] for w in (verdict_sample(l) for l in _sub_cited) if w), default=None)
    if _sub_cited and _sub_w is not None and _sub_w < MIN_LANDING_SAMPLE \
            and not re.search(r"^(CHAMPION-SUBTRACT-ACK|LANDING-UNDER-5000-ACK):\s*\S", msg, re.M):
        print("", file=sys.stderr)
        print(f"BLOCKED by champion_guard: SUBTRAKTION auf n={_sub_w} < {MIN_LANDING_SAMPLE}.",
              file=sys.stderr)
        print(f"  entfernt ({len(removed)}): {', '.join(removed)}", file=sys.stderr)
        print("  Ein Flag auf einem Kleinpool wieder herauszunehmen ist genauso wenig belegt,", file=sys.stderr)
        print("  wie es dort hineinzunehmen.  Breiter messen (--ablate auf >= 5000) oder", file=sys.stderr)
        print("  CHAMPION-SUBTRACT-ACK: <Grund> schreiben.", file=sys.stderr)
        print("", file=sys.stderr)
        return 1
    if re.search(r"^CHAMPION-SUBTRACT-ACK:\s*\S", msg, re.M):
        print(f"champion_guard: {len(removed)} champion flag(s) removed with an explicit ACK -- "
              f"allowed: {', '.join(removed)}", file=sys.stderr)
        return 0

    cited = re.findall(r"\bAB:\s*([a-z0-9_]+)", msg)
    good = [l for l in cited if has_archive(l)]
    if good:
        print(f"champion_guard: {len(removed)} champion flag(s) removed, evidence {good} found "
              f"-- allowed.", file=sys.stderr)
        return 0

    print("", file=sys.stderr)
    print("BLOCKED by champion_guard: this commit REMOVES champion flags without evidence.",
          file=sys.stderr)
    print(f"  removed ({len(removed)}): {', '.join(removed)}", file=sys.stderr)
    if added:
        print(f"  added   ({len(added)}): {', '.join(added)}", file=sys.stderr)
    if cited:
        print(f"  cited but not found in {RESULTS}: {', '.join(cited)}", file=sys.stderr)
    print("", file=sys.stderr)
    print("  Why: on 2026-07-04 f8141ce3 removed twenty mechanisms in one block, judged on one", file=sys.stderr)
    print("  aggregate number, with no A/B.  It cost five weeks and half the FF-free coverage", file=sys.stderr)
    print("  (35 % -> 14 %).  Every gate term in loop.py judges a RUN; a commit that shrinks the", file=sys.stderr)
    print("  champion never runs one, so the gate is never even asked.  Addition is measured,", file=sys.stderr)
    print("  subtraction was free.  This closes that asymmetry.", file=sys.stderr)
    print("", file=sys.stderr)
    print("  Do ONE of:", file=sys.stderr)
    print("    * run the A/B and put   AB:<label>   in the message", file=sys.stderr)
    print("      (results/verdict_<label>.json must exist)", file=sys.stderr)
    print("    * if the removal is deliberate and measured elsewhere, write", file=sys.stderr)
    print("      CHAMPION-SUBTRACT-ACK: <reason>   on its own line", file=sys.stderr)
    print("", file=sys.stderr)
    return 1


def main(argv: list[str]) -> int:
    if len(argv) >= 2 and argv[0] == "--commit-msg":
        return commit_msg_guard(argv[1])
    if argv and argv[0] == "--ledger":
        return ledger()
    if len(argv) >= 2 and argv[0] == "--verdict":
        return read_verdict(argv[1])
    if argv and argv[0] not in ("--audit",):
        print(__doc__, file=sys.stderr)
        return 2
    return audit()


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
