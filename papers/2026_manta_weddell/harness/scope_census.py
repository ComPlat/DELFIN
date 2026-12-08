#!/usr/bin/env python
"""scope_census -- WO liest der Code diesen Schalter, und ist die Stelle ueberhaupt erreichbar?

WARUM ES DAS GIBT.  Am 06./07.08.2026 sind ACHT Messungen an der Reichweiten-Sonde
gestorben, bevor sie irgendetwas gemessen haben -- jede nach einem vollen Bau beider Arme,
zwischen zwanzig Minuten und mehreren Stunden Maschinenzeit:

    realis1k · theoremd    in _enumerate_orbits_topo verdrahtet -- laeuft nur unter
                           DELFIN_ORBIT_ENUM=1, und das ist default 0
    tpr6torn · tpr6torn2   TORN_GATE haengt an `if graph_bonds and ...`; der additive
                           Pfad uebergab graph_bonds nicht
    torswells              nur im CHELAT-Pfad aufgerufen, und dort nur fuer Bindungen ohne
                           eingefrorenes Atom in der bewegten Haelfte
    tpr6_1k · cn3pyr · dualcn3   falscher Pool

KEIN EINZIGER dieser Fehlschlaege lag an der Chemie.  Alle acht waren GELTUNGSBEREICH, und
alle acht standen im Quelltext -- lesbar in Sekunden, widerlegt in Stunden.

Dieses Werkzeug beantwortet dieselbe Frage STATISCH:

    python harness/scope_census.py DELFIN_FFFREE_TPR6
    python harness/scope_census.py --all            (alle Schalter, Kurzform)

Es ersetzt die Sonde NICHT -- es verhindert nur, dass man sie auf einen Schalter ansetzt,
der gar nicht gelesen werden kann.  Was es sagt, ist eine notwendige, keine hinreichende
Bedingung: "erreichbar" heisst nicht "feuert auf diesem Pool".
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


import ast
import os
import re
import sys
from pathlib import Path

SRC = Path(os.environ.get("DELFIN_SRC", _paper_path("ComPlat/DELFIN"))) / "delfin"
CHAMPION = Path(os.environ.get("DELFIN_SRC", _paper_path("ComPlat/DELFIN"))) / "delfin" / "cli_manta.py"
_ENV_RE = re.compile(r'(?:environ\.get|getenv|_delfin_env_int|_env_int)\(\s*["\'](DELFIN_[A-Z0-9_]+)["\']')

# ===== DER BLINDE FLECK: KONSTRUIERTE SCHALTERNAMEN (31.08.2026) ==================
#
# `_elements.py:320` liest
#       os.environ.get("DELFIN_EYE_MD_FACTOR_" + name.upper(), "")
# Der Schalter DELFIN_EYE_MD_FACTOR_COORD_SHAPE steht damit NIRGENDS woertlich im
# Quelltext.  Jedes Werkzeug, das den vollen Namen sucht -- dieses hier eingeschlossen
# -- meldet "NOWHERE", und das liest sich wie "nicht verdrahtet".
#
# GEMESSEN, was das kostet: am 31.08. hat ein Warteschlangen-Durchlauf daraus SECHS
# Fehlalarme erzeugt (RVmdShape/Geom/Dir/Ang/Hax/Coll, alle sechs verdrahtet und in
# BEIDEN Baeumen vorhanden).  Vierte Instanz derselben Klasse innerhalb von zwei Tagen
# -- davor: REFINE_GATE ueber _rg_on(), SHARED_TAIL ueber _delfin_env_int, und
# CLEAN_GATE_KIND_ARRANGEMENT, dessen Name in der FOLGEZEILE von environ.get( steht.
#
# ⇒ Ein Praefix in Anfuehrungszeichen, das auf '_' endet und verkettet wird, ist der
#   Fingerabdruck einer Konstruktion.  Ein Treffer heisst NICHT "wird gelesen" -- er
#   heisst "darf nicht als unlesbar gelten".  Genau dieser Zwischenwert hat gefehlt:
#   das Werkzeug kannte nur "gelesen" und "NOWHERE", und die Wahrheit lag dazwischen.
_CONCAT_RE = re.compile(r'["\'](DELFIN_[A-Z0-9_]*_)["\']\s*\+')

# ===== FUENFTE UMGEHUNGSART: DER NAME STEHT IN EINER MODULKONSTANTEN (31.08.2026) ==
#
# `_refine_gate.py` schreibt
#       FLAG = "DELFIN_FFFREE_REFINE_GATE"
#       def _rg_on(): return os.environ.get(FLAG, "0") == "1"
# An der LESESTELLE steht kein Literal, sondern ein Bezeichner.  Der Name ist damit
# weder woertlich (Fall 1) noch verkettet (Fall 4) -- und das Werkzeug meldete
# "NICHT WOERTLICH IM QUELLTEXT ... kann nicht entscheiden".
#
# ⚠️ DIESER FALL STAND SEIT DEM 31.08. FRUEH IM KOMMENTAR OBEN ("davor: REFINE_GATE
#    ueber _rg_on()") -- als BEKANNT vermerkt, aber NIE GEHEILT.  Eine dokumentierte
#    Luecke ist keine geschlossene Luecke.  Aufgefallen ist es erst, als der Zensus
#    ueber `DELFIN_FFFREE_REFINE_GATE` lief und wieder ausstieg.
#
# 📌 WAS DARAN HAENGT: `picopret6k` (48 Arbeiter, ~2,5 Tage) traegt genau diesen
#    Schalter als ON-Flagge.  Ein Werkzeug, das ihn nicht aufloest, kann so einen Lauf
#    nicht vor dem Start pruefen -- und das ist der einzige Zweck dieses Werkzeugs.
#
# GRENZE, ehrlich benannt: aufgeloest wird nur die Konstante IM SELBEN MODUL.  Wird
# sie importiert (`from ._refine_gate import FLAG`), bleibt die Stelle unsichtbar.
# ⚠️ UND DIE WEISSLISTE WAR SELBST DIE SCHWAECHE (gemessen 31.08., 07:45).
#    `_pi_plane_full.py` liest ueber `_env_flag(ENV_MAIN, "0")` -- ein modul-EIGENER
#    Wrapper.  `_refine_gate.py` nimmt `os.environ.get`, `smiles_converter.py`
#    `_delfin_env_int`, `_elements.py` eine Verkettung.  Jedes Modul erfindet seinen
#    eigenen Zugriffsnamen, und eine feste Liste (`environ.get|getenv|_delfin_env_int|
#    _env_int`) hinkt jedem neuen hinterher.  Sechs Varianten in zwei Tagen.
#
# ⇒ RICHTIGER SCHNITT: nicht raten, WIE gelesen wird, sondern WOMIT.  Eine
#   Modulkonstante, die woertlich einen DELFIN-Schalternamen traegt, hat genau EINEN
#   Zweck.  Taucht sie als Argument in IRGENDEINEM Aufruf auf, ist das eine Lesung --
#   unabhaengig vom Namen der Funktion.  Der Filter ist scharf genug, weil `_alias`
#   nur Namen enthaelt, die in DIESER Datei auf GENAU diesen Schalter gebunden sind.
#   `.pop(` bleibt ausgenommen: das entfernt einen Schalter, es liest ihn nicht --
#   es kommt ausschliesslich in Selbsttests vor.  Zuweisungen (`os.environ[X] = "1"`)
#   sind Subskript, kein Aufruf, und fallen von selbst heraus.
_CONST_DEF_RE = re.compile(
    r'^\s*([A-Za-z_][A-Za-z0-9_]*)\s*=\s*["\'](DELFIN_[A-Z0-9_]+)["\']\s*(?:#.*)?$', re.M)
_ENV_VAR_RE = re.compile(
    r'\b(?!pop\b)(?:[A-Za-z_][A-Za-z0-9_.]*\.)?(?!pop\b)[A-Za-z_][A-Za-z0-9_]*'
    r'\(\s*([A-Za-z_][A-Za-z0-9_]*)\s*[,)]')


def _konstruiert(flag: str, files) -> list:
    """Praefixe, aus denen `flag` zusammengesetzt sein KANN.  Leer heisst: keine."""
    out = []
    for f in files:
        try:
            txt = f.read_text()
        except Exception:
            continue
        for m in _CONCAT_RE.finditer(txt):
            p = m.group(1)
            if flag.startswith(p) and len(flag) > len(p):
                ln = txt[:m.start()].count("\n") + 1
                out.append("%s:%d (%s + ...)" % (f.name, ln, p))
    return out


# ---------------------------------------------------------------- Cache ----
# OHNE DAS ist --all quadratisch: fuer JEDEN Schalter wurden alle Dateien neu gelesen und
# neu geparst, und fuer jede lesende Funktion noch einmal alle Dateien nach Aufrufern
# durchsucht.  Bei ~220 Schaltern und ~100 Dateien sind das zehntausende AST-Parses
# derselben Quelle.  Jetzt wird jede Datei GENAU EINMAL gelesen und geparst, und der
# Aufruf-Index einmal gebaut statt pro Schalter.
_FILES: list[Path] | None = None
_PARSED: dict[Path, tuple[list[str], object]] = {}
_CALL_INDEX: dict[str, list[str]] | None = None
_CONDS: dict[tuple[Path, int], list[str]] = {}
_RANGES: dict[tuple[Path, int], list] = {}


def _files() -> list[Path]:
    global _FILES
    if _FILES is None:
        _FILES = sorted(SRC.rglob("*.py"))
    return _FILES


def _parsed(f: Path) -> tuple[list[str], object]:
    """(Zeilen, AST) -- einmal pro Datei, danach aus dem Cache."""
    hit = _PARSED.get(f)
    if hit is None:
        try:
            lines = f.read_text().splitlines()
            tree = ast.parse("\n".join(lines))
        except Exception:
            lines, tree = [], None
        hit = (lines, tree)
        _PARSED[f] = hit
    return hit


def _if_ranges(f: Path, tree) -> list[tuple[int, int, str]]:
    """(erste_Zeile_des_Rumpfs, letzte_Zeile_des_Rumpfs, Bedingung) fuer JEDES `if` der
    Datei -- EIN AST-Durchlauf pro Datei.

    ⚠ Erster Versuch war genau andersherum: `_enclosing_conditions` lief den ganzen Baum
    PRO ZEILE ab, und der Aufruf-Index rief es fuer jede Zeile mit einem Funktionsaufruf.
    Bei einer 35 000-Zeilen-Datei sind das 35 000 vollstaendige AST-Durchlaeufe -- der
    "Cache" machte die Abfrage LANGSAMER statt schneller.  Jetzt einmal sammeln, dann nur
    noch filtern."""
    key = (f, -1)
    hit = _RANGES.get(key)
    if hit is None:
        hit = []
        if tree is not None:
            for node in ast.walk(tree):
                if not isinstance(node, ast.If) or not node.body:
                    continue
                b0 = min(getattr(s, "lineno", node.lineno) for s in node.body)
                b1 = max(getattr(s, "end_lineno", getattr(s, "lineno", node.lineno))
                         for s in node.body)
                try:
                    hit.append((b0, b1, ast.unparse(node.test)))
                except Exception:
                    pass
        hit.sort()
        _RANGES[key] = hit
    return hit


def _conds_cached(f: Path, tree, lineno: int) -> list[str]:
    """Alle `if`-Bedingungen, in deren Rumpf `lineno` liegt -- aus den Bereichen der Datei."""
    return [c for (b0, b1, c) in _if_ranges(f, tree) if b0 <= lineno <= b1]


def _call_index() -> dict[str, list[str]]:
    """{Funktionsname: ["datei:zeile  unter: ..."]} -- EINMAL ueber alle Dateien gebaut,
    statt pro Schalter und pro Funktion erneut zu suchen."""
    global _CALL_INDEX
    if _CALL_INDEX is not None:
        return _CALL_INDEX
    idx: dict[str, list[str]] = {}
    pat = re.compile(r"\b([A-Za-z_][A-Za-z0-9_]*)\s*\(")
    for f in _files():
        lines, tree = _parsed(f)
        if tree is None:
            continue
        for k, ln in enumerate(lines, 1):
            s = ln.lstrip()
            if s.startswith(("def ", "#")):
                continue
            names = set(pat.findall(ln))
            if not names:
                continue
            conds = None
            for nm in names:
                if conds is None:
                    conds = _conds_cached(f, tree, k)
                idx.setdefault(nm, []).append(
                    f"{f.name}:{k}" + (f"  unter: {' AND '.join(conds)}" if conds else ""))
    _CALL_INDEX = idx
    return idx


def champion_flags() -> set[str]:
    """Die ausgelieferte Menge, expandiert auf ihre Env-Namen."""
    try:
        txt = CHAMPION.read_text()
    except Exception:
        return set()
    out: set[str] = set()
    m = re.search(r"_CHAMPION_FLAGS\s*=\s*\((.*?)\n\)", txt, re.S)
    if m:
        out |= {f"DELFIN_FFFREE_{n}" for n in re.findall(r'"([A-Z][A-Z0-9_]*)"', m.group(1))}
    # UNBEDINGT GESETZTE Schalter zaehlen genauso als "an" -- cli_manta setzt
    # DELFIN_FFFREE_BUILDER, DELFIN_FRAME_RANK_FIX und DELFIN_CHIRAL_ENUM direkt, ohne
    # dass sie je in _CHAMPION_FLAGS stehen.  Ohne sie meldete der Zensus jeden Schalter
    # des FF-freien Bauers faelschlich als "dunkel vorgeschaltet".
    for mm in re.finditer(r'^\s{0,4}os\.environ\[\s*["\'](DELFIN_[A-Z0-9_]+)["\']\s*\]\s*=', txt, re.M):
        out.add(mm.group(1))
    return out


def _enclosing_conditions(tree: ast.AST, lineno: int) -> list[str]:
    """Jede `if`-Bedingung, die die Zeile umschliesst, von aussen nach innen."""
    out: list[tuple[int, str]] = []

    class V(ast.NodeVisitor):
        def visit_If(self, node: ast.If):
            end = getattr(node, "end_lineno", node.lineno)
            in_body = any(getattr(s, "lineno", 0) <= lineno <= getattr(s, "end_lineno", 0)
                          for s in node.body)
            if node.lineno <= lineno <= end and in_body:
                try:
                    out.append((node.lineno, ast.unparse(node.test)))
                except Exception:
                    pass
            self.generic_visit(node)

        def visit_FunctionDef(self, node: ast.FunctionDef):
            self.generic_visit(node)

    V().visit(tree)
    return [c for _, c in sorted(out)]


def _enclosing_func(tree: ast.AST, lineno: int) -> str:
    best = ("", 0)
    for node in ast.walk(tree):
        if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)):
            end = getattr(node, "end_lineno", node.lineno)
            if node.lineno <= lineno <= end and node.lineno > best[1]:
                best = (node.name, node.lineno)
    return best[0]


def _required_on(cond: str, flag: str) -> set[str]:
    """Die Schalter, die in `cond` AUF 1 stehen muessen, damit der Pfad genommen wird.

    ⚠ POLARITAET.  Die erste Fassung sammelte jeden Schalternamen in der Bedingung und
    meldete ihn als Vorschalter.  Falsch bei `not FLAG`: dort wird der Pfad genommen, WENN
    der Schalter AUS ist -- und aus ist der Default.  Belegt an
    DELFIN_TOPOLOGY_STRICT_MODE, das durchweg als `not DELFIN_TOPOLOGY_STRICT_MODE`
    gelesen wird und die fuenf Frame-Emitter ABSCHALTET statt sie freizugeben: der Zensus
    meldete vier Mechanismen als tot, die in Wahrheit standardmaessig LAUFEN.
    Ein negierter Schalter ist also kein Blocker, sondern das Gegenteil."""
    out: set[str] = set()
    # ⚠ strip() ist nicht kosmetisch: ast.parse(mode="eval") wirft bei FUEHRENDEM
    # LEERZEICHEN einen IndentationError, und der except-Zweig fiel dann auf die alte
    # Regex zurueck -- die Polaritaetspruefung war damit wirkungslos, obwohl sie dastand.
    cond = (cond or "").strip()
    try:
        tree = ast.parse(cond, mode="eval")
    except Exception:
        return {o for o in re.findall(r"DELFIN_[A-Z0-9_]+", cond) if o != flag}

    negated: set[str] = set()

    class N(ast.NodeVisitor):
        def visit_UnaryOp(self, node: ast.UnaryOp):
            if isinstance(node.op, ast.Not):
                for s in ast.walk(node.operand):
                    if isinstance(s, ast.Constant) and isinstance(s.value, str):
                        if s.value.startswith("DELFIN_"):
                            negated.add(s.value)
                    if isinstance(s, ast.Name) and s.id.startswith("DELFIN_"):
                        negated.add(s.id)
            self.generic_visit(node)

    N().visit(tree)
    for o in re.findall(r"DELFIN_[A-Z0-9_]+", cond):
        if o != flag and o not in negated:
            out.add(o)
    return out


def _callers(func: str, files: list[Path] | None = None) -> list[str]:
    """Wer ruft diese Funktion -- und unter welcher Bedingung.  Aus dem Index, O(1)."""
    if not func:
        return []
    return _call_index().get(func, [])


def census(flag: str, verbose: bool = True) -> dict:
    files = _files()
    champ = champion_flags()
    sites, gates, funcs = [], set(), set()
    for f in files:
        lines, tree = _parsed(f)
        if tree is None:
            continue
        _txt = "\n".join(lines)
        # Modulkonstanten DIESER Datei, die genau auf `flag` zeigen (s. o., Fall 5).
        _alias = {m.group(1) for m in _CONST_DEF_RE.finditer(_txt)
                  if m.group(2) == flag}
        # ===== FALL 3, ENDLICH GESCHLOSSEN: NAME IN DER FOLGEZEILE (31.08.2026) =====
        #
        # `smiles_converter.py:31694` schreibt
        #       _kind_arr = (os.environ.get(
        #           "DELFIN_FFFREE_CLEAN_GATE_KIND_ARRANGEMENT", "0") == "1")
        # Der Aufruf steht auf der einen, der Name auf der NAECHSTEN Zeile.  `_ENV_RE`
        # erlaubt mit `\(\s*` laengst Zeilenumbrueche -- aber angewendet wurde es ZEILE
        # FUER ZEILE, und damit konnte es den Umbruch per Konstruktion nie sehen.
        # Die Regel war richtig, ihre ANWENDUNG war zu eng.
        #
        # ⚠️ ZWEITE DOKUMENTIERTE LUECKE AN EINEM TAG, DIE NIE GESCHLOSSEN WURDE.
        #    Dieser Fall stand seit heute frueh als "Fall 3" im Kommentar oben, genau
        #    wie die Modulkonstante als "Fall 5".  Beide waren AUFGESCHRIEBEN und
        #    BEIDE ungeheilt.  Ein Werkzeug, dessen bekannte Luecken nur im Kommentar
        #    stehen, meldet weiter falsche Negative -- und dieses hier haette
        #    `cleankind6k` betroffen, den Kopf der Warteschlange (48 Bauer, ~2,5 Tage),
        #    dessen dritte Flagge genau so gelesen wird.
        _multi = set()
        for _m in _ENV_RE.finditer(_txt):
            if _m.group(1) == flag:
                _multi.add(_txt[:_m.start()].count("\n") + 1)
        for k, ln in enumerate(lines, 1):
            _via = ""
            if flag in ln and _ENV_RE.search(ln):
                pass
            elif k in _multi:
                _via = "Folgezeile"
            elif _alias:
                _mv = _ENV_VAR_RE.search(ln)
                if not (_mv and _mv.group(1) in _alias):
                    continue
                _via = _mv.group(1)
            else:
                continue
            fn = _enclosing_func(tree, k)
            funcs.add(fn)
            conds = _conds_cached(f, tree, k)
            sites.append({"file": str(f.relative_to(SRC.parent)), "line": k,
                          "func": fn, "conds": conds,
                          "src": (ln.strip()[:120] +
                                  ("      [ueber die FOLGEZEILE gelesen]" if _via == "Folgezeile"
                                   else f"      [ueber die Konstante {_via}]" if _via else ""))})
            for c in conds:
                gates |= _required_on(c, flag)

    # ⚠ 2026-08-07 KORRIGIERT.  Die erste Fassung bildete die VEREINIGUNG aller
    # Aufrufer-Gates -- und meldete damit jede Funktion als tot, die AUCH einen gegateten
    # Aufrufer hat.  Belegt an DELFIN_5B_VSEPR_H_REALISM: seine Lesefunktion hat zwei
    # Aufrufer, 31749 UNGEGATET und 31769 unter METALLOID_MD_BOTH -- der offene Pfad
    # existiert, der Schalter ist erreichbar, und der Zensus sagte trotzdem "TOT".
    # Richtig ist: die Stelle ist erreichbar, sobald EIN Aufrufer offen ist.
    caller_info = []
    _any_open_caller = False
    _caller_gate_sets: list[set[str]] = []
    for fn in sorted(funcs):
        cs = _callers(fn)
        if not cs:
            _any_open_caller = True          # keine Aufrufer gefunden -> nicht als tot werten
            continue
        for c in cs:
            caller_info.append(c)
            _ct = c.split("unter:", 1)[1] if "unter:" in c else ""
            g = _required_on(_ct, flag) if _ct else set()
            dk = {o for o in g if o not in champ}
            if not dk:
                _any_open_caller = True
            else:
                _caller_gate_sets.append(dk)

    # Die eigenen Bedingungen der Lesestelle gelten IMMER (kein Pfad umgeht sie).
    dark_site = sorted(g for g in gates if g not in champ)
    if _any_open_caller:
        dark = dark_site
    else:
        # Kein offener Aufrufer: was auf JEDEM Pfad noetig ist, ist der Schnitt.
        need = set.intersection(*_caller_gate_sets) if _caller_gate_sets else set()
        dark = sorted(set(dark_site) | need)
    # ⚠ ERST WENN KEIN WOERTLICHER TREFFER DA IST, nach einer Konstruktion suchen --
    #   sonst kostet es bei jedem der ~550 Schalter einen zweiten Volldurchlauf.
    gebaut = _konstruiert(flag, files) if not sites else []
    res = {"flag": flag, "read_sites": sites, "gated_by": sorted(gates),
           "gated_by_dark": dark, "callers": caller_info,
           "konstruiert": gebaut,
           "reachable": (bool(sites) and not dark)}

    if verbose:
        print(f"SCHALTER  {flag}")
        if not sites and gebaut:
            print("  ⚠ NICHT WOERTLICH IM QUELLTEXT -- aber der Name kann KONSTRUIERT")
            print("    werden, und dann ist 'NIRGENDS GELESEN' ein Fehlalarm:")
            for g in gebaut[:4]:
                print(f"      {g}")
            print("    ⇒ Dieses Werkzeug kann hier NICHT entscheiden.  Von Hand nachsehen,")
            print("      welchen Namen die Aufrufstelle uebergibt.")
        elif not sites:
            print("  ⛔ NIRGENDS GELESEN -- ein A/B darauf kann nur 'keine Wirkung' melden.")
            return res
        for s in sites:
            print(f"  gelesen in {s['file']}:{s['line']}  ({s['func'] or '<modul>'})")
            # Die Lesezeile SELBST zeigen: steht der Schalter in einem `if`-Test, sind seine
            # Mit-Bedingungen genau dort und nicht in einem umschliessenden Block.  Der
            # TORN_GATE-Fall (`if graph_bonds and ...`) war so und blieb sonst unsichtbar.
            if s.get("src"):
                print(f"      {s['src']}")
            for c in s["conds"]:
                print(f"      unter: {c}")
        if caller_info:
            print("  Aufrufer der lesenden Funktion:")
            for c in caller_info[:8]:
                print(f"      {c}")
        if dark:
            print(f"  ⛔ HAENGT AN {len(dark)} SCHALTER(N), DIE NICHT IM CHAMPION STEHEN:")
            for g in dark:
                print(f"      {g}   -> ohne den ist die Stelle TOT")
            print("  ⇒ ein A/B auf diesem Schalter allein misst NICHTS.")
        else:
            print("  ✅ kein dunkler Vorschalter -- die Stelle ist im Champion erreichbar.")
            print("     (notwendig, nicht hinreichend: ob sie auf DIESEM Pool feuert,")
            print("      sagt weiter nur die Reichweiten-Sonde.)")
    return res


def main() -> int:
    args = [a for a in sys.argv[1:] if a != "--all"]
    if "--all" in sys.argv[1:]:
        # ⚠️ 31.08.2026: DIE AUFZAEHLUNG WAR DIE ZWEITE HAELFTE DESSELBEN LOCHS.
        #    `census(flag)` loest Modulkonstanten jetzt auf -- aber `--all` musste den
        #    Schalter erst einmal KENNEN, und dafuer stand hier nur `_ENV_RE`, also die
        #    Literalregel.  Zwoelf Schalter (REFINE_GATE, REFINE_GATE_PYR, H_PLACEMENT,
        #    PUCKER_TFD_LOCAL_KOMBI und die sieben PI_PLANE_FULL_*) tragen ihren Namen
        #    NUR in einer Konstanten -- der Rundumschlag, mit dem eine Warteschlange
        #    geprueft wird, hat sie schlicht nie aufgerufen.
        #    Halb repariert ist nicht repariert: hier kommen sie dazu.
        seen = set()
        for f in _files():
            try:
                txt = f.read_text()
            except Exception:
                continue
            for m in _ENV_RE.finditer(txt):
                seen.add(m.group(1))
            for m in _CONST_DEF_RE.finditer(txt):
                seen.add(m.group(2))
        bad = []
        for fl in sorted(seen):
            r = census(fl, verbose=False)
            if r["gated_by_dark"]:
                bad.append((fl, r["gated_by_dark"]))
        print(f"{len(seen)} gelesene Schalter, {len(bad)} haengen an einem dunklen Vorschalter:")
        for fl, dk in bad:
            print(f"  {fl:52s} <- {', '.join(dk)}")
        return 0
    if not args:
        print(__doc__)
        return 2
    for fl in args:
        census(fl)
        print()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
