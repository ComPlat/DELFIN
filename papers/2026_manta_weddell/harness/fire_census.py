#!/usr/bin/env python
"""fire_census -- auf WELCHEN Systemen feuert diese Bauer-Bedingung wirklich?

WARUM ES DAS GIBT.  Am 06.-09.08.2026 sind NEUN Messungen an der Reichweiten-Sonde gestorben,
bevor sie irgendetwas ueber Chemie gesagt haben.  Kein einziger Fehlschlag lag am Mechanismus;
alle neun lagen am GELTUNGSBEREICH -- und in sechs Faellen daran, dass der Pool aus AUGEN-Feldern
abgeleitet war (Koordinationszahl laut Auge, Defektklasse laut Auge), waehrend der Hebel an einer
BAUER-Bedingung haengt.  Die beiden Mengen sind nicht dieselbe Menge.  Das Auge sieht das
FERTIGE Frame; der Bauer entscheidet auf Zwischenzustaenden, die im Frame nicht mehr stehen.

Zwei Werkzeuge gab es dafuer schon, und beide beantworten eine ANDERE Frage:

    scope_census        "ist der Codepfad ueberhaupt erreichbar?"  statisch, ueber alle Systeme
    Reichweiten-Sonde   "aendert sich irgendein Byte?"             nach dem Bau BEIDER Arme

Dazwischen fehlte genau das, was neunmal gefehlt hat: die MENGE.  Diese hier:

    python harness/fire_census.py DELFIN_FFFREE_TPR6 --pool results/pool_full_1000.txt
    python harness/fire_census.py TPR6,HIGHCN,CN3_PYRAMIDAL --nsystems 300   (EIN Bau, N Antworten)

    1. loest den Schalter zu ZEILENNUMMERN auf -- nicht die Lesezeile (die laeuft auch bei
       ausgeschaltetem Schalter), sondern die erste Zeile des von ihm BEWACHTEN Blocks,
    2. baut EINEN Arm mit LOOP_FIRE_TRACE und dem Schalter AN (loop.py --build-only),
    3. schreibt die Systeme, auf denen der Block tatsaechlich lief, als POOL heraus.

Danach ist ein A/B auf diesem Pool per Konstruktion nicht mehr reichweitenlos, und "wirkt
nicht" ist von "lief nicht" getrennt -- was diese ganze Woche nicht moeglich war.

⚠ WAS ES NICHT IST.  Der Feuerpool ist ein DIAGNOSEwerkzeug, keine Landegrundlage.  Ein Pool,
der auf die Zielbedingung angereichert ist, kann per Konstruktion nur zeigen, dass der Hebel
hilft, wo er feuert -- nie, dass er dem Rest nichts tut.  Genau daran ist TPR6 am 08.08.
gescheitert (n=17).  Gelandet wird nach der Regel vom 09.08. auf >= 5000 Systemen, und das Tor
in loop.py setzt das selbst durch (landing_gate.sample).  Der Feuerzensus sagt einem VORHER,
ob sich diese zwei Stunden ueberhaupt lohnen.

    <F1,F2,...>       mehrere Schalter in EINEM Bau.  ⚠ alle sind dabei gleichzeitig AN und
                      koennen einander verdecken -- gut fuer Triage, nicht fuer ein Urteil.
    --solo            einen Bau PRO Schalter (teurer, aber ohne Verdeckung)
    --lines           nur die aufgeloesten Zeilen zeigen, nichts bauen (Sekunden)
    --line F.py:1234  eine Zeile von Hand setzen (mehrfach); ueberschreibt die Aufloesung
    --nsystems N      nur die ersten N Systeme bauen
    --label L         Archiv-/Ausgabename (default: fire_<schalter-kurzform>)
    --reuse           vorhandenes results/fire_<label>.json auswerten, nicht neu bauen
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
    """Kurzform -> tatsaechlich im Quelltext gelesener Name.

    ⚠ Nicht blind DELFIN_FFFREE_ davorsetzen.  Das Repo kennt drei Praefixe -- DELFIN_,
    DELFIN_FFFREE_ und die 32 Schalter mit dem Tippfehler DELFIN_FFREE_ (zwei F), die
    deswegen nie im Champion standen.  Wer den falschen Namen tippt, bekommt "feuert
    nirgends" und haelt es fuer eine Aussage ueber den Mechanismus.  Also nachsehen.
    """
    if f.startswith("DELFIN_"):
        return f
    known = _known_env_names()
    for cand in ("DELFIN_FFFREE_" + f, "DELFIN_" + f, "DELFIN_FFREE_" + f):
        if cand in known:
            if not cand.startswith("DELFIN_FFFREE_"):
                print(f"[fire] {f} heisst im Quelltext {cand}, nicht DELFIN_FFFREE_{f}.")
            return cand
    return "DELFIN_FFFREE_" + f


def _short(f: str) -> str:
    for p in ("DELFIN_FFFREE_", "DELFIN_FFREE_", "DELFIN_"):
        if f.startswith(p):
            return f[len(p):].lower()
    return f.lower()


def _first_exec(body: list) -> int | None:
    """Erste Zeile eines Blocks, auf die beim Ausfuehren wirklich ein LINE-Ereignis faellt.

    Ein DOCSTRING ist keine solche Zeile.  CPython legt ihn beim Uebersetzen in
    ``co_consts`` ab; im Rumpf steht dafuer kein Bytecode, also kann der Tracer ihn
    nie sehen.  Wer ``body[0].lineno`` nimmt, bekommt bei jeder dokumentierten
    Funktion eine Zeile, die per Konstruktion 0-mal laeuft -- und liest das dann als
    "0 % erreichen den Code".  Genau so entstand am 14.08. der NENNER 0/990 fuer
    ``assemble_from_config``, das converter_backend an sechs Stellen aufruft.
    """
    for st in body:
        if isinstance(st, ast.Expr) and isinstance(st.value, ast.Constant) \
                and isinstance(st.value.value, str):
            continue                      # Docstring / nackter String -> kein Bytecode
        return st.lineno
    return None


def _flag_predicates(flag: str) -> dict[str, str]:
    """DRITTE GESTALT: der Schalter wird in einer PRAEDIKATSFUNKTION gelesen.

        joint_declash.py:110   def _enabled() -> bool:
                                   return os.environ.get("...JOINT_DECLASH", "0") == "1"
        assemble_complex.py    if _enabled():          <- der bewachte Block haengt am AUFRUF
                                   <block>

    Diese Form war dem Zensus unsichtbar, und zwar doppelt: er kennt nur if-Tests und
    Zuweisungen, UND er ueberspringt jede Datei, in der der Flagname nicht woertlich
    neben einem `os.environ` steht -- also genau die Datei, in der die bewachten
    Bloecke stehen.  Gemeldet wurde "⛔ KEIN bewachter Block aufloesbar", was wie ein
    Befund ueber den CODE aussieht und einer ueber das WERKZEUG ist.

    ⚠ NUR MODULGENAU, NIE NUR UEBER DEN NAMEN.  Der Praedikatsname ist im Repo NICHT
    eindeutig: `_enabled` gibt es in joint_declash.py (liest JOINT_DECLASH) UND in
    sphere_flex.py (liest SPHERE_FLEX), dazu `_is_enabled`, `_orbit_enum_enabled`,
    `recalc_enabled`.  Wer nur den Namen vergleicht, schreibt den Block von
    sphere_flex.py:263 dem Schalter JOINT_DECLASH zu und misst den falschen Schalter --
    genau die Klasse Fehler, an der die Verdikte schon einmal nach dem LABEL statt nach
    dem ARM benannt waren.  Ein Aufruf zaehlt darum nur, wenn er
      * in der DEFINIERENDEN Datei selbst steht, oder
      * ueber einen Import genau dieses Moduls kommt (`from x import NAME`,
        `import x as A` + `A.NAME()`).
    Rueckgabe: name -> (rel, zeile, modul-stamm).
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
    """(alias -> modul-stamm, {(modul-stamm, direkt importierter name)}) einer Datei."""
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
                # `from .manta import joint_declash [as JD]` -> Modulalias
                alias2stem[al.asname or al.name] = al.name
                # `from .joint_declash import _enabled` -> direkter Name aus mod_stem
                if mod_stem:
                    direct.add((mod_stem, al.name))
    return alias2stem, direct


def _parent_body(tree) -> dict[int, tuple[list, int]]:
    """id(anweisung) -> (rumpfliste, index).  Gebraucht fuer den NEGIERTEN Fall."""
    m: dict[int, tuple[list, int]] = {}
    for p in ast.walk(tree):
        for fld in ("body", "orelse", "finalbody"):
            b = getattr(p, fld, None)
            if isinstance(b, list):
                for i, st in enumerate(b):
                    m[id(st)] = (b, i)
    return m


def _negated(test) -> bool:
    """`if not <schalter>:` -- der Block ist dann der AUSGESCHALTETE Pfad.

    Die haeufigste Wachtform im Repo ist die Fruehrueckgabe (joint_declash.py:470):

        if not _enabled():
            return P                <- laeuft, wenn der Schalter AUS ist

    Wer diese Zeile tract, misst die Systeme, auf denen der Schalter NICHT wirkte, und
    liest sie als "feuert".  Das ist die Umkehrung des Befundes und dieselbe Klasse
    Fehler wie 'removal_never_worse' fuer einen Aktivierungslauf: die Arithmetik
    stimmt, das WORT nicht.  Ziel ist darum die erste Anweisung NACH dem if-Block.
    """
    return isinstance(test, ast.UnaryOp) and isinstance(test.op, ast.Not)


def _pred_calls(test, preds: dict, this_stem: str, alias2stem: dict,
                direct: set) -> list[str]:
    """Praedikatsnamen, die dieser if-Test AUFRUFT -- modulgenau geprueft."""
    found: list[str] = []
    for n in ast.walk(test):
        if not isinstance(n, ast.Call):
            continue
        if isinstance(n.func, ast.Name):
            nm = n.func.id
            if nm in preds and (preds[nm][2] == this_stem or (preds[nm][2], nm) in direct):
                found.append(nm)                     # eigene Datei oder direkt importiert
        elif isinstance(n.func, ast.Attribute):
            nm = n.func.attr
            if nm in preds and isinstance(n.func.value, ast.Name):
                if alias2stem.get(n.func.value.id) == preds[nm][2]:
                    found.append(nm)                 # A.NAME() mit A == definierendes Modul
    return sorted(set(found))


def resolve_lines(flag: str, verbose: bool = True) -> list[tuple[str, int, str]]:
    """(datei, zeile, warum) fuer jeden vom Schalter BEWACHTEN Block.

    Drei Gestalten kommen im Repo vor, alle werden erkannt:

        if os.environ.get("FLAG","0") == "1":      <- Lesung STEHT im if-Test
            <block>
        _on = os.environ.get("FLAG","0") == "1"    <- Lesung in einer Zuweisung,
        ...                                           das if testet die Variable
        if _on and ...:
            <block>

    3. die Lesung steckt in einer PRAEDIKATSFUNKTION, die das if AUFRUFT -- und die in
       einer ANDEREN Datei stehen darf als der bewachte Block (s. _flag_predicates).
       Diese dritte Form war unsichtbar, und mit ihr JOINT_DECLASH.

    Die LESEZEILE selbst ist bewusst NICHT das Ziel: `os.environ.get` laeuft auch dann, wenn
    der Schalter aus ist.  Sie zu tracen wuerde "feuert auf allen Systemen" melden -- genau
    die Klasse von Antwort, die diese Woche neunmal Stunden gekostet hat.
    """
    out: list[tuple[str, int, str]] = []
    preds = _flag_predicates(flag)
    for f in sc._files():
        lines, tree = sc._parsed(f)
        if tree is None:
            continue
        hits = [k for k, ln in enumerate(lines, 1)
                if flag in ln and sc._ENV_RE.search(ln)]
        # Eine Datei ohne Lesezeile kann trotzdem BEWACHTE BLOECKE enthalten, wenn sie das
        # Praedikat importiert.  Frueher wurde sie hier uebersprungen -- deshalb meldete der
        # Zensus fuer JOINT_DECLASH "kein Block aufloesbar", obwohl assemble_complex.py zwei hat.
        # Der Textvergleich davor ist die BREMSE: ohne ihn laufen drei zusaetzliche AST-Laeufe
        # ueber jede Datei des Repos (smiles_converter.py hat 32k Zeilen), und der Aufruf
        # lief in die Zeitschranke.  Ein `in` auf Rohzeilen kostet nichts und schliesst
        # >90 % der Dateien aus, bevor irgendein Baum begangen wird.
        if not hits:
            if not preds or not any(p in ln for ln in lines for p in preds):
                continue
        rel = str(f.relative_to(sc.SRC.parent))
        alias2stem, direct_imports = _import_scope(tree) if preds else ({}, set())
        pmap = None                       # erst bauen, wenn ein negierter Waechter auftaucht
        _blocks: list[int] = []
        # Zuweisungsziele der Lesezeilen einsammeln:  _on = ...FLAG...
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
            # Ziel ist die erste AUSFUEHRBARE Zeile des Blocks: dort entsteht das
            # LINE-Ereignis, sobald der Block betreten wird.  AUSSER bei `if not <flag>:`
            # -- dann ist der Block der AUSgeschaltete Pfad und das Ziel liegt DAHINTER.
            _pol = ""
            if _negated(node.test):
                if pmap is None:
                    pmap = _parent_body(tree)
                _pb = pmap.get(id(node))
                _nx = _first_exec(_pb[0][_pb[1] + 1:]) if _pb and _pb[1] + 1 < len(_pb[0]) else None
                if _nx is None:
                    continue          # negierter Waechter ohne Fortsetzung -> nichts Messbares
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
        # ===== DER NENNER: WIE VIELE SYSTEME ERREICHEN DEN CODE UEBERHAUPT? =====
        # Ohne ihn ist "feuert auf 7 von 27" nicht deutbar.  Gemessen an TPR6: die 7 waren
        # NICHT die TPR-6-faehigen Systeme, sondern schlicht die, die den FF-freien Bauer
        # ueberhaupt betreten (_fffree_isomers laeuft nur unter has_metal + FFFREE_BUILDER).
        # Ich haette das fuer eine Aussage ueber TPR6 gehalten; es ist eine ueber die
        # Abdeckung des Bauers, und sie deckelt JEDEN FF-freien Schalter gleichermassen.
        #
        # ⛔ 14.08.2026 -- WARUM HIER NICHT `node.body[0]` STEHT.  `assemble_from_config`
        # meldete NENNER 0/990: "0 % betreten den Code ueberhaupt", waehrend converter_backend
        # die Funktion an 6 Stellen aufruft.  Der Grund ist keine Chemie und kein Geltungs-
        # bereich, sondern CPython: `body[0]` ist bei jeder DOKUMENTIERTEN Funktion der
        # DOCSTRING, und der wird nie ausgefuehrt -- er liegt in co_consts.  Auf ihn kann
        # also gar kein Zeilenereignis fallen.  Der NENNER war damit fuer JEDE Funktion mit
        # Docstring strukturell null; nur `_fffree_isomers` (hat keinen) hat je gemessen.
        # Eine Null, die die Messung selbst erzeugt, ist der teuerste Befund von allen.
        # Anker fuer den NENNER: die Lesezeilen UND die gefundenen Bloecke.
        #
        # Nur die Lesezeilen zu nehmen faellt in zwei Faellen aus, und beide kommen vor:
        #   * die Lesung steht auf MODULEBENE (`_PLANAR_TOL = ...` in refine.py:53) --
        #     dann umschliesst sie keine Funktion und es entsteht ueberhaupt kein NENNER.
        #     Genau das ist PLANAR_KEEP, dessen "Reichweite 0" seit dem 12.08. als
        #     undiagnostiziert in §4.1 steht: ohne Nenner war sie gar nicht deutbar.
        #   * die Lesung steht in einer ANDEREN Datei als der bewachte Block (Praedikat).
        # Rein additiv: der NENNER ist nie eine Wirkzeile, er kann kein Urteil kippen --
        # er macht nur "feuert auf 0" von "wurde nie erreicht" unterscheidbar.
        _anchor = list(hits) + _blocks
        for node in ast.walk(tree):
            if isinstance(node, (ast.FunctionDef, ast.AsyncFunctionDef)) and node.body:
                if any(node.lineno <= h <= (node.end_lineno or node.lineno) for h in _anchor):
                    _ln = _first_exec(node.body)
                    if _ln is not None:
                        out.append((rel, _ln, f"NENNER: Eintritt in {node.name}()"))
    seen, uniq = set(), []
    for rel, ln, why in out:                    # dieselbe Zeile kann ueber zwei Wege kommen
        if (rel, ln) in seen:
            continue
        seen.add((rel, ln))
        uniq.append((rel, ln, why))
    if verbose:
        print(f"SCHALTER  {flag}")
        if not uniq:
            print("  ⛔ KEIN bewachter Block aufloesbar.")
            print("     Entweder wird der Schalter nirgends gelesen (dann scope_census fragen),")
            print("     oder er wirkt nicht ueber ein `if`, sondern z.B. als Zahlenparameter in")
            print("     einem Vergleich.  Dann --line von Hand setzen; die Spur selbst")
            print("     funktioniert auf JEDER Zeile.")
        for rel, ln, why in uniq:
            print(f"  bewacht {rel}:{ln}   ({why})")
    return uniq


def report_fire(label: str, targets: list[tuple[str, int, str]], pool: str,
                owner: dict[str, list[str]] | None = None) -> int:
    p = RESULTS / f"fire_{label}.json"
    if not p.exists():
        print(f"[fire] {p} fehlt -- der Bau hat keine Spur geschrieben.")
        print("       Das heisst NICHT 'feuert nirgends': es heisst, dass nichts gemessen wurde.")
        return 2
    fires = json.loads(p.read_text())
    # (kalt = gebaut, aber keine der gefragten Zeilen getroffen -- unten aus den Mengen ablesbar)
    per: dict[str, int] = {}
    for h in fires.values():
        for k, n in (h or {}).items():
            per[k] = per.get(k, 0) + (1 if n else 0)
    # GEMESSEN heisst: der Schluessel steht in der Spur, mit Wert 0 oder groesser.  FEHLT er
    # ganz, wurde die Zeile nicht mitgetract (aeltere Spur) -- das ist UNBEKANNT, nicht 0 %.
    measured = {k for h in fires.values() for k in (h or {})}
    reach_keys = {f"{Path(rel).name}:{ln}" for rel, ln, why in targets if why.startswith("NENNER")}
    eff_keys = {f"{Path(rel).name}:{ln}" for rel, ln, why in targets if not why.startswith("NENNER")}
    reach_measured = reach_keys & measured
    eff_measured = eff_keys & measured
    # ===== ⛔ 14.08.2026: HIER STAND DIE BLINDHEIT, GEGEN DIE DIESES WERKZEUG GEBAUT IST =====
    # Der Tracer BELEGT jede gefragte Zeile mit 0 VOR (loop.py:250) -- ausdruecklich, damit
    # "gemessen und nie gelaufen" von "gar nicht gemessen" unterscheidbar bleibt.  Der Leser
    # hier pruefte dann `if h`: den Wahrheitswert des DICTS.  {"a": 0, "b": 0} ist nicht leer,
    # also wahr.  Damit galt JEDES gebaute System als Treffer, sobald die Spur ueberhaupt lief,
    # und ein nachgestelltes `... or hit` ersetzte die echte Null still durch genau diese Zahl.
    # Ergebnis am 14.08. im selben Bericht: "erreicht: 0" UND "feuert: 990" -- und das
    # Schutztor unten (`if not hit`) konnte per Konstruktion nie zuschlagen, also war die
    # einzige Sperre, die einen reichweitenlosen 19-h-Lauf verhindert, ausgeschaltet.
    # EIN NULLWERT IST EIN MESSWERT.  Er wird gezaehlt wie einer, auf beiden Achsen.
    def _fired(h, keys):
        h = h or {}
        return any(h.get(k) for k in keys)
    reached = sorted(r for r, h in fires.items() if _fired(h, reach_measured))
    if eff_measured:
        hit, hit_state = sorted(r for r, h in fires.items() if _fired(h, eff_measured)), "gemessen"
    elif eff_keys:
        hit, hit_state = [], "nicht gemessen"      # aeltere Spur: UNBEKANNT, nicht null
    else:
        # kein bewachter Block aufloesbar (z.B. --line von Hand gesetzt): dann ist jede
        # gefragte Zeile die Wirkzeile -- aber wieder ueber die WERTE, nie ueber das Dict.
        hit, hit_state = sorted(r for r, h in fires.items() if any((h or {}).values())), "roh"
    print()
    print(f"FEUERZENSUS  {label}")
    print(f"  gebaut:   {len(fires)} Systeme")
    if reach_keys and not reach_measured:
        print("  erreicht: NICHT MITGEMESSEN -- die Spur ist aelter als die Nennerzeile.")
        print("            Das ist unbekannt, nicht null.  Neu laufen lassen ohne --reuse.")
    elif reach_measured:
        print(f"  erreicht: {len(reached)}  ({100.0 * len(reached) / max(1, len(fires)):.1f} % "
              f"betreten den Code ueberhaupt -- der NENNER, ohne den die naechste Zahl "
              f"nicht deutbar ist)")
    if hit_state == "nicht gemessen":
        print("  feuert:   NICHT MITGEMESSEN -- die Spur kennt die bewachte Zeile nicht.")
        print("            Unbekannt, nicht null.  Neu laufen lassen ohne --reuse.")
    else:
        print(f"  feuert:   {len(hit)}  ({100.0 * len(hit) / max(1, len(fires)):.1f} % aller gebauten"
              + (f", {100.0 * len(hit) / len(reached):.1f} % der erreichten)" if reached else ")")
              + ("   [roh: irgendeine gefragte Zeile, kein Block aufgeloest]"
                 if hit_state == "roh" else ""))
    # SELBSTWIDERSPRUCH IST EIN WERKZEUGFEHLER, KEIN BEFUND.  Eine bewachte Zeile kann nicht
    # laufen, ohne dass die Funktion betreten wird, in der sie steht.  Genau diese Kombination
    # stand am 14.08. gedruckt da und sah wie Chemie aus.  Ein Bericht, der sich selbst
    # widerspricht, darf keine Zahl liefern, aus der jemand einen Pool ableitet.
    if reach_measured and eff_measured and hit and not reached:
        print()
        print("  ⛔ WERKZEUGFEHLER: feuert > 0, aber erreicht = 0.  Das ist unmoeglich --")
        print("     die bewachte Zeile liegt IN der Funktion, deren Eintritt der NENNER misst.")
        print("     Diesem Bericht nicht glauben und keinen Pool daraus ableiten.")
        return 3
    print("  je Zeile (Zahl der SYSTEME, nicht der Treffer):")
    for rel, ln, why in targets:
        k = f"{Path(rel).name}:{ln}"
        tag = "NENNER " if k in reach_keys else "       "
        print(f"      {tag}{k}   " + (str(per.get(k, 0)) if k in measured else "nicht gemessen"))
    dead = [f"{Path(rel).name}:{ln}" for rel, ln, why in targets
            if not why.startswith("NENNER")
            and f"{Path(rel).name}:{ln}" in measured and not per.get(f"{Path(rel).name}:{ln}")]
    if dead:
        print(f"  ⛔ {len(dead)} bewachte Zeile(n) liefen auf KEINEM System:")
        for d in dead:
            print(f"      {d}")
        print("     Ein Befund ueber den GELTUNGSBEREICH, nicht ueber die Chemie -- und genau")
        print("     der, der neunmal erst nach Stunden Maschinenzeit sichtbar wurde.")
    if hit_state == "nicht gemessen":
        print()
        print("  ⇒ KEIN Urteil moeglich: die bewachte Zeile stand nicht in der Spur.")
        print("     Das ist UNBEKANNT und darf nicht als 'feuert nicht' verbucht werden.")
        return 2
    if not hit:
        print()
        print("  ⇒ KEIN A/B auf diesem Pool fahren.  Es koennte nur 'keine Wirkung' melden,")
        print("     und das waere eine Aussage ueber den POOL, nicht ueber den Hebel.")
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
        # JE SCHALTER eine Menge -- der eigentliche Gewinn: EIN Bau, N Antworten.
        print("  je SCHALTER (aus derselben Bauzeile):")
        for fl in sorted(owner):
            keys = set(owner[fl])
            rids = sorted(r for r, h in fires.items() if any(h.get(k) for k in keys))
            print(f"    {'  ' if rids else '⛔'} {fl:<44} {len(rids):>5}")
            if rids:
                print(f"         {_write_pool(_short(fl), rids)}")
    print(f"  ⇒ gesamt: {_write_pool(label, hit)}, aus dem BAU belegt, nicht aus dem Auge geraten")
    print("     ⚠ Diagnose ja, Landung nein: gelandet wird auf >= 5000 Systemen (Regel 09.08.),")
    print("       und das Landungstor prueft die Breite selbst.")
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
    # MEHRERE SCHALTER IN EINEM BAU.  Der Bau ist der teure Teil, die Spur ist fast gratis --
    # also gibt es keinen Grund, fuer jeden Kandidaten einzeln zu bauen.  Ein Durchgang ueber
    # 300 Systeme beantwortet "wo feuert das?" fuer die ganze Warteschlange auf einmal.
    #
    # ⚠ EHRLICHE EINSCHRAENKUNG: alle genannten Schalter sind in diesem Bau GLEICHZEITIG AN.
    # Schalter koennen einander verdecken -- einer aendert den Kontrollfluss so, dass der Block
    # eines anderen nie erreicht wird.  Der Zensus meldet dann "feuert nicht", obwohl er allein
    # feuern wuerde.  Fuer die Triage ist das weit besser als nichts, fuer ein Urteil nicht
    # gut genug: --solo baut einen Durchgang pro Schalter.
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
        print(f"SCHALTER  {','.join(flags)}  (Zeilen von Hand)")
        for rel, ln, why in targets:
            print(f"  bewacht {rel}:{ln}   ({why})")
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
            print(f"AUFGELOEST: {len(targets)} bewachte Zeilen fuer {len(flags)} Schalter"
                  + (f";  ⛔ {len(_dead)} ohne aufloesbaren Block: {', '.join(_dead)}"
                     if _dead else ""))
    if not targets:
        return 2
    if "--lines" in rest:
        return 0
    if "--reuse" in rest:
        return report_fire(label, targets, pool, owner)

    if not Path(pool).exists():
        print(f"[fire] Pool {pool} existiert nicht")
        return 2
    spec = ",".join(f"{Path(rel).name}:{ln}" for rel, ln, _ in targets)
    env = {**os.environ, "LOOP_FIRE_TRACE": spec}
    # ⛔ IMMER durch capped.sh.  Ein Bau ohne cgroup-Deckel kann die Sitzung mitreissen statt
    # nur den Job -- stehende Regel, und der Grund, warum der Loop nie direkt gestartet wird.
    # ⚠ NUR side<Zahl> ist ein eigener Tier.  capped.sh faellt fuer JEDEN anderen Namen still
    # auf `main` zurueck (case-Zweig `*)`), und `main` ist der exklusive Grossjob-Lock -- ein
    # Feuerzensus wuerde damit einen 50k-Lauf blockieren.  Erst gesehen, als der Testlauf
    # `tier=main` in seinen eigenen Kopf schrieb.
    cmd = ["bash", str(MANTA2 / "EYE" / "capped.sh"),
           # ⚠ 14.08.2026: hier stand 80G.  Der Loop teilt die cgroup-Decke durch 1,5 G
           # pro Bau (mit Absicht ~5x dem gemessenen p90, wegen des echten OOM vom
           # 06.08.), also ergab die Vorgabe 80 * 0,8 / 1,5 = 42 Bauer -- auf einer
           # 376-Kern-Maschine 11 % Auslastung.  Jeder Zensus mit Vorgaben lief damit
           # rund 9-fach zu langsam, und niemand sah es, weil die Zahl im Startbanner
           # steht und nicht im Ergebnis.  NICHT den Divisor senken: der ist die
           # OOM-Reserve.  Den DECKEL heben ist gratis, solange RAM frei ist.
           # 450G -> 240 Bauer, und zwei gleichzeitige Seitenlaeufe passen noch
           # (900G von 1105G frei); capped.sh prueft MemAvailable ohnehin vorab.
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
        print(f"[fire] Bau endete mit rc={r.returncode}")
    return report_fire(label, targets, pool, owner)


if __name__ == "__main__":
    raise SystemExit(main())
