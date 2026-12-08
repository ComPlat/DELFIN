#!/usr/bin/env python3
"""kappe_reichweite_je_schalter.py -- die Reichweite JE KAPPEN-SCHALTER, nicht als Summe.

FRAGE (27.08.2026).  `faltung_warum_kein_ffree.py` hat die AGGREGATZAHL gemessen: rund
2390 der 6000 Systeme fallen an `decompose.py:1019`
    nheavy / max(denticity,1) > cap
zu LEGACY.  Eine Aggregatzahl taugt nicht als Zeilenangabe -- drei verschiedene Schalter
heben drei verschiedene Kappen, und wer sie buendelt, kann kein Verdikt zuordnen.

DIE DREI KAPPEN (decompose.py, Stand DELFIN_dev ef1d31c1):
    MAX_HEAVY_PER_DONOR = _heavy_cap()          :404/:719/:944
        8, ausser DELFIN_FFFREE_CONFORMER_SEATING=1 -> DELFIN_FFFREE_SEATING_HEAVY_CAP (24).
        WIRKT AUF BEIDE PFADE: Hapto-Rumpf (:719, dort die EINZIGE Kappe ueberhaupt)
        UND Werner-Rumpf (:944, dort in die max() eingefaltet).
    _mono_cap                                   :986
        int(env(MONO_HEAVY_CAP, _mono_default)) WENN DELFIN_FFFREE_JOINT_DECLASH=1, sonst 8.
        _mono_default = 18 wenn MONO_REACH_18=1, sonst 12.  Nur denticity==1, nur Werner.
    _chel_cap                                   :1000
        int(env(CHELATE_HEAVY_CAP, 12)) WENN DELFIN_FFFREE_CHELATE_BACKBONE=1, sonst 8.
        Nur denticity>=2, nur Werner.

MESSVERFAHREN -- ZWEI PAESSE, KEIN NACHBAU DER BEDINGUNG.

  PASS BASE   exakte Champion-Umgebung aus der ACHSENDATEI DES LAUFS (nicht aus
              `cli_manta._CHAMPION_FLAGS`, denn die Achsendatei traegt zusaetzlich die
              ARM-Flaggen des Archivs -- CLEAN_GATE*).  `_bail` wird MONKEYGEPATCHT
              (nur im Messprozess, Produktionscode unberuehrt), damit Grund UND Detail
              je System ohne Spurdatei ankommen; die Spurdatei kennt keine
              Systemzuordnung und interleavt unter multiprocessing.
  PASS OFFEN  dieselbe Umgebung, aber ALLE DREI Kappen auf 100000.  Die Kappenschleife
              ist der LETZTE Ausgang von decompose (:1019 -> :1023 return), also heisst
              "in OFFEN erfolgreich" exakt "nur die Kappe stand im Weg", und
              "in OFFEN immer noch None" heisst "kein Kappenschalter der Welt erreicht
              dieses System".  Aus dem Rueckgabewert werden JE ARM (denticity, nheavy,
              is_eta, rigid_planar) gezogen -- die Verteilung, nach der gefragt ist.

  Danach wird die Kappenregel EXAKT nachgerechnet und gegen PASS BASE gehalten
  ("ein Instrument ohne zweites sagt nichts"): die Simulation muss die in BASE
  tatsaechlich gemeldete LIGAND_TOO_LARGE-Menge reproduzieren.  Der Hapto-Rumpf
  meldet seine Kappenablehnung als NACKTES `return None` (:725, kein _bail) -- die
  Abweichung dort ist erwartet und wird getrennt ausgewiesen.

NUR LESEN.  Kein Bau, kein Auge, kein Schreiben ausserhalb agent_workspace.

    /opt/delfin311/bin/python harness/kappe_reichweite_je_schalter.py [--max N] [--procs N]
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


import json
import math
import os
import signal
import sys
from collections import Counter

_DEV = _paper_path("DELFIN_dev")
_WS = _paper_path("MANTA2", workspace=True)

POOL = os.environ.get("KAPPE_POOL", os.path.join(_WS, "results/pool_6000.txt"))
AXIS = os.environ.get("KAPPE_AXIS", os.path.join(_WS, "results/axis_gkfam6kb_on.json"))
LISTEN = os.environ.get("KAPPE_LISTEN",
                        os.path.join(_WS, "harness/_faltung_pfadanteil_listen.txt"))

_MAX = None
_PROCS = 12
for _i, _a in enumerate(sys.argv):
    if _a == "--max":
        _MAX = int(sys.argv[_i + 1])
    elif _a == "--procs":
        _PROCS = int(sys.argv[_i + 1])


# ===== 1. DIE UMGEBUNG DES LAUFS, VOR JEDEM delfin-IMPORT =========================
# decompose.py liest 19 DELFIN_FFFREE_*-Schalter, mehrere WEITEN den Geltungsbereich
# (RIGID_HAPTO, METALLOID_DONOR, NHC_CARBENE, KAPPA4, HAPTO_HALFSANDWICH_GATE, ...).
# Ohne sie misst dasselbe Instrument einen ANDEREN Geltungsbereich -- am 26.08. waren
# das 22 von 76 Falschnegativen (28,9 %).  Flaggen aus der ACHSENDATEI, nicht aus dem Kopf.
def _umgebung_aus_achsendatei():
    ax = json.load(open(AXIS))
    flaggen = list(ax.get("config_flags") or []) + list(ax.get("on") or [])
    env = {f: "1" for f in flaggen}
    env["DELFIN_FFFREE_BUILDER"] = "1"
    env["DELFIN_FRAME_RANK_FIX"] = "1"
    env["DELFIN_CHIRAL_ENUM"] = "1"
    return env, ax


_CHAMP, _AX = _umgebung_aus_achsendatei()
for _k, _v in _CHAMP.items():
    os.environ[_k] = _v
os.environ["DELFIN_FFFREE_ISO_TRACE"] = "0"
# Die Kappen-Schalter EXPLIZIT loeschen: stuende einer aus der Shell in der Umgebung,
# waere er in BEIDEN Paessen gesetzt und damit eine KONSTANTE (Fehler vom 12.08.).
for _k in ("DELFIN_FFFREE_CHELATE_BACKBONE", "DELFIN_FFFREE_CHELATE_HEAVY_CAP",
           "DELFIN_FFFREE_MONO_HEAVY_CAP", "DELFIN_FFFREE_MONO_REACH_18",
           "DELFIN_FFFREE_CONFORMER_SEATING", "DELFIN_FFFREE_SEATING_HEAVY_CAP"):
    if _k not in _CHAMP:
        os.environ.pop(_k, None)

sys.path.insert(0, _DEV)
from delfin.manta import decompose as DEC                       # noqa: E402
# ⚠ SCHON IM ELTERNPROZESS importieren.  `decompose` holt `_prepare_mol_for_embedding`
# LAZY aus `delfin.smiles_converter` (36 000 Zeilen); ohne diesen Import zahlt JEDER
# geforkte Arbeiter den Modulimport noch einmal.
from delfin import smiles_converter as SC                       # noqa: E402,F401

if not os.path.abspath(DEC.__file__).startswith(_DEV + os.sep):
    raise SystemExit(f"ABBRUCH: decompose kam aus {DEC.__file__}, erwartet {_DEV}")

try:
    from rdkit import RDLogger
    RDLogger.DisableLog("rdApp.*")
except Exception as exc:                                        # pragma: no cover
    raise SystemExit(f"ABBRUCH: RDKit fehlt ({exc})")


# ===== 2. _bail abfangen (nur im Messprozess) =====================================
_LETZTER = []


def _bail_spion(reason, detail=""):
    """Ersetzt `decompose._bail` NUR hier: gibt wie das Original None zurueck, schreibt
    aber statt in eine gemeinsame Spurdatei in eine prozesslokale Liste -- die Spur
    traegt keine Systemzuordnung und interleavt unter multiprocessing."""
    _LETZTER.append((reason, detail))
    return None


DEC._bail = _bail_spion


class _Hang(Exception):
    pass


def _kappe_alarm(_s, _f):
    raise _Hang()


_OFFEN = {"DELFIN_FFFREE_CHELATE_BACKBONE": "1",
          "DELFIN_FFFREE_CHELATE_HEAVY_CAP": "100000",
          "DELFIN_FFFREE_MONO_HEAVY_CAP": "100000",
          "DELFIN_FFFREE_CONFORMER_SEATING": "1",
          "DELFIN_FFFREE_SEATING_HEAVY_CAP": "100000"}


def _einmal(smi):
    """(klasse, grund, detail, arme, pfad, cn_geom) fuer EINEN decompose-Aufruf.

    arme = [(denticity, nheavy, is_eta, rigid_planar), ...] -- genau die Groessen,
    ueber die :1007-1021 bzw. :720-725 entscheiden."""
    signal.signal(signal.SIGALRM, _kappe_alarm)
    signal.alarm(int(os.environ.get("KAPPE_TIMEOUT", "120")))
    del _LETZTER[:]
    try:
        d = DEC.decompose(smi)
    except _Hang:
        return ("zeitueberschreitung", "", "", None, None, None)
    except Exception as e:
        return ("ausnahme", type(e).__name__, str(e)[:80], None, None, None)
    finally:
        signal.alarm(0)
    if d is None:
        g, det = _LETZTER[-1] if _LETZTER else ("STILL_return_None", "")
        return ("abgelehnt", g, det, None, None, None)
    arme = []
    for lg in d["ligands"]:
        n = sum(1 for a in lg["mol"].GetAtoms() if a.GetAtomicNum() > 1)
        arme.append((int(lg.get("denticity") or 1), int(n),
                     bool(lg.get("is_eta")), bool(lg.get("rigid_planar"))))
    pfad = "hapto" if ("has_eta" in d) else "werner"
    return ("ok", "", "", arme, pfad, "%s|%s" % (d.get("cn"), d.get("geometry")))


def _beide_paesse(z):
    """BEIDE Paesse in EINEM Arbeiteraufruf -- und das ist keine Bequemlichkeit.

    Die teure Stelle ist `_prepare_mol_for_embedding` (stk.BuildingBlock embettet
    intern).  Sie ist ueber `_PREP_MOL_CACHE` PROZESSLOKAL gecacht, also kostet der
    zweite Aufruf mit DERSELBEN SMILES fast nichts -- getrennte Paesse haetten den
    Preis doppelt bezahlt.  Die Kappen-env wird von `decompose` bei JEDEM Aufruf neu
    gelesen (:944/:986/:1000), der Umschalter wirkt also sofort.
    """
    import time
    rc, _, smi = z.partition("|")
    t0 = time.time()
    r_base = _einmal(smi)
    for k, v in _OFFEN.items():
        os.environ[k] = v
    r_offen = _einmal(smi)
    for k in _OFFEN:
        os.environ.pop(k, None)
    return (rc, r_base, r_offen, round(time.time() - t0, 2))


# ===== 3. die Kappenregel EXAKT nachgerechnet ====================================
def _kappe_lehnt_ab(arme, pfad, hc, mono, chel):
    """True <=> decompose wuerde an der Kappe ablehnen.  Wortgleich zu :720-725 / :1007-1021."""
    if pfad == "hapto":
        # :720-725 -- eta-Arme sind AUSGENOMMEN, alle anderen gegen _heavy_cap() ALLEIN.
        for dent, n, is_eta, _rp in arme:
            if is_eta:
                continue
            if n / max(dent, 1) > hc:
                return True
        return False
    for dent, n, _ie, rp in arme:
        if rp:                       # :1007 rigid_planar exempt (nur unter PLANAR_MER)
            continue
        cap = max(hc, mono) if dent == 1 else max(hc, chel)
        if n / max(dent, 1) > cap:
            return True
    return False


def _kappenbedarf(arme, pfad):
    """(req_mono, req_chel, req_hapto) = kleinste Kappe, die dieses System durchliesse."""
    rm = rch = rh = 0.0
    if pfad == "hapto":
        for dent, n, is_eta, _rp in arme:
            if not is_eta:
                rh = max(rh, n / max(dent, 1))
        return (0.0, 0.0, rh)
    for dent, n, _ie, rp in arme:
        if rp:
            continue
        r = n / max(dent, 1)
        if dent == 1:
            rm = max(rm, r)
        else:
            rch = max(rch, r)
    return (rm, rch, 0.0)


def _gruppenlisten(pfad):
    g, akt = {}, None
    try:
        for ln in open(pfad):
            ln = ln.strip()
            if not ln:
                continue
            if ln.startswith("#"):
                akt = ln[1:].split()[0]
                g[akt] = set()
            elif akt:
                g[akt].add(ln)
    except Exception:
        pass
    return g


def _messlauf(zeilen):
    """Beide Paesse ueber den ganzen Pool.  Die Champion-Umgebung steht bereits im
    Elternprozess, jeder fork erbt sie."""
    import time
    from multiprocessing import Pool as _MP
    base, offen, zeiten = {}, {}, []
    t0 = time.time()
    fertig = 0
    with _MP(processes=_PROCS) as p:
        # chunksize=1: die Kostenverteilung ist EXTREM schief (Stichprobe 200: p50 0,09 s,
        # p95 4,9 s, max 604 s -- der SIGALRM greift dort nicht, weil der Hang in einer
        # C-Erweiterung sitzt).  Groessere Chunks binden ein teures System an vier
        # billige und lassen den Rest des Pools warten.
        for rc, rb, ro, dt in p.imap_unordered(_beide_paesse, zeilen, chunksize=1):
            base[rc] = rb
            offen[rc] = ro
            zeiten.append(dt)
            fertig += 1
            if fertig % 250 == 0:
                el = time.time() - t0
                print(f"    [{fertig}/{len(zeilen)}]  {el/60:.1f} min"
                      f"  -> hochgerechnet {el/fertig*len(zeilen)/60:.1f} min", flush=True)
    zeiten.sort()
    n = len(zeiten)
    print(f"[messlauf] {n} Systeme, {(time.time()-t0)/60:.1f} min bei {_PROCS} Prozessen; "
          f"je System p50={zeiten[n//2]:.2f}s p95={zeiten[int(0.95*n)]:.2f}s "
          f"max={zeiten[-1]:.2f}s", flush=True)
    return base, offen


def _balken(c, titel, heute):
    n = sum(c.values())
    if not n:
        return
    print(f"\n    -- {titel}  (NENNER {n}; heutige Kappe {heute}) --")
    kum = 0
    hoch = max(c.values())
    for k in sorted(c):
        kum += c[k]
        print(f"       Bedarf {k:>3}..{k+1:<3} {c[k]:>6}  kum {kum:>6}"
              f"  ({100.0*kum/n:5.1f} % dieser Klasse)  "
              + "#" * min(50, int(50.0 * c[k] / hoch)))


def main() -> int:
    zeilen = [ln.strip() for ln in open(POOL) if ln.strip() and "|" in ln]
    if _MAX:
        zeilen = zeilen[:_MAX]
    N = len(zeilen)
    print(f"POOL   : {POOL}   NENNER = {N}")
    print(f"AXIS   : {os.path.basename(AXIS)}   "
          f"{len(_AX.get('config_flags') or [])} Champion- + "
          f"{len(_AX.get('on') or [])} Arm-Flaggen")
    for f in ("JOINT_DECLASH", "MONO_REACH_18", "CHELATE_BACKBONE", "CONFORMER_SEATING",
              "PLANAR_MER", "UNION", "HIGHCN", "CN3", "RIGID_HAPTO", "KAPPA4"):
        print(f"    DELFIN_FFFREE_{f:<20} = "
              f"{os.environ.get('DELFIN_FFFREE_' + f, '(nicht gesetzt)')}")
    hc0 = 8
    mono0 = 12 if os.environ.get("DELFIN_FFFREE_JOINT_DECLASH") == "1" else 8
    if os.environ.get("DELFIN_FFFREE_MONO_REACH_18") == "1":
        mono0 = 18
    chel0 = 12 if os.environ.get("DELFIN_FFFREE_CHELATE_BACKBONE") == "1" else 8
    print(f"\n  ==> WIRKSAME KAPPEN IM CHAMPION: hapto/alle={hc0}  mono={mono0}"
          f"  chelat={chel0}", flush=True)

    base, offen = _messlauf(zeilen)

    # ---------- A/B  Basisverteilung ----------
    print(f"\n=== A  BASE: Ausgang von decompose je System (NENNER {N}) ===")
    cb = Counter(v[1] if v[0] != "ok" else "OK_zerlegt" for v in base.values())
    for k, v in cb.most_common():
        print(f"    {k:<26} {v:>6}  ({100.0*v/N:5.2f} % von {N})")

    print(f"\n=== B  OFFEN (alle Kappen 100000): was bleibt uebrig? (NENNER {N}) ===")
    co = Counter(v[1] if v[0] != "ok" else "OK_zerlegt" for v in offen.values())
    for k, v in co.most_common():
        print(f"    {k:<26} {v:>6}  ({100.0*v/N:5.2f} % von {N})")
    ok_base = {r for r, v in base.items() if v[0] == "ok"}
    ok_offen = {r for r, v in offen.items() if v[0] == "ok"}
    print(f"\n    zerlegbar BASE : {len(ok_base):>5} von {N}  ({100.0*len(ok_base)/N:.2f} %)")
    print(f"    zerlegbar OFFEN: {len(ok_offen):>5} von {N}  ({100.0*len(ok_offen)/N:.2f} %)")
    print(f"    NUR die Kappe im Weg (OFFEN ok, BASE nicht): {len(ok_offen - ok_base)}"
          f" von {N}  ({100.0*len(ok_offen - ok_base)/N:.2f} %)")
    print(f"    Rueckschritt (BASE ok, OFFEN nicht): {len(ok_base - ok_offen)}"
          f"   <- muss 0 sein, die Kappe ist der LETZTE Ausgang")

    # ---------- C  Gegenprobe: Simulation gegen BASE ----------
    arme_von = {r: (v[3], v[4]) for r, v in offen.items() if v[0] == "ok"}
    sim_faellt = {r for r, (arme, pf) in arme_von.items()
                  if _kappe_lehnt_ab(arme, pf, hc0, mono0, chel0)}
    base_ltl = {r for r, v in base.items()
                if v[0] == "abgelehnt" and v[1] == "LIGAND_TOO_LARGE"}
    base_still = {r for r, v in base.items()
                  if v[0] == "abgelehnt" and v[1] == "STILL_return_None"}
    print("\n=== C  GEGENPROBE: nachgerechnete Kappe gegen den ECHTEN decompose ===")
    print(f"    BASE meldet LIGAND_TOO_LARGE      : {len(base_ltl):>5} von {N}")
    print(f"    BASE stiller return None          : {len(base_still):>5} von {N}")
    print(f"    Simulation sagt 'Kappe faellt'    : {len(sim_faellt):>5} von {N}")
    ueber = sim_faellt - base_ltl
    print(f"      Simulation \\ BASE_LIGAND_TOO_LARGE = {len(ueber)}"
          f"   davon BASE-still-None: {len(ueber & base_still)}")
    print(f"      BASE_LIGAND_TOO_LARGE \\ Simulation = {len(base_ltl - sim_faellt)}"
          f"   <- muss 0 sein")
    hap = {r for r, (a, pf) in arme_von.items() if pf == "hapto"}
    print(f"      (Hapto-Systeme in OFFEN: {len(hap)}; deren Kappenablehnung ist per"
          f" Konstruktion ein nacktes return None, :725)")
    # dritte Kontrolle: das DETAIL, das _bail selbst mitgeschrieben hat
    stimmt = 0
    for r in base_ltl:
        det = base[r][2]
        arme, pf = arme_von.get(r, (None, None))
        if not arme:
            continue
        try:
            nh = int(det.split("nheavy=")[1].split()[0])
            de = int(det.split("dent=")[1].split()[0])
        except Exception:
            continue
        if any(a[0] == de and a[1] == nh for a in arme):
            stimmt += 1
    print(f"      _bail-Detail (nheavy/dent) im Armvektor wiedergefunden: {stimmt}"
          f" von {len(base_ltl)}")

    # ---------- D  Reichweite JE SCHALTER ----------
    print(f"\n=== D  REICHWEITE JE SCHALTER  (NENNER {N}; 'gewinnt' = faellt heute an"
          f" der Kappe und faellt mit dem Schalter NICHT mehr) ===")
    szenarien = [
        ("0  Champion (heute)", hc0, mono0, chel0),
        ("1  +CHELATE_BACKBONE (chelat 8->12)", hc0, mono0, 12),
        ("1b +CHELATE_BACKBONE cap=18", hc0, mono0, 18),
        ("1c +CHELATE_BACKBONE cap=24", hc0, mono0, 24),
        ("2  +MONO_REACH_18 (mono 12->18)", hc0, 18, chel0),
        ("2b +MONO_HEAVY_CAP=24", hc0, 24, chel0),
        ("3  +CONFORMER_SEATING (alles ->24)", 24, mono0, chel0),
        ("3b +CONFORMER_SEATING cap=12", 12, mono0, chel0),
        ("3c +CONFORMER_SEATING cap=18", 18, mono0, chel0),
        ("4  1+2 zusammen (mono18, chelat12)", hc0, 18, 12),
        ("5  ALLES OFFEN (Obergrenze)", 10 ** 6, 10 ** 6, 10 ** 6),
    ]
    lst = _gruppenlisten(LISTEN)
    legacy = lst.get("bauer_LEGACY", set())
    ffrei = lst.get("bauer_FFFREI", set())
    print(f"    (Archiv: {len(legacy)} legacy-gebaut, {len(ffrei)} FF-frei-gebaut)")
    print(f"    {'Szenario':<38}{'faellt':>8}{'gewinnt':>9}{'% von N':>10}"
          f"{'davon heute legacy':>20}")
    erg = {}
    for name, hc, mo, ch in szenarien:
        f = {r for r, (arme, pf) in arme_von.items() if _kappe_lehnt_ab(arme, pf, hc, mo, ch)}
        gew = sim_faellt - f
        erg[name] = gew
        print(f"    {name:<38}{len(f):>8}{len(gew):>9}{100.0*len(gew)/N:>9.2f}%"
              f"{(len(gew & legacy) if legacy else -1):>20}")

    # ---------- E  Die Verteilung nheavy/denticity ----------
    print(f"\n=== E  VERTEILUNG nheavy/denticity fuer die HEUTE an der Kappe"
          f" scheiternden Systeme (NENNER {len(sim_faellt)}) ===")
    bed_m, bed_c, bed_h = Counter(), Counter(), Counter()
    klasse = Counter()
    for r in sim_faellt:
        arme, pf = arme_von[r]
        rm, rch, rh = _kappenbedarf(arme, pf)
        if pf == "hapto":
            bed_h[int(math.floor(rh))] += 1
            klasse["hapto-Rumpf (nur SEATING_HEAVY_CAP erreicht ihn)"] += 1
            continue
        m_reisst = rm > max(hc0, mono0)
        c_reisst = rch > max(hc0, chel0)
        if m_reisst and c_reisst:
            klasse["BEIDE Armsorten ueber der Kappe"] += 1
        elif m_reisst:
            klasse["nur MONODENTAT ueber der Kappe"] += 1
        elif c_reisst:
            klasse["nur CHELAT ueber der Kappe"] += 1
        if m_reisst:
            bed_m[int(math.floor(rm))] += 1
        if c_reisst:
            bed_c[int(math.floor(rch))] += 1
    print(f"\n    -- WELCHE ARMSORTE reisst die Kappe? (NENNER {len(sim_faellt)}) --")
    for k, v in klasse.most_common():
        print(f"       {k:<48} {v:>6}  ({100.0*v/max(1,len(sim_faellt)):5.2f} %)")
    _balken(bed_c, "CHELAT-Arme (dent>=2): Bedarf floor(nheavy/dent)", max(hc0, chel0))
    _balken(bed_m, "MONODENTAT-Arme (dent==1): Bedarf floor(nheavy/dent)", max(hc0, mono0))
    _balken(bed_h, "HAPTO-Rumpf sigma-Arme: Bedarf floor(nheavy/dent)", hc0)

    # ---------- F  Restmenge: von KEINER Kappe erreichbar ----------
    rest = {r for r, v in offen.items() if v[0] != "ok"}
    print(f"\n=== F  RESTMENGE -- in OFFEN IMMER NOCH abgelehnt: {len(rest)} von {N}"
          f"  ({100.0*len(rest)/N:.2f} %) ===")
    print("    Von KEINEM der drei Kappenschalter erreichbar.")
    cr = Counter(offen[r][1] for r in rest)
    for k, v in cr.most_common():
        print(f"    {k:<26} {v:>6}  ({100.0*v/max(1,len(rest)):5.2f} % der Restmenge,"
              f" {100.0*v/N:5.2f} % von {N})")
    # WELCHE CN?  Der Geltungsbereich ist {4,5,6}; CN3 / CN_EXTEND (2,7,8) / HIGHCN (7,8,9)
    # sind eigene, ebenfalls unverdrahtete Schalter -- die Restmenge ist also nicht
    # zwangslaeufig unerreichbar, sie braucht nur einen ANDEREN Schalter.
    cn_h = Counter()
    for r in rest:
        if offen[r][1] == "CN_OUT_OF_SCOPE":
            try:
                cn_h[int(offen[r][2].split("cn=")[1].split()[0])] += 1
            except Exception:
                cn_h[-1] += 1
    if cn_h:
        ncn = sum(cn_h.values())
        print(f"\n    -- CN_OUT_OF_SCOPE nach cn (NENNER {ncn}; erlaubt sind heute 4,5,6) --")
        for k in sorted(cn_h):
            print(f"       cn={k:<3} {cn_h[k]:>6}  ({100.0*cn_h[k]/ncn:5.2f} % der Klasse,"
                  f" {100.0*cn_h[k]/N:5.2f} % von {N})   Schalter: "
                  + ("DELFIN_FFFREE_CN3" if k == 3 else
                     "DELFIN_FFFREE_CN_EXTEND" if k == 2 else
                     "CN_EXTEND / HIGHCN" if k in (7, 8) else
                     "DELFIN_FFFREE_HIGHCN" if k == 9 else "KEINER"))
    if legacy:
        print(f"\n    davon heute LEGACY-gebaut: {len(rest & legacy)} von {len(rest)}")

    # ---------- G  Kreuzprobe gegen das Archiv ----------
    if legacy:
        print("\n=== G  KREUZPROBE gegen das Archiv (Bauer laut Erstetikett) ===")
        print(f"    zerlegbar BASE & heute legacy-gebaut : {len(ok_base & legacy)}"
              f"   <- decompose sagt ja, gebaut hat trotzdem legacy"
              f" (Polya-Satz / Selbstgate)")
        print(f"    zerlegbar BASE & heute FF-frei       : {len(ok_base & ffrei)}")
        print(f"    NICHT zerlegbar BASE & heute FF-frei : "
              f"{len((set(base) - ok_base) & ffrei)}"
              f"   <- muss klein sein, sonst misst dieses Instrument den falschen Stand")

    # ROHDATEN sichern -- eine Nachfrage darf keinen zweiten Messlauf kosten.
    # ⚠ DER NAME TRAEGT DEN NENNER.  Am 27.08. hat eine EINZELSYSTEM-Sonde die
    # Rohdaten des 6000er-Laufs ueberschrieben: gleicher Pfad, n=1 statt n=6000.
    # Eine Datei, die behauptet der Lauf zu sein und es nicht ist, ist schlimmer
    # als keine.
    roh = os.path.join(_WS, f"results/kappe_reichweite_roh_n{N}.json")
    with open(roh, "w") as fh:
        json.dump({"pool": POOL, "n": N, "axis": AXIS,
                   "kappen_champion": {"hapto_alle": hc0, "mono": mono0, "chelat": chel0},
                   "base": {r: list(v[:3]) for r, v in base.items()},
                   "offen": {r: {"klasse": v[0], "grund": v[1], "detail": v[2],
                                 "arme": v[3], "pfad": v[4], "cn_geom": v[5]}
                             for r, v in offen.items()}}, fh)
    print(f"\nRohdaten -> {roh}")

    aus = os.path.join(_WS, f"harness/_kappe_reichweite_listen_n{N}.txt")
    with open(aus, "w") as fh:
        for name, menge in list(erg.items()) + [("RESTMENGE_kein_kappenschalter", rest)]:
            fh.write(f"# {name.replace(' ', '_')}  n={len(menge)}\n")
            fh.writelines(f"{x}\n" for x in sorted(menge))
    print(f"\nSystemlisten -> {aus}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
