#!/usr/bin/env python3
"""FREEZE-ABLAUF (Code-Freeze ~14./15.10.2026): zehn Schritte, Vorgabe = TROCKENLAUF (liest nur).
Runbook mit Pruefung und Abbruchkriterium je Schritt: harness/freeze/FREEZE_TAG.md.

    python harness/freeze/freeze.py                       # Trockenlauf aller Schritte (Vorgabe)
    python harness/freeze/freeze.py --identity-sample 200 # dazu identity_check auf 200 Systemen (Wegwerf-Klone)
    python harness/freeze/freeze.py --execute --step 1    # einen Schritt AUSFUEHREN (einzeln, nacheinander)
    python harness/freeze/freeze.py --execute --step 6 --label RVF_null6k_b --workers 48

Privat (agent_workspace).  Ein Schritt nach dem anderen; jeder ausgefuehrte Schritt schreibt seinen
Stand nach runs/<datum>/state.json, der naechste liest ihn (Freeze-Hash, Zweignamen).

 1. WACHE: keine Baue/Augen laufen (ps: loop.py, queue_runner.sh, eye.py/delfin.weddell validate),
    QUEUE.txt ohne offene Zeilen, letzte Zeile von results/queue_runner.log = "Warteschlange leer".
 2. FREEZE-COMMIT: Hash von ComPlat/DELFIN main festhalten (ls-remote origin main == origin/main lokal).
 3. MERGE: eyedev/2026-09-17-identity-map (Freeze-Auge, enthaelt die Blindstellen) per merge_eyedev.sh in
    agent_workspace main (nur augenfreies Fenster).  Trocken: Probe in einem Wegwerf-Klon; die folgenden
    Trocken-Schritte lesen dann DIESEN Klon als Original (Generalprobe mit dem gemergten Stand).
 4. NEULESUNG: Queue-Zeilen --revalidate/--compare fuer alle offenen Vergleiche mit dem Freeze-Augensatz
    (freeze_eye_env.txt); --execute haengt sie an QUEUE.txt (Runner danach starten), kein Neubau.
 5. SYNC: weddell_sync vom Original (MANTA2/weddell) in die Kopie (DELFIN_weddell, delfin/weddell), nach
    delfin/weddell/MIGRATION_NOTES.md: neuer Zweig lokal-csd/<datum>-weddell-resync ab dem Werkzeug-Commit,
    reiner Sync-Commit, Aufraeum-Commits per rebase --onto in lokal-csd/<datum>-weddell-freeze (bekannte
    Konflikte loest der gespeicherte rerere-Cache rerere/), Port-Nacharbeit (port_fixes.py,
    kommentare_neutral.sed), Torsionsband-Generator + COD-Tabellen (patches/0002_*), danach (Vorgabe)
    auf den Freeze-Commit gehoben.  Schichtquelle ist der LOKALE Umzugszweig lokal-csd/weddell-move-nicht-pushen
    (bleibt unberuehrt; seine Historie traegt die CSD-Pyramidentabelle, Commits CSD_COMMITS).  Die beiden
    neuen Zweige tragen dieselbe Umzugshistorie und werden NIE gepusht (09.10.2026); gepusht wird nur der
    saubere Squash-Zweig aus Schritt 9.
    Unbekannter Konflikt -> Abbruch mit Anleitung (Upstream-Code nehmen, Aufraeum-Absicht neu anwenden;
    Logik NIE nur in der Kopie aendern).
 6. IDENTITAET: delfin/weddell/tools/identity_check.py auf dem VOLLEN Pool (--sample 0) einer
    abgeschlossenen Lesung des Original-Auges MIT DEM FREEZE-AUGENSATZ; 0 Differenzen verlangt.  Die Kopie
    liest die Tabellen des Originals (Linkordner im Laufordner, nie im Repo) und dessen Bestwert-Historie.
 7. DRAFT: zwei durch den MANTA-Split verschobene Symbole umzeigen (draft_verschobene_symbole.diff:
    DELFIN_FFFREE_DONOR_PYRAMIDAL -> manta/topology_checks.py, DELFIN_FFFREE_CONF_COMPLETE ->
    manta/conformer_complete.py), dann "make links REPO_COMMIT=<hash>", commit + privat pushen.
    \\weddellpublicfalse -> \\weddellpublictrue ist NUR ein kommentierter Schritt fuer die
    Veroeffentlichung (Weddell bleibt privat bis nach dem Preprint) -- dieses Skript setzt ihn nie.
 8. HARNESS: Diff harness_auge_aus_delfin_weddell.diff (LOOP_EYE_SOURCE=delfin, Augenquelle, Stempel)
    wird NUR angezeigt und auf Anwendbarkeit geprueft, nie angewendet.
 9. SHIP-ZWEIG (privat): Sync-Ziel ist der saubere Squash-Zweig SHIP_BRANCH (work/2026-10-09-weddell-ship,
    private-backup; EIN Squash-Commit "delfin.weddell", keine Sync-Historie: der alte Sync-Commit trug eine
    CSD-Tabelle).  Schritt 9 haengt EINEN Aktualisierungs-Commit an dessen Spitze (git commit-tree: Baum =
    Freeze-Zweig, Eltern = alte Spitze + Freeze-Commit; kein Force-Push, keine Umzugshistorie), prueft
    Tests/Guard/Audit, und pusht NUR private-backup -- erst nach der CSD-Wache (csd_wache: kein Zweig mit
    einem der CSD_COMMITS, kein lokal-csd/-Zweig, kein Commit, der die alte CSD-Tabelle beruehrt).  Die
    oeffentlichen Befehle (Push origin, PR, CI headRefOid, Squash --admin) werden nur GEDRUCKT.
10. FREEZE-BAU: Befehle fuer Server (loop.py --build-only, LOOP_PER_BUILD_MEM_GB, Threads) und Cluster
    (split_plan.py, new_run.sh, STARTFREIGABE "FREIGEGEBEN"/"LAEUFE:") und die Augenlesung -- nur gedruckt.

Regeln im Code: der Trockenlauf schreibt nichts ausser in Temp-Verzeichnisse, die er selbst loescht
(und runs/<datum>/trockenlauf.txt); --execute verlangt --step; kein Schritt pusht nach origin von
DELFIN (nur private-backup bzw. den privaten Draft); Schritte 3-7 verweigern, wenn Schritt 1 nicht frei meldet.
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
import datetime as dt
import glob
import json
import os
import re
import shutil
import subprocess
import sys
import tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
HOME = os.path.expanduser("~")
AW = os.path.join(HOME, "agent_workspace")
M2 = os.path.join(AW, "MANTA2")
HARNESS = os.path.join(M2, "harness")
RESULTS = os.path.join(M2, "results")
ORIG_WEDDELL = os.path.join(M2, "weddell")
# Quelle des Originals fuer Sync/Identitaet: im Trockenlauf nach Schritt 3 der Wegwerf-Klon mit dem Merge.
SRC_AW = AW
EYEDEV_BRANCH = "eyedev/2026-09-17-identity-map"
MERGE_SH = os.path.join(HERE, "merge_eyedev.sh")
EYE_ENV = os.path.join(HERE, "freeze_eye_env.txt")
EYE_ENV_PY = os.path.join(HERE, "eye_env.py")
PORT_FIXES = os.path.join(HERE, "port_fixes.py")
NEUTRAL_SED = os.path.join(HERE, "kommentare_neutral.sed")
RERERE_DIR = os.path.join(HERE, "rerere")
PATCHES = sorted(glob.glob(os.path.join(HERE, "patches", "*.patch")))
IDENTITY_SH = os.path.join(HERE, "identity_probe.sh")
SHIP_PR_BODY = os.path.join(HERE, "SHIP_PR_WEDDELL.md")
MANTA_RUN = os.path.join(AW, "justus_batch", "RUN_2026_10_manta")
BATCH_V2 = os.path.join(AW, "SMILES2XYZ", "Batch_v2.txt")
_TEMP = []   # Wegwerf-Ordner des Trockenlaufs, am Ende geloescht
PROBE_COPY = ""   # Trockenlauf: Klon der Kopie nach der Sync-Generalprobe (Freeze-Zweig probe-freeze)
DELFIN_MAIN = os.environ.get("FREEZE_DELFIN", os.path.join(HOME, "ComPlat", "DELFIN"))
COPY_REPO = os.environ.get("FREEZE_COPY_REPO", os.path.join(HOME, "DELFIN_weddell"))
COPY_PKG = os.path.join(COPY_REPO, "delfin", "weddell")
# 09.10.2026: der Umzugszweig heisst lokal so (frueher work/2026-10-01-weddell-move); seine Historie traegt die
# CSD-Pyramidentabelle, die privaten Backup-Zweige mit diesen Commits wurden am 09.10. geloescht.  Er dient NUR
# noch als lokale Schichtquelle fuer den Resync (Schritt 5).  Sync-Ziel fuer Freeze und Ship: SHIP_BRANCH.
MOVE_BRANCH = "lokal-csd/weddell-move-nicht-pushen"
SHIP_BRANCH = "work/2026-10-09-weddell-ship"          # sauberer Squash-Zweig auf private-backup
LOKAL_PREFIX = "lokal-csd/"                            # Zweige mit Umzugshistorie: nie pushen
# Commits mit der CSD-Pyramidentabelle in der Historie (Sync a5df0349, Umzug 4faf8590, und die Vor-Resync-Fassungen
# b95ca0c7 / cd02eb25 im Zweig backup/weddell-move-pre-resync-2026-10-02, dort auch der erste Sync 0c9779f8 mit derselben
# Tabelle -- am 09.10. von der Pfadpruefung gefunden).  Kein Zweig, der einen davon enthaelt,
# darf irgendwohin gepusht werden.  Dieselbe Liste steht im pre-push-Hook (harness/hooks/pre-push).
CSD_COMMITS = ("a5df0349", "b95ca0c7", "4faf8590", "cd02eb25", "0c9779f8")
CSD_PFADE = ("weddell/detectors/_pyramid_env_ceilings.py", "delfin/weddell/detectors/_pyramid_env_ceilings.py")
DRAFT = os.environ.get("FREEZE_DRAFT", os.path.join(HOME, "draft_SMILES2xyz"))
PY = _paper_path("micromamba/envs/delfin/bin/python")
CAPPED = os.path.join(M2, "EYE", "capped.sh")
DRAFT_DIFF = os.path.join(HERE, "draft_verschobene_symbole.diff")
HARNESS_DIFF = os.path.join(HERE, "harness_auge_aus_delfin_weddell.diff")
AUTHOR = {"GIT_AUTHOR_NAME": "hmaximilian", "GIT_AUTHOR_EMAIL": "hmaximilian496@gmail.com",
          "GIT_COMMITTER_NAME": "hmaximilian", "GIT_COMMITTER_EMAIL": "hmaximilian496@gmail.com"}
CHAMPION_HIST = os.path.join(M2, "docs", "champion_best_hist.tsv")
CRYSTALS = os.path.join(AW, "quality_framework", "CCDC_all", "clean_v2")
BATCH = os.path.join(M2, "Batch.txt")
TODAY = dt.date.today().isoformat()


# --------------------------------------------------------------------------- Hilfen
class Protokoll:
    def __init__(self):
        self.lines, self.sperren = [], []

    def say(self, s=""):
        print(s, flush=True)
        self.lines.append(s)

    def ok(self, s):
        self.say(f"   OK      {s}")

    def warnung(self, s):
        self.say(f"   WARNUNG {s}")

    def sperre(self, s):
        self.say(f"   SPERRE  {s}")
        self.sperren.append(s)


def sh(cmd, cwd=None, env=None, check=False):
    r = subprocess.run(cmd, cwd=cwd, env=env, capture_output=True, text=True)
    if check and r.returncode:
        raise SystemExit(f"FEHLER: {' '.join(cmd)}\n{r.stdout}\n{r.stderr}")
    return r


def git(repo, *args, check=False, env=None):
    return sh(["git", "-C", repo, *args], check=check, env=env)


def gout(repo, *args):
    r = git(repo, *args)
    return r.stdout.strip() if r.returncode == 0 else ""


def env_mit_autor():
    env = dict(os.environ)
    env.update(AUTHOR)
    return env


def csd_wache(repo, ref, basis=""):
    """CSD-WACHE (09.10.2026): Gruende, warum ref NICHT gepusht werden darf (leer = frei).
    (1) Zweigname unter lokal-csd/; (2) einer der CSD_COMMITS ist Vorfahr von ref; (3) ein Commit in
    (basis, ref] beruehrt die alte CSD-Tabelle (CSD_PFADE) -- faengt auch neu geschriebene Umzugscommits,
    deren Hash nicht in der Liste steht.  basis leer -> origin/main (falls vorhanden)."""
    gruende = []
    name = ref[len("refs/heads/"):] if ref.startswith("refs/heads/") else ref
    if name.startswith(LOKAL_PREFIX):
        gruende.append(f"{name}: Zweig unter {LOKAL_PREFIX} (Umzugshistorie)")
    spitze = gout(repo, "rev-parse", "--verify", "--quiet", ref + "^{commit}")
    if not spitze:
        return gruende + [f"{ref}: nicht aufloesbar"]
    for c in CSD_COMMITS:
        voll = gout(repo, "rev-parse", "--verify", "--quiet", c + "^{commit}")
        if voll and git(repo, "merge-base", "--is-ancestor", voll, spitze).returncode == 0:
            gruende.append(f"{name} enthaelt CSD-Commit {c}")
    if not basis and gout(repo, "rev-parse", "--verify", "--quiet", "origin/main"):
        basis = "origin/main"
    bereich = [spitze, "--not", basis] if basis else [spitze]
    treffer = gout(repo, "log", "--format=%h", *bereich, "--", *CSD_PFADE).split()
    if treffer:
        gruende.append(f"{name}: {len(treffer)} Commit(s) beruehren die alte CSD-Tabelle ({', '.join(treffer[:4])})")
    return gruende


def push_privat(pr, repo, ref, basis=""):
    """Push nach private-backup NUR nach der CSD-Wache; sonst SPERRE und kein Push."""
    gruende = csd_wache(repo, ref, basis)
    if gruende:
        pr.sperre("CSD-WACHE: kein Push -- " + "; ".join(gruende))
        return None
    return git(repo, "push", "private-backup", ref)


def laufordner():
    d = os.path.join(HERE, "runs", TODAY)
    os.makedirs(d, exist_ok=True)
    return d


def stand_laden():
    p = os.path.join(HERE, "runs", TODAY, "state.json")
    if os.path.exists(p):
        with open(p, encoding="utf-8") as fh:
            return json.load(fh)
    return {}


def stand_sichern(st):
    with open(os.path.join(laufordner(), "state.json"), "w", encoding="utf-8") as fh:
        json.dump(st, fh, indent=1, sort_keys=True)


def sync_modul():
    """weddell_sync aus der Kopie (source_status, EXCLUDE) -- nur gelesen."""
    p = os.path.join(COPY_PKG, "tools")
    if p not in sys.path:
        sys.path.insert(0, p)
    import weddell_sync  # noqa: E402
    return weddell_sync


# --------------------------------------------------------------------------- Schritt 1
def schritt1(pr):
    pr.say("== 1. WACHE: laeuft noch ein Bau oder ein Auge?")
    ps = sh(["ps", "-eo", "pid,etime,args"]).stdout.splitlines()
    muster = [("loop.py", re.compile(r"harness/loop\.py|[/ ]loop\.py ")),
              ("queue_runner", re.compile(r"queue_runner\.sh")),
              ("Auge (Original)", re.compile(r"weddell/eye\.py (validate|full)")),
              ("Auge (Kopie)", re.compile(r"-m delfin\.weddell (validate|full)")),
              ("identity_check", re.compile(r"identity_check"))]
    treffer = 0
    for name, pat in muster:
        rows = [ln for ln in ps if pat.search(ln) and "freeze.py" not in ln
                and "zsh -c" not in ln and "bash -c" not in ln]
        if rows:
            treffer += len(rows)
            labels = sorted({m.group(1) for ln in rows for m in [re.search(r"--label (\S+)", ln)] if m})
            pr.sperre(f"{name}: {len(rows)} Prozess(e)" + (f", Laeufe {', '.join(labels)}" if labels else ""))
    if not treffer:
        pr.ok("kein loop.py, queue_runner, Auge oder identity_check in ps")
    q = os.path.join(HARNESS, "QUEUE.txt")
    offen = []
    if os.path.exists(q):
        with open(q, encoding="utf-8") as fh:
            offen = [ln.split("|")[0].strip() for ln in fh if ln.strip() and not ln.lstrip().startswith("#")]
    if offen:
        pr.sperre(f"QUEUE.txt hat {len(offen)} offene Zeile(n): {', '.join(offen[:6])}")
    else:
        pr.ok("QUEUE.txt ohne offene Zeilen")
    log = os.path.join(RESULTS, "queue_runner.log")
    if os.path.exists(log):
        with open(log, encoding="utf-8", errors="replace") as fh:
            tail = [ln.rstrip() for ln in fh.readlines()[-3:]]
        last = tail[-1] if tail else ""
        if "Warteschlange leer" in last:
            pr.ok(f"queue_runner.log endet mit: {last}")
        else:
            pr.sperre(f"queue_runner.log endet NICHT mit 'Warteschlange leer': {last[:160]}")
    return not pr.sperren


# --------------------------------------------------------------------------- Schritt 2
def schritt2(pr, execute, st):
    pr.say("== 2. FREEZE-COMMIT von ComPlat/DELFIN main")
    local = gout(DELFIN_MAIN, "rev-parse", "origin/main")
    remote = sh(["git", "-C", DELFIN_MAIN, "ls-remote", "origin", "refs/heads/main"]).stdout.split()
    remote = remote[0] if remote else ""
    if execute and remote and remote != local:
        git(DELFIN_MAIN, "fetch", "origin", "main", check=True)
        local = gout(DELFIN_MAIN, "rev-parse", "origin/main")
    if not remote:
        pr.warnung("ls-remote origin main nicht erreichbar -- Hash nur aus dem lokalen origin/main")
    elif remote != local:
        (pr.sperre if execute else pr.warnung)(
            f"origin/main lokal {local[:10]} != GitHub {remote[:10]} (--execute holt per fetch nach)")
    else:
        pr.ok(f"origin/main = {local} (= GitHub)")
    subj = gout(DELFIN_MAIN, "log", "-1", "--format=%cs %s", local)
    pr.say(f"   Freeze-Hash: {local}  ({subj[:110]})")
    head = gout(DELFIN_MAIN, "rev-parse", "HEAD")
    br = gout(DELFIN_MAIN, "branch", "--show-current")
    if head != local:
        pr.warnung(f"Arbeitsbaum ComPlat/DELFIN steht auf {br or 'detached'} {head[:10]}, nicht auf dem Freeze-Hash. "
                   "Das ORIGINAL-Auge importiert delfin aus diesem Baum (eye.DELFIN_CIFIX): fuer Schritt 4 beide "
                   "Augen auf denselben Stand bringen (Nutzer entscheidet; das Skript schaltet den Baum nie um).")
    if execute:
        st["freeze_commit"] = local
        st["freeze_commit_date"] = gout(DELFIN_MAIN, "show", "-s", "--format=%cs", local)
        with open(os.path.join(laufordner(), "FREEZE_COMMIT.txt"), "w", encoding="utf-8") as fh:
            fh.write(f"{local}\n{subj}\nfestgehalten {dt.datetime.now().isoformat(timespec='seconds')}\n")
        stand_sichern(st)
        pr.ok(f"festgehalten in runs/{TODAY}/FREEZE_COMMIT.txt")
    return local


# --------------------------------------------------------------------------- Schritt 3
def schichten(repo):
    """(Werkzeug, Sync, Spitze) des Umzugszweigs; Sync = letzter 'Weddell: synchronised tree'-Commit."""
    for ln in gout(repo, "log", "--format=%H %s", MOVE_BRANCH).splitlines():
        h, _, s = ln.partition(" ")
        if s.startswith("Weddell: synchronised tree"):
            return gout(repo, "rev-parse", h + "^"), h, gout(repo, "rev-parse", MOVE_BRANCH)
    return "", "", ""


def paketordner(repo, commit):
    """Ort des Weddell-Ordners in einem Commit: im Werkzeug-/Sync-Commit noch weddell/ (oben), ab 4faf8590
    delfin/weddell/.  Der Sync-Commit wird mit dem Sync-Skript SEINES Commits erzeugt (reine Ausgabe)."""
    for p in ("delfin/weddell", "weddell"):
        if gout(repo, "cat-file", "-t", f"{commit}:{p}/tools/weddell_sync.py") == "blob":
            return p
    return ""


def resync_ablauf(repo, st, freeze_commit, heben, resync, frz):
    """Das Rezept aus MIGRATION_NOTES ('Refreshing the copy') auf einem beliebigen Klon.
    Rueckgabe (ok, meldung); bei Konflikt bleibt der Klon im Rebase stehen."""
    werkzeug, sync, spitze = schichten(repo)
    for b in (resync, frz):
        if gout(repo, "rev-parse", "--verify", "--quiet", "refs/heads/" + b):
            return False, f"Zweig {b} existiert schon -- nie ueberschreiben"
    git(repo, "switch", "-q", "-c", resync, werkzeug, check=True)
    pk = paketordner(repo, werkzeug)
    sh([PY, os.path.join(repo, pk, "tools", "weddell_sync.py"), "--source", ORIG_WEDDELL,
        "--dest", os.path.join(repo, pk)], cwd=repo, check=True)
    for pyc in glob.glob(os.path.join(repo, pk, "**", "__pycache__"), recursive=True):
        shutil.rmtree(pyc, ignore_errors=True)
    # 19.10.2026: das Sync-Skript des Werkzeug-Commits hat die EXCLUDE-Zeile der CSD-Pyramidentabelle noch nicht
    # und kopiert sie in den Sync-Commit (so trugen a5df0349/4faf8590 sie).  Kein neuer Commit traegt sie: vor dem
    # add loeschen; den Umzugs-Commit (rename/delete) loest rebase_durchziehen als Loeschung.
    for p in CSD_PFADE:
        if os.path.exists(os.path.join(repo, p)):
            os.remove(os.path.join(repo, p))
    git(repo, "add", "-A", pk, check=True)
    src = gout(SRC_AW, "rev-parse", "--short=9", "HEAD")
    leer = git(repo, "diff", "--cached", "--quiet").returncode == 0
    git(repo, "commit", "-q", "--allow-empty", "-m",
        f"Weddell: synchronised tree from the development repository ({src})", env=env_mit_autor(), check=True)
    neu = gout(repo, "rev-parse", "HEAD")
    git(repo, "branch", frz, spitze, check=True)
    st.update(resync_branch=resync, freeze_branch=frz, new_sync=neu, sync_was_empty=leer)
    rerere_einrichten(repo, st)
    r = git(repo, "rebase", "-q", "--onto", neu, sync, frz, env=env_mit_autor())
    ok, msg = rebase_durchziehen(repo, r, st)
    if not ok:
        st["step3"] = "konflikt"
        return False, "REBASE-KONFLIKT (Aufraeum-Commits auf neuem Sync): " + msg
    ok, msg = port_nacharbeit(repo, st)
    if not ok:
        st["step3"] = "port"
        return False, msg
    if heben and freeze_commit:
        r = git(repo, "rebase", "-q", freeze_commit, frz, env=env_mit_autor())
        ok, msg = rebase_durchziehen(repo, r, st)
        if not ok:
            st["step3"] = "konflikt_freeze"
            return False, "KONFLIKT beim Heben auf den Freeze-Commit: " + msg
    st["step3"] = "rebased"
    return True, "ok"


def rerere_einrichten(repo, st=None):
    """Gespeicherte Konfliktloesungen der Generalprobe 09.10. (rerere/) in den Klon legen.  Sie greifen nur,
    wenn der Konflikt-Hunk byte-gleich wiederkehrt (Upstream an diesen Stellen unveraendert)."""
    git(repo, "config", "rerere.enabled", "true", check=True)
    git(repo, "config", "rerere.autoupdate", "true", check=True)
    rr = os.path.join(repo, gout(repo, "rev-parse", "--git-path", "rr-cache"))
    if st is not None:
        st["rr_cache_neu"] = not os.path.isdir(rr)   # 19.10.2026: sync_nach_rebase loescht ihn dann wieder
    if os.path.isdir(RERERE_DIR):
        shutil.copytree(RERERE_DIR, rr, dirs_exist_ok=True)


def rebase_durchziehen(repo, r, st):
    """Rebase weiterfuehren, solange jeder Konflikt bekannt ist: rerere hat ihn geloest (keine Marker mehr),
    eine im Umzug verschobene neue Datei steht konfliktfrei am neuen Ort, oder delfin/cli.py mit zwei
    Unterbefehlen (beide behalten).  Alles andere: (False, Meldung), der Klon bleibt im Rebase stehen."""
    env = env_mit_autor()
    env["GIT_EDITOR"] = "true"
    runden = 0
    while r.returncode:
        runden += 1
        if runden > 60:
            return False, "mehr als 60 Rebase-Runden -- Abbruch"
        sh(["git", "-C", repo, "rerere"])
        # Reste des alten Paketorts (nur __pycache__) stoeren den Umzugs-Commit
        for pyc in glob.glob(os.path.join(repo, "weddell", "**", "__pycache__"), recursive=True):
            shutil.rmtree(pyc, ignore_errors=True)
        offen = gout(repo, "diff", "--name-only", "--diff-filter=U").split()
        geloest = []
        for p in offen:
            fp = os.path.join(repo, p)
            if p in CSD_PFADE:     # 19.10.2026: die CSD-Tabelle bleibt geloescht (siehe resync_ablauf)
                git(repo, "rm", "-q", "-f", "--", p, check=True)
                geloest.append(p + " (CSD-Tabelle bleibt geloescht)")
                continue
            if os.path.isfile(fp):
                with open(fp, encoding="utf-8", errors="replace") as fh:
                    txt = fh.read()
                if "<<<<<<< " not in txt and "\n=======\n" not in txt:
                    git(repo, "add", p, check=True)
                    geloest.append(p)
                    continue
            if p == "delfin/cli.py" and dispatch_konflikt_loesen(fp):
                git(repo, "add", p, check=True)
                geloest.append(p + " (Unterbefehle beider Seiten)")
        rest = gout(repo, "diff", "--name-only", "--diff-filter=U").split()
        if rest:
            return False, f"ungeloest: {', '.join(rest)}\n" + (r.stdout + r.stderr)[-500:]
        if geloest:
            st.setdefault("auto_resolved", []).extend(geloest)
        r = git(repo, "rebase", "--continue", env=env)
    return True, "ok"


def port_nacharbeit(repo, st):
    """Nach dem Rebase der Aufraeum-Commits: mechanischer Port neuer Upstream-Code (port_fixes.py),
    Kommentare neutralisieren (kommentare_neutral.sed), ein Commit; dann Torsionsband-Generator + COD-Tabellen
    (patches/), falls noch nicht im Baum.  Prueft danach Audit und port_fixes --check."""
    pk = os.path.join(repo, "delfin", "weddell")
    r = sh([PY, PORT_FIXES, repo], cwd=repo)
    if r.returncode:
        return False, "port_fixes.py: " + r.stdout[-400:] + r.stderr[-400:]
    pys = [p for p in glob.glob(os.path.join(pk, "**", "*.py"), recursive=True) if "__pycache__" not in p]
    sh(["sed", "-i", "-f", NEUTRAL_SED, *pys], check=True)
    for pyc in glob.glob(os.path.join(pk, "**", "__pycache__"), recursive=True):
        shutil.rmtree(pyc, ignore_errors=True)
    git(repo, "add", "-A", "delfin/weddell", check=True)
    if git(repo, "diff", "--cached", "--quiet").returncode:
        git(repo, "commit", "-q", "-m", "Weddell freeze sync: new upstream code ported to the package layout, the "
            "duplicate COD pyramid table read from calibration, comments without private information",
            env=env_mit_autor(), check=True)
        st["port_commit"] = gout(repo, "rev-parse", "HEAD")
    for p in PATCHES:
        if "torsion" in p and os.path.exists(os.path.join(pk, "tools", "calibration", "torsion_band_tables.py")):
            continue
        a = git(repo, "am", "-3", "-q", p, env=env_mit_autor())
        if a.returncode:
            git(repo, "am", "--abort")
            return False, f"Patch {os.path.basename(p)} passt nicht: " + (a.stdout + a.stderr)[-500:]
        st.setdefault("patches_applied", []).append(os.path.basename(p))
    chk = sh([PY, PORT_FIXES, repo, "--check"], cwd=repo)
    if chk.returncode:
        return False, "port_fixes --check meldet Offenes: " + chk.stdout[-400:]
    return True, "ok"


def dispatch_konflikt_loesen(path):
    """Loest Konfliktbloecke, deren beide Seiten nur 'if arg_list and arg_list[0] == ...'-Unterbefehle
    hinzufuegen, durch Behalten beider Seiten.  False (nichts geschrieben), wenn ein Block anders aussieht
    oder das Ergebnis nicht kompiliert."""
    with open(path, encoding="utf-8") as fh:
        txt = fh.read()
    pat = re.compile(r"^<<<<<<< [^\n]*\n(.*?)^=======\n(.*?)^>>>>>>> [^\n]*\n", re.S | re.M)
    blocks = pat.findall(txt)
    if not blocks:
        return False
    for a, b in blocks:
        for side in (a, b):
            first = next((ln for ln in side.splitlines() if ln.strip()), "")
            if not first.startswith("    if arg_list and arg_list[0] == "):
                return False
    neu = pat.sub(lambda m: m.group(1) + m.group(2), txt)
    tmp = path + ".freeze_check.py"
    with open(tmp, "w", encoding="utf-8") as fh:
        fh.write(neu)
    ok = sh([PY, "-m", "py_compile", tmp]).returncode == 0
    os.remove(tmp)
    if ok:
        with open(path, "w", encoding="utf-8") as fh:
            fh.write(neu)
    return ok


def resync_pruefen(pr, repo, st, push):
    pk = os.path.join(repo, "delfin", "weddell")
    chk = sh([PY, os.path.join(pk, "tools", "weddell_sync.py"), "--source", ORIG_WEDDELL, "--dest", pk, "--check"],
             cwd=repo)
    (pr.ok if chk.returncode == 0 else pr.sperre)("weddell_sync --check: " + chk.stdout.strip()[:160])
    aud = sh([PY, os.path.join(pk, "tools", "weddell_public_audit.py"), "delfin/weddell"], cwd=repo)
    (pr.ok if aud.returncode == 0 else pr.warnung)(f"public audit rc={aud.returncode}: "
                                                   + (aud.stdout.strip().splitlines() or [""])[-1][:160])
    lg = sh([PY, "scripts/license_guard.py", "--package"], cwd=repo)
    (pr.ok if lg.returncode == 0 else pr.sperre)(f"license_guard --package rc={lg.returncode} "
                                                 + (lg.stdout.strip().splitlines() or [""])[-1][:120])
    # 19.10.2026: kein neuer Commit (nicht in origin/main) der beiden Zweige beruehrt die CSD-Tabelle
    for b in (st.get("resync_branch"), st.get("freeze_branch")):
        if b:
            t = gout(repo, "log", "--format=%h", b, "--not", "origin/main", "--", *CSD_PFADE).split()
            (pr.sperre if t else pr.ok)(f"{b}: " + (f"{len(t)} Commit(s) beruehren die CSD-Tabelle ({', '.join(t[:4])})"
                                                    if t else "kein neuer Commit beruehrt die CSD-Tabelle"))
    if push:
        # 09.10.2026: resync- und freeze-Zweig tragen die Umzugshistorie (lokal-csd/) -> NIE pushen.  Die Wache
        # bestaetigt das nur; gepusht wird allein der Squash-Zweig in Schritt 9.
        for b in (st["resync_branch"], st["freeze_branch"]):
            g = csd_wache(repo, b, st.get("freeze_commit", ""))
            pr.say(f"   kein Push von {b} (lokal; CSD-Wache: {'; '.join(g) if g else 'frei, trotzdem lokal'})")


def schritt_sync(pr, execute, st, freeze_commit, heben=True):
    pr.say("== 5. SYNC Original -> Kopie (weddell_sync + Port-Nacharbeit)")
    ws = sync_modul()
    status = ws.source_status(ORIG_WEDDELL, COPY_PKG)
    rec = status["recorded"] or "?"
    if status["dirty"]:
        pr.sperre(f"Original hat {len(status['dirty'])} uncommittete Datei(en) unter weddell/ -- erst committen: "
                  + ", ".join(d.strip() for d in status["dirty"][:5]))
    if status["behind"]:
        pr.say(f"   Kopie steht auf {rec[:10]}; {len(status['behind'])} Original-Commit(s) danach beruehren weddell/:")
        for ln in status["behind"][:12]:
            pr.say(f"      {ln[:120]}")
    elif not status["dirty"]:
        pr.ok(f"Kopie aktuell (SOURCE_COMMIT {rec[:10]} = Original-HEAD fuer weddell/)")
    br = gout(COPY_REPO, "branch", "--show-current")
    if [ln for ln in gout(COPY_REPO, "status", "--porcelain", "--untracked-files=no").splitlines() if ln.strip()]:
        pr.sperre("DELFIN_weddell hat uncommittete Aenderungen")
    werkzeug, sync, spitze = schichten(COPY_REPO)
    if not sync:
        pr.sperre("kein Sync-Commit 'Weddell: synchronised tree' im Umzugszweig gefunden")
        return
    n_auf = len(gout(COPY_REPO, "rev-list", f"{sync}..{spitze}").split())
    pr.say(f"   Schichten: Werkzeug {werkzeug[:10]} ({paketordner(COPY_REPO, werkzeug)}/)  Sync {sync[:10]}  "
           f"Spitze {spitze[:10]} ({n_auf} Aufraeum-Commits, darin der Umzug weddell/ -> delfin/weddell/); "
           f"Arbeitsbaum auf {br}")
    base = gout(COPY_REPO, "merge-base", spitze, freeze_commit) if freeze_commit else ""
    if freeze_commit and base != freeze_commit:
        pr.say(f"   Umzugszweig sitzt auf main {base[:10]}; Freeze-Commit {freeze_commit[:10]} liegt "
               f"{len(gout(COPY_REPO, 'rev-list', f'{base}..{freeze_commit}').split())} Commits weiter "
               "(Schritt 5 hebt den Freeze-Zweig darauf, ausser --no-rebase-on-freeze)")
    if status["behind"] and rec != "?":
        up = gout(SRC_AW, "diff", "--name-only", f"{rec}..HEAD", "--", "MANTA2/weddell").splitlines()
        up = {p.split("MANTA2/weddell/", 1)[1] for p in up if "MANTA2/weddell/" in p}
        cl = set()
        for p in gout(COPY_REPO, "diff", "--name-only", f"{sync}..{spitze}").splitlines():
            for pre in ("delfin/weddell/", "weddell/"):
                if p.startswith(pre):
                    cl.add(p[len(pre):])
        beide = sorted(up & cl)
        pr.say(f"   upstream geaendert {len(up)} Datei(en); davon beim Aufraeumen editiert (Konfliktkandidaten): "
               f"{len(beide)}" + (": " + ", ".join(beide[:15]) if beide else ""))
        daten = sorted(p for p in up if not p.endswith(".py"))
        if daten:
            pr.warnung("geaenderte Nicht-.py-Dateien upstream (EXCLUDE/Kalibrierung pruefen, MIGRATION_NOTES Punkt 6): "
                       + ", ".join(daten[:10]))
    if not execute:
        # GENERALPROBE: das ganze Rezept in einem Wegwerf-Klon (git clone --shared liest nur die Objekte von
        # DELFIN_weddell und schreibt dort nichts).  Ist das Original seit dem letzten Sync unveraendert, muss der
        # neue Sync-Commit dem alten gleichen und delfin/weddell im Freeze-Zweig der heutigen Spitze.
        global PROBE_COPY
        tmp = tempfile.mkdtemp(prefix="freeze_probe_")
        _TEMP.append(tmp)          # bleibt bis zum Ende des Trockenlaufs (Schritte 6 und 9 lesen den Klon)
        if True:
            kl = os.path.join(tmp, "klon")
            sh(["git", "clone", "-q", "--shared", "--branch", MOVE_BRANCH, COPY_REPO, kl], check=True)
            probe = {}
            ok, msg = resync_ablauf(kl, probe, freeze_commit, heben, "probe-resync", "probe-freeze")
            if not ok:
                pr.sperre("Generalprobe: " + msg)
            else:
                PROBE_COPY = kl
                if probe.get("patches_applied") or probe.get("port_commit"):
                    pr.ok("Port-Nacharbeit: " + ", ".join(
                        (["port_fixes + kommentare_neutral committet"] if probe.get("port_commit") else [])
                        + probe.get("patches_applied", [])))
                # SOURCE_COMMIT traegt den neuen agent_workspace-HEAD und aendert sich immer -> nicht mitzaehlen
                d = gout(kl, "diff", "--stat", spitze, "probe-freeze", "--", "delfin/weddell",
                         ":!delfin/weddell/SOURCE_COMMIT")
                gleich = git(kl, "diff", "--quiet", sync, probe["new_sync"], "--", ".", ":!*SOURCE_COMMIT").returncode == 0
                pr.ok(f"Generalprobe im Wegwerf-Klon: neuer Sync + {n_auf} Aufraeum-Commits"
                      + (" + Heben auf den Freeze-Commit" if heben else "") + " durchgelaufen"
                      + (f"; automatisch geloest: {', '.join(probe['auto_resolved'])}" if probe.get("auto_resolved")
                         else " ohne Konflikt"))
                pr.say(f"      neuer Sync-Commit {'== alter (ohne SOURCE_COMMIT)' if gleich else '!= alter'}; "
                       f"delfin/weddell im Freeze-Zweig vs. heutige Spitze: "
                       + ("identisch" if not d else d.splitlines()[-1].strip()))
                if d:
                    for ln in d.splitlines()[:-1][:8]:
                        pr.say("         " + ln.strip()[:140])
                if d and not status["behind"] and not status["dirty"]:
                    pr.sperre("Original unveraendert, aber das Rezept reproduziert die Spitze NICHT -- Rezept pruefen")
                # Sync-Ziel (09.10.2026): der saubere Squash-Zweig; was Schritt 9 dort aendern wird
                alt = ship_basis(kl)
                if not alt:
                    pr.warnung(f"Squash-Zweig {SHIP_BRANCH} nicht unter private-backup/ in {COPY_REPO} -- git fetch "
                               "private-backup noetig")
                else:
                    ds = gout(kl, "diff", "--stat", alt, "probe-freeze", "--", "delfin/weddell",
                              ":!delfin/weddell/SOURCE_COMMIT")
                    pr.say(f"      delfin/weddell im Freeze-Zweig vs. Squash-Zweig {SHIP_BRANCH} ({alt[:10]}): "
                           + ("identisch" if not ds else ds.splitlines()[-1].strip()))
                    g = csd_wache(kl, alt, freeze_commit)
                    (pr.sperre if g else pr.ok)(f"CSD-Wache Squash-Zweig: {'; '.join(g) if g else 'sauber'}")
                resync_pruefen(pr, kl, probe, push=False)
        pr.say(f"   [trocken] --execute --step 5 legt in DELFIN_weddell an: {LOKAL_PREFIX}<datum>-weddell-resync "
               f"(Werkzeug + neuer Sync) und {LOKAL_PREFIX}<datum>-weddell-freeze (+ Aufraeum-Commits"
               + (", auf den Freeze-Commit gehoben)" if heben else ")")
               + f"; beide NUR lokal (Umzugshistorie); der Umzugszweig {MOVE_BRANCH} bleibt unberuehrt")
        return
    if pr.sperren:
        raise SystemExit("Schritt 5 verweigert: " + "; ".join(pr.sperren))
    ok, msg = resync_ablauf(COPY_REPO, st, freeze_commit, heben, f"{LOKAL_PREFIX}{TODAY}-weddell-resync",
                            f"{LOKAL_PREFIX}{TODAY}-weddell-freeze")
    stand_sichern(st)
    if not ok:
        raise SystemExit(msg + "\nRegel: Upstream-Code nehmen, Aufraeum-Absicht (Englisch, keine Privatinfo, _config) "
                         f"neu anwenden; Logik nie nur in der Kopie.\n  git -C {COPY_REPO} status ; loesen ; "
                         "GIT_COMMITTER_NAME=hmaximilian GIT_COMMITTER_EMAIL=hmaximilian496@gmail.com git rebase --continue\n"
                         "Danach: freeze.py --execute --step 5 --resume-after-rebase")
    sync_nach_rebase(pr, st, freeze_commit, heben)


def sync_nach_rebase(pr, st, freeze_commit, heben):
    """Abschluss von Schritt 5 (auch nach einem von Hand geloesten Konflikt)."""
    if st.get("step3") in ("konflikt", "port"):
        ok, msg = port_nacharbeit(COPY_REPO, st)
        if not ok:
            st["step3"] = "port"
            stand_sichern(st)
            raise SystemExit(msg)
    if st.get("step3") in ("konflikt", "port") and heben and freeze_commit:
        r = git(COPY_REPO, "rebase", "-q", freeze_commit, st["freeze_branch"], env=env_mit_autor())
        ok, msg = rebase_durchziehen(COPY_REPO, r, st)
        if not ok:
            st["step3"] = "konflikt_freeze"
            stand_sichern(st)
            raise SystemExit("KONFLIKT beim Heben auf den Freeze-Commit; loesen, rebase --continue, dann "
                             "--resume-after-rebase.\n" + msg)
    resync_pruefen(pr, COPY_REPO, st, push=True)
    # 19.10.2026: DELFIN_weddell ist ein Worktree von ComPlat/DELFIN (gemeinsame .git/config) -- rerere nur fuer
    # die Dauer von Schritt 5, danach wieder aus.  Ohne Schalter gilt rerere als AN, sobald rr-cache existiert:
    # den von Schritt 5 neu angelegten Cache daher wieder loeschen (die Loesungen liegen in rerere/).
    for k in ("rerere.enabled", "rerere.autoupdate"):
        git(COPY_REPO, "config", "--unset", k)
    rr = gout(COPY_REPO, "rev-parse", "--path-format=absolute", "--git-path", "rr-cache")
    if st.get("rr_cache_neu") and rr.endswith("rr-cache") and os.path.isdir(rr):
        shutil.rmtree(rr)
    st.update(step3="fertig", copy_head=gout(COPY_REPO, "rev-parse", "HEAD"))
    stand_sichern(st)
    pr.say("   Hand-Pruefungen nach MIGRATION_NOTES 'What must be checked by hand' 3-7 (pytest, ruff, README).")


# --------------------------------------------------------------------------- Schritt 4
def lesungen(n=6):
    """Abgeschlossene Lesungen (eyever-Stempel + rows-Chunks + eyepkg), neueste zuerst; 'aktuell' heisst:
    der letzte Commit unter MANTA2/weddell liegt vor dem ersten Chunk und nichts ist uncommittet."""
    last = int(gout(AW, "log", "-1", "--format=%ct", "--", "MANTA2/weddell") or 0)
    dirty = bool(gout(AW, "status", "--porcelain", "--", "MANTA2/weddell"))
    with open(os.path.join(HARNESS, "QUEUE_DONE.txt"), encoding="utf-8", errors="replace") as fh:
        qdone = fh.read()
    laufend = [ln + " " for ln in sh(["ps", "-eo", "args"]).stdout.splitlines() if "loop.py" in ln]
    out = []
    for stp in sorted(glob.glob(os.path.join(RESULTS, "eyever_*.json")), key=os.path.getmtime, reverse=True):
        label = os.path.basename(stp)[len("eyever_"):-len(".json")]
        chunks = glob.glob(os.path.join(RESULTS, f"rows_rows_{label}__chunk*.json"))
        pkg = os.path.join(RESULTS, f"eyepkg_{label}")
        if not chunks or not os.path.isdir(pkg):
            continue
        first = min(os.path.getmtime(c) for c in chunks)
        # Queue-Label: das Arm-Label selbst (Revalidierung) oder ohne _on/_off (A/B-Zeile); Zeilenformat
        # "<datum> | LABEL | ...", genau so liest identity_check --env-from-queue.
        qlabel = next((x for x in (label, re.sub(r"_(on|off)$", "", label))
                       if re.search(r"\|\s*" + re.escape(x) + r"\s*\|", qdone)), "")
        out.append(dict(label=label, chunks=len(chunks), stamp=stp, pkg=pkg,
                        n_on=len(glob.glob(os.path.join(pkg, "*_ON.xyz"))),
                        current=bool(last and last < first and not dirty),
                        qlabel=qlabel,
                        done=bool(qlabel) and not any(f"--label {qlabel} " in p for p in laufend),
                        first=dt.datetime.fromtimestamp(first).isoformat(timespec="minutes")))
        if len(out) >= n:
            break
    return out, last, dirty


def tabellen_des_originals():
    """Datendateien, die die Sync ausschliesst und die das Original liest (fuer den Linkordner)."""
    ws = sync_modul()
    keep = ("_core_p999_bands.py", "_bond_sig_bands.py", "_pyramid_env_ceilings.py")
    return [rel for rel in sorted(ws.EXCLUDE)
            if (rel.endswith((".tsv", ".json")) or os.path.basename(rel) in keep)
            and os.path.isfile(os.path.join(ORIG_WEDDELL, rel))]


def freeze_satz():
    env = {}
    with open(EYE_ENV, encoding="utf-8") as fh:
        for ln in fh:
            ln = ln.split("#", 1)[0].strip()
            if "=" in ln:
                k, v = ln.split("=", 1)
                env[k.strip()] = v.strip()
    return env


def stempel_gegen_satz(stamp):
    """Augenschalter des Freeze-Satzes, die der Lesung fehlen oder anders stehen (DELFIN_EYE_*; WEDDELL_* fuehrt
    der Stempel nicht und kommt per --env aus dem Satz)."""
    try:
        with open(stamp, encoding="utf-8") as fh:
            sw = {k: str(v) for k, v in (json.load(fh).get("eye_switches") or {}).items()}
    except (OSError, ValueError):
        return ["Stempel unlesbar: " + stamp]
    return [f"{k}={v} (Lesung: {sw.get(k, 'fehlt')})" for k, v in freeze_satz().items()
            if k.startswith("DELFIN_EYE_") and sw.get(k) != v]


def schritt_identitaet(pr, execute, st, label=None, workers=32, mem="200G", probe_n=0,
                       probe_results=None, probe_label=None):
    pr.say("== 6. IDENTITAET Original vs Kopie mit dem FREEZE-AUGE (voller Pool, 0 Differenzen verlangt)")
    if not execute and probe_n:
        res = probe_results or os.path.join(HOME, "agent_workspace_eyedev", "ANALYSE_2026_10_08_weddell_blind",
                                            "wt", "MANTA2", "results")
        lab = probe_label or "RV29_null6k_b"
        if not PROBE_COPY:
            pr.sperre("Identitaetsprobe: kein Klon der Kopie aus Schritt 5 (Generalprobe gescheitert?)")
        else:
            fehlt = stempel_gegen_satz(os.path.join(res, f"eyever_{lab}.json"))
            if fehlt:
                pr.sperre(f"Probe-Lesung {lab} traegt nicht den Freeze-Satz: " + "; ".join(fehlt[:6]))
            out = tempfile.mkdtemp(prefix="freeze_identity_")
            _TEMP.append(out)
            pr.say(f"   Probe: {probe_n} Systeme der Lesung {lab} (Original {ORIG_WEDDELL}, Kopie {PROBE_COPY})")
            r = sh([IDENTITY_SH, ORIG_WEDDELL, PROBE_COPY, res, lab, out, str(probe_n), "16", "60G"])
            for ln in [x for x in r.stdout.splitlines() if x.startswith(("identical", "frame 0", "   "))][:12]:
                pr.say("      " + ln[:150])
            if os.path.exists(os.path.join(out, "report.json")):
                shutil.copy(os.path.join(out, "report.json"),
                            os.path.join(laufordner(), f"identity_probe_{lab}_{probe_n}.json"))
            letzte = ((r.stdout + r.stderr).strip().splitlines() or [""])[-1][:200]
            (pr.ok if r.returncode == 0 else pr.sperre)(
                f"Identitaetsprobe {probe_n} Systeme rc={r.returncode}" + ("" if r.returncode == 0 else f" -- {letzte}"))
    cands, last, dirty = lesungen()
    pr.say("   letzter Commit unter MANTA2/weddell: "
           + (dt.datetime.fromtimestamp(last).isoformat(timespec="minutes") if last else "?")
           + ("; UNCOMMITTETE Aenderungen!" if dirty else ""))
    for c in cands:
        pr.say(f"   Lesung {c['label']:<26} Chunks {c['chunks']:>3}  Systeme {c['n_on']:>5}  erster Chunk {c['first']}  "
               + ("aktuelles Auge" if c["current"] else "Auge danach geaendert -> ungeeignet")
               + ("" if c["done"] else ", Lauf nicht abgeschlossen (nicht in QUEUE_DONE oder laeuft)"))
    # Vorgabe: neueste abgeschlossene Lesung des aktuellen Auges auf einem GROSSEN Pool (>= 1000 Systeme), die den
    # Freeze-Satz traegt (am Freeze-Tag: eine RVF_-Lesung aus Schritt 4)
    pick = (next((c for c in cands if c["label"] == label), None) if label
            else next((c for c in cands if c["current"] and c["done"] and c["n_on"] >= 1000
                       and not stempel_gegen_satz(c["stamp"])), None))
    if not pick:
        (pr.sperre if execute else pr.warnung)(
            "keine abgeschlossene Lesung mit dem eingefrorenen Original-Auge UND dem Freeze-Satz -- am Freeze-Tag "
            "nach Schritt 3/4 (RVF_-Lesungen) erneut")
        return
    if not pick["current"]:
        pr.sperre(f"{pick['label']}: das Original-Auge wurde nach Beginn dieser Lesung geaendert")
    fehlt = stempel_gegen_satz(pick["stamp"])
    if fehlt:
        pr.sperre(f"{pick['label']} traegt nicht den Freeze-Satz: " + "; ".join(fehlt[:6]))
    out = os.path.join(HERE, "runs", TODAY, f"identity_{pick['label']}")
    cmd = [IDENTITY_SH, ORIG_WEDDELL, COPY_REPO, RESULTS, pick["label"], out, "0", str(workers), mem]
    for p, what in ((CRYSTALS, "Kristallordner"), (BATCH, "Batch.txt"), (CHAMPION_HIST, "Bestwert-Historie"),
                    (CAPPED, "capped.sh"), (IDENTITY_SH, "identity_probe.sh")):
        (pr.ok if os.path.exists(p) else pr.sperre)(f"{what}: {p}")
    pr.ok(f"Lesung {pick['label']}, {pick['n_on']} Systeme")
    pr.say("   Befehl (Kopie = DELFIN_weddell auf dem Freeze-Zweig; Tabellen des Originals per Linkordner in OUT):")
    pr.say("      " + " ".join(cmd))
    if not execute:
        pr.say("   [trocken] nichts gestartet")
        return
    if pr.sperren:
        raise SystemExit("Schritt 6 verweigert: " + "; ".join(pr.sperren))
    if st.get("step3") != "fertig":
        raise SystemExit("Schritt 6 verlangt Schritt 5 = fertig (state.json)")
    if gout(COPY_REPO, "branch", "--show-current") != st.get("freeze_branch"):
        raise SystemExit(f"DELFIN_weddell steht nicht auf {st.get('freeze_branch')}")
    r = subprocess.run(cmd)
    rj = os.path.join(out, "report.json")
    st.update(identity_label=pick["label"], identity_rc=r.returncode, identity_report=rj,
              calibration_dir=os.path.join(out, "calibration_original"))
    stand_sichern(st)
    if r.returncode == 0:
        pr.ok(f"identity_check: 0 Differenzen ({rj})")
    else:
        pr.sperre(f"identity_check rc={r.returncode}: Differenzen klassifizieren (MIGRATION_NOTES), Logik nur im Original fixen")


# --------------------------------------------------------------------------- Schritt 5
def schritt_draft(pr, execute, st, freeze_commit):
    pr.say("== 7. DRAFT: verschobene Symbole umzeigen, make links REPO_COMMIT=<hash>")
    commit = st.get("freeze_commit") or freeze_commit
    passt = git(DRAFT, "apply", "--check", "-p1", DRAFT_DIFF).returncode == 0
    drin = git(DRAFT, "apply", "--check", "--reverse", "-p1", DRAFT_DIFF).returncode == 0
    if drin:
        pr.ok("draft_verschobene_symbole.diff ist schon eingespielt")
    elif passt:
        pr.ok("draft_verschobene_symbole.diff passt auf den Draft (DONOR_PYRAMIDAL, CONF_COMPLETE)")
    else:
        pr.sperre("draft_verschobene_symbole.diff passt NICHT mehr -- Zeile 'candidates in flight on day~90' von Hand umzeigen")
    tmp = tempfile.mkdtemp(prefix="freeze_draft_")
    try:
        cp = os.path.join(tmp, "draft")
        shutil.copytree(DRAFT, cp, ignore=shutil.ignore_patterns(".git", "*.pdf", "figures", "paper_data", "__pycache__"))
        if passt and not drin:
            sh(["patch", "-s", "-p1", "-d", cp, "-i", DRAFT_DIFF], check=True)
        r = sh([sys.executable, os.path.join(cp, "tools", "impl_map_links.py"), "--commit", commit])
        pr.say("   Probe in Temp-Kopie: " + ((r.stdout.strip().splitlines() or ["?"])[-1]))
        rp = os.path.join(cp, "tools", "impl_map_links_report.md")
        if os.path.exists(rp):
            with open(rp, encoding="utf-8") as fh:
                txt = fh.read()
            m = re.search(r"## Unresolved or misplaced[^\n]*\n\n(.*?)(\n\n|\Z)", txt, re.S)
            if m:
                for ln in m.group(1).splitlines()[2:]:
                    pr.sperre("unaufgeloest: " + ln)
        if r.returncode:
            pr.sperre(f"impl_map_links rc={r.returncode}")
    finally:
        shutil.rmtree(tmp, ignore_errors=True)
    pr.say("   Weddell-Zeilen: der Resolver liest Weddell weiter aus dem privaten Baum (MANTA2) und druckt "
           "delfin/weddell/... ohne Link, solange \\weddellpublicfalse.")
    pr.say("   VEROEFFENTLICHUNG (NICHT jetzt, nur auf Nutzer-Ansage nach dem Preprint; dieses Skript setzt es nie):")
    pr.say("   #   manuscript.tex Z. 116: \\weddellpublicfalse  ->  \\weddellpublictrue")
    pr.say("   #   make links REPO_COMMIT=<oeffentlicher Commit, der delfin/weddell enthaelt> && make pdf")
    if not execute:
        pr.say(f"   [trocken] --execute --step 7: git apply {os.path.basename(DRAFT_DIFF)}; make links "
               f"REPO_COMMIT={commit[:10]}; commit + push (Draft-Repo ist privat)")
        return
    if pr.sperren:
        raise SystemExit("Schritt 7 verweigert: " + "; ".join(pr.sperren))
    if not st.get("freeze_commit"):
        raise SystemExit("Schritt 7 verlangt den festgehaltenen Freeze-Hash (Schritt 2 --execute)")
    if git(DRAFT, "status", "--porcelain", "--untracked-files=no").stdout.strip():
        raise SystemExit("Draft hat uncommittete Aenderungen -- erst committen")
    if not drin:
        git(DRAFT, "apply", "-p1", DRAFT_DIFF, check=True)
    r = sh(["make", "links", f"REPO_COMMIT={commit}"], cwd=DRAFT)
    print(r.stdout[-1500:], r.stderr[-800:])
    if r.returncode:
        raise SystemExit("make links scheiterte -- nichts committet; Bericht tools/impl_map_links_report.md")
    git(DRAFT, "add", "si_implementation.tex", "data/repo.tex", "data/impl_map_lines.tex",
        "tools/impl_map_links_report.md", check=True)
    git(DRAFT, "commit", "-q", "-m", f"Code-Freeze: Implementation map auf DELFIN {commit[:10]} gepinnt; zwei durch den "
        "MANTA-Split verschobene Schalter zeigen auf manta/topology_checks.py und manta/conformer_complete.py",
        env=env_mit_autor(), check=True)
    p = git(DRAFT, "push", "origin", gout(DRAFT, "branch", "--show-current"))
    (pr.ok if p.returncode == 0 else pr.warnung)(f"Draft committet, push rc={p.returncode}")
    st["step5"] = "fertig"
    stand_sichern(st)


# --------------------------------------------------------------------------- Schritt 6
def schritt_harness(pr):
    pr.say("== 8. HARNESS auf delfin/weddell umstellen -- NUR Diff/Anleitung, wird nie angewendet")
    r = git(AW, "apply", "--check", "-p1", HARNESS_DIFF)
    if r.returncode == 0:
        pr.ok(f"{os.path.basename(HARNESS_DIFF)} passt auf MANTA2/harness/loop.py")
    else:
        pr.warnung(f"{os.path.basename(HARNESS_DIFF)} passt NICHT mehr auf loop.py -- von Hand nachziehen: "
                   + r.stderr.strip()[:200])
    pr.say("   Inhalt: LOOP_EYE_SOURCE=original|delfin, LOOP_WEDDELL_REPO, LOOP_WEDDELL_CALIBRATION_DIR; die drei")
    pr.say("   'eye.py validate'-Aufrufe ueber _eye_cmd()/_eye_env(); eye_version hasht bei delfin die Kopie")
    pr.say("   (eye_source=delfin, Code, Tabellen, SOURCE_COMMIT) und in beiden Modi docs/champion_best_hist.tsv")
    pr.say("   (Befund: der Stempel hashte zwei nicht existierende Pfade; das Auge liest MANTA2/docs/).")
    pr.say("   Einspielen (nach Schritt 6 = 0 Differenzen, im augenfreien Fenster, Nutzer/Agent):")
    pr.say(f"      git -C {AW} apply -p1 {os.path.relpath(HARNESS_DIFF, AW)}")
    pr.say("      Queue-Env KOMMAGETRENNT: LOOP_EYE_SOURCE=delfin,LOOP_WEDDELL_REPO=~/DELFIN_weddell,"
           "LOOP_WEDDELL_CALIBRATION_DIR=<runs/<datum>/calibration_original>")
    pr.say("      LOOP_MANTA2_ROOT bleibt MANTA2 (results/, Pools, Kristalle, QUEUE, rt_topo).")
    pr.say("      Danach: neue Stempel != alte -> offene A/Bs beide Arme --revalidate; MANTA2/weddell wird Archiv;")
    pr.say("      Augenfixes nur noch in delfin/weddell (die Sync-Regel kehrt sich um: die Kopie ist das Original).")


# --------------------------------------------------------------------------- Schritt 3: Merge eyedev
def schritt_merge(pr, execute, st):
    global SRC_AW, ORIG_WEDDELL
    pr.say(f"== 3. MERGE {EYEDEV_BRANCH} -> agent_workspace main (Freeze-Auge; nur augenfreies Fenster)")
    if git(AW, "merge-base", "--is-ancestor", EYEDEV_BRANCH, "HEAD").returncode == 0:
        pr.ok(f"{EYEDEV_BRANCH} ist schon in main")
        return
    n = gout(AW, "rev-list", "--count", f"HEAD..{EYEDEV_BRANCH}")
    pr.say(f"   {n} Commits aus {EYEDEV_BRANCH} ({gout(AW, 'rev-parse', '--short=9', EYEDEV_BRANCH)})")
    if not execute:
        tmp = tempfile.mkdtemp(prefix="freeze_merge_")
        _TEMP.append(tmp)
        kl = os.path.join(tmp, "aw")
        sh(["git", "clone", "-q", "--shared", "--no-checkout", "--branch", "main", AW, kl], check=True)
        sh(["git", "-C", kl, "sparse-checkout", "set", "--cone", "MANTA2/weddell", "MANTA2/docs"], check=True)
        sh(["git", "-C", kl, "checkout", "-q", "main"], check=True)
        r = sh(["bash", MERGE_SH, kl, "origin/" + EYEDEV_BRANCH])
        for ln in (r.stdout + r.stderr).strip().splitlines():
            pr.say("      " + ln[:150])
        if r.returncode:
            pr.sperre(f"Merge-Probe im Wegwerf-Klon gescheitert (rc={r.returncode})")
            return
        pr.ok("Merge-Probe im Wegwerf-Klon sauber; die folgenden Trocken-Schritte lesen diesen Klon als Original")
        SRC_AW, ORIG_WEDDELL = kl, os.path.join(kl, "MANTA2", "weddell")
        q = sh([PY, EYE_ENV_PY, "diff-queue"]).stdout.strip().splitlines()
        pr.say("   Freeze-Augensatz gegen die letzte Queue-Zeile: " + (q[-1] if q else "?"))
        pr.say(f"   [trocken] --execute --step 3: bash {MERGE_SH} {AW}; danach git -C {AW} push origin main (privat)")
        return
    if pr.sperren:
        raise SystemExit("Schritt 3 verweigert: " + "; ".join(pr.sperren))
    r = subprocess.run(["bash", MERGE_SH, AW])
    if r.returncode:
        raise SystemExit("merge_eyedev.sh gescheitert -- nichts gepusht (git -C ~/agent_workspace status)")
    st["merge_commit"] = gout(AW, "rev-parse", "HEAD")
    p = git(AW, "push", "origin", "main")
    (pr.ok if p.returncode == 0 else pr.warnung)(f"Merge {st['merge_commit'][:10]}; push origin main (privat) "
                                                 f"rc={p.returncode} {p.stderr.strip()[-160:]}")
    stand_sichern(st)


# --------------------------------------------------------------------------- Schritt 4: Neulesung
def _queue_src(label):
    """DELFIN_SRC der letzten QUEUE_DONE-Zeile des Laufs (oder seiner Arme)."""
    src = ""
    with open(os.path.join(HARNESS, "QUEUE_DONE.txt"), encoding="utf-8", errors="replace") as fh:
        for ln in fh:
            parts = [p.strip() for p in ln.split(" | ")]
            if len(parts) >= 6 and parts[1] in (label, re.sub(r"_(on|off|a|b)$", "", label)):
                m = re.search(r"(?:^|\s)DELFIN_SRC=(\S+)", parts[-1])
                if m:
                    src = m.group(1)
    return src


def schritt_neulesung(pr, execute, st, labels):
    pr.say("== 4. NEULESUNG aller offenen Vergleiche mit dem Freeze-Auge (--revalidate, kein Neubau)")
    satz = " ".join(f"{k}={v}" for k, v in freeze_satz().items())
    zeilen = []
    for lab in labels:
        arme = [a for a in (f"{lab}_off", f"{lab}_on") if os.path.isdir(os.path.join(RESULTS, f"archive_{a}"))]
        if not arme and os.path.isdir(os.path.join(RESULTS, f"archive_{lab}")):
            arme = [lab]
        if not arme:
            pr.sperre(f"{lab}: kein Archiv results/archive_{lab}[_off|_on]")
            continue
        src = _queue_src(arme[0]) or _queue_src(lab)
        if not src:
            pr.sperre(f"{lab}: kein DELFIN_SRC in QUEUE_DONE -- von Hand ergaenzen")
            continue
        env = f"LOOP_BUILD_CACHE= DELFIN_SRC={src} LOOP_REACH_PROBE=0 {satz}"
        for a in arme:
            zeilen.append(f"RVF_{a} | - | --revalidate {a} --label RVF_{a} | 16 | {env}")
        if len(arme) == 2:
            zeilen.append(f"CMPF_{lab} | - | --compare RVF_{arme[0]} RVF_{arme[1]} | 4 | {env}")
        pr.ok(f"{lab}: {len(arme)} Arm(e), DELFIN_SRC {src}")
    datei = os.path.join(laufordner(), "queue_neulesung.txt")
    with open(datei, "w", encoding="utf-8") as fh:
        fh.write("# Freeze-Neulesung (freeze.py Schritt 4); Satz freeze_eye_env.txt; Spalte 5 = EXTRA_ENV\n")
        fh.write("\n".join(zeilen) + ("\n" if zeilen else ""))
    pr.say(f"   {len(zeilen)} Queue-Zeile(n) -> {os.path.relpath(datei, HERE)}")
    for z in zeilen[:6]:
        pr.say("      " + z[:150] + (" ..." if len(z) > 150 else ""))
    if not execute:
        pr.say("   [trocken] QUEUE.txt unveraendert; --execute --step 4 haengt die Zeilen an (erst nach Schritt 3)")
        return
    if pr.sperren:
        raise SystemExit("Schritt 4 verweigert: " + "; ".join(pr.sperren))
    if git(AW, "merge-base", "--is-ancestor", EYEDEV_BRANCH, "HEAD").returncode:
        raise SystemExit("Schritt 4 verlangt Schritt 3 (eyedev in main) -- sonst liest das alte Auge")
    with open(os.path.join(HARNESS, "QUEUE.txt"), "a", encoding="utf-8") as fh:
        fh.write("\n".join(zeilen) + "\n")
    st["neulesung"] = [z.split(" | ")[0] for z in zeilen]
    stand_sichern(st)
    laeuft = any("queue_runner.sh" in ln for ln in sh(["ps", "-eo", "args"]).stdout.splitlines())
    pr.ok(f"{len(zeilen)} Zeile(n) an QUEUE.txt angehaengt; Runner {'laeuft' if laeuft else 'LAEUFT NICHT'}")
    if not laeuft:
        pr.say(f"   STARTEN: cd {M2} && nohup bash harness/queue_runner.sh >/dev/null 2>&1 &   "
               "(dann tail results/queue_runner.log: START muss erscheinen)")


# --------------------------------------------------------------------------- Schritt 9: Ship-Zweig
SHIP_TESTS = ["tests/test_weddell_*.py", "tests/test_delfin_weddell_*.py", "tests/test_license_guard.py",
              "tests/test_the_manual_every_recipe_runs.py", "tests/test_functional_contracts.py"]
RUFF = _paper_path("micromamba/bin/ruff")


def ship_basis(repo, ship=SHIP_BRANCH):
    """Lokaler Zweig ship (sauberer Squash-Zweig).  Fehlt er: aus private-backup/<ship> anlegen (DELFIN_weddell),
    im Wegwerf-Klon aus den Remote-Refs von COPY_REPO holen.  Rueckgabe: Spitze oder ''."""
    if gout(repo, "rev-parse", "--verify", "--quiet", "refs/heads/" + ship):
        return gout(repo, "rev-parse", "refs/heads/" + ship)
    if gout(repo, "rev-parse", "--verify", "--quiet", f"refs/remotes/private-backup/{ship}"):
        git(repo, "branch", "-q", ship, f"refs/remotes/private-backup/{ship}")
    else:
        git(repo, "fetch", "-q", COPY_REPO, f"+refs/remotes/private-backup/{ship}:refs/heads/{ship}")
    return gout(repo, "rev-parse", "--verify", "--quiet", "refs/heads/" + ship)


def ship_bauen(pr, repo, quelle, freeze_commit, ship=SHIP_BRANCH):
    """Sync-Ziel = sauberer Squash-Zweig ship (09.10.2026).  EIN Aktualisierungs-Commit an seiner Spitze:
    Baum = Freeze-Zweig quelle, Eltern = alte Spitze + Freeze-Commit (git commit-tree, kein Merge-Konflikt
    moeglich, Push ist ein Fast-Forward, keine Umzugshistorie).  Danach pruefen.  (ok, meldung)"""
    if not freeze_commit or git(repo, "cat-file", "-e", freeze_commit + "^{commit}").returncode:
        git(repo, "fetch", "-q", DELFIN_MAIN, "+refs/remotes/origin/main:refs/remotes/freeze/main")
    if git(repo, "merge-base", "--is-ancestor", freeze_commit, quelle).returncode:
        return False, f"{quelle} sitzt nicht auf dem Freeze-Commit {freeze_commit[:10]} (Schritt 5 mit Heben)"
    alt = ship_basis(repo, ship)
    if not alt:
        return False, f"Squash-Zweig {ship} weder lokal noch unter private-backup/ gefunden"
    g = csd_wache(repo, alt, freeze_commit)
    if g:
        return False, f"Squash-Zweig {ship} selbst nicht sauber: " + "; ".join(g)
    baum = gout(repo, "rev-parse", quelle + "^{tree}")
    if baum == gout(repo, "rev-parse", alt + "^{tree}"):
        pr.ok(f"{ship} traegt den Baum des Freeze-Zweigs schon ({alt[:10]}) -- kein neuer Commit")
        git(repo, "switch", "-q", ship, check=True)
    else:
        msg = os.path.join(HERE, "SHIP_UPDATE_WEDDELL.txt")
        neu = sh(["git", "-C", repo, "commit-tree", baum, "-p", alt, "-p", freeze_commit, "-F", msg],
                 env=env_mit_autor(), check=True).stdout.strip()
        git(repo, "switch", "-q", ship, check=True)
        git(repo, "merge", "-q", "--ff-only", neu, check=True)
    if git(repo, "diff", "--quiet", quelle, "HEAD").returncode:
        return False, "Baum des Squash-Zweigs != Freeze-Zweig"
    g = csd_wache(repo, ship, freeze_commit)
    if g:
        return False, "CSD-Wache: " + "; ".join(g)
    pr.ok(f"{ship}: {alt[:10]} -> {gout(repo, 'rev-parse', '--short=10', 'HEAD')} "
          f"({len(gout(repo, 'rev-list', '--first-parent', alt + '..HEAD').split())} neuer Commit(s) ueber dem sauberen Squash)")
    fremd = [p for p in gout(repo, "diff", "--name-only", freeze_commit, "HEAD").splitlines()
             if not p.startswith("delfin/weddell/")]
    pr.say(f"   Squash {gout(repo, 'rev-parse', '--short=9', 'HEAD')} auf {freeze_commit[:10]}: "
           f"{gout(repo, 'diff', '--shortstat', freeze_commit, 'HEAD')}; ausserhalb delfin/weddell: {', '.join(fremd)}")
    lg = sh([PY, "scripts/license_guard.py", "--package"], cwd=repo)
    (pr.ok if lg.returncode == 0 else pr.sperre)("license_guard: " + (lg.stdout.strip().splitlines() or [""])[-1][:100])
    au = sh([PY, "delfin/weddell/tools/weddell_public_audit.py", "delfin/weddell"], cwd=repo)
    (pr.ok if au.returncode == 0 else pr.sperre)("public audit: " + (au.stdout.strip().splitlines() or [""])[-1][:100])
    if os.path.exists(RUFF):
        rf = sh([RUFF, "check", "delfin/", "tests/", "--select", "F821,F811,F601,F402,F823", "-q"], cwd=repo)
        (pr.ok if rf.returncode == 0 else pr.sperre)(f"ruff (CI-Auswahl) rc={rf.returncode}")
    tests = sorted({t for pat in SHIP_TESTS for t in glob.glob(os.path.join(repo, pat))})
    for name, env in (("Nutzer-LD_LIBRARY_PATH", dict(os.environ)),
                      ("ohne LD_LIBRARY_PATH", {k: v for k, v in os.environ.items() if k != "LD_LIBRARY_PATH"})):
        env["PYTHONPATH"] = repo
        t = sh([PY, "-m", "pytest", "-q", "-p", "no:cacheprovider", *tests], cwd=repo, env=env)
        last = (t.stdout.strip().splitlines() or [""])[-1]
        (pr.ok if t.returncode == 0 else pr.sperre)(f"pytest Weddell-Satz ({name}): {last[:100]}")
    return True, "ok"


def schritt_ship(pr, execute, st, freeze_commit):
    pr.say("== 9. SHIP-ZWEIG delfin.weddell (privat vorbereitet; OEFFENTLICH NUR NACH NUTZER-FREIGABE)")
    ship = SHIP_BRANCH        # 09.10.2026: Sync-Ziel = der saubere Squash-Zweig, kein neuer Zweig je Datum
    if not execute:
        if not PROBE_COPY:
            pr.warnung("kein Klon aus Schritt 5 -- Ship-Probe uebersprungen")
        else:
            ok, msg = ship_bauen(pr, PROBE_COPY, "probe-freeze", freeze_commit, ship)
            (pr.ok if ok else pr.sperre)("Ship-Probe im Wegwerf-Klon: " + msg)
        pr.say(f"   [trocken] --execute --step 9: EIN Aktualisierungs-Commit auf {ship} in DELFIN_weddell (Baum = "
               "Freeze-Zweig, Eltern = alte Spitze + Freeze-Commit), Pruefungen, CSD-Wache, push NUR private-backup "
               "(Fast-Forward)")
    else:
        if pr.sperren:
            raise SystemExit("Schritt 9 verweigert: " + "; ".join(pr.sperren))
        if st.get("step3") != "fertig" or st.get("identity_rc") != 0:
            raise SystemExit("Schritt 9 verlangt Schritt 5 = fertig und Schritt 6 = 0 Differenzen (state.json)")
        f = git(COPY_REPO, "fetch", "-q", "private-backup", ship)
        (pr.ok if f.returncode == 0 else pr.warnung)(f"fetch private-backup {ship}: rc={f.returncode}")
        ok, msg = ship_bauen(pr, COPY_REPO, st["freeze_branch"], st.get("freeze_commit") or freeze_commit, ship)
        if not ok:
            raise SystemExit(msg)
        if pr.sperren:
            raise SystemExit("Pruefungen auf dem Ship-Zweig gescheitert -- nichts gepusht: " + "; ".join(pr.sperren))
        p = push_privat(pr, COPY_REPO, ship, st.get("freeze_commit") or freeze_commit)
        if p is None:
            raise SystemExit("CSD-Wache: nichts gepusht -- " + "; ".join(pr.sperren))
        (pr.ok if p.returncode == 0 else pr.warnung)(f"push private-backup {ship}: rc={p.returncode} "
                                                     + p.stderr.strip()[-200:]
                                                     + ("  (abgelehnt: NICHT umgehen, kein Force -- melden)"
                                                        if p.returncode else ""))
        st.update(ship_branch=ship, ship_commit=gout(COPY_REPO, "rev-parse", ship))
        stand_sichern(st)
    pr.say("   OEFFENTLICHER SHIP -- NUR auf ausdrueckliche Nutzer-Freigabe (nach dem Preprint), nie durch dieses Skript:")
    pr.say(f"   #  cd {COPY_REPO} && git switch {ship} && git fetch origin main && git merge --no-edit origin/main   "
           "(MERGE, kein Rebase: der Zweig traegt Aktualisierungs-Merges; bei Konflikt delfin/cli.py: beide Unterbefehle "
           "behalten; der PR wird ohnehin gesquasht)")
    pr.say(f"   #  DELFIN_PUBLIC_PUSH_ACK=1 git push origin {ship}   (der pre-push-Hook prueft die CSD-Commits)")
    pr.say(f"   #  gh pr create --repo ComPlat/DELFIN --base main --head {ship} "
           f"--title \"Weddell, the structure judge, moves into DELFIN as delfin.weddell\" --body-file {SHIP_PR_BODY}")
    pr.say("   #  H=$(gh pr view <PR> --repo ComPlat/DELFIN --json headRefOid -q .headRefOid); "
           "gh run list --repo ComPlat/DELFIN --branch " + ship + " --json headSha,status,conclusion,name "
           "-q '.[] | select(.headSha==\"'$H'\")'   (gruen NUR wenn headSha == headRefOid)")
    pr.say("   #  gh pr merge <PR> --repo ComPlat/DELFIN --squash --admin")
    pr.say("   #  danach Draft: \\weddellpublicfalse -> \\weddellpublictrue, make links REPO_COMMIT=<neuer main-Hash>")


# --------------------------------------------------------------------------- Schritt 10: Freeze-Bau
def schritt_freezebau(pr, st, freeze_commit):
    pr.say("== 10. FREEZE-BAU Batch_v2 (Server + Cluster RUN_2026_10_manta) und Augenlesung -- nur Befehle")
    h = (st.get("freeze_commit") or freeze_commit)[:12]
    for p, what in ((BATCH_V2, "Batch_v2.txt"), (os.path.join(MANTA_RUN, "inputs", "est_times.tsv"), "est_times.tsv"),
                    (os.path.join(MANTA_RUN, "server", "split_plan.py"), "split_plan.py"),
                    (os.path.join(MANTA_RUN, "STARTFREIGABE.txt"), "STARTFREIGABE.txt")):
        (pr.ok if os.path.exists(p) else pr.sperre)(f"{what}: {p}")
    try:
        with open(os.path.join(MANTA_RUN, "STARTFREIGABE.txt"), encoding="utf-8") as fh:
            erste = fh.readline().strip()
        pr.say(f"   STARTFREIGABE.txt heute: {erste}")
    except OSError:
        pass
    pr.say("   Entscheidungen VORHER (ANLEITUNG.md Abschnitt 7): Threads/Bau (Vorschlag 2, beide Seiten gleich), "
           "LOOP_PER_BUILD_MEM_GB=<G> (oom wie Zeitlimit zensiert), Clusteranteil 10/20 Tasks, Lazy-Fix "
           "(DELFIN_FFFREE_PUCKER_LAZY_COMBOS) nur wenn gelandet (dann steckt er im Champion des Freeze-Hashs).")
    pr.say(f"   1  cd {MANTA_RUN} && python server/split_plan.py --batch {BATCH_V2} --est inputs/est_times.tsv "
           "--server-cores 376 --cluster-cores 960 --server-only TMC125903,TMC142191,TMC162413,TMC156682,TMC178431 "
           "--out-cluster inputs/pools/freeze_cluster_src.txt --out-server inputs/pools/freeze_server_src.txt "
           "--report docs/split_plan_freeze.txt")
    pr.say(f"   2  bash server/new_run.sh freeze_cluster build manta_freeze {h} inputs/pools/freeze_cluster_src.txt "
           "--threads 2 --mem-gb <G>   (Freeze-Hash ist public main: kein --bundle)")
    pr.say(f"      bash server/new_run.sh freeze_server build manta_freeze_srv {h} inputs/pools/freeze_server_src.txt "
           "--threads 2 --mem-gb <G>   (nur fuer ref_build; NICHT in LAEUFE:)")
    pr.say("   3  STARTFREIGABE.txt: erste Zeile FREIGEGEBEN, Zeile 'LAEUFE: freeze_cluster' (+ laufende A/B-Laeufe), "
           "commit + push agent_workspace; Cluster: 02_submit.sh freeze_cluster")
    pr.say("   4  Server: bash server/ref_build.sh freeze_server A 450 340   (loop.py --build-only, bereinigte Umgebung, "
           "Code = git archive des Freeze-Hashs, LOOP_PER_BUILD_MEM_GB aus der conf)")
    pr.say("   5  Rueckgabe: 05_return.sh; python server/import_archives.py --returned <ret> --delfin-src ~/DELFIN_manta_"
           f"{h}; Zeitlimit-/oom-Systeme BEIDER Seiten gemeinsam nachbauen (eigener Lauf, gleiche Einstellungen)")
    pr.say("   6  Auge NUR auf dem Server, Freeze-Satz: Queue-Zeilen wie Schritt 4 (freeze.py --labels manta_freeze,"
           "manta_freeze_srv_srvA) -> RVF_*; nach Schritt 8 mit LOOP_EYE_SOURCE=delfin")


# --------------------------------------------------------------------------- main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--execute", action="store_true", help="einen Schritt wirklich ausfuehren (verlangt --step)")
    ap.add_argument("--step", type=int, choices=range(1, 11), help="nur diesen Schritt")
    ap.add_argument("--label", help="Schritt 6: Lesung, gegen die verglichen wird (Vorgabe: neueste mit Freeze-Satz)")
    ap.add_argument("--labels", default="null6k_b",
                    help="Schritt 4: Laeufe (kommagetrennt), deren Vergleiche neu gelesen werden (Arme _off/_on)")
    ap.add_argument("--workers", type=int, default=32)
    ap.add_argument("--mem", default="200G", help="Schritt 6: capped.sh-Deckel (mit G-Suffix!)")
    ap.add_argument("--identity-sample", type=int, default=0,
                    help="Trockenlauf: identity_check auf N Systemen in den Wegwerf-Klonen (0 = aus)")
    ap.add_argument("--identity-results", help="Trockenlauf-Probe: results-Ordner der Lesung (Vorgabe: Blindstellen-Baum)")
    ap.add_argument("--identity-label", help="Trockenlauf-Probe: Lesung (Vorgabe RV29_null6k_b = Freeze-Auge)")
    ap.add_argument("--no-rebase-on-freeze", action="store_true",
                    help="Schritt 5: Freeze-Zweig nicht auf den Freeze-Commit heben")
    ap.add_argument("--resume-after-rebase", action="store_true", help="Schritt 5 nach geloestem Konflikt abschliessen")
    # 19.10.2026 (Freeze-Tag): die Wache (Schritt 1) schuetzt das augenfreie Fenster des ORIGINAL-Auges
    # (MANTA2/weddell).  Schritt 5 LIEST das Original nur und schreibt allein in DELFIN_weddell, darf also neben
    # dem laufenden Freeze-Bau / einer wartenden Neulesung laufen.  Nur zusammen mit --step 5.
    ap.add_argument("--kopie-ohne-wache", action="store_true",
                    help="nur Schritt 5: Wache ueberspringen (Schritt 5 schreibt nur in die Kopie DELFIN_weddell)")
    a = ap.parse_args(argv)
    if a.execute and not a.step:
        ap.error("--execute nur zusammen mit --step N (ein Schritt nach dem anderen)")
    if a.kopie_ohne_wache and a.step != 5:
        ap.error("--kopie-ohne-wache nur zusammen mit --step 5")
    if not re.fullmatch(r"\d+G", a.mem):
        ap.error("--mem braucht das G-Suffix (nacktes 200 = 200 BYTES)")
    pr = Protokoll()
    st = stand_laden()
    pr.say(f"FREEZE-ABLAUF {dt.datetime.now().isoformat(timespec='seconds')}  Modus: "
           + (f"AUSFUEHREN Schritt {a.step}" if a.execute else "TROCKENLAUF (liest nur)"))
    steps = [a.step] if a.step else list(range(1, 11))
    frei = True
    try:
        if a.kopie_ohne_wache:
            pr.say("== 1. WACHE uebersprungen (--kopie-ohne-wache: Schritt 5 schreibt nur in DELFIN_weddell)")
        elif 1 in steps or any(s in (3, 4, 5, 6, 7) for s in steps):
            frei = schritt1(pr)
        if a.execute and a.step in (3, 4, 5, 6, 7) and not frei:
            raise SystemExit("Wache meldet laufende Baue/Augen -- Schritt verweigert")
        fc = st.get("freeze_commit", "")
        if 2 in steps:
            pr.say("")
            fc = schritt2(pr, a.execute and a.step == 2, st)
        elif not fc:
            fc = gout(DELFIN_MAIN, "rev-parse", "origin/main")
        if 3 in steps:
            pr.say("")
            schritt_merge(pr, a.execute, st)
        if 4 in steps:
            pr.say("")
            schritt_neulesung(pr, a.execute, st, [x for x in a.labels.split(",") if x])
        if 5 in steps:
            pr.say("")
            if a.execute and a.resume_after_rebase:
                sync_nach_rebase(pr, st, fc, not a.no_rebase_on_freeze)
            else:
                schritt_sync(pr, a.execute, st, fc, not a.no_rebase_on_freeze)
        if 6 in steps:
            pr.say("")
            schritt_identitaet(pr, a.execute, st, a.label, a.workers, a.mem, a.identity_sample,
                               a.identity_results, a.identity_label)
        if 7 in steps:
            pr.say("")
            schritt_draft(pr, a.execute, st, fc)
        if 8 in steps:
            pr.say("")
            schritt_harness(pr)
        if 9 in steps:
            pr.say("")
            schritt_ship(pr, a.execute, st, fc)
        if 10 in steps:
            pr.say("")
            schritt_freezebau(pr, st, fc)
    finally:
        for t in _TEMP:
            shutil.rmtree(t, ignore_errors=True)
    pr.say("")
    pr.say(f"ERGEBNIS: {len(pr.sperren)} Sperre(n)" + ("" if not pr.sperren else " -- " + " | ".join(pr.sperren)[:900]))
    if not a.execute:
        p = os.path.join(laufordner(), "trockenlauf_" + dt.datetime.now().strftime("%H%M") + ".txt")
        with open(p, "w", encoding="utf-8") as fh:
            fh.write("\n".join(pr.lines) + "\n")
        print(f"Protokoll: {p}")
    return 1 if pr.sperren else 0


if __name__ == "__main__":
    sys.exit(main())
