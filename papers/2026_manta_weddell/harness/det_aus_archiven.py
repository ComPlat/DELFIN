#!/usr/bin/env python
"""DETERMINISMUS AUS VORHANDENEN ARCHIVEN (06.09.2026, Synthese Rang 3).

`_nd_base` (loop.py) entschuldigt einen Sperrterm, wenn das System in
`det_<basislabel>.json` als nichtdeterministisch steht.  Diese Datei gibt es nur fuer 4 von
25 breiten Kandidaten, weil der A/B-Pfad `determinism()` nur fuer den Kandidatenarm ruft.
Dieselbe Messung -- EINE Replik gegen das Archiv, byteweise -- liegt aber laengst auf der
Platte: jeder Champion-OFF-Arm eines anderen Laufs ist eine Replik, SOFERN Bauer-Signatur,
Champion-Flags und DELFIN_*-Umgebung identisch sind.  ⚠️ TMC113229-Lehre (Leser 05.09.): Hash-
Unterschiede zwischen Archiven waren UMGEBUNG (DELFIN_FFFREE_UNION), nicht Rauschen -- darum
ist die Gleichheitsbedingung hart, und Archive OHNE aufgezeichnete Umgebung zaehlen nicht.

Schreibt `det_<label>_off.json` im Format von `determinism()` (n, byte_identical,
nondeterministic_refs, not_compared_refs, deterministic) plus Herkunft (methode, quellarchive,
code_sig).  ⛔ NIE ueberschreiben: existiert die Datei, wird `det_<label>_off_archivvergleich.json`
geschrieben und gesagt, dass `_nd_base` sie NICHT liest.

Gebrauch:  python harness/det_aus_archiven.py <label> [--min-archive 2]
"""
import hashlib, json, sys
from pathlib import Path

RES = Path(__file__).resolve().parent.parent / "results"


def _axis(p):
    try:
        return json.loads(p.read_text())
    except Exception:
        return None


def _env_delfin(ax):
    env = ax.get("env") or {}
    return tuple(sorted((k, str(v)) for k, v in env.items() if k.startswith("DELFIN_")))


def main():
    if len(sys.argv) < 2:
        print(__doc__); return 2
    label = sys.argv[1]
    min_arch = int(sys.argv[sys.argv.index("--min-archive") + 1]) if "--min-archive" in sys.argv else 2
    ax0 = _axis(RES / f"axis_{label}_off.json")
    if not ax0:
        print(f"axis_{label}_off.json fehlt"); return 2
    sig, flags, env = ax0.get("code_sig"), tuple(sorted(ax0.get("config_flags") or [])), _env_delfin(ax0)
    if not sig or not flags:
        print("axis ohne code_sig/config_flags -- unbelegt"); return 2
    if not (ax0.get("env")):
        print(f"⚠️ axis_{label}_off.json hat KEINE Umgebung aufgezeichnet -- Gleichheit nicht pruefbar, UNBELEGT")
        return 3
    quellen = []
    for p in sorted(RES.glob("axis_*_off.json")):
        ax = _axis(p)
        if not ax or not ax.get("env"):
            continue
        if ax.get("code_sig") == sig and tuple(sorted(ax.get("config_flags") or [])) == flags and _env_delfin(ax) == env:
            lab = p.name[len("axis_"):-len(".json")]
            if (RES / f"archive_{lab}").is_dir():
                quellen.append(lab)
    print(f"{label}: code_sig {sig[:8]}, {len(flags)} Flags, {len(env)} DELFIN_-Env-Schluessel -> {len(quellen)} gleiche Archive: {' '.join(quellen)}")
    if len(quellen) < min_arch:
        print("zu wenige Archive -- keine Aussage"); return 3
    hashes = {}
    for lab in quellen:
        for f in (RES / f"archive_{lab}").glob("*.xyz"):
            hashes.setdefault(f.stem, {}).setdefault(hashlib.md5(f.read_bytes()).hexdigest(), []).append(lab)
    verglichen = {rc: h for rc, h in hashes.items() if sum(len(v) for v in h.values()) >= 2}
    nd = sorted(rc for rc, h in verglichen.items() if len(h) >= 2)
    out = {"n": len(verglichen), "byte_identical": len(verglichen) - len(nd), "nondeterministic": len(nd),
           "nondeterministic_refs": nd, "not_compared_refs": [], "deterministic": len(nd) == 0 and len(verglichen) > 0,
           "methode": "archivvergleich", "quellarchive": quellen, "code_sig": sig,
           "detail": {rc: {h: labs for h, labs in verglichen[rc].items()} for rc in nd[:200]}}
    ziel = RES / f"det_{label}_off.json"
    if ziel.exists():
        ziel = RES / f"det_{label}_off_archivvergleich.json"
        print(f"⛔ det_{label}_off.json existiert -- NICHT ueberschrieben; schreibe {ziel.name} (liest _nd_base NICHT)")
    ziel.write_text(json.dumps(out, indent=1))
    print(f"verglichen {out['n']}  identisch {out['byte_identical']}  nichtdeterministisch {len(nd)}: {' '.join(nd[:40])}")
    print(f"-> {ziel.name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
