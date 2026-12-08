#!/usr/bin/env python3
"""xtb_zu_archiv.py -- GFN2-xTB-Nachoptimierungen eines Vergleichswerkzeugs (Lauf des xtb-Pakets
justus_batch/RUN_2026_10_xtb, Server-Lauf runs_2026_10_xtb_server/<tool>_s1_<sel>_xtb) -> Archiv im Format des
Zenodo-Datensatzes (12.11.2026).

    python xtb_zu_archiv.py --run RUN_DIR --out NEUER_ORDNER [--partial]

LOCKBOX: auf stage1-Laeufen ERST NACH lockbox.sh (Marker FREEZE2_AUSWERTUNG/out/LOCKBOX_GEOEFFNET); das Skript
prueft den Marker, wenn der Lauf ein stage1-Lauf ist (manifest "archive" endet auf _s1), und bricht sonst ab.
Getestet nur auf Nicht-Lockbox-Daten (test_xtb_zu_archiv.py, Kalibriersatz).

Liest (nur lesen, nichts im Lauf veraendern):
  RUN/manifest.json, RUN/units_index.tsv, RUN/shards/shard_NNNN.txt, RUN/tool_versions.json, RUN/run_meta.json,
  RUN/provenance_server.json (falls da) und aus den FINALEN Shards RUN/out/shard_NNNN.tar NUR die Einheiten-JSONs
  units/<ID>/f<k>_u<u>.json (im tar gelesen, nie ausgepackt).  NICHT gelesen: RUN/out/_part_superseded_*
  (Zwischenstaende, die der finale Shard ersetzt; nur gezaehlt), Logs (*.out.gz, *.traj.gz), logs/, work/, res/.
Rollenlogik und Koordinatenformat = tools/collect_xtb.py des Pakets (dieselbe Regel, dieselben Bytes je Atom).

Schreibt NEUER_ORDNER (darf nicht existieren; Bau in NEUER_ORDNER.part, dann umbenannt):
  archive/<ID>.xyz   je System EINE Mehrframe-xyz: ein Frame je Einheit (Quellframe k x Spin uhf) MIT xtb-Geometrie
                     (Status converged oder unconverged = letzte Geometrie bei Zyklengrenze); Einheiten ohne Geometrie
                     (no_geometry, timeout) haben KEINEN Frame und stehen nur in units.csv.  Kommentarzeile:
                     "<ID> frame<k> <Label des Werkzeugs>|xtb uhf=<u> roles=<r1,r2> E=<Eh|na> conv=<0|1> status=<s>"
                     (frame<k> = Index im Archiv des Werkzeugs = dessen Label frameN; roles = Spinrollen rule/low/high/
                     mid wie collect_xtb.py).  Framereihenfolge KANONISCH: md5 des Atomblocks, Gleichstand nach
                     (k, uhf) -- byte-gleich zur awk-Regel FREEZE2_AUSWERTUNG/canon_one.sh.  Systeme ohne einen
                     einzigen xtb-Frame haben keine Datei (wie leere Bauten der Werkzeuge).
  build_status.json  {ID: ok|partial|fail} (ok = jede Einheit hat eine xtb-Geometrie, fail = keine); Format der
                     build_*.json der Werkzeuge -> paket_bauen.py "status".
  units.csv          refcode;source_frame;uhf;spin_roles;is_rule_spin;n_spin_states;status;converged;energy_Eh;
                     natoms;in_archive -- jede Einheit, auch ohne Geometrie (paket_bauen.py "units_table").
  provenance.json    xtb-Version/Commit/sha256, Protokoll, Auswahl (Ebene, Datei-sha256, Isomerparameter,
                     Spintabellenkopf), sha256 von manifest.json/units_index.tsv/jedem benutzten Shard, Zahl der
                     ignorierten superseded-Teile, Zaehler, sha256 dieses Skripts (paket_bauen.py "json_of").
  SHA256SUMS
Abbruch (nichts geschrieben): fehlende Einheit (ohne --partial), Einheit nicht final, Einheit doppelt mit
anderem Inhalt, Einheit ausserhalb der Shardlisten, Name im tar passt nicht zum JSON, Shardzahl != Manifest,
ID kein Refcode, Kommentar nennt ccdc/csd.
"""
import argparse
import csv
import hashlib
import json
import os
import re
import shutil
import sys
import tarfile

ROLES = ("rule", "low", "high", "mid")
REFCODE = re.compile(r"^[A-Z]{6}(\d{2})?$")
SHARD = re.compile(r"^shard_(\d{4})\.tar$")
MEMBER = re.compile(r"^units/([A-Z]{6}(?:\d{2})?)/f(\d+)_u(\d+)\.json$")
LOCKBOX_MARKER = os.path.expanduser("~/agent_workspace/FREEZE2_AUSWERTUNG/out/LOCKBOX_GEOEFFNET")
CCDC = re.compile(r"ccdc|\bcsd\b", re.I)


class Abbruch(Exception):
    pass


def sha256_datei(p):
    h = hashlib.sha256()
    with open(p, "rb") as fh:
        for b in iter(lambda: fh.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def lies_json(p):
    with open(p) as fh:
        return json.load(fh)


def atomblock(geo):
    """Atomzeilen exakt wie collect_xtb.xyz_text (gleiche Bytes je Atom)."""
    return "".join("%-2s %14.8f %14.8f %14.8f\n" % (s, x, y, z) for s, x, y, z in geo)


def rollen(u, rule, roles):
    """Spinrollen einer Einheit -- Regel aus collect_xtb.py (targets)."""
    rl = roles.get(u, "")
    return (["rule"] if u == rule else []) + (["low", "high"] if rl == "only" else ([rl] if rl in ROLES else []))


def einheiten(run, erlaubt):
    """{(id, k, u): rec} aus den finalen Shards; nur JSON-Mitglieder werden gelesen."""
    out_dir = os.path.join(run, "out")
    alle = sorted(os.listdir(out_dir))
    shards = [f for f in alle if SHARD.match(f)]
    superseded = [f for f in alle if f.startswith("_part_superseded_")]
    fremd = [f for f in alle if f not in shards and f not in superseded]
    if fremd:
        raise Abbruch(f"unbekannte Dateien in {out_dir}: {fremd[:5]}")
    units, shard_sha = {}, {}
    for t in shards:
        p = os.path.join(out_dir, t)
        shard_sha[t] = sha256_datei(p)
        with tarfile.open(p) as tf:
            for m in tf:
                if not m.isfile() or not m.name.endswith(".json"):
                    continue                       # Logs/Trajektorien: nie gelesen
                mm = MEMBER.match(m.name)
                if not mm:
                    raise Abbruch(f"{t}: unerwartetes JSON-Mitglied {m.name}")
                key = (mm.group(1), int(mm.group(2)), int(mm.group(3)))
                rec = json.load(tf.extractfile(m))
                if (rec.get("id"), int(rec.get("frame", -1)), int(rec.get("uhf", -1))) != key:
                    raise Abbruch(f"{t}:{m.name}: Inhalt passt nicht zum Namen")
                if not rec.get("final"):
                    raise Abbruch(f"{t}:{m.name}: nicht final")
                if key not in erlaubt:
                    raise Abbruch(f"{t}:{m.name}: Einheit steht in keiner Shardliste")
                if key in units and units[key] != rec:
                    raise Abbruch(f"{m.name}: doppelt mit verschiedenem Inhalt")
                units[key] = rec
    return units, shard_sha, len(superseded)


def ist_stage1(man):
    return bool(re.search(r"_s1/?$", man.get("archive", "")))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--run", required=True, help="Laufordner (manifest.json, units_index.tsv, shards/, out/)")
    ap.add_argument("--out", required=True, help="neuer Ausgabeordner")
    ap.add_argument("--partial", action="store_true", help="fehlende Einheiten erlauben (als missing gefuehrt)")
    a = ap.parse_args()
    run, ziel = os.path.abspath(a.run), os.path.abspath(a.out)
    man = lies_json(os.path.join(run, "manifest.json"))
    if ist_stage1(man) and not os.path.exists(LOCKBOX_MARKER):
        raise Abbruch(f"stage1-Lauf, Lockbox zu ({LOCKBOX_MARKER} fehlt) -- erst nach lockbox.sh konvertieren")
    if os.path.exists(ziel) or os.path.exists(ziel + ".part"):
        raise Abbruch(f"{ziel} (oder .part) existiert -- nie ueberschreiben")

    with open(os.path.join(run, "units_index.tsv")) as fh:
        index = list(csv.DictReader(fh, delimiter="\t"))
    erwartet = {}
    sd = os.path.join(run, "shards")
    n_shardlisten = 0
    for f in sorted(os.listdir(sd)):
        if re.match(r"^shard_\d{4}\.txt$", f):
            n_shardlisten += 1
            with open(os.path.join(sd, f)) as fh:
                for ln in fh:
                    p = ln.split()
                    if len(p) >= 3:
                        erwartet[(p[0], int(p[1]), int(p[2]))] = f
    if man.get("n_shards") is not None and n_shardlisten != man["n_shards"]:
        raise Abbruch(f"Shardlisten {n_shardlisten} != manifest n_shards {man['n_shards']}")
    units, shard_sha, n_superseded = einheiten(run, erwartet)
    if man.get("n_shards") is not None and len(shard_sha) != man["n_shards"]:
        raise Abbruch(f"finale Shards {len(shard_sha)} != manifest n_shards {man['n_shards']}")
    if man.get("n_units") is not None and len(erwartet) != man["n_units"]:
        raise Abbruch(f"Shardlisten nennen {len(erwartet)} Einheiten, manifest n_units {man['n_units']}")
    fehlend = sorted(set(erwartet) - set(units))
    if fehlend and not a.partial:
        raise Abbruch(f"{len(fehlend)} Einheiten ohne finales JSON, z. B. {fehlend[:3]} (--partial erlaubt das)")

    by_id = {}
    for r in index:
        if not REFCODE.match(r["id"]):
            raise Abbruch(f"ID kein Refcode: {r['id']!r}")
        by_id.setdefault(r["id"], []).append(r)
    idx_keys = set()
    for rid, rows in by_id.items():
        for r in rows:
            for u in [int(x) for x in r["states"].split(",") if x != ""]:
                idx_keys.add((rid, int(r["frame"]), u))
    if idx_keys != set(erwartet):
        raise Abbruch(f"units_index und Shardlisten verschieden ({len(idx_keys ^ set(erwartet))} Einheiten)")

    part = ziel + ".part"
    os.makedirs(os.path.join(part, "archive"))
    try:
        status, zaehler, n_frames, n_dateien, roh = {}, {}, 0, 0, 0
        zeilen = []
        for rid in sorted(by_id):
            bloecke, hat = [], []
            for r in sorted(by_id[rid], key=lambda r: int(r["frame"])):
                k, rule = int(r["frame"]), int(r["rule"])
                states = [int(x) for x in r["states"].split(",") if x != ""]
                roles = dict((int(x.split(":")[0]), x.split(":")[1]) for x in r["roles"].split(",") if x)
                for u in states:
                    rec = units.get((rid, k, u))
                    rl = rollen(u, rule, roles)
                    if rec is None:
                        zeilen.append((rid, k, u, ",".join(rl), int(u == rule), len(states), "missing", "", "",
                                       r["natoms"], 0))
                        hat.append(False)
                        zaehler["missing"] = zaehler.get("missing", 0) + 1
                        continue
                    geo, e = rec.get("geo"), rec.get("energy")
                    st = rec.get("status")
                    zaehler[st] = zaehler.get(st, 0) + 1
                    hat.append(geo is not None)
                    if geo is not None:
                        if len(geo) != int(r["natoms"]):
                            raise Abbruch(f"{rid} f{k} u{u}: {len(geo)} Atome, units_index {r['natoms']}")
                        kom = "%s frame%d %s|xtb uhf=%d roles=%s E=%s conv=%d status=%s" % (
                            rid, k, r["label"], u, ",".join(rl) or "-", "na" if e is None else "%.8f" % e,
                            1 if rec.get("converged") else 0, st)
                        if "\n" in kom or CCDC.search(kom):
                            raise Abbruch(f"{rid} f{k} u{u}: Kommentarzeile ungueltig/nennt ccdc")
                        blk = atomblock(geo)
                        bloecke.append((hashlib.md5(blk.encode()).hexdigest() + "%06d" % (len(bloecke) + 1),
                                        "%d\n%s\n%s" % (len(geo), kom, blk)))
                    zeilen.append((rid, k, u, ",".join(rl), int(u == rule), len(states), st,
                                   int(bool(rec.get("converged"))), "" if e is None else "%.8f" % e, r["natoms"],
                                   int(geo is not None)))
            status[rid] = "ok" if hat and all(hat) else ("partial" if any(hat) else "fail")
            if bloecke:
                txt = "".join(t for _k, t in sorted(bloecke))
                with open(os.path.join(part, "archive", rid + ".xyz"), "w") as fh:
                    fh.write(txt)
                n_frames += len(bloecke)
                n_dateien += 1
                roh += len(txt.encode())
        with open(os.path.join(part, "build_status.json"), "w") as fh:
            json.dump(status, fh, indent=0, sort_keys=True)
        with open(os.path.join(part, "units.csv"), "w") as fh:
            fh.write("refcode;source_frame;uhf;spin_roles;is_rule_spin;n_spin_states;status;converged;energy_Eh;"
                     "natoms;in_archive\n")
            for z in zeilen:
                fh.write(";".join(str(x) for x in z) + "\n")
        tv = lies_json(os.path.join(run, "tool_versions.json")) if os.path.exists(
            os.path.join(run, "tool_versions.json")) else {}
        rm = lies_json(os.path.join(run, "run_meta.json")) if os.path.exists(os.path.join(run, "run_meta.json")) else {}
        ps = lies_json(os.path.join(run, "provenance_server.json")) if os.path.exists(
            os.path.join(run, "provenance_server.json")) else {}
        sel = man.get("selection", "")
        prov = {
            "method": "GFN2-xTB geometry optimisation of the tool's frames, gas phase, every allowed spin state",
            "xtb": {k: tv.get("xtb", {}).get(k) for k in ("version", "commit", "sha256", "build")},
            "protocol": rm.get("protocol"), "timeout_s_per_unit": rm.get("timeout_s"),
            "threads_per_unit": rm.get("threads"),
            "tool": man.get("tool"),
            "frame_selection": {"rule": "server/select_frames.py of the xtb package: per isomer the frames ranked "
                                        "by the structure check's hard findings (no crystal comparison); level "
                                        "cgall = systems of the 1000-system conformer-search comparison subset, "
                                        "every distinct graph-valid frame; top3 = all other systems, best 3 "
                                        "frames per isomer (disjoint system sets)",
                                "level": os.path.basename(sel).split("_")[1] if sel.count("_") >= 2 else None,
                                "selection_file": os.path.basename(sel),
                                "selection_sha256": man.get("selection_sha256"),
                                "isomer_params": man.get("isomer_params"), "spin_mode": man.get("spin_mode"),
                                "none_slots": man.get("none_slots"),
                                "spin_table_header": man.get("spin_table_header")},
            "source": {"manifest_sha256": sha256_datei(os.path.join(run, "manifest.json")),
                       "units_index_sha256": sha256_datei(os.path.join(run, "units_index.tsv")),
                       "shards_sha256": shard_sha,
                       "n_superseded_partial_tars_ignored": n_superseded,
                       "package_commit": ps.get("package_commit"),
                       "xtb_explicit_lock_sha256": ps.get("xtb_explicit_lock_sha256"),
                       "host_cpu": ps.get("cpu_model")},
            "counts": {"n_systems": len(by_id), "n_units": len(erwartet), "n_units_missing": len(fehlend),
                       "unit_status": zaehler, "by_class": {c: sum(1 for v in status.values() if v == c)
                                                            for c in ("ok", "partial", "fail")},
                       "n_structure_files": n_dateien, "n_frames": n_frames, "xyz_bytes": roh},
            "frame_order": "canonical: md5 of the atom block (ties: source frame, then uhf); comment keeps "
                           "frame<k> (index in the tool's archive) and uhf",
            "converter_sha256": sha256_datei(os.path.abspath(__file__)),
        }
        with open(os.path.join(part, "provenance.json"), "w") as fh:
            json.dump(prov, fh, indent=1, sort_keys=True)
        namen = ["build_status.json", "units.csv", "provenance.json"]
        with open(os.path.join(part, "SHA256SUMS"), "w") as fh:
            for n in namen:
                fh.write(f"{sha256_datei(os.path.join(part, n))}  {n}\n")
        os.replace(part, ziel)
    except BaseException:
        shutil.rmtree(part, ignore_errors=True)
        raise
    print(json.dumps({"out": ziel, **prov["counts"]}, sort_keys=True))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Abbruch as e:
        print(f"ABBRUCH: {e}", file=sys.stderr)
        sys.exit(2)
