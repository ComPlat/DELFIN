"""mc_one_v3b.py INPUT_JSON OUT_XYZ (abgeleitet von mc_one.py / mc_one_v3.py) -- ein System durch MeCoBi v0.1.1 (1e6b047e) wie ausgeliefert, CLI-Verhalten.

Eingabe: eine Zeile aus mc_convert.py (Metall, Oxidationsstufe, Ligand-SMILES, Donoratome aus unserem Graphen).
Aufruf je Geometrie genau wie cli.py "mecobi build --all-isomers" (relax=True, xtb_bin, formats=("xyz",), alle
anderen build_complex-Argumente auf ihrer Vorgabe: xtb_timeout_s=600 je Struktur, Isomer-Kappe 64, MCHammer,
GFN-FF -> GFN2, Waechter wie ausgeliefert, Spin LOW = Vorgabe des Modells).  Die Donoratome gehen als dokumentierte
Notation "[geometry|]ligIdx(donorAtoms);..." hinein (keine Plaetze).
Abweichung vom CSV-Weg (begruendet): inputs.parse_csv verwirft Liganden, die wie Gegenionen aussehen (BF4-, OTf-,
ClO4-, PF6-, ...), auch wenn unser Graph sie an das Metall bindet, und verschiebt dann die ligIdx der Notation.
Daher wird der Complex hier wie inputs._row_to_complex gebaut (inputs._make_ligand je Ligand), nur ohne dieses
Verwerfen; gezaehlt in "counterion_kept".
Geometrien: MeCoBis eigene KZ (Plaetze nach Hapto-Zusammenfassung, perception mit den gepinnten Donoren) ->
geometry.geometries_for_cn(KZ), JEDE angebotene Geometrie ein eigener Bau (KZ2 linear/bent, KZ4 SP/T, KZ5 TBP/SPY,
KZ8 SAPR/DD).  Zwei eta-Kappen: build_complex erzwingt selbst linear/gewinkeltes Metallocen -> ein Bau ohne Vorgabe.
KZ ausserhalb 2..9 -> not_expressible.
Ausgabe: alle Frames in EINE Mehrfach-XYZ, Kommentar
  "RID frameK geom=<g> iso=<label> xtb=<gfn2|gfn2_dissoc|gfnff|timeout|failed|skipped> conn=<ok|changed> E=<Eh|na> tool=mecobi".
Druckt eine JSON-Statuszeile.  Das Zeitlimit setzt der Aufrufer (mc_wrap.sh).
Ebene B (Nachtrag 3, 13.11.2026): MECOBI_RELAX=0 ruft build_complex mit relax=False, sonst alles gleich (Donoren,
alle Isomere, jede Geometrie, Waechter vor xtb wie ausgeliefert); Kommentar dann xtb=off, Statuszeile mit "relax": false.
Ohne die Variable (oder MECOBI_RELAX=1) ist der Pfad byte-gleich zu Ebene A.

v3 (15.11.2026, Nutzer: "jedes Tool muss das fuer seine Konstruktion beste SMILES-Input bekommen"), sonst unveraendert:
* Rueckfall Vorgabe-Isomer: liefert build_complex(all_isomers=True) fuer eine Geometrie KEINE Struktur (v0.1.1 bei
  dreizaehnigen Liganden, 374 stage1-Systeme leer; dieselbe Eingabe mit all_isomers=False baut, KONKURRENZ_FAIRNESS_
  2026_11_15/eingabe_pruefung/mc_empty_results.jsonl), wird fuer DIESE Geometrie MeCoBis Vorgabeaufruf
  (all_isomers=False, sonst identisch; CLI ohne --all-isomers) gebaut.  Statuszeile: "fallback_default_isomer":
  [Geometrien]; Kommentar dann "iso=<label>" wie MeCoBi es setzt plus "fallback=default_isomer".
* Eingabe nach Regel R1 (mc_convert_v3.py); Statuszeile "input": batch_v2 | original:fixed | original:api.
* Statuszeile mit Versionen: mecobi (Paketversion), mecobi_commit, wrapper.

v3b (15.11.2026, Nutzer: "Einheit = ein Werkzeugaufruf"), sonst byte-gleich zu v3 im Ergebnis je Geometrie:
* Jede Geometrie (= ein MeCoBi-Aufruf build_complex, samt Rueckfall) laeuft in einem eigenen Kindprozess mit eigener
  Prozessgruppe (xtb-Kinder sterben mit) und bekommt einen gleichen Anteil an der Restzeit -- dieselbe Regel wie
  mas_one_v3.py (KONKURRENZ_MOLASSEMBLER/runner/fix_v3/MERGE_HINWEIS.txt "Zeitanteil-Regel"): deadline = t0 +
  MC_WALL_S - 60 s (MC_WALL_S = Zeitlimit des Aufrufers, 21 600 s), share = (deadline - jetzt) / (Zahl der noch
  offenen Geometrien), unmittelbar vor dem Start; ueber dem Anteil -> SIGKILL an die Gruppe, geom_errors "time share
  of N s exceeded"; fertige Geometrien zaehlen.  SIGTERM des Aufrufers: fertige Geometrien werden geschrieben, status
  timeout, "partial": true.  Zaehler geoms_time_share_exceeded.
* Reihenfolge: MeCoBis eigene Vorgabegeometrie (geometry.propose_geometry wie in pipeline.build_complex) zuerst, dann
  der Rest des Registers; Statuszeile "geometry_order".  Die Frames einer Geometrie sind dieselben wie in v3, nur die
  Reihenfolge der Geometrien in der Datei kann anders sein.
"""
import json
import os
import shutil
import signal
import sys
import tempfile
import time
from importlib import metadata

from mecobi import geometry, inputs, pipeline, spin
from mecobi.model import Complex, Metal

XTB = os.path.join(os.path.dirname(sys.executable), "xtb")
RELAX = os.environ.get("MECOBI_RELAX", "1") != "0"
MECOBI_COMMIT = "1e6b047ec3dbb5c826c277ce77f0ef11777098f4"  # tag v0.1.1, env ../env (editable install of ../src)


def make_complex(rec, iso_spec):
    ligs = [inputs._make_ligand(s) for s in rec["ligands"]]
    return Complex(metal=Metal(inputs._resolve_symbol(rec["metal"]), int(rec["ox"])), ligands=ligs,
                   name=rec["rid"], isomer_spec=iso_spec)


def xtb_state(r):
    if not RELAX:
        return "off"
    w = " ".join(r.warnings)
    if "f-block element" in w:
        return "skipped"
    if r.total_energy is not None:
        return "gfn2"
    if "time limit" in w:
        return "timeout"
    if "kept the GFN-FF pre-relaxed" in w:
        return "gfnff"
    if "kept the assembled" in w or "relaxation failed" in w:
        return "failed"
    if "dissociated" in w:
        return "gfn2_dissoc"
    return "gfn2_noE"


WALL_S = float(os.environ.get("MC_WALL_S", "21600"))  # the caller's per-system wall limit (mecobi_wrap_v3b.sh sets it)
WALL_MARGIN_S = 60.0  # the geometries stop this long before it, so that the finished ones are written
_CHILD = {}


class Mc3bTimeout(Exception):
    pass


def mc3b_on_term(signum, _frame):
    """SIGTERM from the caller's wall limit: stop the running geometry (its whole process group, xtb included)."""
    pid = _CHILD.get("pid")
    if pid:
        try:
            os.killpg(pid, signal.SIGKILL)
        except ProcessLookupError:
            pass
    raise Mc3bTimeout()


def mc3b_one_geometry(rec, g, base, tmp_root):
    """In a forked child (own process group): one MeCoBi call for geometry g exactly as mc_one_v3.py (all isomers,
    fallback to the default-isomer call when empty) -> base.json (written whole, then renamed)."""
    rid = rec["rid"]
    spec = (f"{g}|" if g else "") + rec["notation"]
    gname = g or "auto_metallocene"
    td = tempfile.mkdtemp(prefix=f"mc_{rid}_", dir=tmp_root)
    out = {"geom": gname}
    try:
        results = pipeline.build_complex(make_complex(rec, spec), td, all_isomers=True, relax=RELAX, xtb_bin=XTB,
                                         formats=("xyz",))
        tag = ""
        if not results:  # v3: MeCoBi's default isomer call for this geometry (CLI without --all-isomers)
            shutil.rmtree(td, ignore_errors=True)
            td = tempfile.mkdtemp(prefix=f"mc_{rid}_", dir=tmp_root)
            results = pipeline.build_complex(make_complex(rec, spec), td, all_isomers=False, relax=RELAX,
                                             xtb_bin=XTB, formats=("xyz",))
            out["fallback"] = True
            tag = " fallback=default_isomer"
        frames = []
        for r in results:
            lines = open(r.xyz_path).read().splitlines()
            n = int(lines[0])
            e = f"{r.total_energy:.8f}" if r.total_energy is not None else "na"
            label = (r.isomer_label or "default").replace(" ", "_")
            frames.append((f"geom={gname} iso={label} xtb={xtb_state(r)} "
                           f"conn={'ok' if r.connectivity_ok else 'changed'} E={e}{tag}", lines[2:2 + n]))
        out.update(n=len(results), frames=frames)
    except Exception as e:  # noqa: BLE001 -- jede gescheiterte Geometrie ist ein Ergebnis
        out["error"] = f"{type(e).__name__}: {str(e)[:200]}"
    finally:
        shutil.rmtree(td, ignore_errors=True)
    with open(base + ".json.part", "w") as fh:
        json.dump(out, fh)
    os.replace(base + ".json.part", base + ".json")


def mc3b_default_first(probe, geoms):
    """MeCoBi's own default geometry for this complex (pipeline: geometry.propose_geometry) first, then the rest of
    its register in register order."""
    try:
        d = geometry.propose_geometry(
            probe.coordination_number,
            spin.d_count_or_none(probe.metal.symbol, probe.metal.oxidation_state),
            denticities=[l.denticity for l in probe.ligands],
            lone_pair=spin.has_stereo_active_lone_pair(probe.metal.symbol, probe.metal.oxidation_state)).value
    except Exception:  # noqa: BLE001
        return geoms
    return ([d] + [g for g in geoms if g != d]) if d in geoms else geoms


def main():
    rec = json.loads(open(sys.argv[1]).read())
    out = sys.argv[2]
    rid = rec["rid"]
    t0 = time.time()
    res = {"rid": rid, "status": "fail"}
    if not RELAX:
        res["relax"] = False
    res.update(wrapper="mc_one_v3b", mecobi=metadata.version("mecobi"), mecobi_commit=MECOBI_COMMIT,
               input=rec.get("input", "batch_v2"))
    fallback, timed_out = [], False
    frames, per_geom, errs, n_share = [], {}, {}, 0
    signal.signal(signal.SIGTERM, mc3b_on_term)
    try:
        n_counter = sum(1 for s in rec["ligands"] if inputs.is_counterion(s))
        probe = make_complex(rec, rec["notation"])
        for i, d in enumerate(rec["donors"]):
            probe.ligands[i].donor_override = list(d)
        pipeline.resolve_perception(probe)
        cn = probe.coordination_number
        caps = sum(1 for l in probe.ligands for s in (l.pi_sites or []) if len(s) >= 3)
        charge_ok = probe.total_charge == rec["total_charge"]
        res.update(cn_mecobi=cn, caps=caps, counterion_kept=n_counter, charge_match=charge_ok)
        if caps == 2:
            geoms = [None]
        else:
            try:
                geoms = mc3b_default_first(probe, [g.value for g in geometry.geometries_for_cn(cn)])
            except geometry.DenticityMismatchError as e:
                res.update(status="not_expressible", reason=f"cn_{cn}_unsupported", error=str(e)[:200])
                res["time_s"] = round(time.time() - t0, 2)
                print(json.dumps(res), flush=True)
                return
        res["geometry_order"] = [g or "auto_metallocene" for g in geoms]
        tmp_root = os.environ.get("MC_TMP") or None
        deadline = t0 + WALL_S - WALL_MARGIN_S
        for idx, g in enumerate(geoms):
            gname = g or "auto_metallocene"
            base = f"{out}.geom{idx}"
            share = (deadline - time.time()) / (len(geoms) - idx)  # equal share of what is left, unused carries over
            ts = time.time()
            pid = os.fork()
            if pid == 0:  # child: one MeCoBi call in its own process group (xtb children die with it)
                os.setpgid(0, 0)
                signal.signal(signal.SIGTERM, signal.SIG_DFL)
                try:
                    mc3b_one_geometry(rec, g, base, tmp_root)
                finally:
                    os._exit(0)
            _CHILD["pid"] = pid
            how = None
            while True:
                done_pid, _ = os.waitpid(pid, os.WNOHANG)
                if done_pid:
                    break
                if time.time() > ts + share:
                    try:
                        os.killpg(pid, signal.SIGKILL)
                    except ProcessLookupError:
                        pass
                    os.waitpid(pid, 0)
                    how = "time_share"
                    break
                time.sleep(0.2)
            _CHILD.pop("pid", None)
            try:
                r = json.load(open(base + ".json"))
            except Exception:  # noqa: BLE001
                r = {"error": f"time share of {share:.0f} s exceeded" if how == "time_share"
                     else "geometry process ended without result"}
            if how == "time_share":
                n_share += 1
            if "error" in r:
                errs[gname] = r["error"]
            else:
                per_geom[gname] = r["n"]
                if r.get("fallback"):
                    fallback.append(gname)
                frames.extend(r["frames"])
    except Mc3bTimeout:
        timed_out = True
    except Exception as e:  # noqa: BLE001
        res.update(status="fail", error=f"{type(e).__name__}: {str(e)[:300]}")
    signal.signal(signal.SIGTERM, signal.SIG_DFL)
    d = os.path.dirname(os.path.abspath(out))
    for f in os.listdir(d):
        if f.startswith(os.path.basename(out) + ".geom"):
            os.remove(os.path.join(d, f))
    if "cn_mecobi" in res and res.get("status") != "not_expressible":
        res.update(geoms=per_geom, geom_errors=errs, geoms_time_share_exceeded=n_share)
        if fallback:
            res["fallback_default_isomer"] = fallback
        if frames:
            with open(out + ".part", "w") as fh:
                for k, (label, atoms) in enumerate(frames):
                    fh.write(f"{len(atoms)}\n{rid} frame{k} {label} tool=mecobi\n" + "\n".join(atoms) + "\n")
            os.replace(out + ".part", out)
            res.update(status="timeout" if timed_out else "ok", n_frames=len(frames))
            if timed_out:
                res["partial"] = True
        elif timed_out or (errs and n_share == len(errs)):
            res.update(status="timeout", n_frames=0)
        else:
            res.update(status="empty" if not errs else "fail",
                       error="; ".join(f"{k}: {v}" for k, v in errs.items())[:400])
    elif timed_out:
        res.update(status="timeout", n_frames=0)
    res["time_s"] = round(time.time() - t0, 2)
    print(json.dumps(res), flush=True)


if __name__ == "__main__":
    main()
