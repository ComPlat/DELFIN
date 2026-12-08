#!/usr/bin/env python
"""Warum landen TMC168221, TMC107915, TMC170471 und TMC001133 auf LEGACY?

BEFUND 27.08.: keiner der vier hat das Metall auf Atomindex 0 -- alle vier sind
LEGACY-Bauten.  Damit ist die meridionale Krankheit, wie der Nutzer sie
angetroffen hat, KEIN FF-freies Problem: die FF-freien Zweige (`PLANAR_MER`,
`KAPPA3_FLEX`) laufen an diesen Systemen gar nicht.

⚠️ DAS WIDERLEGT MEINE EIGENE ZUORDNUNG VON VORHIN.  Ich hatte `planarmer6k` und
   dann `KAPPA3_FLEX` als Kandidaten benannt -- beide sind FF-frei.  Bevor einer
   davon als Fix gelten darf, muss geklaert sein, ob er die Systeme ueberhaupt
   erreicht, und das heisst: WARUM fallen sie auf Legacy?

Der Grund geht in `decompose._bail` -> `_ff_trace_write` und haengt an
DELFIN_FFFREE_ISO_TRACE.  Hier auf eine Datei gelenkt und je System ausgelesen.

Kandidaten, mit dem, was sie bedeuten wuerden:
  CHELATE_EMPTY / nchel=0  -> der FLEXIBLE-Dreizaehner-Zweig fehlt
                              (polya_isomer_count:524, DELFIN_FFFREE_KAPPA3_FLEX
                              Vorgabe AUS).  Dann WAERE KAPPA3_FLEX der Fix --
                              aber ueber einen Wechsel Legacy -> FF-frei, also
                              ein Scope-Schalter, also nur mit UNION.
  LIGAND_TOO_LARGE         -> die Heavy-Atom-Kappe (monocap19 / chelbb6k)
  DENTICITY_GT_3           -> KAPPA4 (TMC001133)
  etwas anderes            -> dann ist keiner der eingereihten Schalter der Fix
"""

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
import sys
import tempfile

sys.path.insert(0, _paper_path("DELFIN_dev"))

POOL = _paper_path("MANTA2/results/pool_6000.txt", workspace=True)
FAELLE = ["TMC168221", "TMC107915", "TMC170471", "TMC001133"]


def main() -> int:
    smi_von = {}
    with open(POOL) as fh:
        for z in fh:
            z = z.strip()
            if not z or z.startswith("#"):
                continue
            t = z.split("|", 1)
            if len(t) == 2:
                smi_von[t[0].strip()] = t[1].strip()

    print("=" * 72)
    print("WARUM LANDEN DIESE VIER AUF LEGACY?")
    print("=" * 72)
    for rc in FAELLE:
        smi = smi_von.get(rc)
        if smi is None:
            print("  %-8s nicht im Pool" % rc)
            continue
        spur = tempfile.NamedTemporaryFile(prefix="dec_%s_" % rc, suffix=".log",
                                           delete=False)
        spur.close()
        os.environ["DELFIN_FFFREE_ISO_TRACE"] = spur.name
        for name in list(sys.modules):
            if "delfin" in name:
                del sys.modules[name]
        try:
            from delfin.manta import decompose as DEC
            d = DEC.decompose(smi)
        except Exception as exc:
            print("  %-8s decompose wirft: %s" % (rc, type(exc).__name__))
            continue
        gruende = []
        try:
            with open(spur.name) as fh:
                for z in fh:
                    if "DECOMPOSE_" in z:
                        gruende.append(z.split("DECOMPOSE_", 1)[1].strip())
        except Exception:
            pass
        if d is not None:
            zaehn = sorted(lg.get("denticity", 0) for lg in (d.get("ligands") or []))
            print("  %-8s decompose LIEFERT d   cn=%s geom=%s  Zaehnigkeiten %s"
                  % (rc, d.get("cn"), d.get("geometry"), zaehn))
            print("           -> es ist NICHT decompose, das es auf Legacy schickt")
        else:
            print("  %-8s decompose -> None    Grund: %s"
                  % (rc, gruende[0] if gruende else "(keine Spur)"))
        try:
            os.unlink(spur.name)
        except Exception:
            pass
    print()
    print("=" * 72)
    print("LESART")
    print("=" * 72)
    print("  CHELATE_EMPTY / nchel=0 -> der FLEXIBLE-Dreizaehner-Zweig fehlt")
    print("     (polya_isomer_count:524, DELFIN_FFFREE_KAPPA3_FLEX Vorgabe AUS).")
    print("     Dann WAERE KAPPA3_FLEX der Fix -- aber ueber einen Wechsel")
    print("     Legacy -> FF-frei, also ein SCOPE-Schalter, also nur mit UNION.")
    print("  LIGAND_TOO_LARGE -> die Heavy-Atom-Kappe (monocap19 / chelbb6k)")
    print("  DENTICITY_GT_3   -> KAPPA4 (das ist TMC001133)")
    print("  liefert d        -> dann schickt NICHT decompose es auf Legacy,")
    print("                      sondern eine spaetere Stufe (Selbstgate?).")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
