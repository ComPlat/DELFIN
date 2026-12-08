#!/usr/bin/env python3
"""faltung_fp_importprobe.py -- EINE Ladereihenfolge in EINEM frischen Interpreter.

Gehoert zu ``faltung_fp_kosten.py``.  Eigene Datei, weil die Frage nur in einem
FRISCHEN Interpreter beantwortbar ist (ein bereits geladenes Modul kann keinen
Ringimport mehr ausloesen) -- und weil an einen Interpreter kein Programmtext
uebergeben werden soll.

Aufruf:  faltung_fp_importprobe.py {rp_zuerst|ac_zuerst|mitgezogen}
"""
from __future__ import annotations

import json
import sys

RP = "delfin.manta._ring_pucker"
AC = "delfin.manta.assemble_complex"


def main() -> int:
    modus = sys.argv[1] if len(sys.argv) > 1 else "rp_zuerst"
    import importlib
    if modus == "mitgezogen":
        vor = set(sys.modules)
        importlib.import_module(RP)
        neu = sorted(m for m in set(sys.modules) - vor if m.startswith("delfin"))
        print(json.dumps({"modus": modus, "delfin_module_nach_ring_pucker": neu},
                         ensure_ascii=False))
        return 0
    erst, dann = (RP, AC) if modus == "rp_zuerst" else (AC, RP)
    importlib.import_module(erst)
    importlib.import_module(dann)
    print(json.dumps({"modus": modus, "erst": erst, "dann": dann, "ok": True},
                     ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
