"""Subprocess probe for tests/test_constructor_funnel.py (not a test itself).

Reads a CONTROL file written from a template head -- ``old``:
define.OLD_TEMPLATE, the head shipped before 23.12.2026; ``shipped``:
define.TEMPLATE -- for every one of the ten
constructor modes, asks the pipeline whether it would take the constructor
funnel, converts one SMILES for real with QUICK, and prints, as JSON, the
decisions and which of the funnel's new modules got imported along the way.
Run in a fresh interpreter so ``sys.modules`` starts clean.

The funnel of the shipped head optimises and refines its frames through ORCA
(xTB OPT, GOAT).  CI runners have no ORCA, a workstation does, so the probe
puts a stand-in ``orca`` first in DELFIN's resolver (DELFIN_ORCA_BINARY) on
every host: it answers each input with the frame it was given and a fixed
energy, and counts its calls.  The builder and the funnel's own code run for
real; only the external program is shadowed.

    python tests/constructor_funnel_old_path_probe.py WORKDIR [old|shipped]
"""

from __future__ import annotations

import json
import os
import sys
from pathlib import Path

NEW_MODULES = ("delfin.workflows.constructor_funnel", "delfin.workflows.selection",
               "delfin.common.auto_builder", "delfin.common.best_version")


_ORCA_STAND_IN = r'''#!{python}
"""Stand-in for ORCA: echoes the input frame, fixed energy, normal end."""
import re, sys
from pathlib import Path
inp = Path(sys.argv[1])
text = inp.read_text()
with open({calls!r}, "a") as log:
    log.write(inp.name + "\n")
xyzfile = re.search(r"\*\s*xyzfile\s+\S+\s+\S+\s+(\S+)", text, re.I)
if xyzfile:
    rows = Path(xyzfile.group(1)).read_text().splitlines()[2:]
    rows = [r for r in rows if r.strip()]
    out = inp.with_name(inp.stem + ".globalminimum.xyz")
else:
    block = text.split("*xyz", 1)[1].splitlines()[1:]
    rows = [r for r in block[:block.index("*")] if r.strip()]
    out = inp.with_suffix(".xyz")
out.write_text(f"{{len(rows)}}\nstand-in\n" + "\n".join(rows) + "\n")
print("FINAL SINGLE POINT ENERGY      -1.000000000000")
print("****ORCA TERMINATED NORMALLY****")
'''


def _install_orca_stand_in(work: Path) -> Path:
    folder = work.resolve() / "orca_stand_in"
    folder.mkdir(parents=True, exist_ok=True)
    calls = folder / "calls.txt"
    calls.write_text("", encoding="utf-8")
    orca = folder / "orca"
    orca.write_text(_ORCA_STAND_IN.format(python=sys.executable, calls=str(calls)),
                    encoding="utf-8")
    orca.chmod(0o755)
    os.environ["DELFIN_ORCA_BINARY"] = str(orca)
    return calls


def _template_control(mode: str, head: str) -> str:
    from delfin import define
    template = define.OLD_TEMPLATE if head == "old" else define.TEMPLATE

    fixed = {"charge": "0", "solvent": "Acetonitrile", "smiles_converter": mode,
             "global_optimizer": "none", "global_opt_method": "xtb", "method": "classic",
             "thdy_smiles_converter": "NORMAL", "thdy_preopt": "none",
             "PAL": "2", "maxcore": "1000", "ESD_modul": "no"}
    out, seen = [], set()
    for line in template.splitlines():
        key = line.split("=", 1)[0].strip() if "=" in line else None
        if key in fixed:
            out.append(f"{key}={fixed[key]}")
            seen.add(key)
        else:
            out.append(line)
    out.extend(f"{k}={v}" for k, v in fixed.items() if k not in seen)
    return "\n".join(out) + "\n"


def main(argv) -> int:
    from delfin.common.control_validator import SMILES_CONVERTER_MODES
    from delfin.config import read_control_file
    from delfin.workflows import pipeline

    work = Path(argv[1])
    head = argv[2] if len(argv) > 2 else "old"
    calls = _install_orca_stand_in(work)
    decisions = {}
    for mode in SMILES_CONVERTER_MODES + ("GUPPY",):
        folder = work / mode
        folder.mkdir(parents=True, exist_ok=True)
        control = folder / "CONTROL.txt"
        control.write_text(_template_control(mode, head), encoding="utf-8")
        config = read_control_file(str(control))
        converter = pipeline._resolve_smiles_converter(config)
        decisions[mode] = {"converter": converter,
                           "funnel": pipeline._wants_constructor_funnel(config, converter)}
    quick = work / "QUICK"
    (quick / "input.txt").write_text("CCO\n", encoding="utf-8")
    config = read_control_file(str(quick / "CONTROL.txt"))
    pipeline.normalize_input_file(config, quick / "CONTROL.txt")
    print(json.dumps({
        "decisions": decisions,
        "quick_start_written": (quick / "start.txt").exists(),
        "imported": [m for m in NEW_MODULES if m in sys.modules],
        "orca_calls": len(calls.read_text(encoding="utf-8").split()),
    }))
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
