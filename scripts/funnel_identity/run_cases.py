"""Run the CONTROL route on fixed cases and keep every file it writes.

The identity harness for the constructor funnel: run this once with the DELFIN
of origin/main on PYTHONPATH and once with the branch, then ``diff -r`` the two
output folders.  Identical folders mean the branch builds the same plan, writes
the same start.txt and the same GUPPY/ funnel folder for every case.

What is replaced, identically for both versions, so the run is fast and
deterministic:

* the MANTA build (``build_isomers_isolated``) replays the frames in
  ``<fixture>.xyz`` (made by make_fixtures.py from public textbook complexes);
* every external builder (``external_builders.build_frames``) returns the same
  frames, labelled with the tool;
* ORCA (``guppy_sampling.run_orca``) answers an xTB optimisation with the start
  geometry and a deterministic energy computed from the input text, and a GOAT
  run likewise;
* the single-point screen (``_gfnff_rank``) answers with a deterministic energy;
* the global job manager is unavailable, so every run uses local threads and
  the PAL split is fixed.

Every call to a builder is recorded in calls.json; the log of each case is kept
in run.log.  QUICK and NORMAL run for real (RDKit / Open Babel, seeded).

    PYTHONPATH=<delfin> python -B scripts/funnel_identity/run_cases.py OUT_DIR [CASE ...]
"""

from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import sys
import traceback
from pathlib import Path

HERE = Path(__file__).resolve().parent

MOLECULES = {
    "cisplatin": ("[Pt](Cl)(Cl)([NH3])[NH3]", 0),
    "co_tetraammine_dichloro": ("Cl[Co+3](Cl)([NH3])([NH3])([NH3])[NH3]", 1),
}

OLD_MODES = ("QUICK", "NORMAL", "MANTA", "ARCHITECTOR", "MOLSIMPLIFY", "MACE",
             "RXEMBED", "MOLASSEMBLER", "METALLOGEN", "MECOBI")

#: Funnel variants run with smiles_converter=MANTA: name -> CONTROL overrides.
MANTA_VARIANTS = {
    "template_defaults": {},
    "screen_keep_mults": {"MANTA_SCREEN": "gfn2", "MANTA_SCREEN_KEEP": "5",
                          "MANTA_MULTIPLICITIES": "1 3"},
    "screen_only": {"MANTA_SCREEN": "gfn2", "MANTA_OPT": "none", "MANTA_REFINE": "none"},
    "goat_top2_window": {"MANTA_REFINE": "goat", "MANTA_REFINE_TOPK": "2",
                         "MANTA_ENERGY_WINDOW": "5", "MANTA_SCREEN": "gfn1",
                         "MANTA_SCREEN_KEEP": "6"},
    "legacy_spellings": {"GUPPY": "yes", "smiles_converter": "", "GUPPY_GOAT": "2",
                         "MANTA_SCREEN": "", "MANTA_SCREEN_KEEP": "", "MANTA_OPT": "",
                         "MANTA_REFINE": "", "MANTA_REFINE_TOPK": "",
                         "MANTA_RANK": "gfn1", "MANTA_KEEP": "4", "MANTA_RANK_OPT": "yes"},
    "guppy_alias_no_threshold": {"smiles_converter": "GUPPY", "MANTA_SCREEN_ABOVE": "0"},
    "opt_method_and_multiplicity": {"MANTA_OPT_METHOD": "XTB1",
                                    "MANTA_RANK_MULTIPLICITY": "3",
                                    "MANTA_MULTIPLICITIES": ""},
}

CALLS: list = []


def _fake_energy(text: str, lo: float, span: float) -> float:
    digest = hashlib.md5(text.encode("utf-8")).hexdigest()
    return lo + span * (int(digest[:12], 16) / float(16 ** 12))


def _read_fixture(name: str):
    frames = []
    lines = (HERE / f"{name}.xyz").read_text(encoding="utf-8").splitlines()
    i = 0
    while i < len(lines):
        n = int(lines[i].split()[0])
        label = lines[i + 1].strip()
        rows = lines[i + 2:i + 2 + n]
        frames.append(("\n".join(rows) + "\n", label))
        i += 2 + n
    return frames


def _install_fakes(fixture: str) -> None:
    import delfin.common.manta_build as manta_build
    import delfin.common.external_builders as external_builders
    import delfin.guppy_sampling as sampling
    import delfin.manta._gfnff_rank as ranking

    frames = _read_fixture(fixture)

    def fake_manta(smiles, kwargs, *, timeout=None, env=None):
        CALLS.append({"builder": "manta", "smiles": smiles,
                      "kwargs": {k: kwargs[k] for k in sorted(kwargs)},
                      "timeout": timeout})
        return list(frames), None

    def fake_build_frames(tool, smiles, *, options=None, python=None, timeout=None,
                          workdir=None, environ=None):
        CALLS.append({"builder": str(tool), "smiles": smiles,
                      "options": options, "timeout": timeout})
        out = []
        for i, (body, label) in enumerate(frames[:8], start=1):
            rows = [r for r in body.splitlines() if r.strip()]
            out.append((body, len(rows), f"{tool} {i} {label}"))
        return out, None

    def fake_run_orca(inp, out, working_dir=None, isolate=True, **_kw):
        inp_path = Path(inp)
        text = inp_path.read_text(encoding="utf-8")
        work = Path(working_dir) if working_dir else inp_path.parent
        if "GOAT" in text.splitlines()[0]:
            match = re.search(r"\*xyzfile\s+\S+\s+\S+\s+(\S+)", text)
            src = work / match.group(1)
            body = src.read_text(encoding="utf-8").splitlines()
            (work / "goat.globalminimum.xyz").write_text(
                "\n".join(body) + "\n", encoding="utf-8")
            energy = _fake_energy(text, -101.0, 1.0)
        else:
            rows = text.split("*xyz", 1)[1].splitlines()[1:]
            rows = [r for r in rows if r.strip() and r.strip() != "*"]
            (work / "XTB.xyz").write_text(
                f"{len(rows)}\nfake xtb\n" + "\n".join(rows) + "\n", encoding="utf-8")
            energy = _fake_energy(text, -100.0, 1.0)
        Path(out).write_text(f"FINAL SINGLE POINT ENERGY {energy:.10f}\n", encoding="utf-8")
        return True

    def fake_screen(block, *, charge=0, uhf=0, method="gfn2", solvent="", **_kw):
        return _fake_energy(f"{block}|{charge}|{uhf}|{method}|{solvent}", 0.0, 30.0)

    def no_manager():
        raise RuntimeError("no global manager in the identity harness")

    manta_build.build_isomers_isolated = fake_manta
    external_builders.build_frames = fake_build_frames
    sampling.run_orca = fake_run_orca
    sampling.get_global_manager = no_manager
    ranking.available = lambda *a, **k: True
    ranking.gfnff_energy = fake_screen


def _filled_template(mode: str, charge: int, overrides: dict) -> str:
    from delfin.define import TEMPLATE

    fixed = {"charge": str(charge), "solvent": "Acetonitrile", "smiles_converter": mode,
             "global_optimizer": "none", "global_opt_method": "xtb", "method": "classic",
             "thdy_smiles_converter": "NORMAL", "thdy_preopt": "none",
             "PAL": "2", "maxcore": "1000", "ESD_modul": "no"}
    fixed.update(overrides)
    out = []
    seen = set()
    for line in TEMPLATE.splitlines():
        key = line.split("=", 1)[0].strip() if "=" in line else None
        if key in fixed:
            out.append(f"{key}={fixed[key]}")
            seen.add(key)
        else:
            out.append(line)
    for key, value in fixed.items():
        if key not in seen:
            out.append(f"{key}={value}")
    return "\n".join(out) + "\n"


def run_case(out_root: Path, case: str, fixture: str, mode: str, overrides: dict) -> None:
    from delfin.config import read_control_file
    from delfin.common.manta_settings import apply_construction_env
    from delfin.workflows import pipeline

    smiles, charge = MOLECULES[fixture]
    folder = out_root / case
    folder.mkdir(parents=True, exist_ok=True)
    control = folder / "CONTROL.txt"
    control.write_text(_filled_template(mode, charge, overrides), encoding="utf-8")
    (folder / "input.txt").write_text(smiles + "\n", encoding="utf-8")

    handler = logging.FileHandler(folder / "run.log", mode="w", encoding="utf-8")
    handler.setFormatter(logging.Formatter("%(levelname)s %(name)s %(message)s"))
    root = logging.getLogger()
    root.addHandler(handler)
    root.setLevel(logging.INFO)
    CALLS.clear()
    _install_fakes(fixture)
    try:
        config = read_control_file(str(control))
        apply_construction_env(config)
        pipeline.normalize_input_file(config, control)
        status = "ok"
    except Exception as exc:  # noqa: BLE001 - recorded, compared like any output
        status = f"error: {type(exc).__name__}: {exc}"
        (folder / "error.txt").write_text(traceback.format_exc().splitlines()[-1] + "\n",
                                          encoding="utf-8")
    finally:
        root.removeHandler(handler)
        handler.close()
    (folder / "calls.json").write_text(json.dumps(CALLS, indent=1, default=str) + "\n",
                                       encoding="utf-8")
    print(f"{case}: {status}")


def all_cases():
    for fixture in MOLECULES:
        for mode in OLD_MODES:
            yield f"{fixture}__mode_{mode}", fixture, mode, {}
        for name, overrides in MANTA_VARIANTS.items():
            yield f"{fixture}__manta_{name}", fixture, "MANTA", overrides


def main(argv) -> int:
    os.environ.setdefault("OMP_NUM_THREADS", "1")
    out_root = Path(argv[0]).resolve()
    wanted = set(argv[1:])
    import delfin
    print(f"delfin from {Path(delfin.__file__).resolve().parent}")
    for case, fixture, mode, overrides in all_cases():
        if wanted and case not in wanted:
            continue
        run_case(out_root, case, fixture, mode, overrides)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
