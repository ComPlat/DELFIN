# Weddell evaluation tools (`delfin/weddell/tools/eval/`)

Scripts that evaluate eye / probe output across arms of systems. Every one was
ported from a private analysis workspace; all of its inputs are now arguments
or environment variables -- no hard-coded home paths.

Shared environment variables:

| Variable | Meaning |
|---|---|
| `WEDDELL_POOL_FILE` | `<id>|<SMILES>` pool file (parity gate scripts, geom_audit `--pool` default) |
| `WEDDELL_EVAL_RESULTS_DIR` | results root holding `archive_<LABEL>/<rid>.xyz` folders (distinkt) |
| `WEDDELL_EVAL_TOOLS_DIR` | folder holding `parity_compare.py` (parity gate scripts; default: alongside the script) |
| `WEDDELL_PROBE_DIR` | optional: another `rw_probe` copy for geom_audit (default: the bundled `rw_probe.py`) |
| `WEDDELL_CRYSTAL_DIR` | reference crystals `<id>.xyz` (rw_probe `--crystal`/`--floor`, geom_audit crystal and arm modes); not shipped |
| `WEDDELL_CRYSTAL_SUBDIRS` | optional comma-separated sub-folders of the crystal folder, searched in order before it |
| `WEDDELL_EXCLUDE_IDS` | comma-separated held-out id files for geom_audit |
| `WEDDELL_EYE_DETECTORS_DIR` | optional eye `detectors` folder for distinkt's `--selftest` cross-check |

Scripts (all print aggregates only; no crystal coordinate is ever written):

- `eye_sum.py LABEL=rows.json [...]` -- aggregate frames / hard / broken /
  valid / manifold-clean / crystal-isomer columns of several revalidated arms
  on their common systems, paired lost/gained vs the first arm.
- `k2_arms.py LABEL=probe.jsonl [...] [--metals Fe,Co,...]` -- M-L arms
  against the paired crystal floor K2; share of systems reaching K2 at
  0.03/0.05/0.08/0.10 A, per-metal breakdown, paired better/worse.
- `lost_sys.py REF=rows_a.json ARM=rows_b.json` -- which systems lose / gain
  a valid frame or the crystal isomer between two arms.
- `subset.py EXCLUDE_IDS IN OUT` -- drop listed systems from a probe `.jsonl`
  (key `rid`) or an eye rows `.json` (key `refcode`).
- `canon_archive.sh SRC_DIR DST_DIR` -- copy of an archive with every
  system's frames in a canonical (md5-of-atom-block sorted) order, so ranked
  and unranked arms are compared on the same frame order.
- `geom_audit.py crystal|table|arm|one --pool ... --out ...` -- crystal-
  calibrated local-geometry audit of every frame (independent of the eye;
  chemistry from the SMILES graph).  Uses the bundled `rw_probe`
  (`WEDDELL_PROBE_DIR` substitutes another copy).
- `rw_probe.py OUT.jsonl ARCHIVE_DIR POOL [--crystal|--floor] [--ids F] [--workers N]` -- per-frame
  defect classes against the SMILES graph (VF2 mapping, WL donor classes); with `--crystal`/`--floor`
  the M-D deviations from the system's own crystal.  Also the helper library of geom_audit.
- `geom_report.py --dir ... --arms a,b --pair a,b [--ref ...]` -- aggregates
  of geom_audit arm files; 20-worst lists go to `--worst DIR`.
- `parity_gate.sh HASH IDS ARCH WORK PAR [VAR=VALUE ...]` -- fresh clone of
  `HASH` (`DELFIN_REPO`, default this package's repo), clean venv
  (`DELFIN_PY`, default python3.12), `pip install .`, public CLI on every id
  (SMILES from `WEDDELL_POOL_FILE`), then `parity_compare.py` against `ARCH`.
- `parity_cli_env.sh IDS ARCH WORK PAR PYBIN SRC [VAR=VALUE ...]` -- the
  public CLI (`python -m delfin.cli_manta`) from source tree `SRC` under
  interpreter `PYBIN` without installing; separates library versions from the
  entry path.
- `parity_compare.py OUT ARCH IDS` -- compare public-CLI builds with harness
  archives byte-exact after token join; prints one line per system plus a
  `SUMMARY` counter.
- `distinkt.py --thr T [--workers N] [--json OUT] REF=ARCH,ROWS.json,PROBE.jsonl ARM=...`
  -- distinct-frame (near-duplicate-clustered) counting per arm; landing-rule
  points 2 and 4 on distinct frames.  `--selftest` runs the Kabsch/Hungarian
  permutation-RMSD checks, optionally against the eye's own
  `csd_rmsd_best_isomer` (point `WEDDELL_EYE_DETECTORS_DIR` at it).

No crystal data ships with these scripts.  Pointed at CSD crystals (`WEDDELL_CRYSTAL_DIR`), the
crystal-dependent outputs (geom_audit crystal units and tables, rw_probe `--crystal`/`--floor`) are
CSD-derived: keep them outside the repository under `*_ccdc_*` names, which the licence guard refuses.
