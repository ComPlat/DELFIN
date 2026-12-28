# EXISTING — prior art for the OPI adapter output-contract wave

Scope files: `delfin/tools/adapters/orca_goat_opi.py`,
`delfin/tools/adapters/orca_mlip_opt_opi.py`,
`delfin/tools/adapters/orca_sp_opi.py`.

| part of the task | state | existing definition (file:line) and purpose |
|---|---|---|
| GOAT temperature from CONFTEMP | PARTIAL | `orca_goat_opi.py:372 read_goat_output` hard-codes 298.15 at :407; `orca_goat_opi.py:257 read_goat_ensemble` takes `temperature_k` but never reads it; `_boltzmann_weights` (:241) is the live weight formula. An ORCA `%block` reader already exists: `delfin/common/orca_input.py:208 parse_job` + `:745 block_value` ("The value ORCA reads for `%name key`"). Reused: no second input parser. |
| GOAT geometry/ensemble on StepResult | MISSING | `orca_goat_opi.py:517-519` declares `produces_geometry=True`, `produces=("geometry","ensemble")` but `execute` (:571) passes no `geometry=` / `artifacts=`. Pattern reused: `delfin/tools/adapters/crest.py:127` (`artifacts["ensemble"]` + `geometry=best_xyz`). |
| MLIP opt convergence gate | PARTIAL | `orca_mlip_opt_opi.py:410` `done = ok and terminated_normally`; `read_mlip_opt` (:263) already computes `geom_converged = "THE OPTIMIZATION HAS CONVERGED" in out_text`. Pattern reused: `delfin/tools/orca_opt_opi.py:1144-1147` (FAILED + `ErrorKind.CONVERGENCE` when `opt_converged is False`). |
| MLIP opt geometry on StepResult | MISSING | `orca_mlip_opt_opi.py:330-332` declares `produces_geometry=True`, `produces=("qc_output","geometry")`; `execute` (:418) sets only `data["geometry"]` (a str). Pattern reused: `delfin/tools/orca_opt_opi.py:1179` (`geometry=geometry_out`). |
| SP OPI gbw artifact | MISSING | `orca_sp_opi.py:442` declares `produces=("gbw","qc_output","property_json")`, `execute` (:513) passes no `artifacts=`. Existing collector to reuse: `delfin/tools/opi_chain.py:265 collect_artifacts` (returns `{"gbw": …}`) and classic `delfin/tools/adapters/orca.py:462-466`. |
| capability tag `gbw` -> `moread` wiring | EXISTS | `delfin/tools/_wiring.py:46-53 DEFAULT_RULES` injects `moread` when `gbw` is in `current_artifacts`; `delfin/tools/pipeline.py:1721` feeds `_result_artifacts` (:165) into it. |
| geometry propagation in pipeline | EXISTS | `delfin/tools/pipeline.py:1718-1721` advances `current_geom` only from `result.geometry`. |
| non-converged optimisation status | EXISTS | `StepStatus.FAILED` + `ErrorKind.CONVERGENCE` (delfin/tools/_types.py:28, 37; used by orca_opt_opi.py:1144). No new status added. |
| `property_json` artifact | MISSING repo-wide | declared in several `produces` tuples, never populated anywhere (`git grep '"property_json"' delfin` shows declarations only). For SP the file `<base>.property.json` is populated if present. |
