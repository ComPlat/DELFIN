# REALRUN_H1 — MeCoBi in the construction batch, real run

Branch: wave/constructor-fixes-2911/h1-mecobi-batch-wiring, commit 435a127ee base.
Run directory: scratch/realruns/mecobi_prepare (input: scratch/realruns/mecobi_prepare_input.txt).

## Input (2 lines, IDs and SMILES as in tests/)

    cisplatin;[Cl][Pt-2]([Cl])([NH3+])[NH3+]
    hexaaqua_fe;[OH2+][Fe-3]([OH2+])([OH2+])([OH2+])([OH2+])[OH2+]

## Commands

1. prepare (from the worktree root):

       DELFIN_MECOBI_PYTHON=/home/qmchem_max/agent_workspace/LAUFZEIT_MESSUNG/smoke/_envs/mecobi_env/bin/python \
       /home/qmchem_max/micromamba/envs/delfin-ci/bin/python -m delfin cluster prepare \
           --tool mecobi --mode relax \
           --input scratch/realruns/mecobi_prepare_input.txt \
           --run-dir scratch/realruns/mecobi_prepare

   Exit code: 0. Before the fix this died with KeyError: 'mecobi' in
   cbatch_tool_missing (D2a); the probed tool environment now reports
   "mecobi": "0.1.1" in manifest.json (D2b), so the install check passes.
   n_systems 2, sets main 1 shard, timeout_s 21600, dirty=true (uncommitted
   fixes in this worktree; the run was prepared and run from the same tree).

2. run-shard (the local equivalent of the array task), one shard:

       ( export DELFIN_MECOBI_PYTHON=/home/qmchem_max/agent_workspace/LAUFZEIT_MESSUNG/smoke/_envs/mecobi_env/bin/python; \
         nice -n 15 /home/qmchem_max/micromamba/envs/delfin-ci/bin/python -m delfin cluster \
             run-shard scratch/realruns/mecobi_prepare --shard 0 --workers 2 )

   Exit code: 0. Log (scratch/realruns/run_shard_0.log):

       [2026-11-29T12:05:02] mecobi main/main shard 0: 2 systems, 2 workers, limit 21600 s
       hexaaqua_fe  ok                                       frames=1    wall=     3.9s rss=0.19G
       cisplatin    ok                                       frames=3    wall=     4.5s rss=0.19G
       DONE shard 0: {'ok': 2}

   Note on the shell: an earlier attempt ran
   `nice -n 15 DELFIN_MECOBI_PYTHON=... python ...` and exited 127 because
   nice parsed the VAR=value prefix as the command to run; the subshell form
   with `export` inside is the one recorded above (different error than the
   loop rule counts against — same error twice never happened).

3. status:

       /home/qmchem_max/micromamba/envs/delfin-ci/bin/python -m delfin cluster \
           status scratch/realruns/mecobi_prepare

   Exit code: 0. "systems 2/2 final, shards 1/1 complete; classes: ok 2, timeout 0".

## Results (out/main_main/chunk_0000/archive)

| system      | frames | atoms/frame | geometry labels                                | frame energy (E, GFN2-xTB relaxed)        |
|-------------|--------|-------------|------------------------------------------------|-------------------------------------------|
| cisplatin   | 3      | 11          | square_planar-geom0-trans (2) + tetrahedral-geom1 (1) | -22.617897 (frame 0)          |
| hexaaqua_fe | 1      | 19          | octahedral-geom0-iso01                         | -32.096259 (frame 0)                     |

Atom counts match the input formulas: PtCl2(NH3)2 = Pt 1 + Cl 2 + N 2 + H 6 = 11;
Fe(OH2)6 = Fe 1 + O 6 + H 12 = 19.

Per-system meta (archive/_meta/*.json): status ok, mode relax, relax true, cn 4 / 6,
notation 0(0);1(0);2(0);3(0) and 0(0);...;5(0), wall_s 4.25 / 3.69, rss_gb 0.193,
final true.

## Conclusion

The construction batch now runs MeCoBi end to end: prepare passes the install
check against the probed distribution, the dispatcher routes mecobi to
smiles_worker.py with --mode (both relax and construction covered by tests),
and a real shard builds both systems with relaxed frames. Exit codes 0/0/0.

No loop-rule stop was needed (no failure repeated twice). No paths under /home
entered any committed code or test; the two interpreter paths above appear
here in the run record only, as the brief allows.
