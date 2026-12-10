# Freeze-2 evaluation (prepared 09.11.2026)

Chain for the paper numbers from the Freeze-2 build (main c3189ce42, Batch_v2 185 549 systems:
server part manta_freeze2_srv 61 854, cluster part manta_freeze2 123 695). Private; outputs
related to CSD carry _ccdc_ in the name (gitignored).

| Step | Tool | checked |
|---|---|---|
| Canonical frame order | canon_par.sh (+ canon_one.sh) | byte-identical to canon_archive.sh, 5858/5858, 45 s instead of ~18 min |
| Probe | reichweite/rw_probe.py --crystal | 20 dev systems identical to v6/probe_canon_l10a_cod |
| Eye | eye_part.sh (arm_eye.sh + adjustable fan-out/cap, aborts without WEDDELL_ML_COLLAPSE=1) | tested on 20 dev systems |
| Cluster import | justus_batch/RUN_2026_10_manta/server/import_archives.py | (existing, pilot) |
| Union | vereinen.py (disjointness, completeness, status census, symlink archive) | 6000 set split into two halves and united: probe, rows, build log identical |
| Sums | eye_sum.py, k2_arms.py, distinct.py with one arm | eye_sum/k2_arms tested single-armed |
| Part chain | part.sh srv|cl (canonical, probe + eye in parallel, done marker), guard_srv.sh running since 09.11. 22:16 | building blocks individually identical |
| Wrap-up | finish.sh: union + dev check (pool_6000 in the freeze archive) | -- |
| Lockbox | lockbox.sh: only with LOCKBOX_FREIGABE.txt ("LOCKBOX OPEN" + user's wording), seal check, one-time (out/LOCKBOX_GEOEFFNET); stage1, Lockbox 2 (all/random/Northstar), the whole Batch_v2 | refused without release; seal intact 09.11. |
| Competitors | cmp_part.sh RUN_DIR LABEL TIER (link, canonical, probe, eye like MANTA); stage1 comparison in lockbox.sh | calibration sets (145 each, 0 lockbox systems): all three tools done (probe 144/144, eye rc 0) |

Competitors only stage1 (user 09.10.: do not compute stage 2) -> Lockbox 2 has NO competitor numbers
(LOCKBOX2/README assumes s2bNN builds that do not exist; decision with the user).

Lockbox coverage (only ID counting): stage1_v2 21 119 = 7018 server + 14 101 cluster; LOCKBOX2 1000 = 314 + 686.
Finding from the test: the eye delivers no row for ~0.6 % of the ok systems (6000 set: 34 of 5858) --
vereinen.py lists them, they are reported in the paper as "not read by the eye".
