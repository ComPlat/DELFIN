# Freeze-2-Auswertung (vorbereitet 09.11.2026)

Kette fuer die Paper-Zahlen aus dem Freeze-2-Bau (main c3189ce42, Batch_v2 185 549 Systeme:
Server-Teil manta_freeze2_srv 61 854, Cluster-Teil manta_freeze2 123 695). Privat; Ausgaben mit
CSD-Bezug tragen _ccdc_ im Namen (gitignored).

| Schritt | Werkzeug | geprueft |
|---|---|---|
| Kanonische Frame-Reihenfolge | canon_par.sh (+ canon_one.sh) | byte-gleich zu canon_archive.sh, 5858/5858, 45 s statt ~18 min |
| Probe | reichweite/rw_probe.py --crystal | 20 Dev-Systeme identisch zu v6/probe_canon_l10a_cod |
| Auge | eye_teil.sh (arm_eye.sh + Fan-out/Deckel einstellbar, bricht ohne WEDDELL_ML_COLLAPSE=1 ab) | Test auf 20 Dev-Systemen |
| Cluster-Import | justus_batch/RUN_2026_10_manta/server/import_archives.py | (bestehend, Pilot) |
| Vereinigung | vereinen.py (Disjunktheit, Vollstaendigkeit, Status-Zensus, Symlink-Archiv) | 6000er in zwei Haelften geteilt und vereint: Probe, Zeilen, Bauprotokoll identisch |
| Summen | eye_sum.py, k2_arms.py, distinkt.py mit einem Arm | eye_sum/k2_arms einarmig getestet |
| Teil-Kette | teil.sh srv|cl (Kanon, Probe + Auge parallel, Fertigmarke), waechter_srv.sh laeuft seit 09.11. 22:16 | Bausteine einzeln gleich |
| Abschluss | abschluss.sh: vereinen + Dev-Pruefung (pool_6000 im Freeze-Archiv) | -- |
| Lockbox | lockbox.sh: nur mit LOCKBOX_FREIGABE.txt ("LOCKBOX OEFFNEN" + Wortlaut Nutzer), Siegelpruefung, einmalig (out/LOCKBOX_GEOEFFNET); stage1, Lockbox 2 (alle/Zufall/Nordstern), ganze Batch_v2 | verweigert ohne Freigabe; Siegel 09.11. intakt |
| Konkurrenten | cmp_teil.sh RUN_DIR LABEL TIER (verlinken, Kanon, Probe, Auge wie MANTA); Vergleich stage1 in lockbox.sh | Kalibriersaetze (je 145, 0 Lockbox-Systeme): alle drei Werkzeuge durch (Probe 144/144, Auge rc 0) |

Konkurrenten nur stage1 (Nutzer 09.10.: Stufe 2 nicht rechnen) -> Lockbox 2 hat KEINE Konkurrenzzahlen
(LOCKBOX2/README nimmt s2bNN-Bauten an, die es nicht gibt; Entscheidung beim Nutzer).

Lockbox-Deckung (nur ID-Zaehlung): stage1_v2 21 119 = 7018 Server + 14 101 Cluster; LOCKBOX2 1000 = 314 + 686.
Befund aus dem Test: das Auge liefert fuer ~0,6 % der ok-Systeme keine Zeile (6000er: 34 von 5858) --
vereinen.py listet sie, sie werden im Paper als "vom Auge nicht gelesen" ausgewiesen.
