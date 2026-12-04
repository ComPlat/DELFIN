# Review-Stand von PR #746

Dieser PR ist eine Implementierung des biomolekularen Grundgerüsts mit ausgewählten
ausführbaren Pfaden. Er beansprucht keine vollständige wissenschaftliche oder
funktionale QM-Parität. Die [weiteren Ausbauschritte](ACCEPTANCE.md) bleiben
sichtbar und werden nicht durch einen grünen Schnittstellentest erledigt.

## Abgegrenzter Inhalt

Reviewt werden die typisierten Pläne und Artefakte, 38 Ausführungsbindungen,
elf isolierte Installationsrezepte, vorhandene Cluster-Umgebungen, serialisierte
Ausführung und Wiederaufnahme sowie Processing, Viewer und die dokumentierten
eingeschränkten Engine-Adapter. Der OpenMM-Pfad unterstützt ff14SB-Protein mit optional einem SMIRNOFF-Liganden,
Vakuum oder feste orthorhombische TIP3P/PME-Box, CPU/Reference. Die periodische
Analyse rekonstruiert keine über Boxgrenzen geteilten Moleküle.

Automatische Liganden-Ladungserzeugung, weitere Liganden-Kraftfelder, zusätzliche Predictor-/MD-/Design-Engineausführung,
automatische Modellbeschaffung, NPT, allgemeine Metall-/Cofaktorchemie,
Pro-Knoten-Scheduling und Bio-QM/MM-Regionsaufbau sind Folgearbeit. Diese Grenzen
müssen bei Planung, Ausführung und Ergebnisinterpretation erhalten bleiben.

## Vor dem Review geschlossene Blocker

- Vollständiges `main` bis `c80dbbff0246c2df10d9063d6b691a3e1ad47277` integriert;
  Konflikte im Chat-Viewer, Producer-Hinweis und QM/MM-Vertrag aufgelöst;
  Binärartefakte sind vorhanden und hashgeprüft.
- PoseBusters-Provisionierung wird jetzt vom DAG-Ausführungspreflight erreicht;
  read-only-Preflight und fehlerhafte Pläne installieren weiterhin nichts.
- Die beiden reinen Bio-MCP-Planungswerkzeuge sind im Gate-Snapshot und in den
  Modusprüfungen berücksichtigt; Ausführungswerkzeuge erhalten dadurch keine
  allgemeine read-only-Freigabe.
- Der echte Vina-Smoke ist ein explizites Cluster-Beispiel statt eines vom
  Host abhängigen Tests. Installer-Testprozesse bekommen ein isoliertes HOME
  über den bestehenden `child_env`-Mechanismus.
- Fixture-Reexports passieren die CI-Lintprüfung. Die bisher bekannten
  Vertragsfehler bei ORCA-Thermochemie, QM/MM-Kategorie und Producer-Hinweisen
  sind korrigiert, ohne wissenschaftliche ORCA-Ausführung zu ändern.

## Prüfung und Umgebungsgrenzen

Die Prüfung umfasst alle durch den PR hinzugefügten oder geänderten Python-
Testdateien sowie angrenzende Installer-, Laufzeit-, Plattform- und CI-Gates.
Echte Engines, Paketinstallationen, Modell-Downloads und Slurm-Jobs werden
hier nicht ausgeführt. Die externe Abnahme bleibt in [ACCEPTANCE.md](ACCEPTANCE.md)
beschrieben.

Die vorhandene Python-Umgebung enthält alte `delfin-complat`-Metadaten mit
`numpy>=1.26`; der aktuelle Checkout deklariert `numpy>=1.26,<2.3`. Deshalb wurde
die PEP-517-Metadatenfunktion von setuptools für den aktuellen Checkout in einem
temporären Verzeichnis ausgeführt. Nur diese erzeugten Distributionsmetadaten
werden für die abschließende lokale Testsitzung zusätzlich auf den Python-Pfad
gelegt. Kein Paket wurde installiert oder aktualisiert, kein Test abgeschwächt.
Auf CI und Cluster muss DELFIN regulär aus dem zu prüfenden Checkout installiert
sein. Ohne diese passende Metadatenbasis scheitert lokal der vorhandene Test,
der das Weiterreichen der NumPy-Obergrenze an Familieninstaller prüft.

Der CI-Lintumfang mit ruff 0.16.3 (`F821,F811,F601,F402,F823`) ist fehlerfrei.
Die JavaScript-Viewer-Steuerprüfung und das Offline-Processing-Beispiel laufen
erfolgreich. Das belegt weder Browser/WebGL-Rendering noch wissenschaftliche
Qualität eines Docking- oder MD-Laufs.

Der vorherige veröffentlichte Stand nach Integration von `main` bestand mit **754 bestandenen
und acht übersprungenen Tests**, ohne Fehler, in 50 Testdateien. Die Dateiliste
steht in [REVIEW_TESTS.txt](REVIEW_TESTS.txt). Der abschließende Lauf meldet
keine Fehler oder Warnungen. Die Viewer-Prüfung umfasst jetzt auch die
Kombination aus globaler Darstellungskonfiguration und Bio-Steuerungen.
Die vollständige GitHub-CI muss auf dem veröffentlichten Commit erneut laufen;
frühere Einzeljobs werden nicht als Prüfung dieses neuen Commits ausgegeben.

## Reihenfolge für Reviewer

1. Verträge, Bindings und Input-/Output-Prüfungen in `delfin/tools/bio/` lesen.
2. Installer/Discovery und gemeinsame Änderungen an `qm_runtime`, Installer,
   Step-Runner und Slurm-CLI gegen bestehende QM-Pfade prüfen.
3. Je Engine den dokumentierten Eingabeteilbereich und die zugehörigen
   Mock-/Negativtests vergleichen. Besonders Chemieerhalt, Einheiten,
   verschachtelte Hashes, Box und Checkpoint-Protokoll prüfen.
4. Processing-/Viewer-Beispiel öffnen und die Abnahmematrix auf einem
   geeigneten Cluster mit echten Versionen und Referenzsystemen durchführen.

Ein Merge setzt erfolgreiche verpflichtende GitHub-Checks und Review voraus.
Externe Engine-Abnahme muss vor produktiver wissenschaftlicher Verwendung des
jeweiligen Pfads erfolgen. Der Draft wird nicht allein wegen lokaler Tests
automatisch freigegeben oder gemergt.

## Erweiterung: Ligandenparameter

Der [neue Vier-Schritt-Pfad](LIGAND_PARAMETERIZATION.md) ergänzt gelieferte
atomzugeordnete Ladungen, lokale SMIRNOFF-Kraftfelder und Protein-Ligand-MD.
Vakuum und TIP3P/PME sowie Resume werden mit simulierten Engine-Antworten geprüft.
Wissenschaftliche Referenzläufe und eine echte Installation bleiben offen.

## Einschätzung zur Review-Freigabe am 30. November 2026

Für einen begrenzten **Fundament-PR** sind keine weiteren Enginefamilien als
Voraussetzung vorgesehen. Vor der Umstellung von Draft auf Ready for review
müssen die verpflichtenden GitHub-Prüfungen auf dem aktualisierten Head bestehen.
Die früheren Prüfungen von `a95a291d` waren erfolgreich; sie ersetzen die neuen
Prüfungen nicht. Zum Zeitpunkt der Aktualisierung lagen keine GitHub-Reviews oder
Inline-Reviewkommentare vor.

Vor Merge sollte ein unabhängiges Review besonders die gemeinsamen Installer-/
QM-Laufzeitänderungen, den Umgang mit geladenen Cluster-Modulen, verschachtelte
Artefakte und den Chemieerhalt prüfen. Die externe Abnahme bleibt ein eigener
Schritt: echte Installation und Reparatur, ein Docking-Referenzlauf, ein
Protein-Ligand-MD-Referenzlauf mit Resume sowie Browser-/Desktop-Darstellung.
Diese Tests werden auf dem Cluster durchgeführt. Ohne sie ist der Pfad nicht
für wissenschaftliche Produktion abgenommen.

Für das ursprünglich gewünschte **vollständige QM-Niveau** bleibt dagegen
Implementierungsarbeit offen: 18 der 48 Backendverträge haben noch keine
DAG-Ausführungsbindung. Darunter fallen AlphaFold/ColabFold/Boltz/Chai,
GROMACS/Amber/NAMD, weitere Docking-/Design-Backends und die Bio-QM/MM-Region.
ESMFold hat einen Adapter, aber noch kein verwaltetes Installationsrezept.
smina erhält im lokalen Folgeausbau ein SHA-256-gepinntes statisches Rezept (siehe unten).
GNINA hat jetzt ein gepinntes natives Release-Rezept mit Prüfung vor Ausführung.
Automatische Ligandenladungen, breitere Rezeptorchemie, NPT/Unwrapping und
Pro-Knoten-Recovery sind ebenfalls Folgearbeit. Die Katalogzahl darf nicht als
Anzahl fertig integrierter oder wissenschaftlich validierter Engines erscheinen.

Empfehlung: diesen abgegrenzten Fundament-PR nach grüner aktueller CI zur Review
freigeben und die oben genannten Ausbauschritte separat verfolgen. Nicht als
vollständige QM-Parität deklarieren. Der Status bleibt bis zur Freigabe Draft.


## Lokaler Paritätsausbau

Der Paritätsausbau wurde lokal auf `bio/docking-parity-local` vorbereitet,
basierend auf `origin/main` `51cce004ddcc305d2bfd2de029cf4425366002b3`.
Der bestehende Bio-Draft wurde darauf übernommen. Neue Änderungen werden erst
nach ausdrücklicher Freigabe veröffentlicht.

Der öffentliche Installer-Test für GNINA scheitert auf diesem Main-Stand mit
„gnina has no central installer entry“. Auf dem lokalen Branch wird das Tool
über denselben zentralen Einstieg geplant und installiert. Weitere Tests prüfen
Hash-/Größen-/Architekturfehler vor Ausführung, Ownership, fehlgeschlagene Reparatur,
Timeout, Plattformablehnung, Modulvorrang, Opt-out und den echten `run_step`-Einstieg
mit ersetzter Engine-Prozessgrenze. Kein wissenschaftliches Programm wurde gestartet.


### Lokaler Abschluss dieses Ausbauschritts

**775 bestanden, 8 übersprungen**, ohne Fehler oder Warnungen im Python-Testlauf,
über die 51 Dateien aus `REVIEW_TESTS.txt`. Darin sind 21 gezielte Tests zum
GNINA-Installer und seiner Docking-Anbindung enthalten. Die vorgeschriebenen
Lintregeln und beide JavaScript-Viewer-Prüfungen bestehen. Ruff meldet zusätzlich
eine bereits auf main vorhandene ungültige `noqa`-Anmerkung in
`tests/test_branch_dropdown_options.py`; diese fremde Datei bleibt unverändert.

Der identische Test
`tests/test_bio_docking_installation.py::test_docking_is_available_through_the_central_installer`
wurde mit `PYTHONPATH=/tmp/delfin-parity-red-main` gegen einen unveränderten
Worktree von `51cce004` ausgeführt: ein erwarteter Assertion-Fehler, weil der
zentrale Installer GNINA nicht kennt. Im lokalen Paritätsbranch besteht derselbe
Test. Die übrigen Fälle ersetzen Netzwerk und Engine-Prozess, prüfen aber die
echten Installer-, Reparatur- und Docking-Einstiege.

Die Übernahme dieses Ausbaus in Draft #746 wurde ausdrücklich freigegeben.
Der [PR-Text](PARITY_PR_DRAFT.md) dokumentiert den Umfang. Weitere Veröffentlichungen,
PR-Statuswechsel und Merge erfordern weiterhin ausdrückliche Freigabe. Dieser Ausbau
verändert keine der reservierten Schwarm-Funktionen; die mitübernommene frühere
Bio-Basis ist vom neuen Installer-Inkrement im Commitverlauf getrennt.


### CI-Korrektur nach dem veröffentlichten Paritätsausbau

Auf dem veröffentlichten Draft-Stand `9114fe0e` scheiterte CI-Lauf
`46526561868` im Test `test_the_committed_map_is_what_the_code_renders`:
Die Bio-Erweiterungen hatten zusätzliche Leser von Konfigurationsschlüsseln
hinzugefügt, ohne `docs/WORKFLOW_CONNECTIVITY.md` neu zu generieren.
Lokal auf diesem Stand reproduziert: **1 fehlgeschlagen, 6 bestanden**.
Dies ist ein Rot-Nachweis auf dem betroffenen Draft, nicht auf unverändertem main.

Aktueller main `5d01d6be99d09ae283c0ae101e68b5a40f628812` wurde konfliktfrei
übernommen. Anschließend wurde die Übersicht ausschließlich mit
`python -m delfin.workflow_connectivity` regeneriert. Der bestehende Test blieb
unverändert und gehört jetzt zur regulären Auswahl in `REVIEW_TESTS.txt`.

Ergebnis auf diesem Stand: **782 bestanden, 8 übersprungen** über 52 Testdateien
in 106,12 Sekunden, einschließlich aller sieben Konnektivitätsprüfungen.
Die CI-Lintregeln (`F821,F811,F601,F402,F823`), beide JavaScript-Viewer-Prüfungen
und `git diff --check` bestehen. Es wurden weder wissenschaftliche Engines noch
reale Downloads oder Installationen ausgeführt.

Diese CI-Korrektur und die neue Main-Übernahme bleiben lokal bis zur erneuten
Push-Freigabe. Der veröffentlichte CI-Status wird dadurch noch nicht grün;
er muss nach Veröffentlichung erneut durch GitHub Actions bestätigt werden.
Vollständige QM-Parität wird weiterhin nicht behauptet.


### Lokaler Folgeausbau: smina

Das offizielle statische smina-Binary ist über den zentralen Installer, dessen
Reparaturfunktion und den öffentlichen Docking-Einstieg angebunden. SHA-256,
Bytezahl, Architektur und vollständiges Datumsbanner sind fest eingetragen.
Versions- oder Hashabweichungen werden nicht durch andere Builds ersetzt.
Der GNINA-Prefix bleibt unverändert; Größenangaben und GPU-Hinweis beziehen
sich jetzt auf das jeweilige Tool.

Der identische öffentliche Installer-Test für smina scheitert auf unverändertem
main `51cce004` (Importpfad außerhalb des Bio-Worktrees geprüft) und besteht hier.
45 gemeinsame GNINA-/smina-Tests bestehen, einschließlich tatsächlichem
`run_step`, Reparatur, Cluster-Modulvorrang, Opt-out, ungültigen Bytes und falschem
Versionsbanner. Downloads und Engine-Prozesse sind synthetische Testgrenzen.
Der neue Main-Stand `f7d352fd9b44330ff888adc128ea5d0fb568afe9` wurde konfliktfrei
integriert; die dortigen Schwarm-Änderungen wurden unverändert übernommen.

Die lokale Ergänzung wartet auf eine neue Push-Freigabe. Der veröffentlichte
Draft-Stand `a1207a4d6` hatte zuvor erfolgreiche GitHub-CI; diese Aussage gilt
nicht automatisch für die neuen lokalen Commits. Die Einschränkungen des alten
smina-Builds stehen in [INSTALLATION.md](INSTALLATION.md).

Gesamtprüfung nach dieser Main-Übernahme: **806 bestanden, 8 übersprungen**
über 52 Testdateien in 105,36 Sekunden. CI-Lintregeln, beide Viewer-Prüfungen
und `git diff --check` bestehen. Der Konnektivitätsgenerator bestätigt die
bereits aktuelle Übersicht; keine Änderung an `WORKFLOW_CONNECTIVITY.md` nötig.

Der öffentliche smina-Installer-Test wurde zusätzlich unverändert gegen den
eigenen, sauberen Main-Worktree `f7d352fd` wiederholt: erwarteter Fehler
„smina has no central installer entry“. Damit liegt der Rot-Nachweis auch
für die jetzt integrierte Main-Basis vor.


### Lokaler Folgeausbau: ProteinMPNN und Design-Weitergabe

Der Katalog enthält jetzt 55 Verträge mit 38 Bindungen: gegenüber dem vorherigen
Stand eine neue Engine-Anbindung und sieben Konverter für Design→Prediction.
17 Backendverträge haben weiterhin keine Ausführungsbindung. Die zusätzlichen
Konverter starten keine Predictor-Engines. ProteinMPNN benötigt eine extern
bereitgestellte Python-Umgebung; ein verwalteter Installer fehlt weiterhin.

Der neue Adapter prüft fest gepinnte lokale Upstream-Quellen, lokale Assets,
Backbone-/Residuenmapping, Kettenwahl, fixe Positionen, Batch-/Seed-Parameter und
alle nativen Ergebnisse. Der öffentliche Registrierungs-Einstieg scheitert auf
unverändertem main `f7d352fd` und besteht auf dem lokalen Branch.
Der echte DAG durch Design, ESMFold-Eingabeexport, ESMFold, Modellauswahl und
Viewer wird mit ersetzten Inferenzprozessen geprüft.

Dabei wurde eine bestehende FASTA-Mehrdeutigkeit sichtbar: gültige Proteine wie
MD teilen ihre Buchstaben mit DNA-Ambiguitätscodes. Explizite Protein-Header lösen
diese Mehrdeutigkeit; die Aminosäureprüfung bleibt bestehen. Der Regressionstest
scheitert auf der unveränderten vorherigen Bio-Basis `987971dbb` und besteht hier.
Auf main fehlt die gesamte Bio-Leseschicht; ein dortiger Importfehler wird nicht
als Nachweis dieses spezifischen FASTA-Fehlers ausgegeben.

Die genaue Bereitstellung, Einschränkungen, Worker-Prüfung und Cluster-Abnahme
stehen in [PROTEIN_DESIGN.md](PROTEIN_DESIGN.md). Keine reale Engine oder
Gewichtsdatei wurde hier ausgeführt oder geladen. Neue Veröffentlichung bleibt
von einer ausdrücklichen Push-Freigabe abhängig.


#### Abschlussprüfung des lokalen Protein-Design-Inkrements

Main `1f2d3ee5ac6fe67f449944cac3fb5753bf97f4b0` ist konfliktfrei integriert.
Die finale Auswahl aus 53 Testdateien besteht mit **869 bestanden, 8 übersprungen**
in 104,05 Sekunden. Darin sind 55 ProteinMPNN-/Konverter-/Worker-/DAG-Prüfungen,
unter anderem Mehrketten-Design mit expliziter Cofolding-Reihenfolge, feste
Positionen, Residuen- und Kettenmapping, geänderte Quellen/Gewichte, ungültige
GPU-Zuteilung, fehlende Atombesetzung, native Ergebnisfehler und Resume.
Die CI-Lintregeln, beide JavaScript-Viewer-Prüfungen und `git diff --check` bestehen.
Die generierte Konnektivitätsübersicht wurde ebenfalls geprüft.

Der identische Test
`tests/test_bio_proteinmpnn.py::test_a_missing_backbone_is_reported_through_the_design_step`
wurde gegen den unveränderten Main-Worktree `1f2d3ee5` ausgeführt: erwarteter
Fehler am öffentlichen `run_step`, weil `proteinmpnn_design` dort unbekannt ist.
Im Bio-Branch liefert derselbe Einstieg den geprüften Eingabefehler statt eines
unbekannten Tools. Die erfolgreichen Ausführungs- und Verbraucherpfade sind durch
die synthetischen Engine-Grenztests darüber hinaus abgedeckt.

Der FASTA-Rotnachweis auf der vorherigen Bio-Basis `987971dbb` umfasst vier
konkrete Sequenzen (MD, AAAA, ACGT, XXXX). Ihre ausdrückliche Protein-Kennzeichnung
wurde dort ignoriert. Hier bleiben sie Proteine; ungekennzeichnete mehrdeutige
Sequenzen, ungültige Aminosäuren und widersprüchliche Typangaben bleiben Fehler.

Weiter offen sind die 17 nicht angebundenen Katalog-Backends, Runtime-Installer
für ESMFold/ProteinMPNN, breitere Chemie, Dynamik/Analyse, QM/MM und Recovery.
Auch transitive, unveränderlich SHA-256-gepinnte Umgebungs-Locks müssen für die
Conda-basierten Rezepte gesondert nachgewiesen werden: Versions-Solverrezepte
allein sind kein solcher Nachweis. Die nativen GNINA-/smina-Artefakte haben bereits
fest eingetragene SHA-256-Werte. Vollständige Parität wird nicht behauptet.


#### Slurm review correction (2026-12-04)

Submission scripts, JSON parameters and scheduler logs are stored outside the
adapter work directory. This preserves the fresh-directory contracts of
ProteinMPNN, ESMFold and OpenMM. A synthetic ProteinMPNN regression replays the
submitted CLI for new, empty and automatic directories, including scheduler log
creation. All three cases fail against the old submission function and pass here.
The focused suite passes 89 tests; the full 53-file review suite passes 872 tests
with 8 skips using checkout-generated distribution metadata. Viewer checks and
required lint pass. No real scheduler job or scientific engine was launched.
