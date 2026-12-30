# Fundament-Abnahme und offene Arbeit

## Vier getrennte Statusstufen

| Stufe | Bedeutung | Kein Nachweis für |
| --- | --- | --- |
| Katalog/Export | Vertrag, Plan oder native Eingabe vorhanden | Engine-Ausführung |
| Implementiert | Adapter, Laufzeitweg und Ergebnisprüfung vorhanden | Installierbarkeit auf jedem Cluster |
| Schnittstelle getestet | Parser, Mocks, Fehler- und Identitätsfälle geprüft | Wissenschaftliche Richtigkeit eines echten Laufs |
| Extern abgenommen | Reale Installation und dokumentierter Referenzlauf auf benanntem System | Universelle Eignung für andere Chemie/Hardware |

Die bisherigen externen Engine-Grenztests nutzen überwiegend Mocks. Ein früherer
synthetischer Vina-I/O-Smoke ist kein Redocking-Benchmark. Hier werden keine
wissenschaftlichen Programme, Modell-Downloads oder Cluster-Jobs ausgeführt.

## Noch notwendige Arbeit bis zur umfassenden QM-Parität

| Priorität | Arbeit | Konkretes Abnahmekriterium |
| --- | --- | --- |
| 1 | Liganden-Parameterzuweisung extern abnehmen | Der implementierte SMIRNOFF-Pfad mit gelieferten Ladungen benötigt echte Referenzläufe; automatische Ladungserzeugung und weitere Kraftfelder bleiben Ausbau |
| 1 | Installationsabdeckung | Ausführbare Adapter besitzen ein geprüftes Rezept oder dokumentierten externen Bereitstellungsvertrag; keine stillen Downloads. Transitive SHA-256-Locks der Conda-Rezepte sind separat nachzuweisen; Version-Pins allein genügen dafür nicht |
| 1 | Echte Kernpfade | Vorbereitung → Docking → Validierung → Viewer und Systemaufbau → Dynamik → Analyse auf dem Zielcluster, inklusive kontrollierter Fehler |
| 1 | Visualisierungsabnahme | Browser/WebGL und Desktop-Exports mit richtigen Posen, Ketten, Einheiten, Konfidenzen und Dateien |
| 2 | Breitere Rezeptorchemie | Protonierungszustände, Cofaktoren, Metalle, Modifikationen und kovalente Bindungen mit explizitem Erhaltungs-/Änderungsprotokoll |
| 2 | Predictor-Ausführung | Je Engine überprüfte native Eingabe, Version, Assets, MSA-/Template-/Netzwerkpolitik, Ressourcen und geprüfter Output |
| 2 | Periodische Analyse/MD | Molekülrekonstruktion, Unwrapping, weitere Kraftfelder/Ensembles und NPT mit passenden Box-/Checkpoint-Verträgen |
| 2 | Ressourcen und Recovery | Pro-Knoten-Anforderungen, bounded Retry, Prozessabbruch und Wiederaufnahme ohne stillen Methoden- oder Chemiewechsel |
| 2 | QM/MM-Brücke | Auswahl, Grenzatome/Caps, Ladung/Multiplizität und Embedding mit überprüfbarer Bio↔QM-Atomzuordnung |
| 3 | Weitere Engines und Design | GROMACS/Amber/NAMD sowie Design-/weitere Docking-Backends mit eigenständigen Adaptern und Referenzen |
| 3 | Vergleichende Ergebnisse | Ensembles, Trajektorienansichten, Kontakt-Overlays und vergleichende Berichte mit konsistenter Identität |

Priorität 3 bedeutet Ausbau nach dem überprüfbaren Kern und ist keine Aussage,
dass diese Bereiche für das gewünschte umfassende Fundament entfallen.

## Externe Abnahmematrix

Jeder echte Test protokolliert Git-Revision, Betriebssystem, Scheduler,
Interpreter/Modulkontext, genaue Paket-/Engineversionen, Eingabe- und Asset-Hashes,
Ressourcen, Seeds, Ausgaben, Prüfungen und verbleibende Grenzen.

- **Installation:** passende Installation vorhanden; Tool fehlt; falsche Version;
  defekter verwalteter Prefix; Autoinstall deaktiviert; Netzwerk-/Solverfehler;
  zwei konkurrierende Installationsversuche; explizite Reparatur.
- **Cluster:** Modul stellt eigenes Python oder ein abhängiges Python bereit;
  Preflight und Worker importieren dieselben Pakete; Slurm-Exitcode, Timeout und
  Abbruch werden korrekt weitergegeben.
- **Docking:** kleiner dokumentierter Redocking-Fall mit Referenzpose,
  explizitem Rezeptor-/Ligandzustand, Box und Seed; Scoreeinheit, Mapping,
  RMSD und fehlgeschlagene Posen prüfen.
- **MD:** gültiges Referenzprotein im unterstützten Teilbereich; Vakuum und
  solvatisierte feste Box; Masse/Ladung/Constraints/PME/Einheiten prüfen;
  kurze Dynamik, Fortsetzung und absichtlich inkompatibler Checkpoint.
- **Analyse:** bekannte Translation/Rotation, bekannte RMSD-/RMSF-Werte,
  Auswahl-/Gewichtungswechsel und periodischer Grenzübertritt. Bis zur
  Unwrapping-Unterstützung muss dessen Einschränkung sichtbar bleiben.
- **Prediction:** lokale verifizierte Assets, passende Sequenz und
  Konfidenzzuordnung; fehlendes Asset und Versionsabweichung verweigern;
  Laufzeit/GPU-Speicher dokumentieren.
- **Viewer:** lokale Dateien ohne Netzwerk, Pose-/Ketten-/Wasserumschaltung,
  Bindungsbox, Konfidenz und Desktop-Skripte prüfen; Browser und Version nennen.
- **Resume:** erfolgreicher unveränderter Wiederanlauf; Änderungen an Eingabe,
  Einstellungen, Code, Laufzeit oder verschachtelten Artefakten werden erkannt.

## Integrationsstand

Am 20. November wurden die 46 gezielten System-/Periodik-/Dynamik-/Analysetests
erneut erfolgreich ausgeführt. Das sind Schnittstellentests ohne echte OpenMM-
oder MDAnalysis-Engineausführung.

Die zuvor bekannten Fehler bei `orca_th_opi.output_file`, der Kategorie von
`orca_qmmm_opi` und abgeschnittenen Producer-Hinweisen sind im Review-Stand
behoben. Die zugehörige Vertrags-/Plattform-/ORCA-Suite besteht mit 98 bestandenen
und sieben übersprungenen Tests.

`main` ist bis `c80dbbff0246c2df10d9063d6b691a3e1ad47277` integriert. Die Merge-Konflikte wurden aufgelöst; die neueren QM-Verträge
und globalen Viewer-Einstellungen bleiben erhalten. Der vollständige Snapshot einschließlich Binärdateien wurde
über GitHub übertragen und anhand der Git-Objekthashes geprüft. Der frühere
Übertragungsblocker ist damit aufgehoben. Die lokale Kopie hält diesen
Main-Commit als flache Historiengrenze; der veröffentlichte Merge referenziert
den echten Main-Commit als zweiten Elterncommit.

Die aktuelle Review-Abnahme und ihre Umgebungsgrenzen stehen in [REVIEW.md](REVIEW.md).
PR #746 bleibt bis zur erfolgreichen CI-/Review-/Cluster-Abnahme Draft.

Der echte Vina-I/O-Smoke gehört jetzt ausdrücklich zur manuellen Cluster-Abnahme:

```sh
python -m examples.biomolecular_foundation.vina_smoke --output /shared/new-vina-smoke
```

Er verlangt ein bereits installiertes Vina und einen neuen Ausgabeordner. Er
läuft nicht durch gewöhnliche pytest-Sammlung und wurde hier nicht gestartet.
Die regulären Tests verwenden kontrollierte Engine-Grenzen; ein zufällig auf
dem Testrechner vorhandenes Vina führt zu keiner echten Rechnung.

## Maschinenlesbare Referenzabnahme

`python -m delfin.tools.bio.acceptance --plan plan.json --reference reference.json
--output /new/reference-run --cores 1` führt einen vorhandenen nativen Bio-Plan
explizit aus und bewertet skalare numerische Adapterdaten. Vorher ist eine
unabhängig kuratierte Referenz nötig; dieses Werkzeug erzeugt keine Sollwerte aus
seinem eigenen Lauf. Der Ausgabeordner muss neu sein. Die Installation folgt der
bestehenden nativen Bereitstellungspolitik des Plans.

Neue Referenzen verwenden Schema 2:

```json
{
  "schema_version": 2,
  "source": "Publikation oder dokumentierter unabhängiger Referenzlauf",
  "revision": "unveränderliche Referenzrevision",
  "plan_sha256": "Digest des nativen Plans",
  "inputs_sha256": {"complex": "SHA-256 der Eingabedatei"},
  "settings_sha256": {"simulate": {}},
  "checks": [
    {"node": "simulate", "path": ["observable"], "expected": 0.0,
     "atol": 0.001, "unit": "Einheit des Adapterfelds"}
  ]
}
```

Das Beispiel ist nur das Schema, kein ausführbarer wissenschaftlicher
Referenzfall. `path` muss existierende Schlüssel innerhalb von `step.data`
benennen. Es erfolgt keine Einheitenkonvertierung. Die Referenz muss dieselbe
Einheit verwenden wie das konkrete Adapterfeld. Der Plan-Digest wird mit
`delfin.tools.bio.acceptance.digest(plan)` gebildet. Alle Plan-Eingaben benötigen
Hashes; sie werden vor und nach dem Lauf geprüft. Native Laufprotokolle erfassen
zusätzlich Implementierungen, Laufzeitabhängigkeiten und verschachtelte Artefakte.
Schema 2 enthält zusätzlich `settings_sha256`: für **jeden** Knoten eine
Zuordnung aller explizit gesetzten, im nativen Adaptervertrag als `path`
deklarierten Datei-Einstellungen zu ihren SHA-256-Werten. Auch Knoten ohne solche
Dateien erhalten `{}`. Beispielsweise werden `charges_file`, `forcefield_file`,
`assets_file` und `source_manifest` nach demselben Vertrag erfasst wie bei der
nativen Ausführung. Fehlende, zusätzliche oder geänderte Einträge verweigern die
Abnahme. Datei-Hashes werden blockweise gelesen.

`python` bleibt als Laufzeitpfad im Plan-Digest enthalten, wird aber nicht als
wissenschaftliche Eingabedatei gehasht. Indirekte Assets innerhalb von Manifesten
werden weiterhin vom zuständigen Adapter validiert; die neue Prüfung ersetzt
weder dessen Asset-Prüfungen noch eine strengere Umgebungsabnahme. Unbekannte
Einstellungen und das Überschreiben gebundener Workflow-Eingaben werden bereits
bei der Erstellung des Snapshots abgewiesen.

Die Dateiidentitäten können ohne Engine-Start oder Runtime-Probe erzeugt werden:

```sh
python -m delfin.tools.bio.acceptance --plan plan.json --snapshot --output identities.json
```

Die Ausgabedatei muss neu sein. Dieser Snapshot enthält ausschließlich
`schema_version`, `plan_sha256`, `inputs_sha256` und `settings_sha256`. Er ist noch
keine ausführbare Referenz: `source`, `revision` und unabhängig bestimmte `checks`
müssen ergänzt werden. Es werden keine Sollwerte aus einer Kandidatenrechnung
abgeleitet. Alternativ liefert `input_snapshot(plan)` dieselben Identitäten.

Bestehende Schema-1-Referenzen bleiben lesbar. Ihre Berichte tragen ausdrücklich
`input_coverage: top_level_files_only`; Schema 2 meldet
`declared_files_and_settings`. Für neue kuratierte Abnahmen wird Schema 2
verwendet.

Fehlende, nichtendliche oder außerhalb der Toleranz liegende Werte, blockierte
Ausführung und fehlgeschlagene Knoten führen zum Status `failed` und CLI-Exitcode
1. `plan.json`, `reference.json`, `execution.json` und `acceptance.json` bleiben
zusammen erhalten. Die Eingaben werden auch nach der Ausführung erneut geprüft.
Wenn sie sich während des Laufs ändern, bleibt das native Ausführungsprotokoll
mit seinen Ergebnissen erhalten; nur die Abnahme wird mit
`reference_validation_error` als fehlgeschlagen markiert. Ist der tatsächliche
Ausführungsstatus nach einer Exception unbekannt, wird er nicht als sicher
unausgeführt behauptet (`execution_performed: null`). Liegt bereits ein lesbares
natives `run/run.json` vor, wird dieses unverändert als Ausführungsnachweis
übernommen. Die Exception bleibt als `execution_error` im fehlgeschlagenen
Abnahmebericht sichtbar, auch wenn das Journal bereits `success` meldet.
Ein beschädigtes Journal bleibt erhalten und wird zusätzlich als `journal_error`
gemeldet. Das Ausführungsprotokoll wird vor der numerischen Bewertung gesichert.
Ein bestandener Vergleich gilt ausschließlich für die
angegebenen Observablen. Reale Docking-/MD-/Parameter-Referenzfälle auf dem
Zielcluster sind weiterhin ausstehend; die neuen automatisierten Tests prüfen
nur den Abnahmevertrag ohne externe Engine.

Methodischer Bezug: PoseBusters prüft chemische/geometrische Plausibilität
zusätzlich zur Referenzpose, siehe https://doi.org/10.1039/D3SC04185A.
Die jeweiligen Prüfwerte und Toleranzen müssen im kuratierten Fall getrennt
festgelegt werden; ein Dockingscore allein ist keine Pose-Abnahme.
MD-Unsicherheiten und Equilibrierung sind eine weitere Ausbaustufe, orientiert an
https://pymbar.readthedocs.io/en/stable/timeseries.html.

## Relative tolerance

A check may additionally declare a finite, nonnegative, dimensionless `rtol`.
Both supported schemas accept this optional field; omission preserves the
existing absolute-only behavior (`rtol = 0`). Acceptance uses
`abs(actual - expected) <= atol + rtol * abs(expected)`. The expected value
sets the relative scale, never the measured value. At zero expectation only
`atol` contributes. An overflowing tolerance fails the check. Units are still
explicit and no conversion is inferred. Choose tolerances with the curated
reference, before examining candidate results.
