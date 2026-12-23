# Autoinstaller und Cluster-Laufzeit

## Gemeinsamer Mechanismus mit QM

Bio-Rezepte hängen an der zentralen Installer-Gruppe `bio` und verwenden
DELFINs Laufzeit- und Discovery-Infrastruktur. Eine passende vorhandene
Installation soll genutzt werden, bevor eine neue Umgebung entsteht.
Python-Pakete werden durch Import und exakte Distributionsversion geprüft;
Kommandozeilentools durch ihren Versionsaufruf. Eine reine Präsenzanzeige ist
schwächer als diese Laufzeitprüfung.

Cluster-Module werden im passenden Modulkontext geprüft und ausgeführt.
Dieser Kontext bleibt beim Worker erhalten. Modul-Python verwendet `-s -P`,
damit das Modul-PYTHONPATH nutzbar bleibt und User-Site beziehungsweise unsichere
Suchpfade ausgeschlossen werden; gewöhnliche separate Umgebungen verwenden
`-I`. Virtuelle Python-Umgebungen dürfen durch Symlink-Auflösung nicht versehentlich
auf den Basisinterpreter zurückfallen. Reale Modulkonfigurationen sind noch extern
abzunehmen.

## Vorhandene verwaltete Rezepte

| Tool | Standardversion | Prüfungen / zusätzliche Abhängigkeiten |
| --- | --- | --- |
| Vina | 1.2.5 | `vina --version` |
| smina | 2019.10.15 | Offizielles statisches Linux-x86_64-Binary; feste SHA-256, Größe, ELF-Architektur und vollständiges Versionsbanner |
| GNINA | 1.3.3 | Offizielles CUDA-12.8-Release, Linux x86_64; feste SHA-256, Größe, ELF-Architektur und Versionsbanner |
| Meeko | 0.7.1 | Import und Version; RDKit, gemmi, scipy; Vorbereitungs-/Exportkommandos |
| PDBFixer | 1.12 | Import und Version; OpenMM 8.4.0 |
| OpenMM | 8.4.0 | Import und Version |
| OpenMMForceFields | 0.15.0 | Generatoren, OpenFF Toolkit 0.17.0, OpenMM 8.4.0 und RDKit |
| MDAnalysis | 2.9.0 | MDAnalysis, Align-Modul und NumPy; Biopython |
| ProLIF | 2.2.3 | ProLIF, MDAnalysis und RDKit |
| PLIP | 3.0.1 | PLIP und Open Babel; PLIP-Kommando |
| PoseBusters | 0.5.1 | Paket und CLI-Modul, RDKit ≥2024.9, pandas, NumPy, PyYAML; `bust` |

Die maßgeblichen Rezepte stehen in `delfin/tools/bio/environments.py`.
Die angegebenen Pakete sind keine Behauptung, dass Solver und echte Engines hier
ausgeführt wurden. Weitere transitive Paketversionen werden beim Lösen bestimmt
und anschließend mit Build-/Hash-Provenienz aufgezeichnet.

## Provisionierung und Reparatur

Der Standardpfad ist `~/.local/share/delfin/bio_tools`; ein anderer Speicherort
kann mit `DELFIN_BIO_TOOLS_ROOT` gewählt werden. Rezept und Versionen bestimmen
einen eigenen Prefix unter `envs`. Die Installation verändert keine vorhandene
Cluster-Umgebung und nicht die DELFIN-Hauptumgebung.

Für die Conda-Rezepte wird ein vorhandenes micromamba, mamba oder conda benötigt.
GNINA verwendet stattdessen den unten beschriebenen gepinnten Releasepfad. Der Bio-Installer
bootstrapt keinen Paketmanager. Er nutzt conda-forge mit strikter Kanalpriorität
und Python 3.11. Ein Dateilock schützt die Prefix-Installation; ein Ownership-
Manifest dokumentiert die beabsichtigte Umgebung schon vor dem Installationslauf.
Beschädigte fremde oder nicht zuordenbare Prefixe werden nicht automatisch repariert.
Eine explizite Reparatur verlangt ein passendes Ownership-Manifest.

Der gemeinsame Schalter `DELFIN_AUTO_INSTALL_QM_TOOLS` gilt auch für diese
automatische Bio-Provisionierung. Read-only-Planung installiert niemals;
auch im Engine-Kindprozess gibt es keinen versteckten Installer. Ein gescheiterter
Versuch wird innerhalb der Sitzung nicht endlos wiederholt.

Die folgenden Kommandos sind für die spätere Zielumgebung dokumentiert; sie
wurden für diese Dokumentation nicht ausgeführt:

```sh
python -m delfin.installer --list
python -m delfin.installer --plan openmm,mdanalysis
python -m delfin.installer --install openmm mdanalysis
python -m delfin.installer --repair openmm
```

## Noch fehlende Installationsparität

Nicht jeder Adapter besitzt bereits ein verwaltetes Rezept. Insbesondere sind
ESMFold nicht durch die obige Rezeptliste abgedeckt.
ESMFold benötigt außerdem lokal bereitgestellte, hashgeprüfte Modellgewichte;
der Adapter lädt sie nicht selbst herunter. Für weitere Predictor-, Design- und
MD-Backends fehlen zusätzlich Ausführungsadapter oder vollständig geprüfte
Installationspfade.

Neue Rezepte benötigen Versions-/Importproben, vorhandene-Installation-zuerst,
separate Prefixe, nachvollziehbare Fehler, Reparaturtests und eine spätere echte
Installation auf dem Zielcluster. GPU-, Lizenz-, Modell- und Datenbankvoraussetzungen
müssen separat ausgewiesen werden. Ein Katalogeintrag darf diese Voraussetzungen
nicht verdecken.

PoseBusters 0.5.1 ist im [conda-forge-Paketbestand](https://anaconda.org/channels/conda-forge/packages/posebusters/files)
verfügbar. Abhängigkeiten und `bust`-Einstiegspunkt wurden anhand der
[versionierten Projektmetadaten](https://github.com/maabuu/posebusters/blob/v0.5.1/pyproject.toml)
abgeglichen. Das Rezept verwendet bewusst die zum bestehenden Adapterbeispiel
passende Version. Installation und wissenschaftlicher Lauf bleiben extern zu prüfen.

Auch ein explizit ausgewählter Interpreter und weitere Pakete eines Workers
müssen die Importprüfung bestehen. Vorhandene Versionsmetadaten allein reichen
nicht: eine fehlende native Bibliothek oder ein beschädigtes Python-Modul darf
nicht erst nach erfolgreichem Preflight als fehlgeschlagene Rechnung erscheinen.


## GNINA: gepinntes Release statt ungeprüftem Download

Der zentrale Einstieg ist `python -m delfin.installer --install gnina`; die
DAG-/Docking-Ausführung nutzt dasselbe Rezept, wenn GNINA fehlt und Autoinstall
erlaubt ist. Vorhandene Cluster-Module haben weiterhin Vorrang. Read-only-
Preflight und der globale Opt-out installieren nichts. Ein Paketmanager ist
für dieses native Release nicht erforderlich.

| Eigenschaft | Fest eingetragener Wert |
| --- | --- |
| Version | 1.3.3 |
| Plattform | Linux x86_64 |
| Asset | `gnina.cuda12.8.static` |
| Größe | 2,056,131,000 Bytes (etwa 2.06 GB) |
| SHA-256 | `3340c1f49cd3c7c84d8699182a1c6af13c7fa2a22448d1204640446106f72172` |

Quelle ist das [offizielle Release v1.3.3](https://github.com/gnina/gnina/releases/tag/v1.3.3);
URL, Größe und SHA-256 stammen aus dessen GitHub-Asset-Metadaten. Die Werte werden
zur Laufzeit nicht aus einer veränderlichen Prüfsummendatei übernommen.

Der Download läuft mit Zeitlimit in einem Kindprozess des vorhandenen Installers.
Er landet zunächst in einem temporären Verzeichnis. Größe, ELF-Architektur und
SHA-256 werden geprüft, bevor `--version` ausgeführt oder das Programm installiert
wird. Auch ein später wiedergefundenes verwaltetes GNINA wird vor seiner
Versionsabfrage erneut hashgeprüft. Ein Dateilock serialisiert Installationen;
ein Ownership-Manifest dokumentiert Quelle, Version, Hash und Ergebnis. Erst ein
geprüftes Programm ersetzt die Zieldatei atomar. Eine fehlgeschlagene Reparatur
lässt die bisherige Zieldatei bestehen; fremde oder umgeleitete Prefixe werden
nicht überschrieben.

Andere Releaseversionen und Plattformen brauchen ein eigenes geprüftes Rezept.
Es gibt kein automatisches Ausweichen auf eine andere Version, einen anderen
Download oder einen Source-Build. Für GPU-Nutzung muss der Cluster einen zum
CUDA-12.8-Build passenden NVIDIA-Treiber bereitstellen; der Installer verändert
keine Treiber. Ein erfolgreicher Versionsaufruf beweist keine GPU-Funktion.

Der Docking-Adapter erwartet weiterhin das **vollständige tatsächliche**
`--version`-Banner, einschließlich Build-Angaben. Beim erstmaligen Einrichten
zuerst den zentralen Installer verwenden, dann das Banner aus dem geprüften
Installationsmanifest in den Workflow übernehmen. Ein bekannter exakter Banner
kann die fehlende Installation beim Ausführungspreflight direkt provisionieren.
Falsche Banner führen nach der Prüfung zum Abbruch, nicht zu einem Methodenwechsel.

Hier wurden nur synthetische Download-/Prozessgrenzen getestet. Der echte
2-GB-Download, CPU-/GPU-Start und ein Referenz-Docking bleiben Cluster-Abnahme.


## smina: festes statisches Release

`python -m delfin.installer --install smina` und `run_step('smina_dock', ...)`
nutzen dasselbe isolierte Rezept. Vorhandene Cluster-Module haben Vorrang;
Autoinstall-Opt-out, Reparatur mit Ownership und Prüfung vor jeder Ausführung
entsprechen dem GNINA-Pfad. Andere Versionen werden nicht automatisch geladen.

| Eigenschaft | Fester Wert |
| --- | --- |
| Rezeptversion | `2019.10.15` |
| URL | `https://downloads.sourceforge.net/project/smina/smina.static` |
| SHA-256 | `ffe5e1e78c947f76b0df8805e2c54383d0bbaf2e827a633b643a708cf682a958` |
| Größe | 9.853.920 Bytes |
| Plattform | Linux x86_64 |
| Erwartetes vollständiges Banner | `Smina Oct 15 2019. Based on AutoDock Vina 1.1.2.` |

Die Prüfsumme stammt von der [offiziellen Downloadseite](https://sourceforge.net/projects/smina/files/smina.static/download),
die Bytezahl aus dem [Workshop der GNINA-Entwickler](https://gnina.github.io/gnina/rsc_workshop2021/).
Der Dateiname ist upstream veränderbar; geänderte Bytes werden abgelehnt,
nicht als Update akzeptiert. Der Datumsname ist keine semantische Versionsnummer:
der Installer prüft deshalb das vollständige Banner statt einer Teilzeichenfolge.

Dieses ältere Binary ist nicht mit dem aktuellen smina-Quellstand gleichzusetzen.
Der Maintainer beschreibt einen späteren Fix für die Zufallsinitialisierung von
OpenBabel bei geladenen Liganden im [Upstream-Fehlerbericht](https://sourceforge.net/p/smina/discussion/help/thread/8010aea28d/).
Ein gesetzter Docking-Seed allein belegt deshalb für dieses Release keine
Reproduzierbarkeit sämtlicher Ligandenpräparationen. Download, Host-Kompatibilität,
Version und wissenschaftliche Referenzfälle bleiben auf dem Cluster abzunehmen.
Hier wurden nur synthetische Download-/Prozessgrenzen getestet.
