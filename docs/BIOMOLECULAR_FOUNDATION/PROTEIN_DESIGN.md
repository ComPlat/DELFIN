# ProteinMPNN: Design, Ergebnisprüfung und Weiterverwendung

Der Backend `proteinmpnn` führt den Adapter `proteinmpnn_design` über denselben
`run_step`-/DAG-Pfad wie die übrigen Bausteine aus. Er erzeugt ein geprüftes
`sequence_set`. Die Konverter `design_to_esmfold`, `design_to_alphafold2`,
`design_to_alphafold_multimer`, `design_to_alphafold3`, `design_to_colabfold`,
`design_to_boltz2` und `design_to_chai1` wählen daraus einen expliziten Sample und
explizite Ketten für native Prediction-Eingaben. Nur ESMFold hat in diesem Stand
bereits einen ausführbaren nachfolgenden Predictor. Die anderen Konverter sind
Eingabeexporte, keine neu implementierten Inferenz-Engines.

## Bereitstellung und Identität

Es gibt für ProteinMPNN noch kein verwaltetes Installationsrezept. Ein vorhandener
Python-Interpreter mit passenden PyTorch-/NumPy-Versionen, die zwei geprüften
Upstream-Quelldateien und lokale Modellgewichte müssen explizit bereitgestellt
werden. Der Adapter lädt weder Programme noch Gewichte herunter. `python` ist der
absolute Interpreterpfad einer vorbereiteten Umgebung; `torch_version` und
`numpy_version` müssen deren genaue Distributionsversionen nennen. Der Worker
läuft isoliert über die bestehende Prozessverwaltung mit Timeout und Logdatei.

Die unterstützte Quelle ist der
[Upstream-Commit `8907e6671bfbfc92303b5f79c4b5e6ce47cdef57`](https://github.com/dauparas/ProteinMPNN/tree/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57).
Die folgenden SHA-256-Werte sind im Code fest eingetragen. Ein geänderter Quelltext
wird auch dann abgelehnt, wenn jemand dessen Hash im eigenen Manifest aktualisiert.

```json
{
  "schema_version": 1,
  "engine": "proteinmpnn_code",
  "files": [
    {
      "path": "protein_mpnn_run.py",
      "sha256": "61f2c519a7f73fa12da9eb90da97b97ec2f8d5f31d42605639c7600cbd321cbe"
    },
    {
      "path": "protein_mpnn_utils.py",
      "sha256": "74c8f9b7553422a7a0bbd705874844ee103c8926c2c96f154a87e0b824071e1b"
    }
  ]
}
```

Das Gewichtsmanifest verwendet dieselbe Form, aber `engine: "proteinmpnn"` und
beispielsweise `path: "vanilla_model_weights/v_48_020.pt"`. Sein `sha256` ist der
vom Betreiber geprüfte Hash der bereitgestellten lokalen Datei. Er ist eine
aufgezeichnete Asset-Identität, kein Beleg für die Herkunft oder wissenschaftliche
Eignung beliebiger Gewichte. Unterstützte Vollbackbone-Modellnamen sind
`v_48_002`, `v_48_010`, `v_48_020` und `v_48_030`; CA-only-/Soluble-Modelle und
stille Modellwechsel sind nicht Teil dieses Adapters.

Vor Start werden Quellen und Assets geprüft. Der Worker prüft die tatsächlich
kopierten Bytes erneut. Er führt die Upstream-Skripte aus einem sicher benannten
temporären Quellverzeichnis aus, weil deren Git-Versionsabfrage einen Shell-Aufruf
mit dem Skriptpfad enthält. DELFIN verändert den gepinnten Upstream-Code nicht.
Code und Gewichte werden nicht mit DELFIN ausgeliefert; die Upstream-Quelle steht
unter der [MIT-Lizenz](https://github.com/dauparas/ProteinMPNN/blob/8907e6671bfbfc92303b5f79c4b5e6ce47cdef57/LICENSE).

## Eingabe und explizite Entscheidungen

- `backbone_file`: ein PDB-/mmCIF-Modell mit kanonischen Proteinresiduen und
  vollständigen, eindeutigen N/CA/C/O-Atomen mit positiver endlicher Besetzung. Altlocs, Modifikationen,
  Nichtprotein-Komponenten, berichtete fehlende Residuen, Nummerierungslücken
  und Liganden-Verbindungen werden abgelehnt. Auswahl und Vorbereitung sind
  eigene vorgeschaltete Schritte. Eine fehlende Annotation beweist keine
  experimentelle Vollständigkeit des Backbones.
- `designed_chains`: ursprüngliche Ketten-IDs, die neu entworfen werden sollen.
  Alle übrigen Ketten bleiben Kontext mit ihrer ursprünglichen Sequenz.
- `fixed_positions`: Dictionary ursprünglicher Ketten-IDs mit festen **1-basierten
  Positionen innerhalb der jeweiligen Kette**, nicht PDB-Residuenummern.
  `{}` bedeutet keine zusätzlich fixierten Positionen. Mindestens eine Position
  muss designbar bleiben.
- `seed`: positive Ganzzahl. Null wird abgelehnt, da Upstream dann zufällig wählt.
- `num_sequences`, `batch_size`: positive Ganzzahlen; die Samplezahl muss durch
  die Batchgröße teilbar sein. Upstream würde sonst still abrunden.
- `temperature`: positive endliche Sampling-Temperatur, keine MD-Temperatur.
- `device`: `cpu` oder `cuda:N`. N ist ein Index innerhalb einer vorhandenen
  `CUDA_VISIBLE_DEVICES`-Zuteilung; ein fehlendes/unzulässiges GPU-Gerät löst
  keinen stillen CPU-Ersatz aus. Die CPU-Threadzahl folgt `cores`.

Kettennamen werden für den nativen PDB-Parser auf einzelne Zeichen abgebildet,
Residuen innerhalb einer Kette fortlaufend nummeriert. Das Mapping bewahrt die
ursprüngliche Kette, Residuenummer, den Insertionscode und die Aminosäure.
Die native Datei enthält nur Backbone-Atome und PDB-Koordinatenpräzision (0,001 Å);
das vollständige Original bleibt als separates gehashtes Artefakt erhalten.

## Ausgaben und Nutzung im Agenten-Workflow

`sequence_set.json` enthält Original-/Native-Dateihashes, Mapping, Einstellungen,
alle erzeugten Sequenzen einschließlich fester Kontextketten, die Original-Scores,
Laufzeit-/Quell-/Asset-Identität und `scientific_validation: "not_performed"`.
Samples müssen vollständig und in Reihenfolge vorliegen. Native Referenzsequenz,
Kettenlisten, Modellname, Seed, Temperatur, Sequenzlängen, Aminosäurealphabet,
feste Positionen und Sequenz-Recovery werden geprüft. Scores sind dimensionslose
mittlere negative Log-Wahrscheinlichkeiten; sie sind weder Bindungsaffinitäten
noch Energien. Doppelte erzeugte Sequenzen sind erlaubt und werden nicht versteckt.

Ein nachfolgender Konverter verlangt `sequences_file`, `sample_id`, `chains`,
`seeds` und `msa_policy`. Er validiert das gesamte Bundle erneut, wählt ausdrücklich
aus und verwendet den vorhandenen engine-spezifischen Exporter. Dessen Grenzen
bleiben bestehen: beispielsweise genau eine Kette für ESMFold und die derzeitige
ColabFold-Eingabe. Der Exportbericht bewahrt das Mapping der ursprünglichen
Ketten zu den neuen Entity-IDs und den Hash des verwendeten Design-Sets.

Der folgende Knoten kann hinter `proteinmpnn` stehen:

```json
{
  "id": "fold_input",
  "backend": "design_to_esmfold",
  "inputs": {"sequences": "design.sequences"},
  "settings": {
    "sample_id": 1,
    "chains": ["A"],
    "seeds": [9],
    "msa_policy": "single_sequence"
  }
}
```

Danach folgen `esmfold` mit `request: "fold_input.request"`, `select_model` und
`visualize`. Der Predictor benötigt weiterhin seine eigenen Versionen, Assets,
Ressourcen und denselben ausdrücklich gewählten Prediction-Seed; ein FASTA
kodiert keinen Seed. Dieser vollständige Pfad ist mit ersetzten Inferenzprozessen
getestet, einschließlich echter Artefaktprüfung und Viewer-Erzeugung.

Erzeugte ESMFold-FASTAs tragen `molecule=protein` im Header. So werden gültige
kurze Proteindesigns wie `MD` nicht anhand überlappender DNA-Ambiguitätscodes
fehlklassifiziert. Ungültige Aminosäuren und widersprüchliche Typangaben bleiben
Fehler. Ungekennzeichnete, mit DNA/RNA mehrdeutige Datensätze bleiben konservativ
abgewiesen; der Leser rät keine wissenschaftliche Identität.

## Abnahme und verbleibende Grenzen

Die Tests ersetzen ausschließlich externe Quellen-/Gewichts-/Prozessgrenzen;
kein echtes ProteinMPNN, PyTorch-Modell, Download oder Clusterjob wurde ausgeführt.
Cluster-Abnahme muss CPU/GPU, Thread-/Scheduler-Zuteilung, Torch-/NumPy-Kompatibilität,
Modellgewichte, Monomer/Multimer, feste Positionen, Fehler/Timeout und den
Design→Faltung→Viewer-Pfad mit einem benannten Referenzfall bestätigen.

Tied positions/Symmetrie, PSSM-/Kompositionsrestriktionen, nichtkanonische Chemie,
Ligand-konditioniertes Design und automatische Laufzeitinstallation bleiben
Ausbau. Eine entworfene Sequenz ist kein experimenteller Funktionsnachweis und
kein Beleg für Faltbarkeit, Stabilität oder Bindung.
