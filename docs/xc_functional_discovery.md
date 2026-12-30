# Compact XC discovery foundation (draft)

The target is a very fast, accurate, lightweight functional. This opt-in prototype
establishes a measurable evaluation loop; it does not claim to have discovered a
better functional. A successful scientific result must improve the accuracy/cost
tradeoff against strong baselines on independent data, while remaining stable in
self-consistent calculations.

For DELFIN swarm/framework integration, use the native application and fixed
trial requests documented in [the architecture](xc_method_development_architecture.md).
The standalone CLI below remains useful for small evaluator diagnostics.

## What runs now

- Strict, versioned JSON candidates and reaction datasets; no generated Python or
  unrestricted expression evaluation.
- CPU PySCF reference calculations and a two-parameter semilocal PBE exchange
  template with fixed Libxc PBE correlation. The default parameters reproduce
  PBE; changing them is an experiment, not evidence of improvement.
- JAX float64 differentiation of exchange energy **per volume**, returning the
  energy **per electron** and rho/sigma derivatives expected by PySCF.
- Self-consistent (`scf`) or reference-density (`frozen`) energy evaluation.
- A bounded, sequential candidate screen with persisted individual results and
  an exploratory error/wall-time Pareto frontier for self-consistent runs.
- Failure accounting, implementation/dataset/candidate/settings fingerprints, software versions,
  explicit train/validation/test labels, and exclusive JSON output publication.

There is no dispersion, geometry optimization, nuclear force/Hessian support,
GMTKN55 importer, WTMAD-2 implementation, optimizer, persistent density cache,
LLM agent, or PySR integration yet. Baseline Libxc calculations support RKS/UKS;
the custom JAX template supports closed-shell RKS and first/second density derivatives.
Density fitting, explicit SCF strategies/fallbacks, repeated nested timing and
process-parallel species evaluation are configurable. The optional GPU4PySCF
path supports Libxc DIIS; custom JAX families remain CPU-only. GPU parity requires
validation on suitable hardware. This draft is not a production electronic-structure
method.

## Quick start

Use a separate environment from the dashboard, from the repository root:

```sh
python -m venv .venv-xc
. .venv-xc/bin/activate
python -m pip install -r examples/xcfit/requirements.txt
python -m delfin.xcfit --dataset examples/xcfit/smoke.json \
  --candidate examples/xcfit/pbe_x.json --validate-only
python -m delfin.xcfit --dataset examples/xcfit/smoke.json \
  --candidate examples/xcfit/pbe_x.json --basis sto-3g \
  --output /tmp/xc-pbe-scf.json
python -m delfin.xcfit.screen --dataset examples/xcfit/smoke.json \
  --candidates examples/xcfit/pbe.json examples/xcfit/pbe_x.json \
  --basis sto-3g --output-dir /tmp/xc-screen
```

Choose a new output filename/directory for each run. Exit status is nonzero for
failed calculations; a valid report is still produced with the failure details.
`--validate-only` checks the schema without importing PySCF or JAX. It does not
validate molecular electron counts, basis availability, or physical correctness.

**The example is an identity smoke test:** two identical H2 geometries have an
exact zero energy difference. A zero error here establishes no chemical accuracy.
No literature benchmark values are fabricated or bundled.

## Candidate contract

`family=libxc` accepts an XC identifier for reference calculations. `family=pbe_x`
accepts only `mu` and `kappa` (defaults 0.2195149727645171 and 0.804). Its enhancement
factor is `Fx = 1 + kappa - kappa / (1 + mu*s²/kappa)`, with
`s² = sigma / (4*(3*pi²)^(2/3)*rho^(8/3))` and `sigma=|grad rho|²`.
The draft bounds `0 < mu <= 1` and `0 < kappa <= 0.804` limit this template's
search space; they do not prove all exact constraints or transferability.

Numerical vacuum handling masks exchange below rho=1e-14 in atomic units.
Energy and derivatives are zero in that branch; the cutoff is not globally
smooth. Grid/vacuum sensitivity and forces must be validated before broad use.
JAX x64 is enabled on first use and therefore affects JAX in the current process;
use the dedicated CLI environment. Compilation and host/device transfers may make
this research implementation slower than native Libxc. A compact formula alone
does not demonstrate a fast implementation.

## Data, scoring and split discipline

Atoms are `[element, x, y, z]` in Angstrom. `spin` means `N_alpha - N_beta`, not
multiplicity. Reactions map species IDs to stoichiometric coefficients, with
products positive and reactants negative. Targets are kcal/mol; species total
energies are Hartree. The conversion factor is recorded in source as
627.5094740631 kcal/mol per Hartree. Dataset `source` must identify reference
provenance and version. Keep raw reference documents alongside real datasets.

A species ID cannot appear in multiple splits. This catches direct ID leakage,
but not renamed duplicate geometries or related chemical families. Real dataset
curation must group those before splitting and audit overlap with other published
training datasets. Charge/element balance is not yet audited by this importer.

A single-candidate test run requires `--split test --final-test`. Screening does
not expose a test-split option. This is an accidental-use guard, not an access
control system: future agents must receive only train/validation artifacts, with
final-test evaluation held separately. Repeated test feedback makes the test set
part of development.

Metrics are reaction MAE, maximum absolute error and per-subset MAE. One failed
required species invalidates the aggregate metric; difficult cases are never
silently dropped. These values are **not WTMAD-2**. A GMTKN55 adapter must specify
the dataset revision, complete scope, subset counts and corrected normalization
before reporting WTMAD-2. GMTKN55 alone cannot certify transition-metal chemistry.

Frozen mode converges the chosen reference XC (default PBE), then evaluates the
candidate total energy on its density matrix without candidate SCF relaxation.
`candidate_scf_converged` is null, and SCF cycle counts refer to the reference.
Frozen screening cannot enter the self-consistent accuracy/time frontier.

## How to measure lightweight performance

Keep hardware, threads, basis, grid, tolerances, dataset and software fixed.
The report preserves those settings and software versions, but the platform/CPU
strings are not a complete hardware inventory. Record the machine model, CPU,
RAM and accelerator explicitly in a real benchmark campaign.

Wall time includes setup and JAX compilation; frozen mode also includes reference
SCF. The screen retains nondominated candidates (no other successful candidate is
both at least as accurate and at least as fast, and strictly better in one).
Single-run timings are noisy and order-dependent. Repeat and randomize order;
measure warm XC throughput, total SCF runtime, peak memory and failure rate
separately before making speedup claims. Do not rank frozen and SCF timings together.
The PBE control is fixed and tiny; reviewed family plugins must also
record expression size, parameters, expensive operators and generated-code cost.

## Numerical acceptance and next milestones

```sh
python -m pip install pytest
python -m pytest --noconftest -q tests/test_xcfit.py
```

Contract tests run without the optional numerical engines. Numerical tests skip
if those engines are missing; skipped tests are not evidence of numerical parity.
The dedicated CI job installs both engines, verifies the imports, and runs:

1. Exchange energy and rho/sigma derivatives against Libxc PBE and finite differences.
2. Uniform-density limit and uniform coordinate scaling of exchange.
3. Self-consistent and frozen H2 energy reproduction against Libxc PBE.

Next development gates:

1. Broader grid/spin/vacuum and SCF robustness tests; spin-polarized custom exchange.
2. A versioned real-data importer with family-level splits and known-baseline reproduction.
3. Reusable density/grid caches with complete protocol keys and precision checks.
4. D4 with explicit candidate-specific damping and an energy-term audit.
5. Bounded parameter optimization, then a constrained expression representation for
   PySR and LLM proposals; both use the same evaluator and compute budget.
6. Meta-GGA ingredients only after the GGA derivative path is verified; evaluate
   r²SCAN-based candidates, r²SCAN-3c as a full-method reference, and versioned Skala.
7. GPU and native compiled XC kernels with CPU parity, measured throughput and memory.

References for the design: [SyFES](https://arxiv.org/abs/2203.02540),
[GradDFT](https://arxiv.org/abs/2309.15127),
[PySCF custom XC](https://pyscf.org/pyscf_api_docs/pyscf.dft.html),
[GMTKN55](https://www.chemie.uni-bonn.de/grimme/de/software/gmtkn/gmtkn55),
[Skala timing protocol](https://microsoft.github.io/skala/benchmarks/index.html).

## Execution contract

The full numerical settings are accepted by `python -m delfin.xcfit --help` and
`python -m delfin.xcfit.screen --help`; `prepare --settings` reads the same fields
from JSON. For bounded parallel **candidate** execution, use
`xc_development_batch` from [the architecture](xc_method_development_architecture.md).
The diagnostic `screen` CLI remains sequential across candidates. Setting
`workers` parallelizes its species, not the candidate list. Native trial execution
provides the process-tree RSS/wall watchdog; the direct diagnostic CLI does not.

`solver=newton` or `fallback=newton` requires second density derivatives.
`stability=true` performs internal stability analysis and rejects unstable results.
`density_fit=true` enables PySCF density fitting; `auxbasis` can pin its auxiliary
basis. These choices change the measurement protocol and must match between
candidate and baseline. `warmup_runs=1,repeats=3` is a useful measurement setup,
not a claim of statistical significance. Reports retain raw measurements and all
SCF attempts. Throughput and per-species latency are reported separately.

## Versionierte Benchmark-Auswertung und physikalische Vorprüfung

Ein Datensatz darf jetzt ein optionales `benchmark`-Objekt enthalten:

```json
{
  "schema_version": 1,
  "source": "DOI / unveränderliche Datenquelle",
  "revision": "konkrete Datenrevision",
  "scale_kcal_mol": 56.84,
  "subsets": {"subset_name": 10.0}
}
```

Die Zahlen sind ein Schema-Beispiel, keine gelieferten GMTKN55-Referenzdaten.
`subsets` enthält die mittleren absoluten Referenzenergien der kuratierten
Referenz-Teilmengen in kcal/mol. Diese Normalisatoren werden vor der Optimierung
festgelegt, nicht aus erfolgreichen Rechnungen oder dem aktuellen Split neu
berechnet. Der native Runner ergänzt bei vollständig erfolgreichen Rechnungen
`metrics.benchmark.selected_wtmad2_kcal_mol`:

`scale / N * sum(abs(error_r) / mean_abs_reference_subset(r))`.

Revision, Quelle, Normierung, Referenz-Digest und ausgewertete Teilmengengrößen
werden mit ausgegeben. Ein fehlgeschlagenes Molekül verhindert weiterhin die
Gesamtbewertung. Der Wert bezeichnet nur die ausgewählten Reaktionen und ist
**kein Nachweis einer vollständigen GMTKN55-Auswertung**. Der bestehende
Pareto-Vergleich verwendet weiterhin MAE und Laufzeit, nicht automatisch diese
neue gewichtete Metrik.

Die Originalpublikation verwendet 56.84; die aktuelle Grimme-Lab-v1-Referenz
beschreibt eine korrigierte Normierung von 57.82 und v2 geänderte Referenzdaten.
Deshalb wird keine Normierung implizit gewählt:
https://github.com/grimme-lab/GMTKN55/tree/v1
Originalpublikation: https://doi.org/10.1039/C7CP04913G.

Kuratierte Reaktionstabellen lassen sich importieren:

```sh
python -m delfin.xcfit.import_benchmark --reactions reactions.csv \
  --species species.json --benchmark normalizers.json \
  --name curated-set --source 'DOI and source revision' --output dataset.json
```

Die CSV besitzt genau `id,subset,split,stoichiometry,reference_kcal_mol`.
`stoichiometry` ist ein korrekt CSV-quotiertes JSON-Objekt. `species.json`
verwendet die vorhandenen Atom-/Ladungs-/Spin-/Gruppenverträge. Quelldatei-Hashes
werden aus exakt denselben einmal eingelesenen Bytes gebildet, die der Import
verarbeitet; eine zwischenzeitliche Dateiänderung vermischt keine Datenstände.
Split-Leakage wird wie bei nativen Datensätzen abgewiesen.
Dies ist ein Import kuratierter Tabellen, kein automatischer Download oder
Parser aller historischen GMTKN55-Rohformate. Referenzdaten, chemische Zustände
und eine vollständige Abdeckungsprüfung bleiben separat zu kuratieren.

```sh
python -m delfin.xcfit.physical --candidate examples/xcfit/pbe_x.json
```

Diese explizite JAX-Prüfung untersucht PBE-Austausch auf einem begrenzten
Dichte-/Gradientengitter: homogenen Grenzfall, Enhancement-Grenzen,
Koordinatenskalierung, erste Ableitungen gegen finite Differenzen, endliche
zweite Ableitungen und die inaktive Dichteschwelle. Exitcode 1 bedeutet einen
fehlgeschlagenen Check. Sie ersetzt weder SCF-/Gitterkonvergenztests noch
Korrelations-, Spin- oder Molekülbenchmarks und beweist keine Bedingungen für
alle möglichen Dichten. Die numerische CI führt sie mit installiertem JAX aus.
Methodischer Bezug zur Kombination von Bedingungen und numerischer Stabilität:
https://arxiv.org/abs/2008.03374 (r²SCAN). Symbolische Optimierung nach
https://arxiv.org/abs/2203.02540 bleibt ein nächster Schritt; dieser Ausbau
implementiert noch keinen autonomen Suchlauf oder persistenten Dichtecache.

Nichtendliche Reaktionsenergien oder Fehler sowie überlaufende gewichtete
Metriken führen zu einem fehlgeschlagenen Versuch ohne Gesamtscore. Vorhandene
Molekülergebnisse bleiben im Bericht erhalten; boolesche Werte werden nicht als
Energien akzeptiert.

### Fortschritt laufender Batches

Jeder Batch veröffentlicht unter `progress/` fortlaufend nummerierte, atomar
und exklusiv geschriebene JSON-Ereignisse. `queued` nennt alle Versuche in
Request-Reihenfolge; `started` nennt Versuch, CPU-Affinität, RAM und GPU-Index;
`succeeded` beziehungsweise `failed` erscheint erst nach dem zugehörigen
`result-NNN.json`. Dadurch kann der Schwarm Fortschritt ohne Zugriff auf
unfertige Ergebnisdateien beobachten. Ein `started` ohne Abschlussereignis
ist bei einem Prozessabbruch **unbekannt**, kein Erfolg. Die Ereignisse
sind Beobachtungsdaten, keine automatische Wiederaufnahme oder neue Queue.
