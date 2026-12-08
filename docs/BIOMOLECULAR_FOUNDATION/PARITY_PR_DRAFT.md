# Biomolecular workflow foundation: managed docking and checked protein design

Current scope for draft PR #746. Publication of the review fixes is authorized;
the PR remains Draft and is not authorized for merge.

The foundation makes biomolecular operations composable through DELFIN's shared
`run_step`, typed DAG, installer, process tracking, artifact validation and resume
paths. Current main `1f2d3ee5ac6fe67f449944cac3fb5753bf97f4b0` is integrated.
The catalogue has 55 contracts and 38 execution bindings. These include processing
and conversion steps; they are not 38 scientifically validated external engines.

The implemented core covers ligand/receptor processing, Vina/GNINA/smina docking,
pose validation and interaction analysis, restricted OpenMM system preparation
and dynamics, MDAnalysis statistics, offline visualization, ESMFold inference and
ProteinMPNN design. Eleven installation recipes are registered. GNINA and smina
use fixed native-artifact SHA-256 values, sizes and platform checks before
execution. Existing cluster installations retain priority; repair requires
matching ownership. ESMFold and ProteinMPNN still require externally provisioned
runtimes/assets. Full immutable transitive locks for Conda recipes remain an
installation audit item, not an already established guarantee.

ProteinMPNN checks pinned local upstream code, local asset identities, explicit
chains/fixed positions, sampling controls, CPU/GPU allocation and native results.
Seven converters expose selected designs to existing native prediction exporters.
They do not add seven inference engines. The tested design→ESMFold→model selection
→viewer path includes semantic output checks and original-chain mapping.
Explicit protein FASTA headers resolve overlapping nucleotide/amino-acid alphabets
while retaining invalid-residue and untyped-ambiguity checks.

Validation on the final local implementation: **872 passed, 8 skipped** across
53 test files, including 55 design/worker/conversion/workflow tests. Required lint,
both JavaScript viewer checks, generated connectivity-map validation and
`git diff --check` pass. The public design `run_step` regression fails on unchanged
main and passes here. The specific typed-FASTA regression fails on the previous
Bio draft and passes here; main lacks that Bio reader entirely. REVIEW.md records
the distinctions and evidence. No scientific engine, model-weight download,
package installation or cluster job was performed for this validation.

Scientific acceptance remains on the cluster: actual installation/runtime
compatibility, reference docking and MD, model inference, device allocation,
resume and browser/desktop rendering. Seventeen catalogue backends still lack
execution bindings, and the documented chemistry, periodic/NPT, QM/MM and recovery
gaps remain open. This is not a claim of complete QM parity or production
scientific validation. Details and provisioning contracts are in
INSTALLATION.md, PROTEIN_DESIGN.md and ACCEPTANCE.md.

Review correction: Slurm scripts, parameter snapshots and scheduler logs now live
in a unique sibling submission directory, leaving explicit adapter work directories
empty until execution. Three regression cases replay the generated CLI through
ProteinMPNN with synthetic engine boundaries (new, existing empty and automatic
work directories). They fail against the previous submission implementation and
pass with this fix. The focused CLI/design suite passes 89 tests; viewer checks
and the full 53-file suite pass. Metadata was generated from this checkout in a
temporary directory; no installed package was modified. Current-head GitHub CI
must be checked separately after publication.
