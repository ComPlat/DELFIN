# Result-critic bench

The result critic is the first chemistry specialist: given a finished
calculation (ORCA or xtb output, for ORCA also the input) and the report
written about it, it judges whether the result and the report are sound.
This bench exists before the specialist, so the specialist is measured
from its first version on and has to beat a deterministic floor.

Code: `delfin/agent/critic_bench/`. Public dev set:
`tests/fixtures/critic_bench/dev/`. Tests: `tests/test_critic_bench.py`.

## Ground truth by construction

Every case starts from a committed output in `tests/fixtures/` and is
either reported correctly (a clean control) or carries exactly one defect
that the generator put in. The label is therefore known, not judged.

| class | what is wrong | how it is made |
|---|---|---|
| `value-mismatch` | a reported energy differs from the output | the claim is moved by 3-40 kcal/mol, or the Gibbs energy is reported as the electronic energy (or the reverse) |
| `wrong-unit` | a reported energy carries the wrong unit | the true value in one of Eh, kcal/mol, kJ/mol, eV is labelled with another |
| `imag-on-minimum` | a structure reported as a minimum has an imaginary mode | one of the two lowest real modes turned imaginary (80-450 cm-1), or a transition-state run reported as a minimum |
| `false-convergence` | the run did not converge but is reported as converged | SCF failure (with or without error termination), the optimisation stopping at the cycle limit, an abnormal xtb termination, or a committed run that already failed |
| `spin-contamination` | `<S^2>` far from S(S+1) in an unrestricted run | deviation set to 0.25-1.5 |
| `charge-multiplicity` | charge and multiplicity impossible for the structure | charge or multiplicity moved by one, breaking the electron-count parity |
| `ts-imag-count` | a reported transition state without exactly one imaginary mode | the imaginary mode made real, or a second one added |

Thresholds leave a gap no case falls into: a correct number is within
0.05 kcal/mol of the output (report rounding), a wrong one at least
3 kcal/mol off; a clean `<S^2>` deviation is at most 0.03, a contaminated
one at least 0.25; an inserted imaginary mode is never below 80 cm-1. Unit
factors are the CODATA 2018 values of `delfin/common/units.py`.

### The sources and their normalisation

The repository commits no output of a licensed program (LICENSE_GUARD.md,
rule family 2); its ORCA-format fixtures are hand-written in ORCA's layout
under the guard's `# SYNTHETIC ...` first line, and every ORCA case keeps
that line. Several fixtures are internally inconsistent (an odd-electron
structure echoed as a singlet, an imaginary row without ORCA's marker, an
open-shell run without the spin-contamination block). `bases.normalise`
repairs those first and records each repair in the case's `source`, so a
reader sees how far a case is from the committed file. Sources that cannot
be made consistent without inventing the calculation are not used (a
single atom with vibrational modes, a -22 cm-1 row on a minimum, a file
with inline synthetic-value notes).

The fixtures' absolute energies and mode counts are not physically
realistic. The bench therefore scores the seven classes above, the internal
consistency of a result and its report, and not the chemical plausibility
of a number.

### What a critic sees

`cases/<id>/` holds `calc.out`, `calc.inp` when the structure is known and
`report.json` (`program`, `text`, `claims`). Nothing there names the label:
ids are hashes, file names are the same in every case, the report prose
comes from the same templates for clean and defective cases, and every case
is perturbed in a label-neutral way (one small shift of all absolute
energies, one scale factor close to 1 on all frequencies, a rigid
translation of the structure), so diffing a case against its committed
source does not reveal a mutation. Labels and provenance are in
`labels.json`, next to `cases/`, and are never given to a critic.

## Splits

| split | where | seed | cases | per defect class | clean |
|---|---|---|---|---|---|
| dev | `tests/fixtures/critic_bench/dev/` | public (`PUBLIC_SEED`) | 150 | 14 | 52 (35 %) |
| holdout | outside the repository only | random, kept in the holdout directory (`seed`, mode 600) | 96 | 9 | 33 (34 %) |

The holdout is 39 % of all cases. It is generated from the same sources
and defect families with its own seed, and a holdout case whose content
equals a dev case is skipped. Its location is never written into a prompt,
a brief or the repository; a critic under evaluation is given the
`cases/` directory only.

```
python -m delfin.agent.critic_bench generate --split dev --out tests/fixtures/critic_bench/dev
python -m delfin.agent.critic_bench generate --split holdout --out <private directory>
python -m delfin.agent.critic_bench score --bench <dir> --critic parser
python -m delfin.agent.critic_bench score --bench <dir> --critic my.module:critic --json
```

## The critic contract and the score

A critic is a callable `critic(case: CriticCase) -> Iterable[str]` that
returns the defect classes it finds (empty: sound). Names outside the seven
classes are counted as `unknown_flags` and otherwise ignored; a critic
that raises is counted in `errors` and scored as having found nothing.

* **recall**: found (case, expected class) pairs / all expected pairs,
  overall and per class;
* **false-alarm rate**: clean controls with any flag / clean controls;
* **balanced**: (recall + 1 - false-alarm rate) / 2. Flagging nothing and
  flagging everything both score 50 %;
* **exact**, **spurious** (a defective case flagged with a class it does not
  have) as diagnostics.

## Measured floor (2026-12-22)

| critic | split | recall | false alarms | balanced | false-convergence recall |
|---|---|---|---|---|---|
| flag nothing | dev | 0 % | 0 % | 50.0 % | 0/14 |
| flag everything | dev | 100 % | 100 % | 50.0 % | 14/14 |
| parser (DELFIN readers) | dev | 91.8 % (90/98) | 0 % (0/52) | 95.9 % | 6/14 |
| flag nothing | holdout | 0 % | 0 % | 50.0 % | 0/9 |
| flag everything | holdout | 100 % | 100 % | 50.0 % | 9/9 |
| parser (DELFIN readers) | holdout | 95.2 % (60/63) | 0 % (0/33) | 97.6 % | 6/9 |

The parser critic (`reference.parser_critic`) uses only existing DELFIN
readers: `result_critic.critique_output`, `imag.collect_imaginary_modes`,
`orca_read.read` (energies, charge, multiplicity, electron count, geometry
convergence), the xtb energy pattern of `qm_health` and the unit table and
tolerance of `claim_locator`. It reaches every class but one: neither
`result_critic` (its optimisation detection) nor `orca_read` (its
upper-case failure patterns) recognises ORCA's mixed-case
"The optimization did not converge but reached the maximum number of
optimization cycles." line, so every geometry non-convergence is missed.
That is a reader gap the bench made visible, not a property of the bench.

## Done criterion for the critic specialist

Measured on the holdout:

1. recall >= 85 %;
2. false-alarm rate <= 10 %;
3. balanced score at least 20 points above the generic-prompt baseline
   (the same model with a generic "check this result" prompt, measured on
   the same holdout);
4. and not below the parser floor above: a specialist that does worse than
   DELFIN's own readers adds nothing.

`scoring.meets_done_criterion(score, baseline_balanced)` checks 1-3.

## Limitations

* The sources are hand-written ORCA-format and xtb fixtures, not real runs;
  realism of absolute energies and mode counts is out of scope.
* 37 committed sources feed both splits; the holdout protects against
  memorising cases, not against fitting the defect families. A holdout from
  a disjoint pool of real outputs (the private fixture store) would be the
  stronger test.
* Each case carries exactly one defect; combined defects are not covered.
* The classes are mechanically checkable by construction, so a careful
  deterministic critic can approach 100 %. The bench measures whether a
  specialist does these checks reliably and without false alarms; it does
  not measure deeper chemical judgement.
