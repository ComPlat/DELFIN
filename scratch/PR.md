# r-w201-a1: Classic/manual job population and the OCCUPIER file rewrite each exist once

## Prediction BEFORE measuring (rule 3)

- Control run of the 36 consumer suites + the census freeze test on the
  untouched tree: I predict **all pass, 0 failures** (these are CI-gated
  suites on main). If anything fails here it is pre-existing and must be
  reported, not blamed on my change.
- After folding: I predict the clone-size rows
  `classic.py::_populate_classic_jobs|_populate_manual_jobs` (1213) and
  `cli.py` OCCUPIER rewrite (not currently in the fixture — the inline block
  in `main()` is too small to be a cluster member on its own) drop or
  disappear from `tests/fixtures/duplication_census.txt`.
- Mutation proof: 3 mutants on the folded shared code, all killed by the new
  tests + existing consumer tests.

## Control run (untouched tree)

(measurement appended below after the run)
