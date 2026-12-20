# AGENTS.md — rlab-stats

R analysis package for the plant trial. R 4.4, renv-locked.

## Restore & run
- `Rscript -e 'renv::restore()'` before anything else.
- `Rscript -e 'devtools::test()'` — testthat suite.
- Reproduce a figure: `Rscript figures/fig3.R` writes to `figures/out/`.

## House rules
- Data are read-only. Raw CSVs in `data/raw/` are checksummed
  (`data/raw/CHECKSUMS.md5`); a run must not touch them.
- Derived tables go to `data/derived/`, always regenerable from raw.
- Statistical decisions (test choice, multiplicity correction) belong in
  `analysis_plan.md` with the protocol amendment number, not inline.
- Every figure script starts by setting the seed and calling
  `checks::verify_raw()`.

## Reviews
Plot code is reviewed like code: no ad-hoc filtering inside plotting calls;
filter in a script step that writes a derived table first.
