# DELFIN.md — climate-notebooks

Jupyter notebooks analysing station climate data, plus the `cnb` package.

## Order of execution
- `notebooks/01_ingest.ipynb` → `02_clean.ipynb` → `03_trends.ipynb`.
- The numbered prefix is the execution order; keep it when adding one.
- `papermill` runs the chain headless: `make report` executes all three
  and writes `report/summary.html`.

## House rules
- A notebook must run top-to-bottom with restarted kernel; CI checks this
  with `nbmake`.
- Hard-coded paths are forbidden: read locations from `config.toml`.
- Plots use the shared style in `cnb/plotting.py` so every figure in the
  report looks the same.
- Clear outputs before committing: `make clean-outputs`.

## Data
Station CSVs are fetched by `01_ingest.ipynb` from the public NOAA endpoint
listed in `README.md`; the cleaning steps are pure and unit-tested in
`tests/test_clean.py`.
