LATEXMK=latexmk
TARGET=manuscript
PYTHON?=python3

.PHONY: techref ci-test ci-figures-dev all pdf figures figures-main si-figures trajectories numbers check-numbers clean data links check-impl-map loop-record figures-loop sd-map

# `all` regenerates data/numbers.tex if the registry changed, checks every number, resolves
# the code links of the Implementation map, then builds; last, the map is exported again so
# that its label numbers come from the fresh manuscript.aux.
all: check-numbers links pdf techref sd-map

# Code links of the Implementation map (si_implementation.tex, Note 14, printed with every link;
# also exported as Supplementary Data SD_implementation_map.html/.csv):
# every \RepoFile / \RepoSym
# becomes a GitHub link to the file (and line) at ONE pinned commit.  The commit lives in
# data/repo.tex (generated; the only place); the line numbers in data/impl_map_lines.tex
# (generated; never typed).  Fails on any path/symbol not found at the commit.
#   make links                           # re-resolve at the pinned commit
#   make links REPO_COMMIT=<hash>        # CODE FREEZE: pin the freeze commit once, then `make`
#   make links VERIFY=10                 # + curl 10 random public links from GitHub raw
# WEDDELL (delfin/weddell/...) and the paper code (harness/, bench_competitors/, data/,
# figures/, theory/, tools/ -> paper/ in the same release) are resolved against the prepared
# release branch and print WITHOUT a link until the merge commit is pinned:
#   make links WEDDELL_COMMIT=<merge sha> && make all     # AFTER THE RELEASE SQUASH MERGE
#   make links STRICT=1                  # fail while any name is unlinked or a placeholder
#   (PAPERCODE_DIR=<dir>, PRIVATE_SRC=<agent_workspace ref>, WEDDELL_BRANCH=<branch> override pins)
# Report: tools/impl_map_links_report.md; manifest of the cited paper code: tools/paper_code_manifest.tsv.
links:
	$(PYTHON) tools/impl_map_links.py $(if $(REPO_COMMIT),--commit $(REPO_COMMIT),) $(if $(VERIFY),--verify $(VERIFY),) \
	  $(if $(WEDDELL_COMMIT),--weddell-commit $(WEDDELL_COMMIT),) $(if $(WEDDELL_BRANCH),--weddell-branch $(WEDDELL_BRANCH),) \
	  $(if $(PAPERCODE_DIR),--paper-dir $(PAPERCODE_DIR),) $(if $(PRIVATE_SRC),--private-src $(PRIVATE_SRC),) \
	  $(if $(STRICT),--strict,)
	$(PYTHON) tools/impl_map_export.py
	$(PYTHON) tools/sd_notation_export.py

# Supplementary Data SD_implementation_map.html/.csv from si_implementation.tex, data/repo.tex,
# data/impl_map_lines.tex, data/numbers.tex and manuscript.aux (same URLs as the LaTeX macros).
sd-map:
	$(PYTHON) tools/impl_map_export.py
	$(PYTHON) tools/sd_notation_export.py

# Full check of the Implementation map: links resolved, every name present at the pinned
# commit (WEDDELL at the release commit or branch), every equation/table/figure/mechanism of
# the paper covered (tools/impl_map_report.md); also flags names still unlinked; and the
# Supplementary Data files of the map are up to date with the map and its links.
check-impl-map: links
	$(PYTHON) tools/check_impl_map.py --ref $$(sed -n 's/^\\RepoCommitSet{\([0-9a-f]*\)}.*/\1/p' data/repo.tex) \
	  --weddell-ref $$(sed -n 's/^\\WeddellCommitSet{[0-9a-f]*}{[0-9a-f]*}{\([0-9a-f]*\)}.*/\1/p' data/repo.tex)
	$(PYTHON) tools/impl_map_export.py --check
	$(PYTHON) tools/sd_notation_export.py --check

# Numbers: data/numbers.tex is generated from the registry (never edit it by hand).
# After a new eye reading run data/build_paper_data.py (see data/README.md); it writes
# paper_numbers.json, the tables, the figures AND numbers.tex in one go.
data/numbers.tex: data/paper_numbers.json data/curated_numbers.json data/si_analysis_numbers.json data/numbers_tex.py data/supplementary/shipped_configuration.csv
	$(PYTHON) data/build_paper_data.py --numbers-only

numbers:
	$(PYTHON) data/build_paper_data.py --numbers-only

# Loop record only (verdict census, landing verdicts, curated numbers) into the existing
# paper_numbers.json, without the eye reading; then `make figures-loop` redraws Fig. 4.
loop-record:
	$(PYDATA) data/build_paper_data.py --loop-record-only

figures-loop:
	PYTHONHASHSEED=0 $(PYDATA) figures/make_main_figures.py --only fig4 --no-gallery

# Fails when any kind of link of the printed paper (code links, URLs, citations, cross-references) drops below
# data/link_count_floor.txt (tools/link_census.py), on an undefined \PN key, a stale numbers.tex, and (final mode: \paperfinaltrue in
# manuscript.tex or FINAL=1) on any \prelim{} that still holds a digit.
check-numbers: data/numbers.tex
	$(PYTHON) tools/link_census.py --check
	$(PYTHON) data/check_numbers.py

# Re-render the per-metric trajectory figures from paper_data/metric_trajectory.json.
# To refresh with new data: re-run metric_trajectory.py upstream and copy
# reports/metric_trajectory*.{json,csv} into paper_data/, then `make trajectories pdf`.
trajectories:
	cd figures && PYTHONHASHSEED=0 python3 _render_trajectories.py

figures:
	cd figures && PYTHONHASHSEED=0 python3 _render_figures.py

# Main figures 1-7 from the tables (needs the private archives for the molecule images; cached assets
# are reused) and the Supplementary figures drawn from the tables only (no recomputation).
figures-main:
	PYTHONHASHSEED=0 $(PYDATA) figures/make_main_figures.py --no-gallery

# Per-molecule bootstrap intervals of the tool comparison (data/paired_bootstrap.py): tests, and the dry run on
# the development calibration set into figures/staging (private tables in agent_workspace/PAPER_CI/out_ccdc_).
# Rerun on stage 1 after the lockbox: notes/BOOTSTRAP_INTERVALLE_RERUN_2026_11_12.md.
ci-test:
	nice -n 15 $(PYTHON) -m pytest -q data/check_paired_bootstrap.py -p no:cacheprovider

ci-figures-dev:
	bash $(HOME)/agent_workspace/PAPER_CI/dev_tabellen.sh

si-figures:
	PYTHONHASHSEED=0 $(PYDATA) figures/si_table_figures.py

pdf: check-numbers
	$(LATEXMK) -pdf -synctex=1 -interaction=nonstopmode -halt-on-error $(TARGET).tex

# Technical Reference: the complete supplementary material (techref/, frozen 1.12.2026), built with the
# preamble of manuscript.tex after the paper; each resolves the other's labels (xr-hyper), so build the paper
# again when TR numbers it cites changed (make pdf techref pdf).
techref: check-numbers
	$(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error technical_reference.tex

clean:
	$(LATEXMK) -C $(TARGET).tex
	rm -f $(TARGET).bbl $(TARGET).blg

# ONE command for the final data: every number, table and figure from the input file
# data/final_inputs.yaml (MANTA reading, competitor readings, xTB, CREST/GOAT).
#   make data                                   # data/final_inputs.yaml
#   make data FINAL=data/final_inputs_X.yaml    # another input file (FINAL=1 keeps meaning "final mode")
#   make data SKIPFIG=1                         # without the main figures (no PyMOL needed)
# then `make` (check-numbers + PDF).  Needs numpy/matplotlib/rdkit/yaml: PYDATA below.
PYDATA ?= $(shell test -x $(HOME)/micromamba/bin/python && echo $(HOME)/micromamba/bin/python || echo python3)
INPUTS ?= $(if $(filter-out 1,$(FINAL)),$(FINAL),data/final_inputs.yaml)
data:
	$(PYDATA) data/make_paper_data.py --inputs $(INPUTS) $(if $(SKIPFIG),--skip-main-figures,)

# Preprint with marked gaps: open items "[in progress: ...]", provisional text with a dagger, no colour.
preprint: check-numbers links
	$(LATEXMK) -pdf -interaction=nonstopmode -halt-on-error -jobname=preprint_open_items \
	  -usepretex='\def\PreprintGaps{1}' $(TARGET).tex
