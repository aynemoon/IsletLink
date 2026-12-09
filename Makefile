PYTHON ?= python
INPUTS ?= ../isletlink-cache
PANCREAS = $(INPUTS)/pancreas
export PYTHONPATH := src
export OPENBLAS_NUM_THREADS := 1
export OMP_NUM_THREADS := 1
export NUMBA_NUM_THREADS := 1

.PHONY: public inputs analyze figures test smoke
public: inputs
	$(MAKE) analyze
	$(MAKE) figures
	$(MAKE) test

inputs:
	$(PYTHON) scripts/references.py "$(INPUTS)"
	$(PYTHON) scripts/download_pancreas.py "$(PANCREAS)"

analyze:
	@set -e; for cohort in Segerstolpe Xin; do \
	  $(PYTHON) scripts/pancreas.py "$(PANCREAS)" --cohort $$cohort; \
	  $(PYTHON) scripts/expression.py $$cohort "$(PANCREAS)"; \
	  $(PYTHON) scripts/score.py $$cohort "$(PANCREAS)" "$(INPUTS)"; \
	  $(PYTHON) scripts/seismic.py $$cohort "$(PANCREAS)" "$(INPUTS)"; \
	done
	$(PYTHON) scripts/benchmark.py "$(PANCREAS)"
	$(PYTHON) scripts/pathways.py "$(INPUTS)"
	$(PYTHON) scripts/annotate.py --cache "$(INPUTS)/vep"
	$(PYTHON) scripts/annotate_coursework_leads.py results/tables/coursework_associations.csv.gz "$(INPUTS)/vep" results/tables/coursework_leads.tsv

figures:
	$(PYTHON) scripts/network.py
	$(PYTHON) scripts/visuals.py

test:
	$(PYTHON) -m unittest discover -s tests -v

smoke:
	$(PYTHON) scripts/smoke_cellink.py
