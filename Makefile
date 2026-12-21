# sirna-target-agent
PY ?= python3

.PHONY: help demo demo-all benchmark proximity evidence calibration figures all clean

help:
	@echo "make demo         one worked example, offline (HSD17B13 / MASH)"
	@echo "make demo-all     all four preset examples, offline"
	@echo "make calibration  simulated-world FPR / power / calibration sweep"
	@echo "make benchmark    rebuild the labelled benchmark      (network)"
	@echo "make proximity    rebuild the pathway-proximity table (network)"
	@echo "make evidence     rebuild the two-line evidence table (network)"
	@echo "make figures      redraw figures/ from results/"
	@echo "make all          calibration + figures (no network needed)"

demo:
	$(PY) demo.py HSD17B13 "metabolic dysfunction-associated steatohepatitis"

demo-all:
	@for g in HSD17B13 HAO1 APOC3 SERPINC1; do $(PY) demo.py $$g; done

calibration:
	$(PY) -c "import run_calibration" 2>/dev/null || $(PY) run_calibration.py

benchmark:
	$(PY) benchmark.py results

proximity:
	$(PY) proximity_backtest.py results results

evidence:
	@echo "Needs a GWAS Catalog client; see README 'Reproducing the results'."
	$(PY) -c "import gwas_client, run_evidence_lines as r; \
	          r.run(lambda s, max_records=300: gwas_client.associations_for_gene(s, max_records=max_records))"

figures:
	$(PY) make_figures.py

all: calibration figures

clean:
	rm -rf __pycache__
