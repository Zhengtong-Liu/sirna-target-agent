# sirna-target-agent
PY ?= python3

.PHONY: help demo demo-all benchmark proximity evidence recovery figures all clean

help:
	@echo "make demo         one worked example, offline (HSD17B13 / MASH)"
	@echo "make demo-all     all four preset examples, offline"
	@echo "make benchmark    rebuild the labelled benchmark      (network)"
	@echo "make proximity    rebuild the pathway-proximity table (network)"
	@echo "make evidence     rebuild the two-line evidence table (network)"
	@echo "make recovery     recompute which layer recovers which miss"
	@echo "make figures      redraw figures/ from results/"
	@echo "make all          recovery + figures (no network needed)"

demo:
	$(PY) demo.py HSD17B13 "metabolic dysfunction-associated steatohepatitis"

demo-all:
	@for g in HSD17B13 HAO1 APOC3 SERPINC1; do $(PY) demo.py $$g; done

benchmark:
	$(PY) benchmark.py results

proximity:
	$(PY) proximity_backtest.py results results

evidence:
	@echo "Needs a GWAS Catalog client; see README 'Reproducing the results'."
	$(PY) -c "import gwas_client, run_evidence_lines as r; \
	          r.run(lambda s, max_records=300: gwas_client.associations_for_gene(s, max_records=max_records))"

recovery:
	$(PY) run_recovery.py results

figures:
	$(PY) make_figures.py

all: recovery figures

clean:
	rm -rf __pycache__
