# sirna-target-agent

**Two independent lines of human-genetic evidence for evaluating siRNA
knock-down targets, with every claim traceable to a source ID.**

A per-gene genetics score misses most known siRNA targets. On a benchmark of
49 gene–indication pairs built from approved and phase-2+ oligonucleotide
programmes, the Open Targets per-gene genetics score ranks 26 and misses 23.
This repository asks which of those misses a reasoning step can recover, and
which resist every layer — and ships the evidence, not just the verdict.

Status: **research prototype, preliminary results.** Built in one day as a
scoping exercise. The calibration work is a sketch; see *Limitations*.

---

## Pipeline

![pipeline](figures/pipeline.svg)

A gene and an indication go into two evidence lines that clear their bars
independently, then a pathway step and a direction check, then a dossier that
both verification layers can be run against.

**Line B — association.** Does the data tie this gene to this trait?
- **B1** Open Targets for the exact disease term, split by datasource: GWAS
  credible sets, gene burden (ExWAS/SAIGE, with the portal, cohort, burden
  mask and N preserved), ClinVar, curated panels.
- **B2** GWAS Catalog queried **by gene across all traits** — no disease term.
- **B3** Ontology ladder: the same query on the term's parents and children.
- **B4** FinnGen R12 PheWAS across ~2,500 endpoints — the only source in the
  stack **independent of UK Biobank**, and therefore the only one that can
  replicate rather than re-describe.

**Line A — gene level.** What kind of gene is this, regardless of the trait?
- **A1** FLEX gene-level h², with the rare and ultra-rare bins.
- **A2** Constraint: LOEUF, plus AlphaMissense / SIFT / GERP on lead variants.
- **A3** PrimateAI and background-selection B, from a local table.

In the vocabulary of target triage: Line B is identification-and-validation
evidence, Line A is liability evidence, and the direction check is the gate
between them.

B1's burden evidence and A1's FLEX estimates both read UK Biobank, so "two
lines" means **two estimands** — variance explained versus per-variant
significance — not two disjoint datasets. B4 (FinnGen) is the exception and
the only true replication. The code says so where it matters.

## The three miss types

![miss types](figures/miss_types.png)

Each is fixed by a different layer, and they do not substitute for one
another. Querying **by gene** instead of by disease term is a structural fix
for types 2 and 3 — it sidesteps the ontology entirely — but it does nothing
for type 1, where the gene has no association of its own and only the pathway
step reaches it.

---

## Key result

![recovery](figures/recovery.png)

| Layer | Baseline misses recovered |
|---|---|
| Pathway proximity | **16 / 23** |
| Ontology ladder (B3) | 6 / 23 |
| GWAS Catalog by gene (B2) | 3 / 23 * |
| FLEX exome-wide significant (A1) | 2 / 23 |
| **At least one layer** | **17 / 23** |

\* **A floor set by the trait matcher, not by the source.** B2 is credited only
when the catalog trait name shares a word with the indication. HSD17B13 / MASH
therefore scores zero on B2 even though the catalog gives *abnormality of the
liver* at p~1e-69 and *serum ALT* at p~1e-54 — no shared token with
"metabolic dysfunction-associated steatohepatitis".

That gap is the clearest argument here for a reasoning step rather than a
scoring rule: **matching a biomarker trait to a disease endpoint is a semantic
judgement**, it is where a keyword rule fails, and the match it proposes stays
auditable against the cited study.

| # | Failure mode | Example | Evidence at the queried term | Recovered by |
|---|---|---|---|---|
| 1 | **Absent** — no association anywhere | HAO1 / primary hyperoxaluria | 0 rows; and none in GWAS Catalog or FinnGen either | pathway proximity **only** (STRING 0.985 to AGXT) |
| 2 | **Sparse term** — the node is nearly empty | HSD17B13 / MASH | 0 rows; the whole term holds 4 genes | query **by gene**, or step **up** the ontology |
| 3 | **Saturated term** — diluted, not absent | APOC3 / cardiovascular disorder | **p = 2e-29, real** — but rank 902 of 3000 | score against the **biomarker on the causal path** |

2 and 3 look alike — in both the useful evidence is "somewhere else" — but
they are opposite failures, and the diagnostic is one question: *does the gene
have any evidence at the term at all?* HSD17B13 has none. APOC3 has a credible
set at p = 2e-29 and is still buried, because 901 genes score higher. The
fixes differ accordingly: stepping **up** the ontology rescues case 2 and makes
case 3 worse, since a broader term only adds competitors.

Across the benchmark the split is visible: terms carrying ≤50 genes bury the
known target in 17 of 22 pairs, while terms carrying ≥1,000 rank it in 8 of
10. Sparse terms are the common failure; saturation bites rarely but hard.

Of the 26 pairs the baseline *does* rank, only **12 have a second independent
line**. Half the known targets rest on one line of evidence — worth knowing
before treating "two lines" as a filter rather than a preference.

---

## Quickstart

```bash
git clone <this repo> && cd sirna-target-agent
python3 -m pip install -r requirements.txt     # numpy + matplotlib, for the simulation and figures
make demo
```

`make demo` runs **fully offline** against the committed API cache. The
`A1 FLEX` line below is populated only if you have supplied
`data/flex_results.tsv` (see `data/README.md`); without it the demo prints
`A1 FLEX: not available` and the FLEX line contributes nothing.

```
$ python demo.py HSD17B13 "metabolic dysfunction-associated steatohepatitis"

BASELINE  per-gene Open Targets genetics score
  NOT RANKED -- no genetic evidence for this gene under this term
  (top gene for the term: PNPLA3)

LINE B  association evidence
  B1 Open Targets, this term: 0 rows
  B2 GWAS Catalog BY GENE: 90 associations; strongest traits:
       Abnormality of the liver                   p~1e-69   GCST90476097
       serum alanine aminotransferase amount      p~1e-54   GCST90479507
  B3 ontology ladder:
       parent  non-alcoholic fatty liver          n=1 best p=2.2e-09

LINE A  gene-level evidence
  A1 FLEX (ala_at): h2=0.00190 se=0.00284 p=6.94e-09 cond_sig=FALSE
  A2 LOEUF=1.16

PATHWAY STEP
  nearest seed PNPLA3 at STRING 0.878 -- rank 49 of 135 in the expansion

DOSSIER  NOMINATE  (confidence 0.8)
  GROUNDING: {'verified': 7, 'uncited': 1}  rate=0.875
```

Other entry points:

```bash
python demo.py --list       # the four preset examples
make demo-all               # run all four
make calibration            # simulated-world FPR / power sweep
make figures                # redraw figures/ from results/
```

---

## Repository layout

| Path | What it is |
|---|---|
| `demo.py` | **start here** — evaluate one pair, print the evidence behind the call |
| `ot_tools.py` | Open Targets client (cached): evidence rows, constraint, genetics ranking |
| `gwas_client.py` | standalone GWAS Catalog REST client, with the committed cache |
| `evidence_lines.py` | assembles Line A and Line B, with per-source provenance |
| `pathways.py` | Reactome/GO context and pathway proximity to the genetics seeds |
| `flex_tool.py` | FLEX gene-level h² as a tool and as an independent validation |
| `annotations.py` | pluggable local scores (PrimateAI, B statistic) |
| `grounding.py` | re-queries every cited ID; verifies values, directions and absences |
| `agent.py` | LLM tool-use loop producing a structured dossier (needs an API key) |
| `simworld.py`, `calibration.py` | simulated world with known truth; FPR / power / ECE harness |
| `benchmark.py`, `proximity_backtest.py`, `run_evidence_lines.py`, `run_calibration.py` | the four experiments |
| `make_figures.py` | redraws `figures/` from `results/` |
| `results/` | every table and summary in this README |
| `cache/` | committed Open Targets, GWAS Catalog and FinnGen responses, so the demo is offline |
| `data/` | the indication→trait map; see `data/README.md` for what you must supply |

---

## Reproducing the results

The committed `results/` were produced by these, in order. The first three
need network; `make calibration` does not.

```bash
python benchmark.py results            # label set from drug records -> backtest_pairs.csv
python proximity_backtest.py results results   # pathway proximity -> proximity_pairs.csv
python -c "import gwas_client, run_evidence_lines as r; \
           r.run(lambda s, max_records=300: gwas_client.associations_for_gene(s, max_records=max_records))"
python run_calibration.py results      # simulated-world sweep
python make_figures.py
```

Benchmark labels are **not** typed from memory: `benchmark.py` looks up 32
oligonucleotide drug names in Open Targets and keeps those with a knock-down
mechanism and a phase-2+ indication. 39 of the 49 pairs get their target from
the ChEMBL mechanism record; 10 are entered by hand where that record is empty
and are flagged `label_source=hand` so they can be audited or dropped.

---

## Evaluation

### Grounding — is it real?

Every claim in a dossier names the source ID it rests on, and `grounding.py`
re-queries each one independently: evidence rows, studies, variants, PMIDs,
profile fields, Reactome pathways, GO terms, protein interactions, GWAS
Catalog studies (including effect allele and signed beta), local annotations,
in-silico predictors, FLEX results — **and absences**, by re-running the query
and confirming it is still empty. Without that last one an honest "no evidence
under this term" scores the same as a fabrication, and the misses are exactly
where the negatives live.

Unit tests plant errors: a corrupted p-value, a wrong STRING score and a
10×-inflated FLEX h² are flagged `value_mismatch`; an invented study ID, an
invented Reactome ID, a GO term the gene lacks and a FLEX trait never run are
flagged `id_not_found`.

It earns its keep on real text. The first draft of the HAO1 dossier said "no
FLEX result applies"; the checker flagged `value_mismatch`, because HAO1 *does*
have FLEX rows — what is missing is a trait *mapping* for that indication. The
claim was reworded.

### Calibration — is it right? (sketched, not finished)

Grounding cannot tell you a verdict is right, and cannot run at all where
truth is unknown. `simworld.py` sketches the evaluation a statistical method
would get: 40 indications × 300 genes, noise calibrated to real FLEX output,
one pathway per indication carrying 3 causal genes among 22 null-but-proximal
ones, and a causal gene counting as a valid target only when knock-down is the
helpful direction.

![calibration](figures/calibration.png)

One number is worth carrying forward: **at a matched FPR of 0.001, gating on
direction of effect raises power from 0.24 to 0.63**, because at a stringent
threshold the surviving errors are not nulls — they are causal genes whose
biology makes knock-down the wrong move.

The real-data version of the same point is stronger. For HSD17B13 the signed
betas on serum ALT disagree across alleles:

| Variant | Effect allele | Effect on ALT | p |
|---|---|---|---|
| rs72613567 | TA | **0.0408 decrease** | 1e-52 |
| rs10433937 | T | 0.0455 *increase* | 1e-54 |

Knock-down is the right direction only because the loss-of-function splice
allele is the one that lowers ALT. A rule reading significance alone has a
coin flip on the most important question in the dossier.

---

## Limitations

- **The agent loop is untested.** `agent.py` is written but has never been run
  against the API. The two dossiers in `results/dossiers/` were produced by a
  model in the loop using these same tools and output contract — not by that
  script.
- **The calibration is a sketch.** It sits at the evidence layer, so it grades
  the decision rule and not FLEX; proximity there is a clean in/out-of-pathway
  split, more informative than the real expansion (median 289 genes); and the
  four rules are logistic in the evidence, so their near-zero calibration error
  is a floor, not a finding. The version worth doing drives a genotype-level
  simulator and runs FLEX inside the loop.
- **This is recall, not discovery.** The labels are known drugs, and a model
  has read about them. A clean test needs a time split on evidence dates.
- **No negatives.** The benchmark holds successes and ongoing programmes only,
  so precision against failed programmes is not measured.
- **Six pairs resist every layer**, in three honest classes: somatic biology
  (C5 / paroxysmal nocturnal hemoglobinuria — the lesion is somatic PIGA, so
  no germline association exists), substrate reduction (LDHA and HAO1 —
  genetics points at the defective enzyme while the drug removes substrate
  upstream), and endpoint terms with no usable parent (TTR / polyneuropathy,
  ANGPTL3 / cardiovascular disorder).
- **Substrate-reduction targets are systematically under-ranked** by any
  genetics-led scheme, including this one. HAO1 is approved and this pipeline
  calls it *deprioritise*, which is the right answer on the evidence and the
  wrong answer against the label.
- **Four pairs have no GWAS Catalog result**: SERPINA1's query timed out at
  1,205 associations. That is recorded as unavailable, never as absence.
- The FLEX trait map is hand-made and covers 15 of 39 indications; a wrong
  mapping manufactures a false negative.

---

## Data sources

Open Targets Platform (26.09) · NHGRI-EBI GWAS Catalog · FinnGen release 12
PheWeb · Reactome · Gene Ontology · STRING · gnomAD constraint (via Open
Targets) · ChEMBL drug records (via Open Targets) · FLEX gene-level
heritability (unpublished; supplied locally, see `data/README.md`).

FinnGen pads its search window beyond the gene, so a lead variant can belong
to a neighbour. Every FinnGen row is returned with its variant position for
exactly that reason, and the HSD17B13 dossier flags one such row rather than
counting it.

Clinical precedent is **held out** of the agent's evidence during the
backtest, since it is the label.

## License

MIT — see `LICENSE`. Cite with `CITATION.cff`.
