# Data you supply

Two tables are **not** in this repository and the code reports them as absent
until you add them.

## `flex_results.tsv` — FLEX gene-level heritability

Tab separated, one row per gene-trait pair:

| column | meaning |
|---|---|
| `gene` | HGNC symbol |
| `trait` | trait name, matching `disease_to_flex_trait.tsv` |
| `h2_gene` | gene-level heritability estimate |
| `se` | standard error |
| `p` | gene-level test p-value |
| `p_underflow` | `TRUE` when the source reported p <= 0 (below float resolution) |
| `h2_rare`, `h2_ultrarare` | per-frequency-bin estimates (optional) |
| `cond_significant` | `TRUE` if significant in the conditional analysis (optional) |
| `source` | provenance string (optional) |

**These results are unpublished** (manuscript under revision). They are
excluded from version control by `.gitignore`. Do not commit them to a public
repository before the paper is out.

Without this file the FLEX tool returns `{"available": false}` and the FLEX
line simply contributes nothing — nothing is invented.

## `gene_annotations.tsv` — per-gene functional scores

Tab separated: `gene`, then any score columns, e.g. `primateai`,
`b_statistic`. Neither PrimateAI nor the background-selection B statistic is
in Open Targets, so they load from here. Each value is returned with its
percentile across the table, because a raw value means little without the
distribution.

## `disease_to_flex_trait.tsv` — indication to biomarker trait (included)

Maps each indication to the FLEX biomarker trait that reads out on it. **This
mapping is hand-made and conservative** — 15 of 39 indications are mapped. A
wrong mapping manufactures a false negative, so check it before trusting any
FLEX comparison.
