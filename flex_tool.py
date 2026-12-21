"""FLEX gene-level heritability as an extra, independent line of evidence.

Open Targets tells the agent *whether* a gene has a GWAS hit or a burden
signal. FLEX answers a different question: how much trait variance the gene's
coding variation explains in total, across common, low-frequency, rare and
ultra-rare bins. A gene can carry FLEX h2 with no single significant variant
and no significant burden test, so this is not a re-read of the same evidence.

Why the summary-statistics version (FLEX-summ-h2): it needs only per-variant
effect sizes, burden statistics for the ultra-rare bins and stratified LD
scores. A company can therefore run it on public exome summary statistics or
on its own cohorts without moving individual-level genotypes.

STATUS: interface only. No FLEX numbers ship with this repo; drop a results
table at data/flex_results.tsv and the tool and validation light up.

Expected columns (tab-separated, one row per gene-trait pair):
  gene  trait  h2_gene  se  p  [h2_common h2_lowfreq h2_rare h2_ultrarare]
  [source]   # 'individual' or 'summ' if both versions were run
"""
import csv
import math
import os

HERE = os.path.dirname(os.path.abspath(__file__))
RESULTS = os.path.join(HERE, "data", "flex_results.tsv")
TRAIT_MAP = os.path.join(HERE, "data", "disease_to_flex_trait.tsv")

_cache = None


def _load():
    global _cache
    if _cache is None:
        if not os.path.exists(RESULTS):
            _cache = []
        else:
            with open(RESULTS) as f:
                _cache = list(csv.DictReader(f, delimiter="\t"))
    return _cache


def available():
    return bool(_load())


def flex_gene_h2(gene, trait=None):
    """Tool exposed to the agent. Returns FLEX rows for a gene (optionally one
    trait), or an explicit 'not available' so the agent cannot invent values."""
    rows = [r for r in _load() if r["gene"].upper() == gene.upper()
            and (trait is None or r["trait"].lower() == trait.lower())]
    if not _load():
        return {"available": False,
                "reason": "No FLEX results table loaded (data/flex_results.tsv)."}
    if not rows:
        return {"available": True, "rows": [],
                "note": f"{gene} not in FLEX results" +
                        (f" for trait {trait}" if trait else "")}
    return {"available": True, "rows": rows}


def trait_map():
    """disease_id -> FLEX trait name, from a small editable table."""
    out = {}
    if os.path.exists(TRAIT_MAP):
        with open(TRAIT_MAP) as f:
            for r in csv.DictReader(f, delimiter="\t"):
                if r.get("flex_trait"):
                    out[r["disease_id"]] = r["flex_trait"]
    return out


def validate(pairs, alpha=None):
    """Extra validation of the backtest, independent of Open Targets.

    For each known target-indication pair whose indication maps to a FLEX
    biomarker trait, is the gene FLEX-significant for that trait? Reported
    against the base rate -- the fraction of all tested genes significant for
    that same trait -- so the comparison is enrichment, not a bare count.

    Two thresholds, because they answer different questions:
      marginal     the gene-level score test at exome-wide Bonferroni
      conditional  the paper's conditional analysis, which also conditions on
                   flanking variants; a much stricter call

    p_underflow marks rows whose score-test p fell below floating-point
    resolution (reported as <=0 in the source); they are treated as p ~ 0 and
    counted, never quoted as an exact value.
    """
    rows = _load()
    if not rows:
        return {"available": False}
    tm = trait_map()
    by_trait = {}
    for r in rows:
        by_trait.setdefault(r["trait"].lower(), {})[r["gene"].upper()] = r

    def pval(r):
        try:
            return float(r["p"])
        except (TypeError, ValueError):
            return None

    out = []
    for p in pairs:
        tr = tm.get(p["disease_id"])
        if not tr or tr.lower() not in by_trait:
            continue
        genes = by_trait[tr.lower()]
        thr = alpha if alpha is not None else 0.05 / len(genes)
        base = sum((pval(g) or 1) < thr for g in genes.values()) / len(genes)
        base_c = sum(g.get("cond_significant") == "TRUE"
                     for g in genes.values()) / len(genes)
        r = genes.get(p["gene"].upper())
        pv = pval(r) if r else None
        out.append({
            "gene": p["gene"], "disease": p["disease"], "flex_trait": tr,
            "in_flex": r is not None,
            "flex_h2": float(r["h2_gene"]) if r and r["h2_gene"] else None,
            "flex_p": pv,
            "p_underflow": bool(r) and r.get("p_underflow") == "TRUE",
            "flex_significant": pv is not None and pv < thr,
            "cond_significant": bool(r) and r.get("cond_significant") == "TRUE",
            "ot_rank": p.get("rank"),
            "base_rate": round(base, 5), "base_rate_cond": round(base_c, 5),
            "threshold": thr})
    sig = sum(o["flex_significant"] for o in out)
    csig = sum(o["cond_significant"] for o in out)
    exp = sum(o["base_rate"] for o in out)
    exp_c = sum(o["base_rate_cond"] for o in out)
    return {
        "available": True, "n_pairs_mapped": len(out),
        "n_genes_mapped": len({o["gene"] for o in out}),
        "marginal": {"n_significant": sig, "expected_by_chance": round(exp, 3),
                     "fold_enrichment": (round(sig / exp, 1) if exp > 0 else None)},
        "conditional": {"n_significant": csig,
                        "expected_by_chance": round(exp_c, 3),
                        "fold_enrichment": (round(csig / exp_c, 1) if exp_c > 0 else None)},
        "flex_only": [{"gene": o["gene"], "disease": o["disease"],
                       "flex_trait": o["flex_trait"], "flex_p": o["flex_p"],
                       "cond_significant": o["cond_significant"]}
                      for o in out if o["flex_significant"] and not o["ot_rank"]],
        "rows": out}
