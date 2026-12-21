"""Two independent lines of evidence for a gene-indication pair.

The calibration run showed why this matters: a rule resting on one statistic
drifted 25x off its nominal FPR under inflation, while a rule requiring two
independent lines to be jointly extreme held at target. So the evidence layer
is organised as two lines rather than one blended score.

Line B -- association: does the data tie this gene to this trait?
  B1  Open Targets, for the exact disease term, split by datasource:
        gwas_credible_sets   GWAS Catalog-derived, fine-mapped
        gene_burden          ExWAS / SAIGE-GENE-style burden, and the rows
                             carry their provenance: portal, cohort, burden
                             mask, N (e.g. AstraZeneca PheWAS, UKB 470k,
                             'flexdmg'; CVDI Portal, UKB 450k + AoU + MGB,
                             N=748,879, 'LOF + missense0.5 (MAF<0.1%)')
        eva / clingen / genomics_england / gene2phenotype / orphanet
                             curated and clinical variant evidence
  B2  GWAS Catalog, queried **by gene across all traits**. This is the fix for
      two of the three miss types, and it is structural rather than a patch:
      asking "what is this gene associated with" instead of "is this gene
      associated with term X" sidesteps both disease-term granularity and the
      endpoint-vs-biomarker gap.
  B3  Ontology ladder: the same Open Targets query run on the term's parents
      and children, for when evidence sits one level up or down.
  B4  FinnGen release 12 PheWAS, per gene region, across ~2,500 endpoints.
      A second biobank matters here for a reason the other sources cannot
      supply: B1's burden evidence and A1's FLEX estimates both read UK
      Biobank, so a FinnGen hit is the one piece of genuinely independent
      replication in the stack.

Line A -- gene-level: what kind of gene is this, independent of the trait?
  A1  FLEX gene-level h2 for the matched biomarker trait, with the rare and
      ultra-rare bins. Carries signal where no single variant is significant.
  A2  Constraint and in-silico scores: LOEUF (LoF intolerance) and the
      AlphaMissense / SIFT / GERP values on the lead variants.
  A3  Pluggable local scores (PrimateAI, background-selection B).

A1 is not independent of B in the strict sense -- both read UK Biobank -- but
it is a different estimand (variance explained vs per-variant significance)
and it is the line that survives when no single variant passes threshold.
Treat "two lines" as two estimands, not two disjoint datasets, and say so.
"""
import collections
import json
import os

import annotations
import flex_tool
import ot_tools as ot

GWAS_CACHE = {}
FINNGEN_CACHE = {}

HERE = os.path.dirname(os.path.abspath(__file__))
FINNGEN_DIR = os.path.join(HERE, "cache", "finngen")


# ----------------------------------------------------------------- line B
def b1_opentargets_term(ensembl_id, disease_id, size=200):
    """Open Targets evidence for the exact term, grouped by datasource, with
    burden provenance kept so the ExWAS/SAIGE layer is auditable."""
    ev = ot.genetic_evidence(ensembl_id, disease_id, size=size)
    by = collections.defaultdict(list)
    for r in ev["rows"]:
        by[r["source"]].append(r)
    out = {}
    for src, rs in by.items():
        ps = [r["p_value"] for r in rs if r["p_value"]]
        out[src] = {"n": len(rs), "best_p": _min_p(ps),
                    "max_score": max(r["score"] for r in rs)}
    return {"gene": ev["gene"], "n_total": ev["n_total"], "by_source": out,
            "rows": ev["rows"]}


def b1_burden_detail(ensembl_id, disease_id, size=30):
    """The ExWAS / SAIGE-GENE rows with portal, cohort, mask and N."""
    q = """query($t:String!,$d:[String!]!,$n:Int!){target(ensemblId:$t){
      evidences(efoIds:$d,datasourceIds:["gene_burden"],size:$n){count rows{
        id statisticalMethod cohortId projectId studySampleSize studyCases
        ancestry pValueMantissa pValueExponent beta oddsRatio literature}}}}"""
    t = ot.gql(q, {"t": ensembl_id, "d": [disease_id], "n": size})["target"]
    rows = []
    for r in t["evidences"]["rows"]:
        p = (f"{r['pValueMantissa']}e{r['pValueExponent']}"
             if r["pValueMantissa"] is not None else None)
        rows.append({"mask": r["statisticalMethod"], "portal": r["projectId"],
                     "cohort": r["cohortId"], "n": r["studySampleSize"],
                     "p_value": p, "beta": r["beta"],
                     "odds_ratio": r["oddsRatio"], "pmids": r["literature"]})
    return {"count": t["evidences"]["count"], "rows": rows}


def b2_gwas_catalog_gene(symbol, gwas_fn, max_records=300):
    """GWAS Catalog associations for the gene across every trait.

    gwas_fn is the skill's gwas_associations_for_gene, passed in so this
    module stays importable without the plugin loaded.
    """
    if symbol in GWAS_CACHE:
        return GWAS_CACHE[symbol]
    try:
        r = gwas_fn(symbol, max_records=max_records)
    except Exception as e:                      # report, never silently pass
        out = {"available": False, "error": f"{type(e).__name__}: {e}"}
        GWAS_CACHE[symbol] = out
        return out
    by = collections.defaultdict(list)
    studies = []          # every (study, trait) row, not just the best per trait
    for a in r["associations"]:
        exp = a["pvalue_exponent"]
        for t in (a["efo_traits"] or []):
            rec = {"exponent": exp, "study": a["study_accession_id"],
                   "pmid": a["pubmed_id"], "rs_ids": a["rs_ids"],
                   "beta": a["beta"], "or_value": a["or_value"],
                   "effect_alleles": a["snp_effect_alleles"],
                   "mapped_genes": a["mapped_genes"]}
            by[t["efo_trait"]].append(rec)
            studies.append(dict(rec, trait=t["efo_trait"]))
    traits = []
    for trait, xs in by.items():
        best = min(xs, key=lambda x: (x["exponent"] if x["exponent"] is not None else 0))
        traits.append({"trait": trait, "best_exponent": best["exponent"],
                       "study": best["study"], "pmid": best["pmid"],
                       "rs_ids": best["rs_ids"], "n_assoc": len(xs)})
    traits.sort(key=lambda t: (t["best_exponent"] if t["best_exponent"] is not None else 0))
    out = {"available": True, "gene": symbol, "api_total": r["api_total"],
           "returned": r["returned"], "truncated": r["truncated"],
           "traits": traits, "studies": studies}
    GWAS_CACHE[symbol] = out
    return out


def b4_finngen_gene(symbol, finngen_fn=None, mlogp_min=7.3, refresh=False):
    """FinnGen R12 endpoints associated with this gene's region.

    Reads cache/finngen/<SYMBOL>.json unless refresh is set. `finngen_fn` is
    the caller's finngen_gene implementation; without it and without a cached
    file the call reports itself unavailable rather than inventing a result.

    Caveat kept in the output: FinnGen pads the search window beyond the gene,
    so a row's lead variant can sit in a neighbour. `variant` is returned with
    every row so the position can be checked before a row is read as this
    gene's association.
    """
    symbol = symbol.upper()
    if symbol in FINNGEN_CACHE and not refresh:
        return FINNGEN_CACHE[symbol]
    path = os.path.join(FINNGEN_DIR, f"{symbol}.json")
    if os.path.exists(path) and not refresh:
        with open(path) as f:
            out = json.load(f)
        FINNGEN_CACHE[symbol] = out
        return out
    if finngen_fn is None:
        return {"available": False,
                "reason": f"no cached FinnGen result for {symbol} and no "
                          "finngen_gene call supplied"}
    try:
        r = finngen_fn(symbol, max_phenos=3000)
    except Exception as e:
        return {"available": False, "error": f"{type(e).__name__}: {e}"}
    sig = []
    for p in r["phenotypes"]:
        if p.get("mlogp") is None or p["mlogp"] < mlogp_min:
            continue
        v = p.get("variant") or {}
        sig.append({"phenocode": p["phenocode"], "endpoint": p["phenostring"],
                    "category": p.get("category"), "mlogp": p["mlogp"],
                    "beta": p.get("beta"), "n_cases": p.get("n_cases"),
                    "variant": (f"{v.get('chrom')}:{v.get('pos')}"
                                f"{v.get('ref')}>{v.get('alt')}" if v else None),
                    "rsids": v.get("rsids")})
    sig.sort(key=lambda x: -x["mlogp"])
    out = {"available": True, "gene": symbol, "region": r.get("region"),
           "n_endpoints_tested": r.get("total"),
           "n_genome_wide": len(sig), "significant": sig}
    os.makedirs(FINNGEN_DIR, exist_ok=True)
    with open(path, "w") as f:
        json.dump(out, f)
    FINNGEN_CACHE[symbol] = out
    return out


def b3_ontology_ladder(ensembl_id, disease_id, max_terms=8):
    """Same Open Targets query on the term's parents and children."""
    q = """query($d:String!){disease(efoId:$d){id name
      parents{id name} children{id name}}}"""
    d = ot.gql(q, {"d": disease_id})["disease"]
    if d is None:
        return {"term": disease_id, "neighbours": []}
    nb = [(x["id"], x["name"], "parent") for x in (d["parents"] or [])]
    nb += [(x["id"], x["name"], "child") for x in (d["children"] or [])]
    out = []
    for did, name, rel in nb[:max_terms]:
        try:
            ev = ot.genetic_evidence(ensembl_id, did, size=50)
        except Exception as e:
            out.append({"id": did, "name": name, "rel": rel,
                        "error": str(e)[:120]})
            continue
        ps = [r["p_value"] for r in ev["rows"] if r["p_value"]]
        out.append({"id": did, "name": name, "rel": rel,
                    "n": ev["n_total"], "best_p": _min_p(ps),
                    "sources": sorted({r["source"] for r in ev["rows"]})})
    return {"term": d["name"], "neighbours": out}


# ----------------------------------------------------------------- line A
def a1_flex(symbol, trait):
    return flex_tool.flex_gene_h2(symbol, trait)


def a2_constraint(ensembl_id, b1_rows=None):
    prof = ot.target_profile(ensembl_id, blind=True)
    lof = prof["lof_constraint"] or {}
    preds = collections.defaultdict(list)
    for r in (b1_rows or []):
        for meth, v in (r.get("predictors") or {}).items():
            if v.get("score") is not None:
                preds[meth].append(v["score"])
    return {"gene": prof["gene"], "loeuf": lof.get("oeUpper"), "oe": lof.get("oe"),
            "safety_events": [s["event"] for s in prof["safety_liabilities"]],
            "predictors": {k: {"n": len(v), "max": max(v)} for k, v in preds.items()}}


def a3_annotations(symbol):
    return annotations.gene_annotations(symbol)


# ----------------------------------------------------------------- helpers
def _min_p(ps):
    best = None
    for p in ps:
        try:
            v = float(p)
        except (TypeError, ValueError):
            continue
        if best is None or v < best:
            best = v
    return best


def line_verdict(line_a, line_b, p_cut=5e-8, flex_cut=2.9e-6):
    """Does each line clear its own bar, independently?"""
    b = (line_b.get("b1_best_p") is not None and line_b["b1_best_p"] < p_cut) \
        or (line_b.get("b2_best_exponent") is not None
            and line_b["b2_best_exponent"] <= -8) \
        or (line_b.get("b3_best_p") is not None and line_b["b3_best_p"] < p_cut)
    a = (line_a.get("flex_p") is not None and line_a["flex_p"] < flex_cut)
    return {"line_b": bool(b), "line_a": bool(a), "two_lines": bool(a and b)}
