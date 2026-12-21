"""Pathway context and pathway proximity.

Two different jobs:

1. `pathway_context(gene)` -- what the gene does: Reactome pathways and GO
   terms. This is interpretation, and it is also *checkable*: grounding.py can
   verify that a pathway the agent names really contains the gene.

2. `pathway_proximity(gene, disease)` -- a scored signal, not a label. The
   backtest showed that the biggest failure of a per-gene genetics score is the
   pathway target: the genetics points at gene A, the drug knocks down gene B
   in the same pathway. Primary hyperoxaluria is the clean case -- AGXT is the
   top genetics gene, while the drugs target HAO1 (lumasiran) and LDHA
   (nedosiran). HAO1 shares Reactome "Glyoxylate metabolism and glycine
   degradation" with AGXT and has a STRING score of 0.98 to it.

   So: take the top genetics genes for the indication as seeds, expand along
   STRING interactions and shared pathways, and ask where the candidate falls
   in that expansion. The expansion set size is the denominator -- a gene that
   is "connected to something" is not evidence unless the connected set is
   small relative to the genome.
"""
import ot_tools as ot

_ctx_cache, _int_cache = {}, {}

CTX_Q = """query($t:String!){target(ensemblId:$t){approvedSymbol
  pathways{pathwayId pathway topLevelTerm}
  geneOntology{aspect evidence source term{id label}}}}"""

INT_Q = """query($t:String!,$s:Float!,$n:Int!){target(ensemblId:$t){approvedSymbol
  interactions(scoreThreshold:$s,page:{index:0,size:$n}){count
    rows{intB score sourceDatabase targetB{id approvedSymbol}}}}}"""


def pathway_context(ensembl_id):
    """Reactome pathways and GO terms for a gene. Cached."""
    if ensembl_id in _ctx_cache:
        return _ctx_cache[ensembl_id]
    t = ot.gql(CTX_Q, {"t": ensembl_id})["target"]
    go = {}
    for x in (t["geneOntology"] or []):
        go.setdefault(x["aspect"], {})[x["term"]["id"]] = x["term"]["label"]
    out = {
        "gene": t["approvedSymbol"], "ensembl_id": ensembl_id,
        "reactome": [{"id": p["pathwayId"], "name": p["pathway"],
                      "top_level": p["topLevelTerm"]} for p in (t["pathways"] or [])],
        # P = biological process, F = molecular function, C = cellular component
        "go_bp": go.get("P", {}), "go_mf": go.get("F", {}), "go_cc": go.get("C", {}),
    }
    _ctx_cache[ensembl_id] = out
    return out


def interactors(ensembl_id, threshold=0.7, size=150):
    """STRING/IntAct partners above a score threshold. Cached."""
    key = (ensembl_id, threshold, size)
    if key in _int_cache:
        return _int_cache[key]
    t = ot.gql(INT_Q, {"t": ensembl_id, "s": threshold, "n": size})["target"]
    rows = []
    for r in (t["interactions"]["rows"] or []):
        if r["score"] is None or not r["targetB"]:
            continue
        rows.append({"ensembl_id": r["targetB"]["id"],
                     "symbol": r["targetB"]["approvedSymbol"],
                     "score": r["score"], "source": r["sourceDatabase"]})
    _int_cache[key] = rows
    return rows


def pathway_proximity(ensembl_id, disease_id, n_seeds=10, threshold=0.7,
                      ranking=None):
    """Where does this gene sit relative to the genetics-implicated genes?

    Returns the candidate's max interaction score to a seed, its rank inside
    the expansion set, the size of that set (the denominator), and the shared
    Reactome pathways / GO biological processes with the best seed.
    """
    rk = ranking if ranking is not None else ot.genetics_ranking(disease_id)
    seeds = [(e, s) for _, e, s, _ in rk["rows"][:n_seeds]]
    if not seeds:
        return {"disease_id": disease_id, "n_seeds": 0,
                "note": "no genetics-ranked genes for this indication"}
    seed_ids = {e for e, _ in seeds}
    best = {}          # ensembl -> (score, seed symbol)
    for e, sym in seeds:
        for p in interactors(e, threshold):
            if p["ensembl_id"] in seed_ids:
                continue
            cur = best.get(p["ensembl_id"])
            if cur is None or p["score"] > cur[0]:
                best[p["ensembl_id"]] = (p["score"], sym, p["symbol"])
    order = sorted(best.items(), key=lambda kv: -kv[1][0])
    rank = next((i + 1 for i, (e, _) in enumerate(order) if e == ensembl_id), None)
    hit = best.get(ensembl_id)
    ctx = pathway_context(ensembl_id)
    mine_rx = {p["id"]: p["name"] for p in ctx["reactome"]}
    shared_rx, shared_go = [], []
    for e, sym in seeds:
        sctx = pathway_context(e)
        for p in sctx["reactome"]:
            if p["id"] in mine_rx:
                shared_rx.append({"reactome_id": p["id"], "name": p["name"],
                                  "seed": sym})
        for gid, lab in sctx["go_bp"].items():
            if gid in ctx["go_bp"]:
                shared_go.append({"go_id": gid, "label": lab, "seed": sym})
    return {
        "gene": ctx["gene"], "disease_id": disease_id,
        "disease": rk.get("name"),
        "seeds": [s for _, s in seeds],
        "in_seed_set": ensembl_id in seed_ids,
        "max_interaction_score": hit[0] if hit else None,
        "nearest_seed": hit[1] if hit else None,
        "rank_in_expansion": rank,
        "expansion_size": len(order),
        "shared_reactome": shared_rx,
        "shared_go_bp": shared_go[:20],
    }
