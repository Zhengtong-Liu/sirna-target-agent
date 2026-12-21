"""Assemble both evidence lines for every labelled pair and ask which layer
recovers which miss type. Run inside a cell that has loaded the
sci-bio-human-genetics kernel, so gwas_associations_for_gene is bound.
"""
import csv, json, re, sys
import evidence_lines as el
import flex_tool, ot_tools as ot

STOP = set("of the and in to a with disorder disease syndrome measurement amount "
           "serum blood plasma type i ii 1 2 familial hereditary primary".split())


def tokens(s):
    return {w for w in re.split(r"[^a-z0-9]+", s.lower()) if w and w not in STOP}


def run(gwas_fn, outdir="results"):
    pairs = list(csv.DictReader(open(f"{outdir}/backtest_pairs.csv")))
    prox = {(r["gene"], r["disease"]): r
            for r in csv.DictReader(open(f"{outdir}/proximity_pairs.csv"))}
    tmap = flex_tool.trait_map()
    out = []
    for i, p in enumerate(pairs):
        ens, sym, did = p["ensembl_id"], p["gene"], p["disease_id"]
        b1 = el.b1_opentargets_term(ens, did)
        ps = [r["p_value"] for r in b1["rows"] if r["p_value"]]
        b1_best = el._min_p(ps)
        burden = el.b1_burden_detail(ens, did)
        b2 = el.b2_gwas_catalog_gene(sym, gwas_fn)
        b3 = el.b3_ontology_ladder(ens, did, max_terms=6)
        nb = [n for n in b3["neighbours"] if n.get("best_p") is not None]
        b3_best = min([n["best_p"] for n in nb], default=None)
        b3_term = min(nb, key=lambda n: n["best_p"])["name"] if nb else None
        trait = tmap.get(did)
        fx = el.a1_flex(sym, trait) if trait else {"rows": []}
        frow = (fx.get("rows") or [None])[0]
        con = el.a2_constraint(ens, b1["rows"])
        # heuristic: does any genome-wide GWAS Catalog trait share a word with
        # this indication (or its mapped biomarker)? reported, not trusted
        dtok = tokens(p["disease"]) | ({trait} if trait else set())
        rel = []
        for t in (b2.get("traits") or []):
            if t["best_exponent"] is not None and t["best_exponent"] <= -8:
                if tokens(t["trait"]) & dtok:
                    rel.append(t)
        out.append({
            "gene": sym, "disease": p["disease"], "disease_id": did,
            "ot_rank": p["rank"], "modality": p["modality"], "stage": p["stage"],
            "b1_best_p": b1_best,
            "b1_sources": ";".join(sorted(b1["by_source"])),
            "b1_burden_n": burden["count"],
            "b1_burden_portals": ";".join(sorted({r["portal"] for r in burden["rows"] if r["portal"]})),
            "b2_api_total": b2.get("api_total"),
            "b2_top_trait": (b2.get("traits") or [{}])[0].get("trait"),
            "b2_top_exponent": (b2.get("traits") or [{}])[0].get("best_exponent"),
            "b2_n_gw_traits": sum(1 for t in (b2.get("traits") or [])
                                  if t["best_exponent"] is not None and t["best_exponent"] <= -8),
            "b2_related_trait": rel[0]["trait"] if rel else None,
            "b2_related_exponent": rel[0]["best_exponent"] if rel else None,
            "b2_related_study": rel[0]["study"] if rel else None,
            "b3_best_p": b3_best, "b3_best_term": b3_term,
            "a1_flex_trait": trait,
            "a1_flex_p": float(frow["p"]) if frow and frow.get("p") else None,
            "a1_flex_cond_sig": (frow or {}).get("cond_significant"),
            "a2_loeuf": con["loeuf"],
            "prox_rank": prox.get((sym, p["disease"]), {}).get("rank_in_expansion"),
            "prox_size": prox.get((sym, p["disease"]), {}).get("expansion_size"),
            "prox_seed": prox.get((sym, p["disease"]), {}).get("nearest_seed"),
            "prox_shared_reactome": prox.get((sym, p["disease"]), {}).get("n_shared_reactome"),
        })
        print(f"[{i+1}/{len(pairs)}] {sym} / {p['disease'][:34]}", flush=True)
    cols = list(out[0])
    with open(f"{outdir}/evidence_lines.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols); w.writeheader(); w.writerows(out)
    return out
