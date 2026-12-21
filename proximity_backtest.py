"""Does pathway proximity recover the targets that per-gene genetics misses?

For each labelled pair, take the top-10 genetics genes for the indication as
seeds, expand along STRING interactions (score >= 0.7), and record where the
known target falls. The expansion set size is the denominator; ~20,000
protein-coding genes is the chance baseline.
"""
import csv
import json
import sys

import ot_tools as ot
import pathways

N_CODING = 20000


def run(indir="results", outdir="results", n_seeds=10, threshold=0.7):
    pairs = list(csv.DictReader(open(f"{indir}/backtest_pairs.csv")))
    rankings, out = {}, []
    for p in pairs:
        d = p["disease_id"]
        if d not in rankings:
            rankings[d] = ot.genetics_ranking(d)
        pr = pathways.pathway_proximity(p["ensembl_id"], d, n_seeds=n_seeds,
                                        threshold=threshold, ranking=rankings[d])
        gr = int(p["rank"]) if p["rank"] not in ("", "None") else None
        out.append({
            "gene": p["gene"], "disease": p["disease"], "disease_id": d,
            "genetics_rank": gr,
            "in_seed_set": pr.get("in_seed_set"),
            "nearest_seed": pr.get("nearest_seed"),
            "max_interaction_score": pr.get("max_interaction_score"),
            "rank_in_expansion": pr.get("rank_in_expansion"),
            "expansion_size": pr.get("expansion_size"),
            "n_shared_reactome": len(pr.get("shared_reactome") or []),
            "shared_reactome": "; ".join(sorted({r["name"] for r in
                                                 (pr.get("shared_reactome") or [])}))[:200],
            "n_shared_go_bp": len(pr.get("shared_go_bp") or []),
        })
    with open(f"{outdir}/proximity_pairs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(out[0]))
        w.writeheader()
        w.writerows(out)

    missed = [o for o in out if o["genetics_rank"] is None]
    found_by_prox = [o for o in missed
                     if o["rank_in_expansion"] or o["n_shared_reactome"]]
    sizes = [o["expansion_size"] for o in out if o["expansion_size"]]
    summary = {
        "n_pairs": len(out),
        "n_missed_by_genetics": len(missed),
        "missed_recovered_by_proximity": len(found_by_prox),
        "recovered": [{"gene": o["gene"], "disease": o["disease"],
                       "nearest_seed": o["nearest_seed"],
                       "interaction_score": o["max_interaction_score"],
                       "rank_in_expansion": o["rank_in_expansion"],
                       "expansion_size": o["expansion_size"],
                       "shared_reactome": o["shared_reactome"]}
                      for o in found_by_prox],
        "still_missed": sorted({o["gene"] for o in missed
                                if o not in found_by_prox}),
        "median_expansion_size": sorted(sizes)[len(sizes) // 2] if sizes else None,
        "chance_rate_at_median_expansion": (
            round(sorted(sizes)[len(sizes) // 2] / N_CODING, 4) if sizes else None),
        "note": ("Expansion set = STRING partners (score>=%.1f) of the top-%d "
                 "genetics genes. Chance rate is expansion size over ~%d "
                 "protein-coding genes." % (threshold, n_seeds, N_CODING)),
    }
    json.dump(summary, open(f"{outdir}/proximity_summary.json", "w"), indent=1)
    return out, summary


if __name__ == "__main__":
    _, s = run(*(sys.argv[1:3] or ["results", "results"]))
    print(json.dumps(s, indent=1)[:4000])
