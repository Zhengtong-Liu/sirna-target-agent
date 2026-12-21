#!/usr/bin/env python3
"""Which layer recovers which baseline miss -> results/recovery_summary.json.

Reads results/evidence_lines.csv (both lines, assembled per pair) and asks,
for every pair the per-gene baseline failed to rank, whether any added layer
reaches it.

    python run_recovery.py [resultsdir]
"""
import csv
import json
import sys

GW = 5e-8          # genome-wide significance
FLEX_BONF = 2.9e-6  # 0.05 / ~17,000 genes tested per trait


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def _i(x):
    try:
        return int(x)
    except (TypeError, ValueError):
        return None


def run(resdir="results"):
    rows = list(csv.DictReader(open(f"{resdir}/evidence_lines.csv")))
    for r in rows:
        r["_ranked"] = _i(r["ot_rank"]) is not None
        e, p3, fx = (_f(r["b2_related_exponent"]), _f(r["b3_best_p"]),
                     _f(r["a1_flex_p"]))
        r["b2"] = e is not None and e <= -8
        r["b3"] = p3 is not None and p3 < GW
        r["a1"] = fx is not None and fx < FLEX_BONF
        r["px"] = (_i(r["prox_rank"]) is not None
                   or (_i(r["prox_shared_reactome"]) or 0) > 0)
    missed = [r for r in rows if not r["_ranked"]]
    rec = [r for r in missed if r["b2"] or r["b3"] or r["a1"] or r["px"]]
    out = {
        "n_pairs": len(rows),
        "n_ranked_by_baseline": len(rows) - len(missed),
        "n_missed": len(missed),
        "recovery_by_layer": {
            "pathway_proximity": sum(r["px"] for r in missed),
            "ontology_ladder_b3": sum(r["b3"] for r in missed),
            "gwas_catalog_by_gene_b2": sum(r["b2"] for r in missed),
            "flex_exome_wide_a1": sum(r["a1"] for r in missed),
        },
        "n_recovered_by_any": len(rec),
        "unrecovered": sorted([r["gene"], r["disease"]] for r in missed
                              if r not in rec),
        "note": ("b2 is credited only when the GWAS Catalog trait name shares "
                 "a word with the indication, so it is a floor set by that "
                 "matcher rather than by the source."),
    }
    with open(f"{resdir}/recovery_summary.json", "w") as f:
        json.dump(out, f, indent=1)
    print(json.dumps(out, indent=1))
    return out


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "results")
