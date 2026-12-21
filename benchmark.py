"""Backtest: do known oligonucleotide knock-down targets rank high on
human-genetics evidence alone?

Labels come from drug records (ChEMBL via Open Targets), not from memory:
  positive pair = (gene knocked down by an siRNA/ASO drug, indication at that
                   drug's most advanced clinical stage, phase 2 or later)
Score = Open Targets genetics-only association score. Clinical and literature
evidence never enter the score, so the label cannot leak into it.

Usage:  python benchmark.py [outdir]
"""
import csv
import json
import statistics
import sys

import ot_tools as ot

# Candidate drug names. Each is looked up; nothing is assumed about it.
DRUG_NAMES = """inclisiran patisiran vutrisiran givosiran lumasiran nedosiran
plozasiran zodasiran olpasiran lepodisiran zerlasiran zilebesiran fitusiran
fazirsiran cemdisiran revusiran solbinsiran rapirosiran nucresiran belcesiran
teprasiran tivanisiran eplontersen inotersen pelacarsen olezarsen volanesorsen
mipomersen tofersen donidalorsen vupanorsen sefaxersen""".split()

# Targets for drugs whose ChEMBL record has no mechanism row yet. Entered by
# hand from sponsor disclosures -> flagged `hand` so they can be audited or
# dropped. The headline metric is reported with and without them.
HAND_TARGETS = {
    "plozasiran": "APOC3", "zodasiran": "ANGPTL3", "solbinsiran": "ANGPTL3",
    "lepodisiran": "LPA", "zerlasiran": "LPA", "zilebesiran": "AGT",
    "nedosiran": "LDHA", "fazirsiran": "SERPINA1", "belcesiran": "SERPINA1",
    "rapirosiran": "HSD17B13", "nucresiran": "TTR", "donidalorsen": "KLKB1",
    "sefaxersen": "CFB",
}

STAGE_ORDER = ["APPROVAL", "PREAPPROVAL", "PHASE_3", "PHASE_2_3", "PHASE_2"]

DRUG_Q = """query($c:String!){drug(chemblId:$c){id name drugType
  mechanismsOfAction{rows{mechanismOfAction targets{id approvedSymbol}}}
  indications{rows{maxClinicalStage disease{id name}}}}}"""


def build_labels():
    pairs, log = {}, []
    for name in DRUG_NAMES:
        hits = [h for h in ot.search(name, "drug", 3)
                if h["name"].upper() == name.upper()]
        if not hits:
            log.append((name, "not found"))
            continue
        d = ot.gql(DRUG_Q, {"c": hits[0]["id"]})["drug"]
        if d["drugType"] != "Oligonucleotide":
            log.append((name, f"skipped: {d['drugType']}"))
            continue
        targets, modality, src = [], None, "chembl"
        for m in (d["mechanismsOfAction"] or {}).get("rows", []):
            moa = m["mechanismOfAction"].lower()
            if "inhibitor" in moa and ("rnai" in moa or "antisense" in moa):
                modality = "siRNA" if "rnai" in moa else "ASO"
                targets += [(t["id"], t["approvedSymbol"]) for t in m["targets"]]
        if not targets and name in HAND_TARGETS:
            t = ot.resolve_target(HAND_TARGETS[name])
            targets, src = [(t["id"], t["name"])], "hand"
            modality = "siRNA" if name.endswith("siran") else "ASO"
        if not targets:
            log.append((name, "no knock-down target on record"))
            continue
        rows = [r for r in (d["indications"] or {}).get("rows", [])
                if r["maxClinicalStage"] in STAGE_ORDER and r["disease"]]
        if not rows:
            log.append((name, "no phase 2+ indication"))
            continue
        top = min(STAGE_ORDER.index(r["maxClinicalStage"]) for r in rows)
        for r in rows:
            if STAGE_ORDER.index(r["maxClinicalStage"]) != top:
                continue
            for ens, sym in targets:
                key = (ens, r["disease"]["id"])
                p = pairs.setdefault(key, {
                    "gene": sym, "ensembl_id": ens,
                    "disease_id": r["disease"]["id"],
                    "disease": r["disease"]["name"], "drugs": [],
                    "stage": r["maxClinicalStage"], "modality": set(),
                    "label_source": src})
                p["drugs"].append(d["name"].lower())
                p["modality"].add(modality)
                if STAGE_ORDER.index(r["maxClinicalStage"]) < STAGE_ORDER.index(p["stage"]):
                    p["stage"] = r["maxClinicalStage"]
                if src == "chembl":
                    p["label_source"] = "chembl"
        log.append((name, f"ok: {sorted({s for _, s in targets})} ({src})"))
    out = []
    for p in pairs.values():
        p["modality"] = "+".join(sorted(p["modality"]))
        p["drugs"] = ";".join(sorted(set(p["drugs"])))
        out.append(p)
    return sorted(out, key=lambda p: (p["gene"], p["disease"])), log


def run(outdir="."):
    labels, log = build_labels()
    cache = {}
    for p in labels:
        d = p["disease_id"]
        if d not in cache:
            cache[d] = ot.genetics_ranking(d)
        rk = cache[d]
        hit = [r for r in rk["rows"] if r[1] == p["ensembl_id"]]
        p["n_genes_with_genetics"] = len(rk["rows"])
        p["n_genes_any_evidence"] = rk["count"]
        p["rank"] = hit[0][0] if hit else None
        p["genetic_score"] = round(hit[0][3], 4) if hit else 0.0
        p["top_gene"] = rk["rows"][0][2] if rk["rows"] else None
        # Rankings are read to depth 3000; an unranked gene in a capped list
        # is "not in the top 3000", not "no evidence".
        p["list_capped"] = len(rk["rows"]) >= 3000
    cols = ["gene", "disease", "disease_id", "stage", "modality", "drugs",
            "label_source", "rank", "genetic_score", "n_genes_with_genetics",
            "list_capped",
            "n_genes_any_evidence", "top_gene", "ensembl_id"]
    with open(f"{outdir}/backtest_pairs.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        w.writerows({c: p[c] for c in cols} for p in labels)
    summary = {"data_version": ot.data_version(), "drug_log": log,
               "all": summarise(labels),
               "chembl_labels_only": summarise(
                   [p for p in labels if p["label_source"] == "chembl"]),
               "sirna_only": summarise(
                   [p for p in labels if "siRNA" in p["modality"]])}
    with open(f"{outdir}/backtest_summary.json", "w") as f:
        json.dump(summary, f, indent=1)
    return labels, summary


def summarise(pairs):
    def frac(xs):
        return [sum(xs), len(xs), round(sum(xs) / len(xs), 3)] if xs else [0, 0, None]
    ranks = [p["rank"] for p in pairs]
    genes = {}
    for p in pairs:
        genes.setdefault(p["gene"], []).append(p["rank"])
    best = {g: min([r for r in rs if r] or [10**9]) for g, rs in genes.items()}
    return {
        "n_pairs": len(pairs), "n_genes": len(genes),
        "pair_has_genetic_evidence": frac([r is not None for r in ranks]),
        "pair_top1": frac([r == 1 for r in ranks]),
        "pair_top10": frac([r is not None and r <= 10 for r in ranks]),
        "pair_top50": frac([r is not None and r <= 50 for r in ranks]),
        "median_rank_when_found": (statistics.median([r for r in ranks if r])
                                   if any(ranks) else None),
        "gene_top10_in_any_indication": frac([b <= 10 for b in best.values()]),
        "gene_no_genetic_evidence_in_any_indication": sorted(
            g for g, b in best.items() if b == 10**9),
    }


if __name__ == "__main__":
    out = sys.argv[1] if len(sys.argv) > 1 else "."
    labels, summary = run(out)
    print(json.dumps({k: v for k, v in summary.items() if k != "drug_log"}, indent=1))
