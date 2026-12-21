#!/usr/bin/env python3
"""Evaluate one gene-indication pair and print the evidence behind the call.

    python demo.py --list
    python demo.py HSD17B13 "metabolic dysfunction-associated steatohepatitis"
    python demo.py HAO1 "primary hyperoxaluria type 1"

Runs offline against the committed cache. Add --refresh to re-fetch from
Open Targets and the GWAS Catalog.
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

PRESETS = {
    "HSD17B13": ("metabolic dysfunction-associated steatohepatitis",
                 "MONDO_0007027",
                 "baseline miss: no Open Targets evidence under this term"),
    "HAO1": ("primary hyperoxaluria type 1", "MONDO_0009823",
             "baseline miss: substrate-reduction target, no association evidence"),
    "APOC3": ("hypertriglyceridemia", "MONDO_0005347",
              "baseline hit: ranked 9 of 45"),
    "SERPINC1": ("hemophilia B", "MONDO_0010604",
                 "baseline miss: genetics points at F9"),
}

BAR = "=" * 78


def section(t):
    print(f"\n{BAR}\n{t}\n{BAR}")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("gene", nargs="?", help="HGNC symbol, e.g. HSD17B13")
    ap.add_argument("indication", nargs="?", help="indication name")
    ap.add_argument("--disease-id", help="EFO/MONDO id (skips the name lookup)")
    ap.add_argument("--refresh", action="store_true",
                    help="re-fetch from the APIs instead of using the cache")
    ap.add_argument("--list", action="store_true",
                    help="list the preset examples and exit")
    a = ap.parse_args()

    if a.list or not a.gene:
        print("Preset examples (all run offline):\n")
        for g, (ind, did, why) in PRESETS.items():
            print(f"  python demo.py {g} \"{ind}\"\n      {did} -- {why}\n")
        return 0

    if a.refresh:
        os.environ["SIRNA_REFRESH"] = "1"
    else:
        os.environ.setdefault("SIRNA_OFFLINE", "1")

    import evidence_lines as el
    import flex_tool
    import gwas_client
    import ot_tools as ot
    import pathways

    gene = a.gene.upper()
    ind = a.indication or (PRESETS.get(gene, (None,))[0])
    did = a.disease_id or (PRESETS.get(gene, (None, None))[1] if gene in PRESETS else None)
    if ind is None:
        print(f"No preset for {gene}: pass an indication name.", file=sys.stderr)
        return 2

    t = ot.resolve_target(gene)
    if t is None:
        print(f"Could not resolve gene {gene}", file=sys.stderr)
        return 2
    ens = t["id"]
    if did is None:
        hits = ot.search(ind, "disease", 5)
        if not hits:
            print(f"Could not resolve indication {ind!r}", file=sys.stderr)
            return 2
        did = hits[0]["id"]
        print(f"(resolved {ind!r} -> {did} {hits[0]['name']!r})")

    section(f"{gene}  /  {ind}\n{ens}  /  {did}")

    # --- baseline -----------------------------------------------------
    rk = ot.genetics_ranking(did)
    hit = [r for r in rk["rows"] if r[1] == ens]
    section("BASELINE  per-gene Open Targets genetics score")
    if hit:
        print(f"  rank {hit[0][0]} of {len(rk['rows'])} genes with any genetic evidence"
              f"   (score {hit[0][3]:.3f})")
    else:
        print(f"  NOT RANKED -- no genetic evidence for this gene under this term")
        print(f"  (top gene for the term: {rk['rows'][0][2] if rk['rows'] else 'n/a'})")

    b1 = el.b1_opentargets_term(ens, did)   # needed by Line A's constraint call

    # --- line A -------------------------------------------------------
    section("LINE A  gene-level evidence")
    tr = flex_tool.trait_map().get(did)
    fx = flex_tool.flex_gene_h2(gene, tr) if tr else {
        "available": False,
        "reason": "no biomarker trait mapped for this indication"}
    if fx.get("rows"):
        r = fx["rows"][0]
        print(f"  A1 FLEX ({tr}): h2={r['h2_gene']} se={r['se']} p={r['p']} "
              f"cond_sig={r['cond_significant']}")
    else:
        print(f"  A1 FLEX: not available -- {fx.get('reason') or fx.get('note')}")
    con = el.a2_constraint(ens, b1["rows"])
    print(f"  A2 LOEUF={con['loeuf']}  safety_events={con['safety_events'][:3]}")
    if con["predictors"]:
        print("     in-silico on lead variants: "
              + ", ".join(f"{k} max={v['max']:.3g}"
                          for k, v in con["predictors"].items()))
    ann = el.a3_annotations(gene)
    print("  A3 local annotations: "
          + (json.dumps(ann.get("values")) if ann.get("found")
             else ann.get("reason", "none found")))

    # --- line B -------------------------------------------------------
    section("LINE B  association evidence")
    print(f"  B1 Open Targets, this term: {b1['n_total']} rows")
    for src, v in sorted(b1["by_source"].items()):
        print(f"       {src:<22} n={v['n']:<4} best p={v['best_p']}")
    if not b1["by_source"]:
        print("       (none)")
    bd = el.b1_burden_detail(ens, did)
    if bd["count"]:
        print(f"  B1 burden / ExWAS rows: {bd['count']}")
        for r in bd["rows"][:3]:
            print(f"       {str(r['portal'])[:28]:<29} {str(r['mask'])[:26]:<27} "
                  f"N={r['n']} p={r['p_value']}")
    g = el.b2_gwas_catalog_gene(
        gene, lambda s, max_records=300: gwas_client.associations_for_gene(
            s, max_records=max_records, fetch=bool(a.refresh), refresh=a.refresh))
    if g.get("available"):
        print(f"  B2 GWAS Catalog BY GENE: {g['api_total']} associations; strongest traits:")
        for tr in g["traits"][:6]:
            print(f"       {tr['trait'][:46]:<47} p~1e{tr['best_exponent']:<5} {tr['study']}")
    else:
        print(f"  B2 GWAS Catalog: UNAVAILABLE ({g.get('error','')[:60]})")
    fg = el.b4_finngen_gene(gene)
    if fg.get("available"):
        print(f"  B4 FinnGen R12 (independent biobank): {fg['n_genome_wide']} of "
              f"{fg['n_endpoints_tested']} endpoints genome-wide")
        for p in fg["significant"][:4]:
            print(f"       mlogp={p['mlogp']:<6.1f} {p['endpoint'][:42]:<43} "
                  f"[{p['phenocode']}] {p['rsids']}")
    else:
        print(f"  B4 FinnGen: not available ({fg.get('reason') or fg.get('error','')[:50]})")
    lad = el.b3_ontology_ladder(ens, did, max_terms=6)
    nb = [n for n in lad["neighbours"] if n.get("best_p") is not None]
    print(f"  B3 ontology ladder from {lad['term']!r}:")
    for n in nb[:4]:
        print(f"       {n['rel']:<7} {n['name'][:38]:<39} n={n['n']} best p={n['best_p']}")
    if not nb:
        print("       (no neighbouring term carries evidence)")

    # --- pathway ------------------------------------------------------
    section("PATHWAY STEP  proximity to the genetics-implicated genes")
    pr = pathways.pathway_proximity(ens, did)
    print(f"  seeds: {', '.join(pr.get('seeds') or []) or 'none'}")
    if pr.get("max_interaction_score"):
        print(f"  nearest seed {pr['nearest_seed']} at STRING {pr['max_interaction_score']}"
              f"  -- rank {pr['rank_in_expansion']} of {pr['expansion_size']} in the expansion")
    else:
        print(f"  no interaction with any seed above threshold "
              f"(expansion set size {pr.get('expansion_size')})")
    for sh in (pr.get("shared_reactome") or [])[:3]:
        print(f"  shares Reactome {sh['reactome_id']} {sh['name']!r} with {sh['seed']}")

    # --- dossier ------------------------------------------------------
    dpath = os.path.join(HERE, "results", "dossiers", f"{gene}_{did}.json")
    gpath = dpath.replace(".json", "_grounding.json")
    if os.path.exists(dpath):
        d = json.load(open(dpath))
        section(f"DOSSIER  {d['verdict'].upper()}  (confidence {d['confidence']})")
        print(f"  direction: {d['direction_of_effect']}\n")
        for c in d["claims"]:
            src = c.get("source") or {}
            tag = f"{src.get('type','-')}:{src.get('id','-')}" if src else "(no source)"
            print(f"  - [{c['kind']}] {c['text']}")
            print(f"      source: {tag}")
        if os.path.exists(gpath):
            gr = json.load(open(gpath))
            print(f"\n  GROUNDING: {gr['counts']}  rate={gr['grounding_rate']}")
            for c in gr["claims"]:
                if c["status"] != "verified":
                    print(f"      [{c['status']}] {c['claim'][:60]} {c['detail'][:40]}")
    else:
        section("DOSSIER")
        print("  No saved dossier for this pair. The evidence above is what an")
        print("  agent would be handed; see agent.py to generate one with an LLM.")
    print()
    return 0


if __name__ == "__main__":
    sys.exit(main())
