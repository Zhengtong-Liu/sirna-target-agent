"""Grounding checker: re-query every source the agent cites.

The agent's dossier is a list of claims. Each claim names a source ID and,
where it states a number, the number. This script goes back to the API,
independently of anything the agent saw, and marks every claim:

  verified         ID exists for this gene-disease pair and stated values match
  value_mismatch   ID exists but a stated p-value / beta / LOEUF differs
  id_not_found     the cited ID does not exist for this pair (hallucinated)
  uncited          the claim has no source ID
  unverifiable     source type the checker cannot re-query (e.g. free text)

Grounding rate = verified / all claims. It measures whether the agent's
statements trace to data, not whether its verdict is right; the backtest
measures the second thing.

Usage:  python grounding.py dossier.json
"""
import json
import math
import sys

import annotations
import flex_tool
import ot_tools as ot
import pathways

# GWAS Catalog claims are re-queried through this. It defaults to the bundled
# client reading the committed cache, so the check works on a fresh clone with
# no network; set it to another callable to use a live source.
def _default_gwas(symbol, max_records=300):
    import gwas_client
    return gwas_client.associations_for_gene(symbol, max_records=max_records,
                                             fetch=False)


GWAS_FN = _default_gwas


def _close(a, b, rel=0.05):
    try:
        a, b = float(a), float(b)
    except (TypeError, ValueError):
        return False
    if a == b:
        return True
    if a > 0 and b > 0 and (a < 1e-3 or b < 1e-3):   # p-values: compare on log10
        return abs(math.log10(a) - math.log10(b)) <= 0.5
    return abs(a - b) <= rel * max(abs(a), abs(b), 1e-12)


def check(dossier):
    ens, dis = dossier["ensembl_id"], dossier["disease_id"]
    ev = {r["evidence_id"]: r for r in ot.genetic_evidence(ens, dis, size=500)["rows"]}
    by_study, by_variant, pmids = {}, {}, set()
    for r in ev.values():
        if r["study_id"]:
            by_study.setdefault(r["study_id"], []).append(r)
        for v in (r["variant_id"], r["rsid"]):
            if v:
                by_variant.setdefault(v, []).append(r)
        pmids.update(r["pmids"] or [])
    prof = ot.target_profile(ens)
    pmids.update(s["pmid"] for s in prof["safety_liabilities"] if s["pmid"])
    out = []
    for c in dossier["claims"]:
        src = c.get("source") or {}
        typ, sid, stated = src.get("type"), src.get("id"), c.get("stated") or {}
        status, detail, rows = "verified", "", None
        if not sid:
            status = "uncited"
        elif typ == "evidence":
            rows = [ev[sid]] if sid in ev else None
        elif typ == "study":
            rows = by_study.get(sid)
        elif typ == "variant":
            rows = by_variant.get(sid)
        elif typ == "pmid":
            status = "verified" if str(sid) in pmids else "id_not_found"
        elif typ == "profile":
            if sid == "lof_constraint":
                got = (prof["lof_constraint"] or {}).get("oeUpper")
                if "loeuf" in stated and not _close(stated["loeuf"], got):
                    status, detail = "value_mismatch", f"LOEUF stated {stated['loeuf']}, API {got}"
            elif sid == "safety_liabilities":
                ev_names = {s["event"].lower() for s in prof["safety_liabilities"]}
                if stated.get("event") and stated["event"].lower() not in ev_names:
                    status, detail = "id_not_found", f"no safety event '{stated['event']}'"
            elif sid not in prof and sid not in prof["prioritisation"]:
                status = "id_not_found"
        elif typ == "pathway":
            rx = {p["id"]: p["name"] for p in pathways.pathway_context(ens)["reactome"]}
            if sid not in rx:
                status, detail = "id_not_found", f"{dossier['gene']} is not in {sid}"
        elif typ == "go":
            pc = pathways.pathway_context(ens)
            allgo = {**pc["go_bp"], **pc["go_mf"], **pc["go_cc"]}
            if sid not in allgo:
                status, detail = "id_not_found", f"{dossier['gene']} has no {sid}"
        elif typ == "interaction":
            ints = {i["symbol"].upper(): i
                    for i in pathways.interactors(ens, 0.4, 200)}
            i = ints.get(str(sid).upper())
            if not i:
                status, detail = "id_not_found", f"no interaction with {sid} at score>=0.4"
            elif "score" in stated and not _close(stated["score"], i["score"]):
                status, detail = "value_mismatch", f"score stated {stated['score']}, API {i['score']}"
        elif typ == "annotation":
            a = annotations.gene_annotations(dossier["gene"])
            if not a.get("available") or not a.get("found"):
                status, detail = "id_not_found", "no annotation row for this gene"
            elif sid not in a["values"]:
                status, detail = "id_not_found", f"no column {sid}"
            elif "value" in stated and not _close(stated["value"], a["values"][sid]):
                status, detail = "value_mismatch", f"{sid} stated {stated['value']}, table {a['values'][sid]}"
        elif typ == "predictor":
            vid, _, meth = str(sid).partition(":")
            rows = [r for r in ev.values()
                    if r["variant_id"] == vid or r["rsid"] == vid]
            got = [r["predictors"].get(meth) for r in rows if r.get("predictors")]
            got = [x for x in got if x]
            if not rows:
                status, detail = "id_not_found", f"variant {vid} not in evidence"
            elif not got:
                status, detail = "id_not_found", f"no {meth} score for {vid}"
            elif "score" in stated and not _close(stated["score"], got[0]["score"]):
                status, detail = "value_mismatch", f"{meth} stated {stated['score']}, API {got[0]['score']}"
        elif typ == "absence":
            # A claim that a query returned nothing is checkable: re-run it and
            # confirm it is still empty. Without this, an honest negative is
            # scored "uncited", which is the same label a fabrication gets.
            if sid == "opentargets":
                n = ot.genetic_evidence(ens, stated.get("disease_id", dis),
                                        size=5)["n_total"]
                if n:
                    status, detail = "value_mismatch", f"claimed no evidence, API has {n} rows"
            elif sid == "flex":
                fx = flex_tool.flex_gene_h2(dossier["gene"], stated.get("trait"))
                if fx.get("available") and fx.get("rows"):
                    status, detail = "value_mismatch", "claimed no FLEX row, but one exists"
            elif sid == "gwas_catalog":
                if GWAS_FN is None:
                    status, detail = "unverifiable", "no GWAS Catalog call bound"
                else:
                    import evidence_lines as _el
                    g = _el.b2_gwas_catalog_gene(dossier["gene"], GWAS_FN)
                    kw = [k.lower() for k in (stated.get("absent_keywords") or [])]
                    hits = [t["trait"] for t in (g.get("traits") or [])
                            if any(k in t["trait"].lower() for k in kw)
                            and (t["best_exponent"] or 0) <= -8]
                    if hits:
                        status, detail = "value_mismatch", f"claimed none, found {hits[:3]}"
            else:
                status, detail = "unverifiable", f"unknown absence target {sid}"
        elif typ == "finngen":
            import evidence_lines as _el
            fg = _el.b4_finngen_gene(dossier["gene"])
            if not fg.get("available"):
                status, detail = "unverifiable", str(fg.get("reason") or fg.get("error"))[:90]
            else:
                hit = [p for p in fg["significant"] if p["phenocode"] == sid]
                if not hit:
                    status, detail = "id_not_found", f"{sid} not genome-wide for {dossier['gene']} in FinnGen"
                else:
                    p = hit[0]
                    if "mlogp" in stated and abs(float(stated["mlogp"]) - p["mlogp"]) > 1.0:
                        status, detail = "value_mismatch", f"mlogp stated {stated['mlogp']}, FinnGen {p['mlogp']:.1f}"
                    elif "beta_sign" in stated and (
                            (stated["beta_sign"] == "negative") != ((p["beta"] or 0) < 0)):
                        status, detail = "value_mismatch", f"beta sign stated {stated['beta_sign']}, FinnGen beta {p['beta']}"
                    elif "rsid" in stated and stated["rsid"] not in (p["rsids"] or ""):
                        status, detail = "value_mismatch", f"rsid stated {stated['rsid']}, FinnGen {p['rsids']}"
        elif typ == "gwas_catalog":
            if GWAS_FN is None:
                status, detail = "unverifiable", "no GWAS Catalog call bound"
            else:
                import evidence_lines as _el
                g = _el.b2_gwas_catalog_gene(dossier["gene"], GWAS_FN)
                if not g.get("available"):
                    status, detail = "unverifiable", g.get("error", "")[:120]
                else:
                    # search every association row, not the best-per-trait
                    # summary: a dossier may legitimately cite any study.
                    hit = [t for t in g.get("studies", []) if t["study"] == sid]
                    if not hit:
                        status, detail = "id_not_found", f"{sid} not among {dossier['gene']} associations"
                    else:
                        if "trait" in stated:
                            hit = [t for t in hit
                                   if stated["trait"].lower() in t["trait"].lower()] or hit
                        t = hit[0]
                        if "trait" in stated and stated["trait"].lower() not in t["trait"].lower():
                            status, detail = "value_mismatch", f"study {sid} is for '{t['trait']}', not '{stated['trait']}'"
                        elif "exponent" in stated and abs(float(stated["exponent"]) - (t["exponent"] or 0)) > 2:
                            status, detail = "value_mismatch", f"exponent stated {stated['exponent']}, catalog {t['exponent']}"
                        elif "effect_allele" in stated and stated["effect_allele"] not in (t["effect_alleles"] or []):
                            status, detail = "value_mismatch", f"effect allele stated {stated['effect_allele']}, catalog {t['effect_alleles']}"
                        elif "beta" in stated and stated["beta"].lower() not in (t["beta"] or "").lower():
                            status, detail = "value_mismatch", f"beta stated '{stated['beta']}', catalog '{t['beta']}'"
        elif typ == "flex":
            fx = flex_tool.flex_gene_h2(dossier["gene"], sid)
            if not fx.get("available"):
                # No table loaded is "cannot check", not "claim is false".
                status, detail = "unverifiable", fx.get("reason", "")[:90]
            elif not fx.get("rows"):
                status, detail = "id_not_found", "no FLEX row for this gene/trait"
            elif "h2_gene" in stated and not _close(stated["h2_gene"], fx["rows"][0]["h2_gene"]):
                status, detail = "value_mismatch", "FLEX h2 differs"
        else:
            status = "unverifiable"
        if typ in ("evidence", "study", "variant") and sid:
            if not rows:
                status = "id_not_found"
            else:
                for key in ("p_value", "beta", "odds_ratio"):
                    if key in stated and not any(_close(stated[key], r[key]) for r in rows):
                        status = "value_mismatch"
                        detail = f"{key} stated {stated[key]}, API {[r[key] for r in rows][:3]}"
        out.append({"claim": c["text"], "source": src, "status": status, "detail": detail})
    n = len(out)
    counts = {}
    for o in out:
        counts[o["status"]] = counts.get(o["status"], 0) + 1
    return {"gene": dossier["gene"], "disease_id": dis, "n_claims": n,
            "counts": counts,
            "grounding_rate": round(counts.get("verified", 0) / n, 3) if n else None,
            "claims": out}


if __name__ == "__main__":
    print(json.dumps(check(json.load(open(sys.argv[1]))), indent=1))
