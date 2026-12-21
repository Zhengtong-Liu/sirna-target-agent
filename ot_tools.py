"""Evidence tools for the siRNA target-evaluation agent.

Every function returns plain JSON-serialisable dicts whose rows carry a
resolvable source ID (evidence id, study id, variant id, PMID). The grounding
checker (grounding.py) re-queries those IDs, so nothing the agent cites is
taken on trust. Standard library only.

Data source: Open Targets Platform GraphQL API (public, no key).
"""
import hashlib
import json
import os
import time
import urllib.error
import urllib.request

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

# Responses are cached under cache/opentargets/ so the committed demo runs
# with no network. Set SIRNA_REFRESH=1 to bypass the cache and re-fetch.
CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "cache", "opentargets")
REFRESH = os.environ.get("SIRNA_REFRESH") == "1"
OFFLINE = os.environ.get("SIRNA_OFFLINE") == "1"

# Human-genetics sources only. Clinical precedent (ChEMBL) and text mining
# (Europe PMC) are deliberately excluded: they are the answer key for the
# backtest, so letting them into the score would leak the label.
GENETIC_SOURCES = [
    "gwas_credible_sets", "gene_burden", "eva", "genomics_england",
    "gene2phenotype", "orphanet", "clingen", "uniprot_variants",
    "uniprot_literature",
]


def gql(query, variables=None, retries=4):
    body = json.dumps({"query": query, "variables": variables or {}}).encode()
    key = hashlib.sha1(body).hexdigest()[:20]
    path = os.path.join(CACHE_DIR, f"{key}.json")
    if not REFRESH and os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    if OFFLINE:
        raise RuntimeError(
            "SIRNA_OFFLINE=1 and this Open Targets query is not cached "
            f"({key}). Unset SIRNA_OFFLINE, or run with SIRNA_REFRESH=1 "
            "to populate the cache.")
    err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(
                OT_URL, data=body,
                headers={"Content-Type": "application/json",
                         "User-Agent": "sirna-target-agent/0.1"})
            out = json.loads(urllib.request.urlopen(req, timeout=90).read())
            if out.get("errors"):
                raise RuntimeError(out["errors"][0]["message"])
            os.makedirs(CACHE_DIR, exist_ok=True)
            with open(path, "w") as f:
                json.dump(out["data"], f)
            return out["data"]
        except urllib.error.HTTPError as e:
            err = RuntimeError(f"HTTP {e.code}: {e.read().decode()[:300]}")
            if e.code == 400:
                break
        except Exception as e:  # network hiccup: back off and retry
            err = e
        time.sleep(1.5 * (i + 1))
    raise err


def data_version():
    m = gql("{meta{dataVersion{year month}}}")["meta"]["dataVersion"]
    return f"{m['year']}.{m['month']}"


def search(text, entity, n=5):
    """entity: 'target' | 'disease' | 'drug'. Returns [{id, name}]."""
    q = """query($q:String!,$e:[String!]!,$n:Int!){
      search(queryString:$q,entityNames:$e,page:{index:0,size:$n}){hits{id name}}}"""
    return gql(q, {"q": text, "e": [entity], "n": n})["search"]["hits"]


def resolve_target(symbol):
    hits = search(symbol, "target", 5)
    for h in hits:
        if h["name"].upper() == symbol.upper():
            return h
    return hits[0] if hits else None


def genetic_evidence(ensembl_id, disease_id, size=60):
    """Row-level human-genetics evidence linking a gene to a disease.

    Each row: evidence id, source, score, study, lead variant, p-value, effect
    size and direction. Direction matters for siRNA: knock-down mimics loss of
    function, so the supportive pattern is LoF / lower expression -> protective.
    """
    q = """query($t:String!,$d:[String!]!,$s:[String!],$n:Int!){
      target(ensemblId:$t){approvedSymbol
        evidences(efoIds:$d,datasourceIds:$s,size:$n){count rows{
          id datasourceId score studyId variantRsId
          variant{id rsIds variantEffect{method score normalisedScore assessment}}
          pValueMantissa pValueExponent beta oddsRatio
          directionOnTrait directionOnTarget statisticalMethod
          variantFunctionalConsequence{label}
          diseaseFromSource cohortId publicationYear literature
          disease{id name}
          credibleSet{studyLocusId studyId pValueMantissa pValueExponent beta
            variant{id rsIds variantEffect{method score normalisedScore assessment}}
            study{traitFromSource publicationDate nSamples hasSumstats}}}}}}"""
    t = gql(q, {"t": ensembl_id, "d": [disease_id], "s": GENETIC_SOURCES,
                "n": size})["target"]
    rows = []
    for r in t["evidences"]["rows"]:
        cs = r["credibleSet"] or {}
        st = cs.get("study") or {}
        # GWAS rows keep their statistics on the credible set, not the row.
        for k in ("pValueMantissa", "pValueExponent", "beta"):
            if r[k] is None:
                r[k] = cs.get(k)
        r["studyId"] = r["studyId"] or cs.get("studyId")
        r["variant"] = r["variant"] or cs.get("variant")
        if not r["variantRsId"] and (cs.get("variant") or {}).get("rsIds"):
            r["variantRsId"] = cs["variant"]["rsIds"][0]
        r["diseaseFromSource"] = r["diseaseFromSource"] or st.get("traitFromSource")
        if not r["publicationYear"] and st.get("publicationDate"):
            r["publicationYear"] = int(st["publicationDate"][:4])
        p = None
        if r["pValueMantissa"] is not None and r["pValueExponent"] is not None:
            p = f"{r['pValueMantissa']}e{r['pValueExponent']}"
        rows.append({
            "evidence_id": r["id"], "source": r["datasourceId"],
            "score": r["score"], "study_id": r["studyId"],
            "n_samples": st.get("nSamples"),
            "has_public_sumstats": st.get("hasSumstats"),
            "variant_id": (r["variant"] or {}).get("id"),
            # In-silico predictors OT carries for the lead variant. PrimateAI
            # and B statistics are NOT here; they plug in via annotations.py.
            "predictors": {e["method"]: {"score": e["score"],
                                         "normalised": e["normalisedScore"],
                                         "assessment": e["assessment"]}
                           for e in ((r["variant"] or {}).get("variantEffect") or [])},
            "rsid": r["variantRsId"], "p_value": p, "beta": r["beta"],
            "odds_ratio": r["oddsRatio"],
            "direction_on_trait": r["directionOnTrait"],
            "direction_on_target": r["directionOnTarget"],
            "method": r["statisticalMethod"],
            "consequence": (r["variantFunctionalConsequence"] or {}).get("label"),
            "trait_reported": r["diseaseFromSource"], "cohort": r["cohortId"],
            "year": r["publicationYear"], "pmids": r["literature"],
            "disease": r["disease"],
            "credible_set": cs.get("studyLocusId"),
        })
    return {"gene": t["approvedSymbol"], "ensembl_id": ensembl_id,
            "disease_id": disease_id, "n_total": t["evidences"]["count"],
            "rows": rows}


def target_profile(ensembl_id, blind=True):
    """Liability side of the dossier: constraint, safety events, tractability.

    blind=True drops fields that reveal clinical precedent (the backtest label).
    """
    q = """query($t:String!){target(ensemblId:$t){approvedSymbol approvedName biotype
      geneticConstraint{constraintType oe oeLower oeUpper score}
      safetyLiabilities{event datasource literature effects{direction dosing}
        biosamples{tissueLabel}}
      tractability{modality label value}
      prioritisation{items{key value}}}}"""
    t = gql(q, {"t": ensembl_id})["target"]
    lof = [c for c in (t["geneticConstraint"] or []) if c["constraintType"] == "lof"]
    return {
        "gene": t["approvedSymbol"], "name": t["approvedName"],
        "biotype": t["biotype"],
        # LOEUF = oeUpper for LoF. Low LOEUF = LoF-intolerant = knock-down risk.
        "lof_constraint": lof[0] if lof else None,
        "safety_liabilities": [
            {"event": s["event"], "source": s["datasource"],
             "pmid": s["literature"],
             "tissues": sorted({b["tissueLabel"] for b in (s["biosamples"] or [])
                                if b.get("tissueLabel")}),
             "effects": s["effects"]}
            for s in (t["safetyLiabilities"] or [])],
        "tractability_true": [f"{x['modality']}:{x['label']}"
                              for x in (t["tractability"] or []) if x["value"]],
        "prioritisation": {i["key"]: i["value"]
                           for i in ((t["prioritisation"] or {}).get("items") or [])
                           if not (blind and i["key"] == "maxClinicalStage")},
    }


def genetics_ranking(disease_id, page_size=200, max_rows=3000):
    """All genes for a disease ordered by genetics-only association score.

    Returns [(rank, ensembl_id, symbol, genetic_score)], plus the number of
    genes with any association. This is the non-LLM baseline the agent has to
    beat, and it never sees clinical or literature evidence.
    """
    q = """query($d:String!,$i:Int!,$n:Int!){disease(efoId:$d){name
      associatedTargets(orderByScore:"genetic_association",page:{index:$i,size:$n}){
        count rows{target{id approvedSymbol} datatypeScores{id score}}}}}"""
    out, i, count, name = [], 0, None, None
    while len(out) < max_rows:
        d = gql(q, {"d": disease_id, "i": i, "n": page_size})["disease"]
        if d is None:
            return {"disease_id": disease_id, "name": None, "count": 0, "rows": []}
        name, at = d["name"], d["associatedTargets"]
        count = at["count"]
        stop = False
        for r in at["rows"]:
            g = [s["score"] for s in r["datatypeScores"]
                 if s["id"] == "genetic_association"]
            if not g:            # ordered by genetics, so the rest are zero
                stop = True
                break
            out.append((len(out) + 1, r["target"]["id"],
                        r["target"]["approvedSymbol"], g[0]))
        if stop or len(at["rows"]) < page_size:
            break
        i += 1
    return {"disease_id": disease_id, "name": name, "count": count, "rows": out}


def clinical_precedent(ensembl_id):
    """Drugs in the clinic for this target. HELD OUT of the agent's evidence in
    the backtest (it is the label); available in normal use."""
    q = """query($t:String!){target(ensemblId:$t){approvedSymbol
      drugAndClinicalCandidates{count rows{maxClinicalStage
        drug{id name drugType} diseases{disease{id name}}}}}}"""
    t = gql(q, {"t": ensembl_id})["target"]
    rows = [{"drug": r["drug"]["name"], "chembl_id": r["drug"]["id"],
             "type": r["drug"]["drugType"], "stage": r["maxClinicalStage"],
             "diseases": [d["disease"]["name"] for d in (r["diseases"] or [])
                          if d.get("disease")]}
            for r in t["drugAndClinicalCandidates"]["rows"]]
    return {"gene": t["approvedSymbol"], "rows": rows}


# --- single-ID lookups used by the grounding checker ------------------------

def lookup_study(study_id):
    q = """query($s:String!){study(studyId:$s){id traitFromSource studyType
      nSamples publicationFirstAuthor publicationDate pubmedId}}"""
    return gql(q, {"s": study_id})["study"]


def lookup_variant(variant_id):
    q = """query($v:String!){variant(variantId:$v){id rsIds chromosome position
      mostSevereConsequence{label}}}"""
    return gql(q, {"v": variant_id})["variant"]
