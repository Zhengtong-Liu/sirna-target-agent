"""siRNA target-evaluation agent: an LLM with evidence tools and a strict
output contract.

Given a gene and an indication, the model calls tools to pull human-genetics
evidence, the liability profile and (if loaded) FLEX gene-level heritability,
then must end by calling `submit_dossier`. Every claim in the dossier names
the source ID it rests on; grounding.py re-queries those IDs afterwards.

blind=True (default) withholds clinical precedent, so the agent is judged on
genetics rather than on recalling which drugs exist.

Needs ANTHROPIC_API_KEY. Standard library only.
Usage:  python agent.py APOC3 "hypertriglyceridemia" [out.json]
"""
import json
import os
import sys
import urllib.request

import annotations
import flex_tool
import ot_tools as ot
import pathways

MODEL = os.environ.get("AGENT_MODEL", "claude-sonnet-5-5")
API = "https://api.anthropic.com/v1/messages"

SYSTEM = """You evaluate whether a gene is a good siRNA (knock-down) target for an indication, using human-genetics evidence.

Rules:
1. Use only what the tools return. If a tool returns nothing, say the evidence is absent. Never supply numbers, variants or studies from memory.
2. siRNA lowers expression, so supportive genetics means loss of function or lower expression is protective. Gain-of-function disease, or loss of function causing disease, argues against knock-down. State the direction explicitly and say when the data do not establish it.
3. Weigh liabilities: loss-of-function intolerance (low LOEUF), recorded safety events, and whether the relevant tissue is reachable (liver is the default for GalNAc delivery).
4. Finish by calling submit_dossier exactly once. Each claim needs the source ID it came from and, if it states a number, the number in `stated`.
5. A gene can be the right target while the genetics points at a different gene in the same pathway: the genetics names the broken step, the drug may knock down an upstream one. Use pathway_proximity for this, and say which seed gene the candidate connects to and how. Proximity is a hypothesis, not evidence of efficacy; a large expansion set makes it weak.
6. Verdicts: nominate, deprioritise (some support, key gap), reject (no support or contraindicated)."""

TOOLS = [
    {"name": "search_disease",
     "description": "Resolve an indication name to disease IDs.",
     "input_schema": {"type": "object", "properties": {"name": {"type": "string"}},
                      "required": ["name"]}},
    {"name": "genetic_evidence",
     "description": "Row-level human-genetics evidence (GWAS credible sets, gene burden, ClinVar, curated panels) linking the gene to a disease ID. Rows carry evidence_id, study_id, variant_id, p_value, beta, direction.",
     "input_schema": {"type": "object", "properties": {
         "disease_id": {"type": "string"}}, "required": ["disease_id"]}},
    {"name": "target_profile",
     "description": "Liability profile: LoF constraint (LOEUF = oeUpper), safety events, tractability, tissue specificity.",
     "input_schema": {"type": "object", "properties": {}}},
    {"name": "disease_gene_ranking",
     "description": "Top genes for a disease by genetics-only score, to see where this gene sits among alternatives.",
     "input_schema": {"type": "object", "properties": {
         "disease_id": {"type": "string"}, "top": {"type": "integer"}},
         "required": ["disease_id"]}},
    {"name": "pathway_context",
     "description": "Reactome pathways and GO terms for the gene. Use to state what the gene does and to find shared biology with other genes.",
     "input_schema": {"type": "object", "properties": {}}},
    {"name": "pathway_proximity",
     "description": "Where the gene sits relative to the genetics-implicated genes for this indication: shared Reactome pathways, shared GO processes, STRING interaction score to the nearest seed, and the gene's rank inside the expansion set (with that set's size as the denominator).",
     "input_schema": {"type": "object", "properties": {
         "disease_id": {"type": "string"}}, "required": ["disease_id"]}},
    {"name": "gene_annotations",
     "description": "Local functional-annotation table (e.g. PrimateAI missense constraint, background-selection B statistic) with each value's percentile among all genes in the table. Reports absent values explicitly.",
     "input_schema": {"type": "object", "properties": {}}},
    {"name": "flex_gene_h2",
     "description": "FLEX gene-level heritability for this gene: trait variance explained by its coding variation across frequency bins. Independent of single-variant and burden tests.",
     "input_schema": {"type": "object", "properties": {"trait": {"type": "string"}}}},
    {"name": "submit_dossier",
     "description": "Final answer. Call once.",
     "input_schema": {"type": "object", "properties": {
         "verdict": {"type": "string", "enum": ["nominate", "deprioritise", "reject"]},
         "confidence": {"type": "number", "description": "0-1"},
         "disease_id": {"type": "string"},
         "direction_of_effect": {"type": "string"},
         "claims": {"type": "array", "items": {"type": "object", "properties": {
             "text": {"type": "string"},
             "kind": {"type": "string", "enum": ["genetic_support", "direction",
                                                  "liability", "pathway", "flex",
                                                  "gap"]},
             "source": {"type": "object", "properties": {
                 "type": {"type": "string", "enum": ["evidence", "study", "variant",
                                                     "pmid", "profile", "pathway",
                                                     "go", "interaction",
                                                     "annotation", "predictor",
                                                     "flex"]},
                 "id": {"type": "string"}}},
             "stated": {"type": "object",
                        "description": "numbers asserted, e.g. {\"p_value\": \"3e-40\", \"beta\": -0.21}"}},
             "required": ["text", "kind"]}},
         "open_questions": {"type": "array", "items": {"type": "string"}}},
         "required": ["verdict", "confidence", "disease_id", "claims"]}},
]


def _call(messages):
    body = json.dumps({"model": MODEL, "max_tokens": 4000, "system": SYSTEM,
                       "tools": TOOLS, "messages": messages}).encode()
    req = urllib.request.Request(API, data=body, headers={
        "content-type": "application/json", "anthropic-version": "2023-06-01",
        "x-api-key": os.environ["ANTHROPIC_API_KEY"]})
    return json.loads(urllib.request.urlopen(req, timeout=300).read())


def run_tool(name, args, ensembl_id, gene):
    if name == "search_disease":
        return ot.search(args["name"], "disease", 6)
    if name == "genetic_evidence":
        return ot.genetic_evidence(ensembl_id, args["disease_id"], size=40)
    if name == "target_profile":
        return ot.target_profile(ensembl_id, blind=True)
    if name == "disease_gene_ranking":
        rk = ot.genetics_ranking(args["disease_id"], max_rows=400)
        mine = [r for r in rk["rows"] if r[1] == ensembl_id]
        return {"disease": rk["name"], "top": rk["rows"][:args.get("top", 15)],
                "this_gene_rank": mine[0][0] if mine else None,
                "n_genes_with_genetics_shown": len(rk["rows"])}
    if name == "pathway_context":
        return pathways.pathway_context(ensembl_id)
    if name == "pathway_proximity":
        return pathways.pathway_proximity(ensembl_id, args["disease_id"])
    if name == "gene_annotations":
        return annotations.gene_annotations(gene)
    if name == "flex_gene_h2":
        return flex_tool.flex_gene_h2(gene, args.get("trait"))
    raise ValueError(name)


def evaluate(gene, indication, max_turns=12):
    t = ot.resolve_target(gene)
    messages = [{"role": "user", "content":
                 f"Gene: {t['name']} ({t['id']}). Indication: {indication}. "
                 "Evaluate it as an siRNA target."}]
    trace = []
    for _ in range(max_turns):
        resp = _call(messages)
        messages.append({"role": "assistant", "content": resp["content"]})
        uses = [b for b in resp["content"] if b["type"] == "tool_use"]
        if not uses:
            messages.append({"role": "user", "content":
                             "Finish by calling submit_dossier."})
            continue
        results = []
        for u in uses:
            if u["name"] == "submit_dossier":
                d = dict(u["input"], gene=t["name"], ensembl_id=t["id"],
                         indication=indication, model=MODEL, trace=trace)
                return d
            try:
                out = run_tool(u["name"], u["input"], t["id"], t["name"])
            except Exception as e:     # surface tool errors to the model
                out = {"error": str(e)}
            trace.append({"tool": u["name"], "input": u["input"]})
            results.append({"type": "tool_result", "tool_use_id": u["id"],
                            "content": json.dumps(out)[:60000]})
        messages.append({"role": "user", "content": results})
    raise RuntimeError("agent did not submit a dossier")


if __name__ == "__main__":
    d = evaluate(sys.argv[1], sys.argv[2])
    path = sys.argv[3] if len(sys.argv) > 3 else f"dossier_{sys.argv[1]}.json"
    json.dump(d, open(path, "w"), indent=1)
    print(json.dumps({k: d[k] for k in ("gene", "verdict", "confidence")}))
