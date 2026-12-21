"""Standalone GWAS Catalog client with an on-disk cache.

The repo must not depend on anything private to the environment it was built
in, so this talks to the public NHGRI-EBI GWAS Catalog REST API directly and
caches every response under cache/gwas/<SYMBOL>.json. The cached files are
committed, so `make demo` reproduces the worked examples with no network.

Note on provenance: the committed cache for the demo genes was captured in a
sandbox whose network reaches the catalog only through a declared-request
proxy, so `fetch=True` here has not been exercised in that sandbox. The
request shape matches the API the proxy forwarded (v2 /associations with
mapped_gene), and the cached payloads are the real responses. Anyone running
this outside that sandbox should pass --refresh once and confirm.
"""
import json
import os
import time
import urllib.error
import urllib.parse
import urllib.request

API = "https://www.ebi.ac.uk/gwas/rest/api/v2"
CACHE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)),
                         "cache", "gwas")
PAGE = 500
MAX_PAGES = 8


def _cache_path(symbol):
    return os.path.join(CACHE_DIR, f"{symbol.upper()}.json")


def _get(path, params, timeout=120, retries=3):
    url = f"{API}/{path}?" + urllib.parse.urlencode(params)
    err = None
    for i in range(retries):
        try:
            req = urllib.request.Request(
                url, headers={"Accept": "application/json",
                              "User-Agent": "sirna-target-agent/0.1"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read())
        except urllib.error.HTTPError as e:
            if e.code < 500 and e.code != 429:
                raise RuntimeError(f"GWAS Catalog HTTP {e.code}: "
                                   f"{e.read().decode()[:200]}") from None
            err = e
        except Exception as e:
            err = e
        time.sleep(2 * (i + 1))
    raise RuntimeError(f"GWAS Catalog unreachable after {retries} tries: {err}")


def _normalise(a):
    """One association row, in the shape evidence_lines expects."""
    traits = a.get("efoTraits") or a.get("efo_traits") or []
    return {
        "association_id": a.get("associationId") or a.get("association_id"),
        "pvalue_mantissa": a.get("pvalueMantissa") or a.get("pvalue_mantissa"),
        "pvalue_exponent": a.get("pvalueExponent") or a.get("pvalue_exponent"),
        "or_value": a.get("orValue") or a.get("or_value"),
        "beta": a.get("beta"),
        "snp_effect_alleles": (a.get("snpEffectAlleles")
                               or a.get("snp_effect_alleles") or []),
        "rs_ids": a.get("rsIds") or a.get("rs_ids") or [],
        "mapped_genes": a.get("mappedGenes") or a.get("mapped_genes") or [],
        "efo_traits": [{"efo_id": t.get("efoId") or t.get("efo_id"),
                        "efo_trait": t.get("efoTrait") or t.get("efo_trait")}
                       for t in traits],
        "study_accession_id": (a.get("studyAccessionId")
                               or a.get("study_accession_id")),
        "pubmed_id": a.get("pubmedId") or a.get("pubmed_id"),
    }


def associations_for_gene(symbol, max_records=300, fetch=True, refresh=False):
    """Catalog associations for a gene across every trait.

    Reads the committed cache unless refresh=True. Set fetch=False to fail
    loudly rather than hit the network, which is what the offline demo wants.
    """
    symbol = symbol.upper()
    path = _cache_path(symbol)
    if not refresh and os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    if not fetch:
        raise FileNotFoundError(
            f"No cached GWAS Catalog response for {symbol} at {path}. "
            "Run with --refresh (needs network) to fetch it.")
    rows, total, page = [], None, 0
    while page < MAX_PAGES and len(rows) < max_records:
        d = _get("associations", {"mapped_gene": symbol, "size": PAGE,
                                  "page": page, "sort": "p_value",
                                  "direction": "asc"})
        emb = d.get("_embedded") or {}
        batch = emb.get("associations") or d.get("content") or []
        total = ((d.get("page") or {}).get("totalElements")
                 if total is None else total)
        rows += [_normalise(a) for a in batch]
        if len(batch) < PAGE:
            break
        page += 1
    out = {"available": True, "gene": symbol,
           "api_total": total if total is not None else len(rows),
           "returned": len(rows[:max_records]),
           "truncated": bool(total and len(rows) < total),
           "associations": rows[:max_records]}
    os.makedirs(CACHE_DIR, exist_ok=True)
    with open(path, "w") as f:
        json.dump(out, f)
    return out


def cached_genes():
    if not os.path.isdir(CACHE_DIR):
        return []
    return sorted(f[:-5] for f in os.listdir(CACHE_DIR) if f.endswith(".json"))
