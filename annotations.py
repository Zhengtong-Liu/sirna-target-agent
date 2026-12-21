"""Pluggable per-gene functional annotations (PrimateAI, B statistic, ...).

Open Targets carries VEP, SIFT, GERP and AlphaMissense per variant, which the
evidence rows already return. It does NOT carry PrimateAI or the background
selection statistic (B), and neither is on a host this environment can reach.
They therefore load from a local table, the same way FLEX results do, so that
nothing is ever invented: a score the table does not have is reported absent.

File: data/gene_annotations.tsv, tab separated, one row per gene:
  gene   primateai   b_statistic   <any other column>

Interpretation for an siRNA target:
  low B           strong background selection -> the region matters, but also
                  a hint that knocking the gene down may not be tolerated
  high PrimateAI  missense constraint; alongside LOEUF (LoF constraint) it
                  separates "intolerant of any change" from "intolerant of
                  truncation only"
Both are liability evidence, not efficacy evidence, and are reported as such.
"""
import csv
import os
import statistics

HERE = os.path.dirname(os.path.abspath(__file__))
TABLE = os.path.join(HERE, "data", "gene_annotations.tsv")
_rows = None


def _load():
    global _rows
    if _rows is None:
        if not os.path.exists(TABLE):
            _rows = {}
        else:
            with open(TABLE) as f:
                _rows = {r["gene"].upper(): r
                         for r in csv.DictReader(f, delimiter="\t")}
    return _rows


def columns():
    r = _load()
    if not r:
        return []
    return [c for c in next(iter(r.values())) if c != "gene"]


def gene_annotations(gene):
    """Tool exposed to the agent."""
    rows = _load()
    if not rows:
        return {"available": False,
                "reason": "No annotation table loaded (data/gene_annotations.tsv). "
                          "PrimateAI and B statistics are not in Open Targets."}
    r = rows.get(gene.upper())
    if not r:
        return {"available": True, "found": False, "gene": gene,
                "columns": columns()}
    vals = {}
    for c in columns():
        try:
            vals[c] = float(r[c])
        except (ValueError, TypeError):
            vals[c] = r[c] or None
    return {"available": True, "found": True, "gene": gene, "values": vals,
            "percentiles": {c: percentile(c, vals[c]) for c in vals
                            if isinstance(vals[c], float)}}


def percentile(column, value):
    """Where this value sits among all genes in the table -- a raw PrimateAI or
    B value means little without the distribution behind it."""
    rows = _load()
    xs = []
    for r in rows.values():
        try:
            xs.append(float(r[column]))
        except (ValueError, TypeError, KeyError):
            pass
    if not xs or value is None:
        return None
    return round(sum(x <= value for x in xs) / len(xs), 3)


def compare(pairs, column):
    """Are the known targets different from the genome background on this
    annotation? Reports both medians -- not a significance claim."""
    rows = _load()
    if not rows:
        return {"available": False}
    tgt, bg = [], []
    names = {p["gene"].upper() for p in pairs}
    for g, r in rows.items():
        try:
            v = float(r[column])
        except (ValueError, TypeError, KeyError):
            continue
        (tgt if g in names else bg).append(v)
    return {"available": True, "column": column,
            "n_targets_found": len(tgt), "n_background": len(bg),
            "median_targets": round(statistics.median(tgt), 4) if tgt else None,
            "median_background": round(statistics.median(bg), 4) if bg else None}
