#!/usr/bin/env python3
"""Redraw figures/recovery.png from results/.  python make_figures.py"""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
FIG = os.path.join(HERE, "figures")
RES = os.path.join(HERE, "results")
GW = 5e-8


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


def recovery():
    rows = list(csv.DictReader(open(f"{RES}/evidence_lines.csv")))
    for r in rows:
        r["_ot"] = _i(r["ot_rank"])
        e, p3, fx = (_f(r["b2_related_exponent"]), _f(r["b3_best_p"]),
                     _f(r["a1_flex_p"]))
        r["b2"] = e is not None and e <= -8
        r["b3"] = p3 is not None and p3 < GW
        r["a1"] = fx is not None and fx < 2.9e-6
        r["px"] = (_i(r["prox_rank"]) is not None
                   or (_i(r["prox_shared_reactome"]) or 0) > 0)
    missed = [r for r in rows if r["_ot"] is None]
    n = len(missed)
    rec = sum(1 for r in missed if r["b2"] or r["b3"] or r["a1"] or r["px"])

    # Footnotes go in the figure margin, never inside the axes, so they cannot
    # collide with the axis label.
    fig = plt.figure(figsize=(13.4, 5.9))
    gs = fig.add_gridspec(1, 2, left=.17, right=.975, top=.84, bottom=.30,
                          wspace=.42)
    ax0, ax1 = fig.add_subplot(gs[0]), fig.add_subplot(gs[1])

    labels = ["Pathway proximity", "Ontology ladder (B3)",
              "GWAS Catalog by gene (B2)", "FLEX exome-wide (A1)"]
    vals = [sum(r["px"] for r in missed), sum(r["b3"] for r in missed),
            sum(r["b2"] for r in missed), sum(r["a1"] for r in missed)]
    ax0.barh(range(4), vals, color=["#2b6cb0", "#4a9b6e", "#b07d3a", "#8f6bab"],
             height=.58)
    for k, v in enumerate(vals):
        ax0.text(v + .4, k, f"{v}/{n}", va="center", fontsize=11,
                 fontweight="bold")
    ax0.set_yticks(range(4))
    ax0.set_yticklabels(labels, fontsize=10.5)
    ax0.invert_yaxis()
    ax0.set_xlim(0, n + 3)
    ax0.set_xlabel("baseline misses recovered", fontsize=10.5, labelpad=7)
    ax0.set_title(f"Which layer recovers the {n} baseline misses\n"
                  "(layers are not exclusive)", fontsize=12, fontweight="bold",
                  pad=10)
    ax0.grid(axis="x", alpha=.3)
    ax0.set_axisbelow(True)

    stages = ["49 labelled\npairs", "26 ranked\nby baseline", f"{n} missed",
              f"{rec} recovered\nby \u22651 layer", f"{n - rec} resist\nevery layer"]
    heights = [len(rows), len(rows) - n, n, rec, n - rec]
    ax1.bar(range(5), heights, color=["#444", "#9aa0a6", "#c0392b", "#2b6cb0",
                                      "#7f1d1d"], width=.58)
    for k, v in enumerate(heights):
        ax1.text(k, v + 1.1, str(v), ha="center", fontsize=12, fontweight="bold")
    ax1.set_xticks(range(5))
    ax1.set_xticklabels(stages, fontsize=9)
    ax1.set_ylim(0, 60)
    ax1.set_ylabel("gene\u2013indication pairs", fontsize=10.5)
    ax1.set_title("Where the 49 pairs land", fontsize=12, fontweight="bold",
                  pad=10)
    ax1.grid(axis="y", alpha=.3)
    ax1.set_axisbelow(True)

    fig.text(.17, .175,
             "B2 is credited only when the catalog trait name shares a word with the indication,\n"
             "so 3/23 is a floor set by that matcher, not by the source: HSD17B13 / MASH scores 0\n"
             "here although the catalog gives abnormality of the liver at p~1e-69.",
             fontsize=8.8, color="#7a4a00", va="top", ha="left")
    fig.text(.60, .175,
             "The 6 that resist every layer:\n"
             "somatic biology (C5 / PNH) \u00b7 substrate reduction (LDHA)\n"
             "endpoint terms with no usable parent (TTR, ANGPTL3).",
             fontsize=8.8, color="#7f1d1d", va="top", ha="left")
    fig.savefig(f"{FIG}/recovery.png", dpi=160)
    plt.close(fig)
    print("wrote figures/recovery.png")


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    recovery()
