#!/usr/bin/env python3
"""Redraw figures/ from results/.  python make_figures.py"""
import csv
import json
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

import calibration
import simworld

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
    fig, ax = plt.subplots(1, 2, figsize=(12.8, 4.8))
    labels = ["Pathway proximity", "Ontology ladder (B3)",
              "GWAS Catalog by gene (B2)*", "FLEX exome-wide (A1)"]
    vals = [sum(r["px"] for r in missed), sum(r["b3"] for r in missed),
            sum(r["b2"] for r in missed), sum(r["a1"] for r in missed)]
    ax[0].barh(range(4), vals, color=["#2b6cb0", "#4a9b6e", "#b07d3a", "#8f6bab"],
               height=.6)
    for k, v in enumerate(vals):
        ax[0].text(v + .3, k, f"{v}/{n}", va="center", fontsize=11, fontweight="bold")
    ax[0].set_yticks(range(4)); ax[0].set_yticklabels(labels, fontsize=10.5)
    ax[0].invert_yaxis(); ax[0].set_xlim(0, n + 2)
    ax[0].set_xlabel("baseline misses recovered")
    ax[0].set_title(f"Which layer recovers the {n} baseline misses\n"
                    "(layers are not exclusive)", fontsize=12, fontweight="bold")
    ax[0].grid(axis="x", alpha=.3); ax[0].set_axisbelow(True)
    ax[0].text(0, 3.75, "* a floor set by keyword trait-matching, not by the source:\n"
               "  HSD17B13/MASH scores 0 here although the catalog gives\n"
               "  abnormality of the liver at p~1e-69 \u2014 see README",
               fontsize=8.5, color="#7a4a00", va="top")
    stages = ["49 labelled\npairs", "26 ranked\nby baseline", f"{n} missed",
              f"{rec} recovered\nby \u22651 layer", f"{n - rec} resist\nevery layer"]
    heights = [len(rows), len(rows) - n, n, rec, n - rec]
    ax[1].bar(range(5), heights, color=["#444", "#9aa0a6", "#c0392b", "#2b6cb0",
                                        "#7f1d1d"], width=.6)
    for k, v in enumerate(heights):
        ax[1].text(k, v + .9, str(v), ha="center", fontsize=12, fontweight="bold")
    ax[1].set_xticks(range(5)); ax[1].set_xticklabels(stages, fontsize=9)
    ax[1].set_ylim(0, 58); ax[1].set_ylabel("gene\u2013indication pairs")
    ax[1].set_title("Where the 49 pairs land", fontsize=12, fontweight="bold")
    ax[1].grid(axis="y", alpha=.3); ax[1].set_axisbelow(True)
    ax[1].text(3.45, 47, "the 6 that resist:\nsomatic biology (C5/PNH)\n"
               "substrate reduction (LDHA)\nendpoint terms (TTR, ANGPTL3)",
               fontsize=8.5, va="top", ha="center", color="#7f1d1d")
    plt.tight_layout(); plt.savefig(f"{FIG}/recovery.png", dpi=160); plt.close()
    print("wrote figures/recovery.png")


def calib():
    sweep = json.load(open(f"{RES}/calibration_sweep.json"))
    simworld.RHO = sweep["params"]["RHO"]
    hard = {k: v for k, v in sweep["params"].items()
            if k not in ("RHO", "k", "seeds")}
    seeds = sweep["params"]["seeds"]
    pooled = [r for s in seeds for r in simworld.simulate_world(seed=s, **hard)]
    truth = np.array([r["valid_target"] for r in pooled], bool)
    fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
    for name, fn in simworld.RULES.items():
        conf = np.array([fn(r) for r in pooled])
        fpr, tpr, _, auc = calibration.roc(conf, truth)
        ax[0].plot(fpr, tpr, label=f"{name} ({auc:.3f})", lw=1.6)
    ax[0].set_xscale("log"); ax[0].set_xlim(1e-4, 1)
    ax[0].set_xlabel("false positive rate"); ax[0].set_ylabel("power")
    ax[0].set_title("ROC, clean null"); ax[0].legend(fontsize=7.5); ax[0].grid(alpha=.3)
    for key, xkey, panel, title in (("independent_inflation", "inflation", 1,
                                     "Independent inflation"),
                                    ("shared_confounder", "confounder_sd", 2,
                                     "Shared confounder (both statistics)")):
        for name in simworld.RULES:
            xs = sorted({r[xkey] for r in sweep[key]})
            ys = [np.mean([r["fpr"] for r in sweep[key]
                           if r["rule"] == name and r[xkey] == x]) for x in xs]
            ax[panel].plot(xs, ys, marker="o", label=name, lw=1.6)
        ax[panel].axhline(0.001, ls="--", c="k", lw=1)
        ax[panel].set_yscale("log"); ax[panel].set_xlabel(xkey.replace("_", " "))
        ax[panel].set_ylabel("realised FPR"); ax[panel].set_title(title)
        ax[panel].grid(alpha=.3); ax[panel].legend(fontsize=7.5)
    plt.tight_layout(); plt.savefig(f"{FIG}/calibration.png", dpi=160); plt.close()
    print("wrote figures/calibration.png")


if __name__ == "__main__":
    os.makedirs(FIG, exist_ok=True)
    if os.path.exists(f"{RES}/evidence_lines.csv"):
        recovery()
    if os.path.exists(f"{RES}/calibration_sweep.json"):
        calib()
