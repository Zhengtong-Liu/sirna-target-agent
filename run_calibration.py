#!/usr/bin/env python3
"""Simulated-world calibration sweep -> results/calibration_sweep.json.

Calibrates each decision rule's threshold on the clean null at FPR = 0.001,
then holds it fixed while the null degrades two ways: independent inflation,
and a shared confounder that moves both statistics together.

    python run_calibration.py [outdir]
"""
import collections
import json
import sys

import numpy as np

import calibration
import simworld

HARD = dict(n_indications=40, genes_per=300, pathway_size=25, n_causal=3,
            p_prot=0.6, leak_frac=0.30, leak_z=3.0, q_dir=0.50)
SEEDS = (0, 1, 2, 3, 4)
K = 5


def run(outdir="results"):
    simworld.RHO = 0.012          # median causal GWAS z ~ 2, the hard regime
    clean = {s: simworld.simulate_world(seed=s, **HARD) for s in SEEDS}
    pooled = [r for s in SEEDS for r in clean[s]]
    truth = np.array([r["valid_target"] for r in pooled], bool)
    thr = {n: calibration.threshold_at_fpr(
               np.array([f(r) for r in pooled]), truth, 0.001)[0]
           for n, f in simworld.RULES.items()}

    rows = []
    for infl in (1.0, 1.2, 1.4, 1.6, 2.0):
        for s in SEEDS:
            recs = clean[s] if infl == 1.0 else simworld.simulate_world(
                seed=s, inflation=infl, **HARD)
            for name, fn in simworld.RULES.items():
                conf = np.array([fn(r) for r in recs])
                rows.append(dict(mode="independent_inflation", inflation=infl,
                                 seed=s, rule=name,
                                 **calibration.grade_at_threshold(recs, conf, thr[name], k=K)))
    for cs in (0.0, 0.3, 0.6, 1.0):
        for s in SEEDS:
            recs = clean[s] if cs == 0 else simworld.simulate_world(
                seed=s, confounder_sd=cs, **HARD)
            for name, fn in simworld.RULES.items():
                conf = np.array([fn(r) for r in recs])
                rows.append(dict(mode="shared_confounder", confounder_sd=cs,
                                 seed=s, rule=name,
                                 **calibration.grade_at_threshold(recs, conf, thr[name], k=K)))

    out = {"thresholds": thr, "params": dict(HARD, RHO=simworld.RHO, k=K,
                                             seeds=list(SEEDS)),
           "independent_inflation": [r for r in rows if r["mode"] == "independent_inflation"],
           "shared_confounder": [r for r in rows if r["mode"] == "shared_confounder"]}
    with open(f"{outdir}/calibration_sweep.json", "w") as f:
        json.dump(out, f, indent=1)

    agg = collections.defaultdict(list)
    for r in out["independent_inflation"]:
        agg[(r["rule"], r["inflation"])].append(r)
    print("clean null, threshold at FPR=0.001, then held fixed:")
    print(f"{'rule':<20} {'infl':>5} {'FPR':>9} {'power':>7} {'prec@5':>7}")
    for (rule, infl), rs in sorted(agg.items()):
        m = lambda k: float(np.mean([x[k] for x in rs if x[k] is not None]))
        print(f"{rule:<20} {infl:>5} {m('fpr'):>9.5f} {m('power'):>7.3f} {m('precision_at_k'):>7.3f}")
    return out


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else "results")
