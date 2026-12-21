"""Grade a decision rule (or an agent) against the simulated world.

Reports what a statistical method would be asked for:
  FPR at a stated threshold, power at a fixed FPR, ROC AUC, and whether the
  stated confidence is calibrated (reliability bins + expected calibration
  error). Plus two error breakdowns specific to this problem: how many false
  positives are pathway-proximal nulls, and how many are causal genes whose
  direction makes knock-down the wrong move.
"""
import numpy as np


def roc(conf, truth):
    o = np.argsort(-conf)
    t = truth[o]
    tp = np.cumsum(t); fp = np.cumsum(~t)
    tpr = tp / max(t.sum(), 1); fpr = fp / max((~t).sum(), 1)
    auc = float(np.trapezoid(tpr, fpr)) if len(fpr) > 1 else float("nan")
    return fpr, tpr, conf[o], auc


def threshold_at_fpr(conf, truth, target=0.05):
    fpr, tpr, cs, _ = roc(conf, truth)
    i = np.searchsorted(fpr, target, side="right") - 1
    i = max(i, 0)
    return float(cs[i]), float(fpr[i]), float(tpr[i])


def ece(conf, truth, bins=10):
    """Expected calibration error: sum over bins of |mean confidence - observed
    rate|, weighted by bin occupancy."""
    edges = np.linspace(0, 1, bins + 1)
    tot, out = 0.0, []
    for lo, hi in zip(edges[:-1], edges[1:]):
        m = (conf >= lo) & (conf < hi if hi < 1 else conf <= hi)
        if not m.any():
            out.append({"bin": f"{lo:.1f}-{hi:.1f}", "n": 0,
                        "mean_conf": None, "observed": None})
            continue
        mc, ob = float(conf[m].mean()), float(truth[m].mean())
        tot += m.mean() * abs(mc - ob)
        out.append({"bin": f"{lo:.1f}-{hi:.1f}", "n": int(m.sum()),
                    "mean_conf": round(mc, 3), "observed": round(ob, 3)})
    return float(tot), out


def precision_at_k(recs, conf, k=20):
    """The operating point target selection actually lives at: you can afford
    to validate k genes per indication. Averaged over indications."""
    import collections
    by = collections.defaultdict(list)
    for r, c in zip(recs, conf):
        by[r["indication"]].append((c, r["valid_target"]))
    ps = []
    for v in by.values():
        top = sorted(v, key=lambda x: -x[0])[:k]
        ps.append(sum(t for _, t in top) / len(top))
    return round(float(sum(ps) / len(ps)), 4)


def grade_at_threshold(recs, conf, thr, k=5):
    """Apply a threshold fixed elsewhere -- e.g. calibrated on the clean null
    and then applied to an inflated world. This is the only way to see a
    rule's FPR actually move: a threshold refitted on each world holds its
    FPR at the target by construction and measures nothing.
    """
    import numpy as _np
    conf = _np.asarray(conf, float)
    truth = _np.array([r["valid_target"] for r in recs], bool)
    in_path = _np.array([r["in_pathway"] for r in recs], bool)
    causal = _np.array([r["causal"] for r in recs], bool)
    direction = _np.array([r["direction"] for r in recs], int)
    nom = conf >= thr
    fp = nom & ~truth
    return {
        "threshold": round(float(thr), 6),
        "fpr": round(float(fp.sum() / max((~truth).sum(), 1)), 5),
        "power": round(float((nom & truth).sum() / max(truth.sum(), 1)), 4),
        "n_nominated": int(nom.sum()),
        "precision": round(float(truth[nom].mean()), 4) if nom.any() else None,
        "precision_at_k": precision_at_k(recs, conf, k),
        "false_positives": int(fp.sum()),
        "fp_pathway_proximal_nulls": int((fp & in_path & ~causal).sum()),
        "fp_wrong_direction_causal": int((fp & causal & (direction == -1)).sum()),
        "fp_unrelated_nulls": int((fp & ~in_path & ~causal).sum()),
        "ece": round(ece(conf, truth)[0], 4),
    }


def grade(recs, conf, target_fpr=0.05, k=20):
    conf = np.asarray(conf, float)
    truth = np.array([r["valid_target"] for r in recs], bool)
    in_path = np.array([r["in_pathway"] for r in recs], bool)
    causal = np.array([r["causal"] for r in recs], bool)
    direction = np.array([r["direction"] for r in recs], int)

    fpr_c, tpr_c, _, auc = roc(conf, truth)
    thr, fpr, tpr = threshold_at_fpr(conf, truth, target_fpr)
    nom = conf >= thr
    fp = nom & ~truth
    e, bins = ece(conf, truth)
    return {
        "n_genes": len(recs), "n_valid_targets": int(truth.sum()),
        "prevalence": round(float(truth.mean()), 5),
        "auc": round(auc, 4),
        "threshold_at_target_fpr": round(thr, 4),
        "fpr": round(fpr, 4), "power": round(tpr, 4),
        "n_nominated": int(nom.sum()),
        "precision": round(float(truth[nom].mean()), 4) if nom.any() else None,
        "false_positives": int(fp.sum()),
        "fp_pathway_proximal_nulls": int((fp & in_path & ~causal).sum()),
        "fp_wrong_direction_causal": int((fp & causal & (direction == -1)).sum()),
        "fp_unrelated_nulls": int((fp & ~in_path & ~causal).sum()),
        "precision_at_k": precision_at_k(recs, conf, k),
        "k": k,
        "ece": round(e, 4), "reliability": bins,
    }
