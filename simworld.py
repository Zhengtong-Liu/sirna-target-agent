"""A simulated evidence world with known ground truth, for measuring an
agent's false-positive rate, power and calibration.

Why this and not the grounding check: grounding asks whether a cited ID is
real. It cannot tell you whether the verdict is right, and it cannot be run
on a case where the right answer is unknown -- which is every case that
matters. Here the truth is set by construction, so the agent's decisions get
the evaluation a statistical method would get: FPR at a fixed threshold,
power at a fixed FPR, and whether its stated confidence means anything.

Generative model, per indication s
----------------------------------
M genes. One pathway P of size m carries the biology. k genes in P are
causal; the remaining m-k genes in P are null *but proximal* -- the trap that
a pathway-proximity score is supposed to fall into.

For gene g:
  C_g           = 1 if causal, else 0
  D_g           = +1 with prob p_prot, else -1          (only for causal)
                  +1: more gene product -> worse disease, so knock-down helps
                  -1: loss of function causes disease, so knock-down harms
  valid_g       = C_g AND D_g == +1       <- the thing a good agent nominates

  h2_g          = 0 if null; else drawn from the empirical distribution of
                  FLEX-significant gene h2 (log-normal fit to real LDL data)
  se_g          ~ empirical FLEX SE distribution
  h2hat_g       ~ N(h2_g, se_g^2)                        FLEX observation
  flex_p_g      = one-sided normal tail of h2hat_g / se_g

  z_g           ~ N(sqrt(N rho h2_g), 1) if causal       GWAS-style statistic
                ~ N(0, 1) if null, except a fraction leak_frac of proximal
                  nulls which get N(leak_z, 1) -- LD leakage / pleiotropy
  string_g      high if in P, low otherwise              proximity signal
  dirhat_g      = D_g with prob q_dir, else 0 (unknown); nulls get 0 or, if
                  they leaked, a random sign

The null is exact (h2 = 0, z standard normal), so any false positive measured
here belongs to the decision rule and not to an upstream calibration problem.
`inflation` multiplies the null genes' statistics only (both the FLEX z and
the GWAS z), modelling confounding that inflates the null without helping
true signal. It answers a separate question from the clean run: what happens
to a rule whose threshold was calibrated on a well-behaved null when the
evidence feeding it stops being well behaved.
"""
import math

import numpy as np

# numpy has no erfc; scipy is not a dependency. Vectorise math.erfc instead --
# the arrays here are small (a few thousand genes), so the cost is irrelevant.
_erfc = np.vectorize(math.erfc, otypes=[float])


def _norm_sf(z):
    """Upper-tail probability of the standard normal."""
    return 0.5 * _erfc(np.asarray(z, dtype=float) / math.sqrt(2.0))

# Calibrated against data/flex_results.tsv (LDL, 17,171 genes):
#   significant gene h2: median 2.16e-3, q10 9.5e-4, q90 1.44e-2
#   SE:                  median 2.28e-4, q10 1.43e-4, q90 3.50e-4
H2_LOG_MEAN, H2_LOG_SD = np.log(2.16e-3), 0.95
SE_LOG_MEAN, SE_LOG_SD = np.log(2.28e-4), 0.33
N_GWAS, RHO = 150_000, 0.1      # rho = share of gene h2 carried by the lead variant


def simulate_world(n_indications=40, genes_per=300, pathway_size=25,
                   n_causal=3, p_prot=0.6, leak_frac=0.15, leak_z=2.5,
                   q_dir=0.75, inflation=1.0, confounder_sd=0.0, seed=0):
    """confounder_sd adds a shared latent u_g ~ N(0, sd) to BOTH the FLEX z and
    the GWAS z of each null gene. Independent inflation lets a
    two-statistic rule stay safe by requiring both to be extreme at once;
    a real confounder (population structure, assortative mating) moves both
    together, which is the case that can actually defeat it."""
    rng = np.random.default_rng(seed)
    recs = []
    for s in range(n_indications):
        M, m, k = genes_per, pathway_size, n_causal
        in_path = np.zeros(M, bool); in_path[:m] = True
        causal = np.zeros(M, bool); causal[:k] = True          # causal subset of P
        direction = np.where(rng.random(M) < p_prot, 1, -1) * causal

        h2 = np.zeros(M)
        h2[causal] = rng.lognormal(H2_LOG_MEAN, H2_LOG_SD, causal.sum())
        se = rng.lognormal(SE_LOG_MEAN, SE_LOG_SD, M)
        h2hat = rng.normal(h2, se)
        flex_z = h2hat / se
        if inflation != 1.0:
            # Confounding inflates the null distribution; it does not help true
            # signal. Applied to null genes only, for both statistics, so that
            # power stays put and the realised FPR is the thing that moves.
            flex_z = np.where(causal, flex_z, flex_z * inflation)
        flex_p = _norm_sf(flex_z)                              # one-sided

        z = rng.normal(0.0, 1.0, M)
        z[causal] += np.sqrt(N_GWAS * RHO * h2[causal])
        leaked = (~causal) & in_path & (rng.random(M) < leak_frac)
        z[leaked] += leak_z
        if inflation != 1.0:
            z = np.where(causal, z, z * inflation)
        if confounder_sd > 0:
            u = rng.normal(0.0, confounder_sd, M) * (~causal)
            z = z + u
            flex_z = flex_z + u
            flex_p = _norm_sf(flex_z)
        gwas_p = 2.0 * _norm_sf(np.abs(z))                     # two-sided

        # proximity: STRING-like score to the nearest causal seed
        string = np.where(in_path, rng.uniform(0.70, 0.999, M),
                          rng.uniform(0.0, 0.70, M))
        loeuf = rng.lognormal(np.log(0.8), 0.45, M)

        dirhat = np.zeros(M, int)
        known = causal & (rng.random(M) < q_dir)
        dirhat[known] = direction[known]
        noisy = leaked & (rng.random(M) < 0.5)
        dirhat[noisy] = rng.choice([-1, 1], noisy.sum())

        for g in range(M):
            recs.append({
                "indication": s, "gene": f"S{s}G{g}",
                "causal": bool(causal[g]), "direction": int(direction[g]),
                "valid_target": bool(causal[g] and direction[g] == 1),
                "in_pathway": bool(in_path[g]), "leaked": bool(leaked[g]),
                "h2_true": h2[g], "h2_hat": h2hat[g], "se": se[g],
                "flex_z": flex_z[g], "flex_p": flex_p[g],
                "gwas_z": z[g], "gwas_p": gwas_p[g],
                "string_to_seed": string[g], "loeuf": loeuf[g],
                "dir_hat": int(dirhat[g]),
            })
    return recs


# ---------------------------------------------------------------- rules
# Each rule maps one gene record to a confidence in [0, 1]. These are
# deterministic stand-ins for the LLM agent: the same grading harness takes
# the agent's own dossier confidences once it has been run.

def _sig(x):
    return 1.0 / (1.0 + np.exp(-x))


def rule_genetics_only(r):
    return float(_sig(r["gwas_z"] - 4.0))


def rule_genetics_plus_flex(r):
    return float(_sig(0.7 * (r["gwas_z"] - 4.0) + 0.7 * (r["flex_z"] - 4.0)))


def rule_plus_proximity(r):
    base = 0.7 * (r["gwas_z"] - 4.0) + 0.7 * (r["flex_z"] - 4.0)
    return float(_sig(base + 3.0 * (r["string_to_seed"] - 0.7)))


def rule_direction_aware(r):
    """Same evidence as plus_proximity, but knock-down direction gates it."""
    base = 0.7 * (r["gwas_z"] - 4.0) + 0.7 * (r["flex_z"] - 4.0)
    c = _sig(base + 3.0 * (r["string_to_seed"] - 0.7))
    gate = {1: 1.0, 0: 0.45, -1: 0.04}[r["dir_hat"]]
    return float(c * gate)


RULES = {"genetics_only": rule_genetics_only,
         "genetics_plus_flex": rule_genetics_plus_flex,
         "plus_proximity": rule_plus_proximity,
         "direction_aware": rule_direction_aware}
