#!/usr/bin/env python3
"""Conservative clone-level power planning for the SRL primary contrast.

This is a scenario analysis, not an empirical power claim. Clone and batch SDs
must be replaced or bounded by blinded technical-pilot estimates before submission.
"""

import argparse
from itertools import product
import numpy as np
from scipy import stats


def power(clones=3, batches=2, effect=np.log(0.8), clone_sd=0.10,
          batch_sd=0.10, n_sim=5000, seed=281):
    rows = [(background, genotype, clone)
            for background, genotype in product([0, 1], [0, 1])
            for clone in range(clones)]
    # Fixed intercept, genotype, background, and genotype-by-background terms.
    X = np.array([[1, genotype, background, genotype * background]
                  for background, genotype, clone in rows], dtype=float)
    xtx_inv = np.linalg.inv(X.T @ X)
    # Average genotype effect across the two fixed backgrounds.
    contrast = np.array([0, 1, 0, 0.5])
    df = len(rows) - X.shape[1]
    rng = np.random.default_rng(seed)
    hits = 0
    for _ in range(n_sim):
        y = []
        for background, genotype, clone in rows:
            clone_effect = rng.normal(0, clone_sd)
            batch_mean = rng.normal(0, batch_sd / np.sqrt(batches))
            genotype_effect = -effect if genotype else 0
            y.append(genotype_effect + clone_effect + batch_mean)
        y = np.asarray(y)
        beta = xtx_inv @ X.T @ y
        residual = y - X @ beta
        variance = residual @ residual / df
        estimate = contrast @ beta
        standard_error = np.sqrt(variance * (contrast @ xtx_inv @ contrast))
        hits += abs(estimate / standard_error) > stats.t.ppf(0.975, df)
    return hits / n_sim, df


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--simulations", type=int, default=5000)
    parser.add_argument("--clone-sd", type=float, default=0.10)
    parser.add_argument("--batch-sd", type=float, default=0.10)
    parser.add_argument("--effect", type=float, default=np.log(0.8),
                        help="Absolute genotype effect on the log scale")
    args = parser.parse_args()
    print("clone_sd batch_sd clones batches power residual_df")
    for clones, batches in product([2, 3, 4], [2, 3]):
        estimate, df = power(clones=clones, batches=batches, effect=args.effect,
                             clone_sd=args.clone_sd, batch_sd=args.batch_sd,
                             n_sim=args.simulations)
        print(f"{args.clone_sd:.3f} {args.batch_sd:.3f} {clones} {batches} {estimate:.3f} {df}")


if __name__ == "__main__":
    main()
