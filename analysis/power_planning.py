#!/usr/bin/env python3
"""Hierarchical power scenarios for the SRL primary endpoint.

Generates background -> genotype -> clone -> differentiation batch -> technical
measurement data and analyzes each simulated experiment with the planned mixed
model. This is scenario planning, not an empirical power guarantee.
"""
import argparse
import json
import warnings
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
import statsmodels.formula.api as smf
from scipy import stats


@dataclass(frozen=True)
class Scenario:
    name: str
    effect_bg0: float
    effect_bg1: float
    clone_sd: float = 0.10
    batch_sd: float = 0.10
    technical_sd: float = 0.05
    background_shift: float = 0.0


def simulate_experiment(rng, scenario, clones, batches, technical_replicates):
    rows = []
    for background in (0, 1):
        effect = scenario.effect_bg0 if background == 0 else scenario.effect_bg1
        for genotype in (0, 1):
            for clone in range(clones):
                clone_id = f"B{background}_G{genotype}_C{clone}"
                clone_effect = rng.normal(0, scenario.clone_sd)
                for batch in range(batches):
                    batch_id = f"{clone_id}_D{batch}"
                    batch_effect = rng.normal(0, scenario.batch_sd)
                    for technical in range(technical_replicates):
                        measurement_error = rng.normal(0, scenario.technical_sd)
                        y = (scenario.background_shift * background + genotype * effect
                             + clone_effect + batch_effect + measurement_error)
                        rows.append((y, background, genotype, clone_id, batch_id, technical))
    return pd.DataFrame(rows, columns=["y", "background", "genotype", "clone_id",
                                      "batch_id", "technical"])


def fit_primary(data):
    # Fixed genotype, background, interaction; random clone and batch-within-clone.
    model = smf.mixedlm(
        "y ~ C(genotype) * C(background)", data, groups=data["clone_id"],
        re_formula="1", vc_formula={"batch": "0 + C(batch_id)"},
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        result = model.fit(method="lbfgs", reml=True, disp=False)
    names = list(result.params.index)
    genotype_name = "C(genotype)[T.1]"
    interaction_name = "C(genotype)[T.1]:C(background)[T.1]"
    contrast = np.zeros(len(names))
    contrast[names.index(genotype_name)] = 1.0
    contrast[names.index(interaction_name)] = 0.5
    estimate = float(contrast @ np.asarray(result.params))
    covariance = np.asarray(result.cov_params())
    variance = float(contrast @ covariance @ contrast)
    if variance <= 0 or not np.isfinite(variance):
        raise ValueError("Invalid contrast variance")
    se = np.sqrt(variance)
    z = estimate / se
    p = 2 * stats.norm.sf(abs(z))
    lower = estimate - stats.norm.ppf(.975) * se
    upper = estimate + stats.norm.ppf(.975) * se
    interaction = float(result.params[interaction_name])
    interaction_se = np.sqrt(covariance[names.index(interaction_name), names.index(interaction_name)])
    interaction_p = 2 * stats.norm.sf(abs(interaction / interaction_se))
    return {"estimate": estimate, "se": se, "p": p, "lower": lower, "upper": upper,
            "interaction": interaction, "interaction_p": interaction_p,
            "converged": bool(result.converged)}


def run_scenario(scenario, clones, batches, technical_replicates, simulations, seed):
    rng = np.random.default_rng(seed)
    outputs = []
    failures = 0
    for _ in range(simulations):
        data = simulate_experiment(rng, scenario, clones, batches, technical_replicates)
        try:
            result = fit_primary(data)
            if not result["converged"]:
                failures += 1
                continue
            outputs.append(result)
        except Exception:
            failures += 1
    if not outputs:
        raise RuntimeError(f"All mixed-model fits failed for {scenario.name}")
    return {
        "scenario": scenario.name,
        "effect_bg0": scenario.effect_bg0,
        "effect_bg1": scenario.effect_bg1,
        "equal_weight_effect": (scenario.effect_bg0 + scenario.effect_bg1) / 2,
        "clones_per_cell": clones,
        "batches_per_clone": batches,
        "technical_replicates_per_batch": technical_replicates,
        "clone_sd": scenario.clone_sd,
        "batch_sd": scenario.batch_sd,
        "technical_sd": scenario.technical_sd,
        "requested_simulations": simulations,
        "valid_fits": len(outputs),
        "failed_or_nonconverged_fits": failures,
        "power_equal_weight_average": float(np.mean([r["p"] < .05 for r in outputs])),
        "power_interaction": float(np.mean([r["interaction_p"] < .05 for r in outputs])),
        "mean_estimate": float(np.mean([r["estimate"] for r in outputs])),
        "coverage_95_percent": float(np.mean([
            r["lower"] <= (scenario.effect_bg0 + scenario.effect_bg1) / 2 <= r["upper"]
            for r in outputs
        ])),
    }


def default_scenarios(clone_sd, batch_sd, technical_sd):
    base = dict(clone_sd=clone_sd, batch_sd=batch_sd, technical_sd=technical_sd)
    return [
        Scenario("homogeneous_20_percent_reduction", np.log(.8), np.log(.8), **base),
        Scenario("moderate_heterogeneity_30_and_10", np.log(.7), np.log(.9), **base),
        Scenario("strong_heterogeneity_40_and_0", np.log(.6), 0.0, **base),
        Scenario("sign_reversal_30_reduction_10_increase", np.log(.7), np.log(1.1), **base),
        Scenario("null", 0.0, 0.0, **base),
    ]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--simulations", type=int, default=500)
    parser.add_argument("--clones", type=int, default=3)
    parser.add_argument("--batches", type=int, default=2)
    parser.add_argument("--technical-replicates", type=int, default=2)
    parser.add_argument("--clone-sd", type=float, default=.10)
    parser.add_argument("--batch-sd", type=float, default=.10)
    parser.add_argument("--technical-sd", type=float, default=.05)
    parser.add_argument("--seed", type=int, default=281)
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    results = []
    for index, scenario in enumerate(default_scenarios(args.clone_sd, args.batch_sd, args.technical_sd)):
        results.append(run_scenario(scenario, args.clones, args.batches,
                                    args.technical_replicates, args.simulations,
                                    args.seed + index * 1000))
    text = json.dumps(results, indent=2) + "\n"
    if args.output:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        args.output.write_text(text)
    print(text)


if __name__ == "__main__":
    main()
