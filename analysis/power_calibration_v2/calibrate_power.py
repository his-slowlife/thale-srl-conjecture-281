#!/usr/bin/env python3
"""Small-sample calibration for the frozen Thale design; does not alter PREREG v1.2."""
import argparse
import importlib.util
import json
import platform
import sys
import warnings
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
from scipy import stats
import statsmodels
import statsmodels.formula.api as smf

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location("power_planning", ROOT / "analysis/power_planning.py")
POWER = importlib.util.module_from_spec(SPEC)
sys.modules["power_planning"] = POWER
SPEC.loader.exec_module(POWER)

CELL_CONTRAST = np.array([-0.5, 0.5, -0.5, 0.5])  # B0G0, B0G1, B1G0, B1G1
DESIGNS = {
    "nested_c3": {"clones": 3, "batches": 2, "technical": 2, "shared_batch": False},
    "nested_c4": {"clones": 4, "batches": 2, "technical": 2, "shared_batch": False},
    "shared_c3": {"clones": 3, "batches": 2, "technical": 2, "shared_batch": True},
}


def scenario_named(name):
    return next(s for s in POWER.default_scenarios(.10, .10, .05) if s.name == name)


def simulate_array(rng, scenario, design, simulations):
    c, b, t = design["clones"], design["batches"], design["technical"]
    effects = np.array([0.0, scenario.effect_bg0, 0.0, scenario.effect_bg1])
    shape = (simulations, 4, c, b, t)
    clone = rng.normal(0, scenario.clone_sd, (simulations, 4, c, 1, 1))
    if design["shared_batch"]:
        batch = rng.normal(0, scenario.batch_sd, (simulations, 4, 1, b, 1))
    else:
        batch = rng.normal(0, scenario.batch_sd, (simulations, 4, c, b, 1))
    error = rng.normal(0, scenario.technical_sd, shape)
    shift = np.array([0.0, 0.0, scenario.background_shift, scenario.background_shift])
    return effects[None, :, None, None, None] + shift[None, :, None, None, None] + clone + batch + error


def clone_inference(y, scenario, design):
    """Exact balanced clone-mean OLS and equivalent balanced Satterthwaite inference."""
    n, _, c, b, t = y.shape
    clone_means = y.mean(axis=(3, 4))  # simulation, cell, clone
    cell_means = clone_means.mean(axis=2)
    estimate = cell_means @ CELL_CONTRAST
    residual = clone_means - cell_means[:, :, None]
    df = 4 * (c - 1)
    mse = np.sum(residual**2, axis=(1, 2)) / df
    # X is the 4-cell factorial design with c clones per cell; c'(X'X)^-1 c = 1/c.
    se = np.sqrt(mse / c)
    statistic = estimate / se
    p = 2 * stats.t.sf(np.abs(statistic), df)
    critical = stats.t.ppf(.975, df)
    lower, upper = estimate - critical * se, estimate + critical * se
    effect0 = cell_means[:, 1] - cell_means[:, 0]
    effect1 = cell_means[:, 3] - cell_means[:, 2]
    interaction = effect1 - effect0
    interaction_se = np.sqrt(4 * mse / c)
    interaction_p = 2 * stats.t.sf(np.abs(interaction / interaction_se), df)
    true = (scenario.effect_bg0 + scenario.effect_bg1) / 2
    return {
        "estimate": estimate,
        "se": se,
        "p": p,
        "lower": lower,
        "upper": upper,
        "covered": (lower <= true) & (true <= upper),
        "interaction_p": interaction_p,
        "sign_reversal": effect0 * effect1 < 0,
        "material_heterogeneity": np.abs(effect1 - effect0) >= abs(np.log(.8)),
        "df": np.full(n, df, dtype=float),
    }


def summarize_fast(values, requested, method, satterthwaite_equivalent):
    def rate(x):
        return float(np.mean(x))
    rejection = rate(values["p"] < .05)
    coverage = rate(values["covered"])
    return {
        "method": method,
        "requested_simulations": requested,
        "valid_fits": requested,
        "failed_or_nonconverged_fits": 0,
        "rejection_rate": rejection,
        "rejection_mcse": float(np.sqrt(rejection * (1 - rejection) / requested)),
        "coverage_95": coverage,
        "coverage_mcse": float(np.sqrt(coverage * (1 - coverage) / requested)),
        "power_interaction": rate(values["interaction_p"] < .05),
        "sign_reversal_rate": rate(values["sign_reversal"]),
        "material_heterogeneity_rate": rate(values["material_heterogeneity"]),
        "mean_estimate": float(np.mean(values["estimate"])),
        "mean_df": float(np.mean(values["df"])),
        "balanced_satterthwaite_equivalent": satterthwaite_equivalent,
    }


def array_to_frame(row, design):
    c, b, t = design["clones"], design["batches"], design["technical"]
    records = []
    for cell in range(4):
        background, genotype = divmod(cell, 2)
        for clone in range(c):
            clone_id = f"B{background}_G{genotype}_C{clone}"
            for batch in range(b):
                if design["shared_batch"]:
                    batch_id = f"B{background}_G{genotype}_SHARED_D{batch}"
                else:
                    batch_id = f"{clone_id}_D{batch}"
                for technical in range(t):
                    records.append((float(row[cell, clone, batch, technical]), background,
                                    genotype, clone_id, batch_id, technical))
    return pd.DataFrame(records, columns=["y", "background", "genotype", "clone_id",
                                          "batch_id", "technical"])


def fit_mixed(data, crossed):
    """The original normal-reference fit, plus convergence and boundary diagnostics."""
    if crossed:
        data = data.copy()
        data["all"] = "all"
        model = smf.mixedlm(
            "y ~ C(genotype) * C(background)", data, groups=data["all"], re_formula="0",
            vc_formula={"clone": "0 + C(clone_id)", "batch": "0 + C(batch_id)"},
        )
    else:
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
    se = float(np.sqrt(variance))
    p = float(2 * stats.norm.sf(abs(estimate / se)))
    lower = estimate - stats.norm.ppf(.975) * se
    upper = estimate + stats.norm.ppf(.975) * se
    interaction = float(result.params[interaction_name])
    interaction_se = float(np.sqrt(covariance[names.index(interaction_name), names.index(interaction_name)]))
    clone_variance = float(np.asarray(result.cov_re)[0, 0]) if not crossed else float(result.vcomp[0])
    batch_variance = float(np.asarray(result.vcomp)[0] if not crossed else result.vcomp[1])
    residual_variance = float(result.scale)
    return {
        "estimate": estimate,
        "se": se,
        "p": p,
        "lower": lower,
        "upper": upper,
        "interaction_p": float(2 * stats.norm.sf(abs(interaction / interaction_se))),
        "converged": bool(result.converged),
        "clone_variance": clone_variance,
        "batch_variance": batch_variance,
        "residual_variance": residual_variance,
        "variance_boundary": min(clone_variance, batch_variance, residual_variance) < 1e-8,
    }


def summarize_mixed(rows, failures, requested, scenario, crossed):
    if not rows:
        raise RuntimeError("All mixed-model fits failed")
    true = (scenario.effect_bg0 + scenario.effect_bg1) / 2
    p = np.array([r["p"] < .05 for r in rows])
    covered = np.array([r["lower"] <= true <= r["upper"] for r in rows])
    valid = len(rows)
    rejection = float(np.mean(p))
    coverage = float(np.mean(covered))
    return {
        "method": "crossed_reml_normal" if crossed else "nested_reml_normal",
        "requested_simulations": requested,
        "valid_fits": valid,
        "failed_or_nonconverged_fits": failures,
        "valid_fit_rate": valid / requested,
        "rejection_rate_valid_fits": rejection,
        "rejection_rate_all_requested_counting_failures_as_no_rejection": float(np.sum(p) / requested),
        "rejection_mcse_valid_fits": float(np.sqrt(rejection * (1 - rejection) / valid)),
        "coverage_95_valid_fits": coverage,
        "coverage_mcse_valid_fits": float(np.sqrt(coverage * (1 - coverage) / valid)),
        "power_interaction_valid_fits": float(np.mean([r["interaction_p"] < .05 for r in rows])),
        "variance_boundary_rate": float(np.mean([r["variance_boundary"] for r in rows])),
        "nonconverged_or_failed_rate": failures / requested,
        "mean_estimate": float(np.mean([r["estimate"] for r in rows])),
        "mean_clone_variance": float(np.mean([r["clone_variance"] for r in rows])),
        "mean_batch_variance": float(np.mean([r["batch_variance"] for r in rows])),
        "mean_residual_variance": float(np.mean([r["residual_variance"] for r in rows])),
    }


def run_mixed(rng, scenario, design, simulations):
    rows, failures = [], 0
    for _ in range(simulations):
        row = simulate_array(rng, scenario, design, 1)[0]
        data = array_to_frame(row, design)
        try:
            result = fit_mixed(data, design["shared_batch"])
            if not result["converged"]:
                failures += 1
            else:
                rows.append(result)
        except Exception:
            failures += 1
    return summarize_mixed(rows, failures, simulations, scenario, design["shared_batch"])


def clone_parametric_bootstrap(rng, scenario, design, outer, inner):
    """Parametric bootstrap of the studentized equal-weight contrast at clone-mean level."""
    y = simulate_array(rng, scenario, design, outer)
    observed = clone_inference(y, scenario, design)
    c = design["clones"]
    df = 4 * (c - 1)
    p_boot, covered_boot = [], []
    for i in range(outer):
        clone_means = y[i].mean(axis=(2, 3))
        cell = clone_means.mean(axis=1)
        effects = np.array([cell[1] - cell[0], cell[3] - cell[2]])
        average_effect = effects.mean()
        centered = effects - average_effect
        null_cell = np.empty(4)
        for background in range(2):
            pair = cell[2 * background:2 * background + 2]
            baseline = pair.mean()
            null_cell[2 * background] = baseline - centered[background] / 2
            null_cell[2 * background + 1] = baseline + centered[background] / 2
        mse = observed["se"][i] ** 2 * c
        simulated = null_cell[:, None, None] + rng.normal(0, np.sqrt(mse), (4, c, inner))
        simulated_cell = simulated.mean(axis=1)
        estimates = CELL_CONTRAST @ simulated_cell
        residuals = simulated - simulated_cell[:, None, :]
        boot_mse = np.sum(residuals**2, axis=(0, 1)) / df
        boot_se = np.sqrt(boot_mse / c)
        boot_t = estimates / boot_se
        extreme = np.abs(boot_t) >= abs(observed["estimate"][i] / observed["se"][i])
        p_boot.append((1 + np.sum(extreme)) / (inner + 1))
        q_low, q_high = np.quantile(boot_t, [.025, .975])
        lower = observed["estimate"][i] - q_high * observed["se"][i]
        upper = observed["estimate"][i] - q_low * observed["se"][i]
        true = (scenario.effect_bg0 + scenario.effect_bg1) / 2
        covered_boot.append(lower <= true <= upper)
    p_boot = np.asarray(p_boot)
    rejection = float(np.mean(p_boot < .05))
    coverage = float(np.mean(covered_boot))
    return {
        "method": "clone_level_studentized_parametric_bootstrap",
        "outer_simulations": outer,
        "inner_bootstrap_replicates": inner,
        "rejection_rate": rejection,
        "rejection_mcse": float(np.sqrt(rejection * (1 - rejection) / outer)),
        "coverage_95": coverage,
        "coverage_mcse": float(np.sqrt(coverage * (1 - coverage) / outer)),
        "scope_limit": "Balanced independent clone means; not a mixed-model bootstrap and not valid for shared batches",
    }


def self_test():
    scenario = scenario_named("null")
    design = DESIGNS["nested_c3"]
    y = simulate_array(np.random.default_rng(281), scenario, design, 1)
    fast = clone_inference(y, scenario, design)
    mixed = fit_mixed(array_to_frame(y[0], design), False)
    assert abs(fast["estimate"][0] - mixed["estimate"]) < 1e-8
    assert fast["df"][0] == 8
    original = POWER.fit_primary(POWER.simulate_experiment(np.random.default_rng(281), scenario, 3, 2, 2))
    assert np.isfinite(original["estimate"])


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--scenario", required=True)
    parser.add_argument("--design", choices=DESIGNS, required=True)
    parser.add_argument("--mixed-simulations", type=int, default=5000)
    parser.add_argument("--fast-simulations", type=int, default=10000)
    parser.add_argument("--bootstrap-outer", type=int, default=2000)
    parser.add_argument("--bootstrap-inner", type=int, default=499)
    parser.add_argument("--seed", type=int, default=281)
    parser.add_argument("--output-dir", type=Path, required=True)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
    scenario = scenario_named(args.scenario)
    design = DESIGNS[args.design]
    y = simulate_array(np.random.default_rng(args.seed + 100000), scenario, design, args.fast_simulations)
    fast = clone_inference(y, scenario, design)
    shared = design["shared_batch"]
    result = {
        "status": "exploratory_statistical_calibration_no_prereg_change",
        "scenario": asdict(scenario),
        "design": {"name": args.design, **design},
        "seed": args.seed,
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__,
        },
        "mixed_normal": run_mixed(np.random.default_rng(args.seed), scenario, design, args.mixed_simulations),
        "clone_t": summarize_fast(
            fast, args.fast_simulations,
            "clone_mean_ols_t" if not shared else "naive_clone_mean_ols_t_shared_batch_invalid",
            satterthwaite_equivalent=not shared,
        ),
        "parametric_bootstrap": None,
        "interpretation_limit": (
            "Simulation results under specified normal variance components; not empirical power, "
            "not biological evidence, and not a protocol amendment."
        ),
    }
    if not shared and args.bootstrap_outer > 0:
        result["parametric_bootstrap"] = clone_parametric_bootstrap(
            np.random.default_rng(args.seed + 200000), scenario, design,
            args.bootstrap_outer, args.bootstrap_inner,
        )
    args.output_dir.mkdir(parents=True, exist_ok=True)
    output = args.output_dir / f"{args.scenario}_{args.design}.json"
    output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))
    print(f"Wrote {output}")


if __name__ == "__main__":
    main()
