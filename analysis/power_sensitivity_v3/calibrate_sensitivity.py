#!/usr/bin/env python3
"""Exploratory effect/variance grid for H1/H2 and paired-split H3.

This package does not modify PREREG v1.2, activate the proposed statistical
addendum, estimate laboratory variances, or authorize a clone-number change.
"""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import scipy
from scipy import stats

ROOT = Path(__file__).resolve().parent
CELL_CONTRAST = np.array([-0.5, 0.5, -0.5, 0.5])  # B0G0, B0G1, B1G0, B1G1
EFFECTS = {"null": 0.0, "reduction_20": 0.20, "reduction_35": 0.35, "reduction_50": 0.50}
SD_GRID = [0.10, 0.15, 0.20, 0.25]
DESIGNS = {"c3": {"clones": 3, "df": 8}, "c4": {"clones": 4, "df": 12}}
BATCHES = 2
TECHNICAL = 2
TECHNICAL_SD = 0.05
SIMULATIONS = 20000
BASE_SEED = 18281


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def factorial_t_inference(clone_values, true_effect, clones, df):
    """Balanced four-cell factorial OLS on independent clone-level values."""
    cell_means = clone_values.mean(axis=2)
    estimate = cell_means @ CELL_CONTRAST
    residual = clone_values - cell_means[:, :, None]
    mse = np.sum(residual**2, axis=(1, 2)) / df
    se = np.sqrt(mse / clones)
    statistic = estimate / se
    p = 2 * stats.t.sf(np.abs(statistic), df)
    critical = stats.t.ppf(.975, df)
    lower, upper = estimate - critical * se, estimate + critical * se
    return {
        "estimate": estimate,
        "rejected": p < .05,
        "covered": (lower <= true_effect) & (true_effect <= upper),
    }


def theoretical_power(effect, clone_variance, clones, df):
    """Two-sided noncentral-t power for the balanced clone-level contrast."""
    critical = stats.t.ppf(.975, df)
    ncp = abs(effect * np.sqrt(clones / clone_variance))
    upper_tail = stats.nct.sf(critical, df, ncp)
    opposite_tail = stats.nct.cdf(-critical, df, ncp)
    # SciPy can return NaN for an extraordinarily remote opposite tail. When
    # the upper-tail calculation is finite and ncp exceeds the critical value,
    # that undefined opposite tail is numerically negligible and set to zero.
    if not np.isfinite(opposite_tail) and np.isfinite(upper_tail) and ncp > critical:
        opposite_tail = 0.0
    assert np.isfinite(upper_tail) and np.isfinite(opposite_tail)
    return float(upper_tail + opposite_tail)


def summarize(values, effect, clone_variance, clones, df, requested):
    rejection = float(np.mean(values["rejected"]))
    coverage = float(np.mean(values["covered"]))
    return {
        "rejection_rate": rejection,
        "rejection_mcse": float(np.sqrt(rejection * (1 - rejection) / requested)),
        "coverage_95": coverage,
        "coverage_mcse": float(np.sqrt(coverage * (1 - coverage) / requested)),
        "mean_estimate": float(np.mean(values["estimate"])),
        "theoretical_power": theoretical_power(effect, clone_variance, clones, df),
    }


def h1h2_clone_variance(sd):
    return sd**2 + sd**2 / BATCHES + TECHNICAL_SD**2 / (BATCHES * TECHNICAL)


def h3_clone_difference_variance(response_sd):
    """Variance of a clone's mean 3-Hz-minus-1-Hz response.

    Clone and differentiation-batch intercepts cancel within each paired batch.
    Independent clone-by-condition and batch-by-condition response components do
    not cancel and are therefore included explicitly.
    """
    return (
        2 * response_sd**2
        + 2 * response_sd**2 / BATCHES
        + 2 * TECHNICAL_SD**2 / (BATCHES * TECHNICAL)
    )


def seed_for(analysis, clones, effect_name, sd):
    effect_index = list(EFFECTS).index(effect_name)
    return [BASE_SEED, int(analysis == "h3_paired"), clones, effect_index, round(sd * 100)]


def run_one(analysis, design_name, effect_name, sd):
    design = DESIGNS[design_name]
    clones, df = design["clones"], design["df"]
    reduction = EFFECTS[effect_name]
    true_effect = -np.log1p(-reduction) if reduction else 0.0
    if analysis == "h1h2_nested":
        clone_variance = h1h2_clone_variance(sd)
    else:
        clone_variance = h3_clone_difference_variance(sd)
    cell_effects = np.array([0.0, true_effect, 0.0, true_effect])
    rng = np.random.default_rng(seed_for(analysis, clones, effect_name, sd))
    clone_values = cell_effects[None, :, None] + rng.normal(
        0, np.sqrt(clone_variance), (SIMULATIONS, 4, clones)
    )
    values = factorial_t_inference(clone_values, true_effect, clones, df)
    result = {
        "analysis": analysis,
        "design": design_name,
        "clones_per_cell": clones,
        "df": df,
        "effect": effect_name,
        "reduction": reduction,
        "true_log_effect": true_effect,
        "sd_grid_value": sd,
        "technical_sd": TECHNICAL_SD,
        "batches_per_clone": BATCHES,
        "technical_per_batch_or_condition": TECHNICAL,
        "clone_level_variance": clone_variance,
        "simulations": SIMULATIONS,
        "seed_sequence": seed_for(analysis, clones, effect_name, sd),
        **summarize(values, true_effect, clone_variance, clones, df, SIMULATIONS),
    }
    if analysis == "h3_paired":
        result["response_sd_per_condition"] = sd
        result["contrast"] = "equal-weight genotype difference in paired 3-Hz-minus-1-Hz responses"
        result["intercept_rule"] = "clone and batch intercepts cancel; response heterogeneity remains"
    else:
        result["clone_sd"] = sd
        result["batch_sd"] = sd
        result["contrast"] = "equal-weight background-specific INS/INS versus DEL/DEL effect"
    return result


def write_csv(path, rows):
    fields = [
        "analysis", "design", "clones_per_cell", "df", "effect", "reduction",
        "true_log_effect", "sd_grid_value", "clone_level_variance", "simulations",
        "rejection_rate", "rejection_mcse", "coverage_95", "coverage_mcse",
        "mean_estimate", "theoretical_power", "seed_sequence",
    ]
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, extrasaction="ignore", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def validate(rows):
    assert len(rows) == 64
    assert len({(r["analysis"], r["design"], r["effect"], r["sd_grid_value"]) for r in rows}) == 64
    for analysis in ["h1h2_nested", "h3_paired"]:
        subset = [r for r in rows if r["analysis"] == analysis]
        null = [r for r in subset if r["effect"] == "null"]
        assert len(null) == 8
        assert all(.04 <= r["rejection_rate"] <= .06 for r in null)
        assert all(.94 <= r["coverage_95"] <= .96 for r in subset)
        for design in DESIGNS:
            for sd in SD_GRID:
                ordered = sorted(
                    (r for r in subset if r["design"] == design and r["sd_grid_value"] == sd),
                    key=lambda r: r["reduction"],
                )
                assert [r["effect"] for r in ordered] == list(EFFECTS)
                theoretical = [r["theoretical_power"] for r in ordered]
                assert all(b >= a for a, b in zip(theoretical, theoretical[1:]))
                for a, b in zip(ordered, ordered[1:]):
                    tolerance = 4 * np.hypot(a["rejection_mcse"], b["rejection_mcse"]) + .001
                    assert b["rejection_rate"] + tolerance >= a["rejection_rate"]
        for effect_name in EFFECTS:
            for sd in SD_GRID:
                pair = sorted(
                    (r for r in subset if r["effect"] == effect_name and r["sd_grid_value"] == sd),
                    key=lambda r: r["clones_per_cell"],
                )
                assert pair[1]["theoretical_power"] >= pair[0]["theoretical_power"]
                tolerance = 4 * np.hypot(pair[0]["rejection_mcse"], pair[1]["rejection_mcse"]) + .001
                assert pair[1]["rejection_rate"] + tolerance >= pair[0]["rejection_rate"]
        for effect_name in EFFECTS:
            for design in DESIGNS:
                ordered = sorted(
                    (r for r in subset if r["effect"] == effect_name and r["design"] == design),
                    key=lambda r: r["sd_grid_value"],
                )
                theoretical = [r["theoretical_power"] for r in ordered]
                assert all(b <= a for a, b in zip(theoretical, theoretical[1:]))
                for a, b in zip(ordered, ordered[1:]):
                    tolerance = 4 * np.hypot(a["rejection_mcse"], b["rejection_mcse"]) + .001
                    assert b["rejection_rate"] <= a["rejection_rate"] + tolerance
        for r in subset:
            tolerance = 4 * r["rejection_mcse"] + .003
            assert abs(r["rejection_rate"] - r["theoretical_power"]) <= tolerance


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, default=ROOT)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    rows = [
        run_one(analysis, design, effect, sd)
        for analysis in ["h1h2_nested", "h3_paired"]
        for design in DESIGNS
        for effect in EFFECTS
        for sd in SD_GRID
    ]
    validate(rows)
    h1_path = args.output_dir / "h1h2_sensitivity.csv"
    h3_path = args.output_dir / "h3_paired_sensitivity.csv"
    write_csv(h1_path, [r for r in rows if r["analysis"] == "h1h2_nested"])
    write_csv(h3_path, [r for r in rows if r["analysis"] == "h3_paired"])
    provenance = {
        "status": "exploratory_statistical_sensitivity_no_prereg_change",
        "run_date": "2026-12-18",
        "scenario_count": len(rows),
        "simulations_per_scenario": SIMULATIONS,
        "environment": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "scipy": scipy.__version__,
        },
        "config": {
            "effects": EFFECTS,
            "sd_grid": SD_GRID,
            "designs": DESIGNS,
            "batches": BATCHES,
            "technical": TECHNICAL,
            "technical_sd": TECHNICAL_SD,
            "base_seed": BASE_SEED,
        },
        "interpretation_limit": (
            "Normal-component planning simulations only; not empirical variances, biological results, "
            "final-layout calibration, or authorization to change the registered design."
        ),
        "code_sha256": sha256(Path(__file__)),
        "output_sha256": {
            "h1h2_sensitivity.csv": sha256(h1_path),
            "h3_paired_sensitivity.csv": sha256(h3_path),
        },
        "validation": (
            "64 scenarios passed null/coverage, monotonicity, noncentral-t agreement, and uniqueness checks; "
            "H3 pairing cancels intercepts but retains response heterogeneity."
        ),
    }
    (args.output_dir / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"PASS: {len(rows)} scenarios; {SIMULATIONS} simulations per scenario")
    print(f"Wrote {h1_path}")
    print(f"Wrote {h3_path}")


if __name__ == "__main__":
    main()
