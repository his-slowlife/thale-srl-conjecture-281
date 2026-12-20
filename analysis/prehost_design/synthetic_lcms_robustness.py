#!/usr/bin/env python3
"""Model-mismatch robustness benchmark; not an instrument feasibility study."""
import csv
import json
from pathlib import Path

import numpy as np
from pyteomics import mass
from scipy.optimize import nnls
from scipy.stats import binom

from analysis.derive_srl_products import read_fasta
from analysis.prehost_design.synthetic_lcms_benchmark import envelope, profile, PROTON

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/lcms"


def envelope_c_n(sequence, charge):
    """Independent forward model with C-13 and N-15 approximate isotopes."""
    composition = mass.Composition(sequence=sequence)
    carbon = composition["C[12]"]
    nitrogen = composition["N[14]"]
    neutral = mass.calculate_mass(sequence=sequence)
    kc = np.arange(max(0, int(carbon * .0107 - 6 * np.sqrt(carbon * .0107))),
                   int(carbon * .0107 + 8 * np.sqrt(carbon * .0107) + 8))
    kn = np.arange(0, int(nitrogen * .00364 + 7 * np.sqrt(nitrogen * .00364) + 6))
    pc = binom.pmf(kc, carbon, .0107)
    pn = binom.pmf(kn, nitrogen, .00364)
    dc = mass.nist_mass["C"][13][0] - mass.nist_mass["C"][12][0]
    dn = mass.nist_mass["N"][15][0] - mass.nist_mass["N"][14][0]
    peaks = {}
    for c, p_c in zip(kc, pc):
        for n, p_n in zip(kn, pn):
            probability = float(p_c * p_n)
            if probability < 1e-7:
                continue
            mz = (neutral + c * dc + n * dn + charge * PROTON) / charge
            key = round(float(mz), 8)
            peaks[key] = peaks.get(key, 0.) + probability
    total = sum(peaks.values())
    return [(mz, p / total) for mz, p in sorted(peaks.items())]


def modify_envelope(peaks, charge, neutral_shift=0., drift_ppm=0.):
    return [((mz * charge + neutral_shift) / charge * (1 + drift_ppm * 1e-6), p)
            for mz, p in peaks]


def main():
    names = ["SRL_932", "SRL_857", "SRL_486", "SRL_473"]
    sequences = {name: read_fasta(ROOT / f"reference/derived/{name}.fasta")[0][1] for name in names}
    charges = {"SRL_932": 30, "SRL_857": 30, "SRL_486": 20, "SRL_473": 20}
    grid = np.arange(1450., 3600., .01)
    resolution = 60000
    fit_basis = np.column_stack([profile(grid, envelope(sequences[n], charges[n]), resolution) for n in names])

    cn_envelopes = {n: envelope_c_n(sequences[n], charges[n]) for n in names}
    charge_profiles = {}
    for n in names:
        z = charges[n]
        components = []
        for delta_z, weight in ((-1, .2), (0, .5), (1, .3)):
            components.append(weight * profile(grid, envelope(sequences[n], z + delta_z), resolution))
        charge_profiles[n] = sum(components)
    modified_profiles = {}
    combined_profiles = {}
    for n in names:
        z = charges[n]
        unmodified = cn_envelopes[n]
        glyco = modify_envelope(unmodified, z, neutral_shift=162.0528, drift_ppm=8)
        sodium = modify_envelope(unmodified, z, neutral_shift=21.9819, drift_ppm=-5)
        modified_profiles[n] = (.65 * profile(grid, unmodified, resolution)
                                + .25 * profile(grid, glyco, resolution)
                                + .10 * profile(grid, sodium, resolution))
        combined_profiles[n] = (.45 * charge_profiles[n] + .55 * modified_profiles[n])

    scenarios = {
        "matched_model": {"profiles": {n: fit_basis[:, i] for i, n in enumerate(names)}, "response": [1, 1, 1, 1]},
        "unequal_response": {"profiles": {n: fit_basis[:, i] for i, n in enumerate(names)}, "response": [1, .65, 1.3, .8]},
        "C_N_forward_vs_C_fit": {"profiles": {n: profile(grid, cn_envelopes[n], resolution) for n in names}, "response": [1, 1, 1, 1]},
        "charge_state_mismatch": {"profiles": charge_profiles, "response": [1, 1, 1, 1]},
        "glycoform_adduct_drift": {"profiles": modified_profiles, "response": [1, 1, 1, 1]},
        "carryover_suppression_coelution": {"profiles": {n: fit_basis[:, i] for i, n in enumerate(names)}, "response": [.55, .35, .8, .5], "carryover": True},
        "combined_mismatch": {"profiles": combined_profiles, "response": [1, .65, 1.3, .8], "carryover": True},
    }
    mixtures = {"1:1": [1., 1., .2, .2], "1:4": [1., 4., .2, .2], "4:1": [4., 1., .2, .2],
                "null_857_absent": [1., 0., .2, .2], "null_486_473_only": [0., 0., 1., 1.],
                "blank": [0., 0., 0., 0.]}
    rng = np.random.default_rng(28120261221)
    rows = []
    for scenario, config in scenarios.items():
        forward_basis = np.column_stack([config["profiles"][n] for n in names])
        response = np.asarray(config["response"])
        reference_weights = np.asarray(mixtures["1:1"])
        reference_observed = forward_basis @ (reference_weights * response)
        if config.get("carryover"):
            reference_observed = reference_observed + .08 * fit_basis[:, 0]
            reference_observed += .04 * reference_observed.max() * np.exp(-.5 * ((grid - 3365.) / .035) ** 2)
        reference_fit, _ = nnls(fit_basis, reference_observed)
        reference_pair_signal = reference_fit[:2].sum()
        for mixture, weights in mixtures.items():
            weights = np.asarray(weights)
            nominal = weights[1] / weights[:2].sum() if weights[:2].sum() else np.nan
            noiseless = forward_basis @ (weights * response)
            if config.get("carryover"):
                noiseless = noiseless + .08 * fit_basis[:, 0]
                # Fixed coeluting interference outside the fitting basis.
                noiseless += .04 * noiseless.max() * np.exp(-.5 * ((grid - 3365.) / .035) ** 2)
            for replicate in range(3):
                scale = max(noiseless.max(), 1e-12)
                noise = rng.normal(0, .003 * scale, len(grid))
                baseline = .001 * scale * (1 + np.sin(np.arange(len(grid)) / 7000.))
                observed = np.clip(noiseless + baseline + noise, 0, None)
                fitted, _ = nnls(fit_basis, observed)
                pair_sum = fitted[:2].sum()
                estimated = fitted[1] / pair_sum if pair_sum else np.nan
                total_fitted = fitted.sum()
                pair_signal_fraction = pair_sum / total_fitted if total_fitted else 0.
                pair_signal_relative = pair_sum / reference_pair_signal if reference_pair_signal else 0.
                is_null = not weights[:2].sum()
                false_identification = bool(is_null and pair_signal_fraction > .05 and pair_signal_relative > .05)
                rows.append({"scenario": scenario, "mixture": mixture, "replicate": replicate + 1,
                             "nominal_857_fraction": "" if np.isnan(nominal) else round(float(nominal), 6),
                             "fitted_857_fraction": "" if np.isnan(estimated) else round(float(estimated), 6),
                             "error": "" if np.isnan(nominal) or np.isnan(estimated) else round(float(estimated - nominal), 6),
                             "fitted_pair_signal_fraction": round(float(pair_signal_fraction), 6),
                             "fitted_pair_signal_relative_to_1to1": round(float(pair_signal_relative), 6),
                             "null_pair_false_identification_at_0.05": false_identification,
                             "fit_status": "synthetic_model_mismatch_not_observed_instrument_data"})
    with (OUT / "synthetic_robustness_benchmark.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)

    summary_rows = []
    for scenario in scenarios:
        selected = [r for r in rows if r["scenario"] == scenario]
        errors = [abs(float(r["error"])) for r in selected if r["error"] != ""]
        null = [r for r in selected if r["mixture"] == "null_486_473_only"]
        blank = [r for r in selected if r["mixture"] == "blank"]
        summary_rows.append({"scenario": scenario, "n_runs": len(selected),
                             "max_absolute_fraction_error_nonblank": round(max(errors), 6),
                             "rmse_fraction_nonblank": round(float(np.sqrt(np.mean(np.asarray(errors) ** 2))), 6),
                             "null_486_473_only_max_pair_signal_relative_to_1to1": round(max(float(r["fitted_pair_signal_relative_to_1to1"]) for r in null), 6),
                             "null_486_473_only_false_identification_rate": round(float(np.mean([r["null_pair_false_identification_at_0.05"] for r in null])), 6),
                             "blank_max_pair_signal_relative_to_1to1": round(max(float(r["fitted_pair_signal_relative_to_1to1"]) for r in blank), 6),
                             "blank_false_identification_rate": round(float(np.mean([r["null_pair_false_identification_at_0.05"] for r in blank])), 6)})
    summary = {"status": "synthetic_robustness_model_mismatch_benchmark_not_instrument_validation",
               "n_runs": len(rows), "nominal_resolution_FWHM": resolution,
               "forward_fitting_mismatch": "C-13+N-15 forward isotopes versus C-13-only fit; charge distributions versus fixed charge; glycoform/adduct/drift; response suppression; carryover and coelution.",
               "null_operational_rule": "For synthetic benchmark only, false identification in 486/473-only or blank mixtures requires pair fraction >0.05 and absolute fitted pair signal >5% of the scenario-specific 1:1 reference. This is not a laboratory LoD threshold.",
               "scenario_summary": summary_rows,
               "not_modelled": ["real chromatography", "measured glycan structures", "instrument-specific transmission", "donor matrix", "actual ion statistics", "native abundance"],
               "interpretation_limit": "These stress tests show sensitivity to specified model mismatches. They do not determine sufficient mass resolution, LoQ or instrument feasibility."}
    (OUT / "lcms_robustness_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
