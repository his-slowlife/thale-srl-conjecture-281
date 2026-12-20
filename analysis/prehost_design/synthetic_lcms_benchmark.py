#!/usr/bin/env python3
"""Synthetic intact-proteoform spectra for pipeline testing, not instrument evidence."""
import csv
import json
from pathlib import Path

import numpy as np
from pyteomics import mass
from scipy.optimize import nnls
from scipy.stats import binom

from analysis.derive_srl_products import read_fasta

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/lcms"
PROTON = mass.nist_mass["H+"][0][0]


def envelope(sequence, charge):
    # A transparent carbon-13-only approximation is stable for intact proteins;
    # exact factorial enumeration overflows for these large compositions.
    carbon = mass.Composition(sequence=sequence)["C[12]"]
    neutral = mass.calculate_mass(sequence=sequence)
    mean = carbon * .0107
    upper = int(mean + 8 * np.sqrt(mean) + 5)
    ks = np.arange(upper + 1)
    probabilities = binom.pmf(ks, carbon, .0107)
    keep = probabilities > 1e-5
    ks, probabilities = ks[keep], probabilities[keep]
    probabilities = probabilities / probabilities.sum()
    neutron = mass.nist_mass["C"][13][0] - mass.nist_mass["C"][12][0]
    return [((neutral + k * neutron + charge * PROTON) / charge, float(p))
            for k, p in zip(ks, probabilities)]


def profile(grid, envelope_data, resolution):
    signal = np.zeros_like(grid)
    for mz, intensity in envelope_data:
        fwhm = mz / resolution
        sigma = fwhm / 2.354820045
        lo, hi = np.searchsorted(grid, [mz - 5 * sigma, mz + 5 * sigma])
        if hi > lo:
            signal[lo:hi] += intensity * np.exp(-.5 * ((grid[lo:hi] - mz) / sigma) ** 2)
    area = np.trapezoid(signal, grid)
    assert area > 0
    return signal / area


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    sequences = {name: read_fasta(ROOT / f"reference/derived/{name}.fasta")[0][1]
                 for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473")}
    charges = {"SRL_932": 30, "SRL_857": 30, "SRL_486": 20, "SRL_473": 20}
    names = list(sequences)
    envelopes = {name: envelope(sequences[name], charges[name]) for name in names}
    mass_rows = [{"product": name, "residues": len(sequences[name]),
                  "average_neutral_mass_Da": round(mass.calculate_mass(sequence=sequences[name], average=True), 4),
                  "monoisotopic_neutral_mass_Da": round(mass.calculate_mass(sequence=sequences[name]), 4),
                  "simulated_charge": charges[name], "isotope_peaks_above_threshold": len(envelopes[name])}
                 for name in names]
    with (OUT / "theoretical_masses.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(mass_rows[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(mass_rows)

    grid = np.arange(1450., 3600., .005)
    ratios = {"1:1": [1., 1., .2, .2], "1:4": [1., 4., .2, .2], "4:1": [4., 1., .2, .2]}
    rng = np.random.default_rng(28120261220)
    rows = []
    example = None
    for resolution in (10000, 30000, 60000, 120000, 240000):
        basis = np.column_stack([profile(grid, envelopes[name], resolution) for name in names])
        for ratio, weights in ratios.items():
            expected = np.asarray(weights) / sum(weights)
            noiseless = basis @ expected
            for replicate in range(5):
                observed = noiseless + rng.normal(0, .003 * noiseless.max(), len(grid))
                observed = np.clip(observed, 0, None)
                fitted, _ = nnls(basis, observed)
                fitted_pair = fitted[:2]
                estimated = fitted_pair[1] / fitted_pair.sum() if fitted_pair.sum() else np.nan
                nominal = weights[1] / sum(weights[:2])
                rows.append({"resolution_FWHM": resolution, "mixture": ratio, "replicate": replicate + 1,
                             "noise_sd_relative": .003, "nominal_857_fraction": round(nominal, 6),
                             "fitted_857_fraction": round(float(estimated), 6),
                             "error": round(float(estimated - nominal), 6),
                             "interference_486_coefficient": round(float(fitted[2]), 6),
                             "interference_473_coefficient": round(float(fitted[3]), 6)})
                if resolution == 60000 and ratio == "1:1" and replicate == 0:
                    example = (grid, observed, basis, fitted)
    with (OUT / "synthetic_recovery_benchmark.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)

    if example:
        grid, observed, basis, fitted = example
        keep = (grid > 2800) & (grid < 3500)
        with (OUT / "example_synthetic_spectrum.csv").open("w", newline="") as handle:
            writer = csv.writer(handle, lineterminator="\n")
            writer.writerow(["mz", "observed_relative_intensity"])
            writer.writerows(zip(np.round(grid[keep][::20], 5), np.round(observed[keep][::20], 8)))

    summary_rows = []
    for resolution in sorted({r["resolution_FWHM"] for r in rows}):
        selected = [r for r in rows if r["resolution_FWHM"] == resolution]
        summary_rows.append({"resolution_FWHM": resolution, "n_synthetic_runs": len(selected),
                             "max_absolute_fraction_error": round(max(abs(r["error"]) for r in selected), 6),
                             "rmse_fraction": round(float(np.sqrt(np.mean([r["error"] ** 2 for r in selected]))), 6)})
    summary = {"status": "synthetic_pipeline_benchmark_not_instrument_validation",
               "n_runs": len(rows), "resolution_summary": summary_rows,
               "model": "Sequence-derived carbon-13-only approximate isotope envelopes, Gaussian peaks, four products, fixed charge states and additive noise.",
               "fixed_charge_states": charges,
               "not_modelled": ["real chromatography", "ion suppression", "glycan occupancy", "adducts", "instrument transmission", "native abundance"],
               "matched_model_limit": "The forward generator and NNLS fitting basis are identical: this is an inverse-crime-prone implementation check, not robustness evidence.",
               "robustness_companion": "lcms_robustness_summary.json contains separate model-mismatch and null-mixture stress tests.",
               "interpretation_limit": "Recovery in synthetic data tests the fitting code under its own assumptions. It does not establish real LC-MS feasibility or resolution requirements."}
    (OUT / "lcms_benchmark_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
