#!/usr/bin/env python3
"""Validate and aggregate completed power-calibration outputs."""
import csv
import hashlib
import importlib.util
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
EXPECTED = {
    "null_nested_c3",
    "homogeneous_20_percent_reduction_nested_c3",
    "moderate_heterogeneity_30_and_10_nested_c3",
    "strong_heterogeneity_40_and_0_nested_c3",
    "sign_reversal_30_reduction_10_increase_nested_c3",
    "null_nested_c4",
    "homogeneous_20_percent_reduction_nested_c4",
    "null_shared_c3",
    "homogeneous_20_percent_reduction_shared_c3",
}


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    spec = importlib.util.spec_from_file_location("calibrate_power", ROOT / "calibrate_power.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    module.self_test()

    files = {p.stem: p for p in (ROOT / "results").glob("*.json")}
    assert set(files) == EXPECTED, (set(files), EXPECTED)
    data = {key: json.loads(path.read_text()) for key, path in files.items()}
    for key, result in data.items():
        assert result["status"] == "exploratory_statistical_calibration_no_prereg_change"
        assert result["clone_t"]["requested_simulations"] == 10000
        mixed = result["mixed_normal"]
        assert mixed["valid_fits"] / mixed["requested_simulations"] >= .99
        if result["design"]["name"].startswith("nested"):
            boot = result["parametric_bootstrap"]
            assert boot["outer_simulations"] == 2000 and boot["inner_bootstrap_replicates"] == 499
        else:
            assert result["parametric_bootstrap"] is None

    for key in ["null_nested_c3", "null_nested_c4"]:
        clone = data[key]["clone_t"]
        assert .044 <= clone["rejection_rate"] <= .056
        assert .94 <= clone["coverage_95"] <= .96
        assert data[key]["mixed_normal"]["rejection_rate_valid_fits"] > .065
    shared = data["null_shared_c3"]["clone_t"]
    assert shared["rejection_rate"] > .10 and shared["coverage_95"] < .90
    assert not shared["balanced_satterthwaite_equivalent"]
    assert data["null_nested_c3"]["clone_t"]["mean_df"] == 8
    assert data["null_nested_c4"]["clone_t"]["mean_df"] == 12

    fields = [
        "scenario", "design", "mixed_requested", "mixed_valid", "mixed_rejection",
        "mixed_coverage", "mixed_interaction", "mixed_boundary", "clone_n",
        "clone_rejection", "clone_rejection_mcse", "clone_coverage", "clone_coverage_mcse",
        "clone_interaction", "clone_sign_reversal", "clone_material_heterogeneity",
        "bootstrap_outer", "bootstrap_inner", "bootstrap_rejection", "bootstrap_coverage",
    ]
    with open(ROOT / "calibration_summary.csv", "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for key in sorted(data):
            result = data[key]
            mixed, clone, boot = result["mixed_normal"], result["clone_t"], result["parametric_bootstrap"]
            writer.writerow({
                "scenario": result["scenario"]["name"],
                "design": result["design"]["name"],
                "mixed_requested": mixed["requested_simulations"],
                "mixed_valid": mixed["valid_fits"],
                "mixed_rejection": mixed["rejection_rate_valid_fits"],
                "mixed_coverage": mixed["coverage_95_valid_fits"],
                "mixed_interaction": mixed["power_interaction_valid_fits"],
                "mixed_boundary": mixed["variance_boundary_rate"],
                "clone_n": clone["requested_simulations"],
                "clone_rejection": clone["rejection_rate"],
                "clone_rejection_mcse": clone["rejection_mcse"],
                "clone_coverage": clone["coverage_95"],
                "clone_coverage_mcse": clone["coverage_mcse"],
                "clone_interaction": clone["power_interaction"],
                "clone_sign_reversal": clone["sign_reversal_rate"],
                "clone_material_heterogeneity": clone["material_heterogeneity_rate"],
                "bootstrap_outer": boot["outer_simulations"] if boot else "",
                "bootstrap_inner": boot["inner_bootstrap_replicates"] if boot else "",
                "bootstrap_rejection": boot["rejection_rate"] if boot else "",
                "bootstrap_coverage": boot["coverage_95"] if boot else "",
            })
    provenance = {
        "status": "exploratory_statistical_calibration_no_prereg_change",
        "result_files": {f"results/{key}.json": sha256(path) for key, path in sorted(files.items())},
        "code_sha256": {
            "calibrate_power.py": sha256(ROOT / "calibrate_power.py"),
            "validate_and_summarize.py": sha256(Path(__file__)),
        },
        "summary_sha256": sha256(ROOT / "calibration_summary.csv"),
        "validation": "All numerical and design assertions passed; self_test confirms mixed/clone point-estimate identity and df=8.",
    }
    (ROOT / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print("PASS: 9 scenarios, simulation counts, calibration, shared-batch warning, checksums, and self-test")
    print(f"Wrote {ROOT / 'calibration_summary.csv'}")
    print(f"Wrote {ROOT / 'provenance.json'}")


if __name__ == "__main__":
    main()
