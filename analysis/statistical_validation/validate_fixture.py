#!/usr/bin/env python3
"""Summarise the executed R fixture without upgrading it to final calibration."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/statistical_validation"


def main():
    r = json.loads((OUT / "lmerTest_validation.json").read_text())
    normal = json.loads((ROOT / "analysis/power_calibration_v2/validation_fixture_statsmodels_normal.json").read_text())
    t_squared = (normal["estimate"] / normal["se"]) ** 2
    f = r["kenward_roger"]["F value"]
    assert abs(t_squared - f) / f < 1e-3
    assert abs(r["kenward_roger"]["DenDF"] - 8) < 1e-6
    summary = {
        "status": "single_fixture_R_implementation_check_completed_not_final_layout_calibration",
        "fixture_rows": r["fixture_rows"], "clones": r["clones"], "batches": r["batches"],
        "normal_reference_estimate": normal["estimate"], "normal_reference_se": normal["se"],
        "normal_reference_t_squared": t_squared,
        "satterthwaite_denominator_df": r["satterthwaite"]["DenDF"],
        "satterthwaite_p": r["satterthwaite"]["Pr(>F)"],
        "kenward_roger_denominator_df": r["kenward_roger"]["DenDF"],
        "kenward_roger_p": r["kenward_roger"]["Pr(>F)"],
        "F_matches_normal_t_squared_within_0_1_percent": True,
        "relative_F_difference": abs(t_squared - f) / f,
        "interpretation": "The R fit agrees with the fixture's point estimate and standard error through F approximately equal to t^2 (relative difference below 0.1 percent) and returns approximately eight denominator df. This validates the implementation on one balanced fixture only.",
        "still_required": ["additional fixtures and boundary cases", "actual host batch layout", "blinded variances", "final-layout simulation calibration", "prospective PI and biostatistician approval"],
        "input_sha256": hashlib.sha256((ROOT / "analysis/power_calibration_v2/validation_fixture.csv").read_bytes()).hexdigest(),
        "r_output_sha256": hashlib.sha256((OUT / "lmerTest_validation.json").read_bytes()).hexdigest(),
    }
    (OUT / "validation_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    text = f"""# Executed R small-sample validation

**Status:** single balanced fixture completed; final-layout calibration remains pending.

The committed 48-row fixture (12 clones, 24 batches) was fitted in R with `lmerTest` and `pbkrtest`. The equal-weight contrast gave Satterthwaite denominator df **{summary['satterthwaite_denominator_df']:.6f}**, p = **{summary['satterthwaite_p']:.6f}**, and Kenward–Roger denominator df **{summary['kenward_roger_denominator_df']:.6f}**, p = **{summary['kenward_roger_p']:.6f}**. Both F statistics were **{f:.6f}**.

The normal-reference Python fixture gives estimate **{normal['estimate']:.6f}** and SE **{normal['se']:.6f}**; its squared t statistic is **{t_squared:.6f}**, within **{100 * summary['relative_F_difference']:.4f}%** of the R F statistic. This is an implementation cross-check, not evidence that KR has been calibrated for the eventual host layout.

Reproduce with:

```bash
Rscript analysis/power_calibration_v2/run_lmerTest_validation.R \\
  analysis/power_calibration_v2/validation_fixture.csv \\
  analysis/statistical_validation/lmerTest_validation.json
python3 -m analysis.statistical_validation.validate_fixture
```

Additional fixtures, boundary cases, blinded variances and the actual clone/batch layout remain necessary before prospective activation.
"""
    (OUT / "README.md").write_text(text)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
