# Executed R small-sample validation

**Status:** single balanced fixture completed; final-layout calibration remains pending.

The committed 48-row fixture (12 clones, 24 batches) was fitted in R with `lmerTest` and `pbkrtest`. The equal-weight contrast gave Satterthwaite denominator df **7.999921**, p = **0.103469**, and Kenward–Roger denominator df **8.000000**, p = **0.103469**. Both F statistics were **3.375768**.

The normal-reference Python fixture gives estimate **0.130882** and SE **0.071236**; its squared t statistic is **3.375707**, within **0.0018%** of the R F statistic. This is an implementation cross-check, not evidence that KR has been calibrated for the eventual host layout.

Reproduce with:

```bash
Rscript analysis/power_calibration_v2/run_lmerTest_validation.R \
  analysis/power_calibration_v2/validation_fixture.csv \
  analysis/statistical_validation/lmerTest_validation.json
python3 -m analysis.statistical_validation.validate_fixture
```

Additional fixtures, boundary cases, blinded variances and the actual clone/batch layout remain necessary before prospective activation.
