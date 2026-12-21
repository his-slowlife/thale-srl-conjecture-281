# Proteomics Pilot RFQ v1.0 — SRL proteoform standards and P0a/P0b/P1

**Status:** technical-review and quotation request; no laboratory results and no fixed SOP. The facility must return the missing production and acquisition parameters in writing. They are locked prospectively before acquisition. This pilot develops measurements; it does not test H2 and does not establish a geroprotector.

## 1. Required work

1. **P0a — synthetic-peptide detection.** Evaluate the candidate 857-junction peptide `GGAPQEGGEPQEE`, its ionisation, chromatographic behaviour, experimentally selected PRM/SRM transitions, collision energies, blank response, carryover, LoD and LoQ. The 621 repository rows are theoretical fragments, not ready-made transitions.
2. **P0b — digestion.** Measure release of the same peptide from recombinant SRL or an equivalent sequence-matched substrate, including digestion yield, missed cleavage, independent-preparation CV and internal-standard performance. P0a success alone is insufficient.
3. **P1 — intact/middle-down feasibility.** Resolve and assign recombinant 932 and 857 alone and in mixtures, with 486 and 473 as single-product and mixture interference controls. Evaluate native and deglycosylated conditions where applicable.

## 2. Locked sequence and mass inputs

The exact untagged and N-His8-TEV-G sequences are in `analysis/prehost_design/proteomics/recombinant_construct_sequences.fasta`; sequence SHA-256 values are in `construct_specifications.csv`. Untagged sequence-matched material is preferred. Tagged material is a method-development alternative, not a silent surrogate for donor protein. TEV processing can leave an N-terminal Gly scar and must be measured.

| Product | Residues | Average neutral mass, Da | Monoisotopic neutral mass, Da |
|---|---:|---:|---:|
| SRL_932 | 932 | 100830.3493 | 100769.6886 |
| SRL_857 | 857 | 92783.9248 | 92728.0023 |
| SRL_486 | 486 | 49136.4208 | 49107.7582 |
| SRL_473 | 473 | 54430.1331 | 54396.1574 |

These are **unmodified sequence-only neutral masses**, without protons, adducts, glycans or other PTMs. The average 932/857 gap is 8046.4245 Da; the monoisotopic gap is 8041.6863 Da. The facility must state whether each observed/deconvolved mass is average, monoisotopic or another defined convention and must lock a Da/ppm assignment window appropriate to the calibrated acquisition. These conventions must not be mixed.

## 3. Production parameters the facility must propose

- expression host and rationale;
- exact expression construct, including signal-peptide and tag strategy;
- purification, buffer, concentration and molar-quantification method;
- glycosylation state and lot-specific intact-mass characterisation;
- tag cleavage/scar and removal verification where relevant;
- deglycosylation method and form-specific completeness controls;
- absolute concentration of every analyte in every P1 mixture.

No production route is asserted feasible in advance. A quotation should distinguish sequence-matched eukaryotic production from tagged or deglycosylated method-development material.

## 4. P1 mixture and interference design

For each 932:857 molar ratio **1:1, 1:4 and 4:1**, test four interference conditions:

| Scenario | 486, molar ratio to 932+857 | 473, molar ratio to 932+857 |
|---|---:|---:|
| none | 0 | 0 |
| low | 0.2 | 0.2 |
| equimolar | 1 | 1 |
| high | 5 | 5 |

Use three independent preparations and two acquisition runs per preparation as the **proposed technical-pilot minimum**, not a power-justified confirmatory design. Include process blanks, each of the four products separately, 932/857-only and 486/473-only controls, and deglycosylation-completeness controls. The complete row-level matrix is `recombinant_mixture_design.csv`; controls are in `pilot_control_matrix.csv`.

## 5. Proposed technical acceptance gates for facility review

These gates are proposed starting criteria, not externally locked protocol amendments. The facility may propose a justified alternative before contract/acquisition; the final criteria then become fixed before outcome unblinding.

### P0a

- correct precursor and at least three experimentally selected, coeluting product ions;
- mass error within the prospectively locked calibrated instrument window;
- signal-to-noise at least 10 at the proposed working level;
- blank response no more than 20% of the lowest calibrator response;
- LoD, LoQ, carryover and all excluded transitions reported rather than inferred.

### P0b

- target-peptide recovery measured against a suitable internal standard;
- independent-preparation CV no more than 20% at the working level;
- missed-cleavage and lot/run effects reported;
- no ratio-dependent recovery bias beyond a prospectively justified tolerance.

### P1

- all four single-product controls correctly assigned, with no 932/857 assignment in blanks or 486/473-only controls;
- mass assignment within the locked convention-specific Da/ppm window;
- nominal 857 fraction within the 932+857 pair recovered within 0.80–1.25 of nominal at all three ratios in the no-interference condition;
- preparation-level CV no more than 25% for the working-range response;
- LoQ, response factors, charge-state range, glycoforms/adducts, carryover, suppression and interference reported for every condition;
- failure of an interference condition is reported as such, not removed as an outlier.

### P1 carryover, blanks and interference negative controls

The [synthetic LC-MS robustness benchmark](../analysis/prehost_design/lcms/lcms_robustness_summary.json) is a stress test of the fitting procedure, not measured instrument performance. In its carryover/suppression/coelution and combined-mismatch scenarios, the 486/473-only and blank mixtures were falsely identified as containing the 932/857 pair in every synthetic run (false-identification rate 1.0). In the matched-model scenario the rate was 0.0. In the unequal-response scenario, fitted fractions differed from nominal by up to about 0.11 without false identifications in those negative controls. The carryover scenarios add a fixed synthetic carryover component of the 932 profile to every injection, so they show sensitivity to carryover; they do not estimate carryover on any instrument.

The current P1 gate requires no 932/857 assignment in blanks or 486/473-only controls, but it does not yet specify how carryover is measured. The facility is asked to propose, in writing and before acquisition:

- **Injection order and wash/blank injections.** The planned order of P1 injections, and where solvent blank or wash injections are placed (for example after high-level 932/857 samples and before blanks and 486/473-only controls).
- **Carryover measurement.** How carryover into the following blank or wash injection is quantified, reported relative to the 1:1 932/857 reference signal, separately for 932 and 857.
- **Carryover acceptance limit.** A proposed numeric limit for carryover in blank/wash injections, with its justification. This RFQ does not set an instrument specification; the facility's proposed limit is reviewed and then locked prospectively before acquisition.
- **Negative-control acceptance.** Blanks and 486/473-only controls are evaluated both for the fitted 932/857 pair signal and for carryover from preceding injections. A 932/857 assignment in these controls, or carryover above the locked limit, is reported as a failed control, not removed as an outlier. Injection order is returned with the raw files so that carryover can be checked.
- **Response factors.** How response differences between 932 and 857 are estimated from single-product controls and whether fitted mixture fractions are corrected; uncorrected and corrected values are both reported.
- **Coeluting interference.** Whether background or coeluting species near the 932/857 masses are observed in blanks and single-product controls, and how they are handled in deconvolution.

## 6. Required quotation and data return

The quotation should itemise production, standards, P0a, P0b, P1, deglycosylation, repeats and failure/decision points. Return raw vendor files, converted open-format spectra where feasible, acquisition methods, sequence/construct lots, sample-tracking sheets, transition lists, integration parameters, exclusions and completed versions of `p0a_detection_template.csv`, `p0b_digestion_template.csv` and `p1_intact_template.csv`.

**Quote tracking:** Record returned written quotations in [`proteomics_pilot_vendor_comparison.csv`](proteomics_pilot_vendor_comparison.csv) using the rubric in [`proteomics_pilot_vendor_comparison.md`](proteomics_pilot_vendor_comparison.md).

**Decision rule:** P0a failure stops the current bottom-up junction route; P0b failure prevents its use as a quantitative protein endpoint; P1 failure prevents intact/middle-down quantitation from becoming primary. None of these failures is replaced by RNA evidence or by a structural prediction.
