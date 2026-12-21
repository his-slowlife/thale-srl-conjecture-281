# Proteomics Pilot RFQ — Vendor & Core Comparison Matrix

**Status:** tracking template; **no facility quotations have been received or entered yet.** Do not populate estimated, web-scraped, or unverified prices. Every populated row must come from a written facility quotation responding to [`grant/proteomics_pilot_RFQ_v1_0.md`](proteomics_pilot_RFQ_v1_0.md).

**Machine-readable tracking table:** [`proteomics_pilot_vendor_comparison.csv`](proteomics_pilot_vendor_comparison.csv)

## Column mapping to RFQ v1.0 requirements

| Column group | RFQ v1.0 section | What to record from the written quote |
|---|---|---|
| Vendor, institution, contact, quote date, platform/instrument | Header & §6 | Core or CRO name, mass spectrometer model/configuration (e.g., Orbitrap/Q-TOF/triple-quad for P0a/P0b vs high-resolution intact/middle-down platform for P1), quote date and validity window |
| Standards synthesis & untagged vs tagged options | §2 & §3 | Whether the facility or partner can supply untagged sequence-matched SRL_932 / SRL_857 / SRL_486 / SRL_473 (preferred), or N-His8-TEV-G tagged constructs, expression host, purification, molar quantification, and lot-level intact-mass QC |
| P0a / P0b / P1 scope & deglycosylation | §1, §3 & §4 | Explicit coverage of P0a (`GGAPQEGGEPQEE` detection), P0b (digestion release from recombinant substrate), P1 (1:1, 1:4, 4:1 mixtures across 0x/0.2x/1x/5x 486+473 interference, 3 preps x 2 acquisitions), and PNGase F / Endo H completeness controls |
| Carryover, wash/blank order & negative-control gates | §5 (P1 carryover subsection) | Proposed injection order, placement of solvent blank/wash injections, how carryover is quantified relative to the 1:1 932/857 reference, proposed numeric carryover limit, and explicit failure reporting for blanks and 486/473-only controls |
| Response-factor calibration & coeluting interference | §5 (P1 carryover subsection) | How 932 vs 857 response factors are estimated from single-product controls (reporting both uncorrected and corrected mixture fractions) and how coeluting species near 932/857 masses are checked |
| Mass convention & assignment window | §2 & §5 | Whether deconvolved masses are average or monoisotopic neutral unmodified sequence masses (no mixing of conventions) and the locked Da/ppm assignment window |
| Turnaround time & itemized cost | §6 | Weeks from PO/material receipt to raw-data return; itemized USD quotes for standards production, P0a/P0b, P1, deglycosylation, and repeats |
| Gating pass/fail & notes | §5 & §6 | Whether the facility accepts returning raw vendor files, open-format spectra, injection order, and completed `p0a_detection_template.csv`, `p0b_digestion_template.csv`, and `p1_intact_template.csv`; any exceptions or blocking gaps |

## Evaluation rules before contracting

1. **No silent weakening of P1 negative controls.** A facility quote that omits blank/wash injection order, carryover quantification, or 486/473-only negative controls must be clarified in writing before selection.
2. **Untagged preference.** Tagged constructs are method-development materials, not silent surrogates for donor protein; if a vendor quotes only tagged material, flag the TEV-scar / tag-cleavage verification plan explicitly.
3. **Raw-data return is mandatory.** Quotes that return only summary PDFs without raw spectra, injection order, and integration/deconvolution parameters do not satisfy RFQ §6.
4. **Budget fit.** Compare total quoted cost against the $20,000 targeted-proteomics planning line in [`grant/anthropic_application.md`](anthropic_application.md) and note whether P0a/P0b/P1 must be staged or co-funded.
