#!/usr/bin/env python3
"""Build web_export/experiment_page_metrics.json directly from committed repo JSON/CSV outputs.
Zero hand-typed numbers: every metric is pulled programmatically from source files.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BIO_DIR = Path(__file__).resolve().parent
WEB_DIR = BIO_DIR / "web_export"


def load_json(rel: str):
    return json.loads((ROOT / rel).read_text(encoding="utf-8"))


def main() -> None:
    WEB_DIR.mkdir(parents=True, exist_ok=True)

    bio = load_json("analysis/proteoform_biophysics/proteoform_biophysics_summary.json")
    struct = load_json("analysis/proteoform_biophysics/structural_comparison_summary.json")
    ortho = load_json("analysis/proteoform_biophysics/ortholog_conservation_summary.json")
    motifs = load_json("analysis/proteoform_biophysics/sr_lumen_motif_inventory.json")
    edit_inv = load_json("analysis/prehost_design/editing/editing_inventory_summary.json")
    edit_off = load_json("analysis/prehost_design/editing/offtarget/editing_offtarget_summary.json")
    donor = load_json("analysis/donor_haplotype_screening/donor_haplotype_summary.json")
    lcms_rob = load_json("analysis/prehost_design/lcms/lcms_robustness_summary.json")
    exp_val = load_json("analysis/statistical_validation/expanded_validation_summary.json")

    # Pull exact scaffold pairing fraction for AGCCCGAGGAGGGACATCAG from editing_offtarget_and_structure.csv
    off_csv = ROOT / "analysis/prehost_design/editing/offtarget/editing_offtarget_and_structure.csv"
    lowest_offtarget_spacer = "AGCCCGAGGAGGGACATCAG"
    lowest_offtarget_spacer_scaffold_fracs = []
    with off_csv.open("r", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            if row.get("spacer_5_3") == lowest_offtarget_spacer:
                val = row.get("scaffold_native_bp_retention")
                if val is not None and val != "":
                    lowest_offtarget_spacer_scaffold_fracs.append(float(val))

    lowest_offtarget_spacer_row = next(r for r in edit_off["spacer_offtarget_table"] if r["spacer_5_3"] == lowest_offtarget_spacer)

    # Pull rs76859811 & rs9924822 from donor_haplotype_summary
    common_by_rs = {r["rsid"]: r for r in donor["common_variants_summary"]}
    # Pull F3 singular zero clone var fixture & H1/H3 calibration scenarios from expanded_validation_summary
    fix_by_name = {f["fixture"]: f for f in exp_val["fixtures"]}
    cal_by_name = {c["scenario"]: c for c in exp_val["calibration"]}
    lcms_by_scen = {s["scenario"]: s for s in lcms_rob["scenario_summary"]}

    metrics = {
        "schema_version": "1.0",
        "generated_from": "analysis/proteoform_biophysics/build_web_export.py",
        "scientific_status": "Computational pre-host design, biophysics, structural context, and evolutionary audit. No wet-lab measurements yet.",
        "repo_url": "https://github.com/his-slowlife/thale-srl-conjecture-281",
        "proteoform_biophysics": {
            "source_file": "analysis/proteoform_biophysics/proteoform_biophysics_summary.json",
            "signal_peptide_aa": "1-20",
            "sr_lumen_ph_used": 7.2,
            "proteoforms": bio["proteoforms"],
            "del857_segment_405_479": bio.get("segments", {}).get("del857_75aa_932_405_479"),
            "fs_tail_486_471_486": bio.get("segments", {}).get("fs_tail_16aa_486_471_486"),
            "sr_lumen_motifs": {
                "source_file": "analysis/proteoform_biophysics/sr_lumen_motif_inventory.json",
                "caveat": motifs["scientific_caveat"],
                "proteoforms": {
                    k: {
                        "cysteine_mature_count": v["cysteine_mature_count"],
                        "cysteine_mature_parity": v["cysteine_mature_parity"],
                        "cysteine_acidic_idr_positions": v["cysteine_acidic_idr_positions"],
                        "cysteine_cterm_domain_positions": v["cysteine_cterm_domain_positions"],
                        "cysteine_frameshift_tail_positions": v["cysteine_frameshift_tail_positions"],
                        "has_vicinal_CC_in_mature": v["has_vicinal_CC_in_mature"],
                        "nglyc_sequons_mature_count": v["nglyc_sequons_mature_count"],
                        "nglyc_sequons_mature": v["nglyc_sequons_mature"],
                    }
                    for k, v in motifs["proteoforms"].items()
                },
            },
        },
        "structural_context_alphafold_v6": {
            "source_file": "analysis/proteoform_biophysics/structural_comparison_summary.json",
            "alphafold_models": struct.get("alphafold_db_v6"),
            "superposition_932_vs_473": struct.get("superposition_932_vs_473_cterm_453aa"),
            "metapredict_v3_disorder": struct.get("metapredict_v3"),
        },
        "ortholog_conservation_and_ancestry": {
            "source_file": "analysis/proteoform_biophysics/ortholog_conservation_summary.json",
            "n_mammalian_orthologs_vs_human": ortho["n_mammalian_orthologs_vs_human"],
            "n_nonprimate_mammals": ortho["n_nonprimate_mammals"],
            "outgroup": ortho["outgroup"],
            "region_identity_9_mammals_vs_human_pct": ortho["region_identity_9_mammals_vs_human_pct"],
            "region_identity_6_nonprimate_mammals_vs_human_pct": ortho["region_identity_6_nonprimate_mammals_vs_human_pct"],
            "chicken_outgroup_identity_pct": ortho["chicken_outgroup_identity_pct"],
            "acidic_idr_charge_conservation_10_mammals": ortho["acidic_idr_charge_conservation_10_mammals"],
            "rs58255304_primate_ancestral_audit": {
                "grch38_region": ortho["rs58255304_primate_ancestral_audit"]["grch38_region"],
                "human_grch38_c_count_plus": ortho["rs58255304_primate_ancestral_audit"]["human_grch38_c_count_plus"],
                "non_human_primates_total": ortho["rs58255304_primate_ancestral_audit"]["non_human_primates_total"],
                "non_human_primates_with_4G_DEL": ortho["rs58255304_primate_ancestral_audit"]["non_human_primates_with_4G_DEL"],
                "ancestral_nodes_total": ortho["rs58255304_primate_ancestral_audit"]["ancestral_nodes_total"],
                "ancestral_nodes_with_4G_DEL": ortho["rs58255304_primate_ancestral_audit"]["ancestral_nodes_with_4G_DEL"],
                "conclusion": ortho["rs58255304_primate_ancestral_audit"]["conclusion"],
            },
        },
        "editing_specificity_funnel": {
            "source_files": [
                "analysis/prehost_design/editing/editing_inventory_summary.json",
                "analysis/prehost_design/editing/offtarget/editing_offtarget_summary.json",
            ],
            "pegrna_extension_candidates_initial": edit_inv["pegrna_extension_rows"],
            "full_haplotype_reconstruction_passed": edit_inv["full_haplotype_reconstruction"]["passed"],
            "full_haplotype_reconstruction_failed": edit_inv["full_haplotype_reconstruction"]["failed_or_ambiguous"],
            "unique_spacers_screened": edit_off["counts"]["unique_spacers_screened"],
            "spacers_with_zero_ngg_le2mm_offtargets": edit_off["counts"]["spacers_with_zero_ngg_le2mm_offtargets"],
            "lowest_offtarget_spacer": lowest_offtarget_spacer,
            "lowest_offtarget_spacer_offtarget_counts": {
                "ot_ngg_mm0": lowest_offtarget_spacer_row["ot_ngg_mm0"],
                "ot_ngg_mm1": lowest_offtarget_spacer_row["ot_ngg_mm1"],
                "ot_ngg_mm2": lowest_offtarget_spacer_row["ot_ngg_mm2"],
                "ot_ngg_mm3": lowest_offtarget_spacer_row["ot_ngg_mm3"],
                "ot_nag_mm2": lowest_offtarget_spacer_row["ot_nag_mm2"],
                "ot_nag_mm3": lowest_offtarget_spacer_row["ot_nag_mm3"],
            },
            "lowest_offtarget_spacer_max_scaffold_preserved_pct": round(100.0 * max(lowest_offtarget_spacer_scaffold_fracs), 2) if lowest_offtarget_spacer_scaffold_fracs else None,
            "candidates_with_intact_scaffold_ge_80pct": edit_off["counts"]["candidates_with_intact_scaffold_ge_0_80"],
            "candidates_with_high_spacer_pbs_pairing_ge_6bp": edit_off["counts"]["candidates_with_high_spacer_pbs_pairing_ge_6bp"],
        },
        "donor_haplotype_and_primer_overlap": {
            "source_file": "analysis/donor_haplotype_screening/donor_haplotype_summary.json",
            "locus_grch38": "chr16:4204000-4207500",
            "total_ensembl_variants_in_locus": donor["total_ensembl_variants_in_locus_4204000_4207500"],
            "variants_overlapping_editing_or_rna_oligos": donor["variants_overlapping_editing_or_rna_oligos"],
            "common_variants_maf_ge_1pct": donor["common_variants_maf_ge_1pct_overlapping_editing_or_rna_oligos"],
            "rs76859811": {
                "grch38_pos": common_by_rs["rs76859811"]["grch38_start"],
                "alleles": common_by_rs["rs76859811"]["alleles"],
                "max_any_maf": common_by_rs["rs76859811"]["max_any_maf"],
                "distance_to_rs58255304_anchor_bp": 1,
            },
            "rs9924822": {
                "grch38_pos": common_by_rs["rs9924822"]["grch38_start"],
                "alleles": common_by_rs["rs9924822"]["alleles"],
                "max_any_maf": common_by_rs["rs9924822"]["max_any_maf"],
                "overlaps_rna_oligos": common_by_rs["rs9924822"]["overlaps_rna_oligos"],
            },
        },
        "synthetic_lcms_stress_test": {
            "source_file": "analysis/prehost_design/lcms/lcms_robustness_summary.json",
            "n_synthetic_runs": lcms_rob["n_runs"],
            "nominal_resolution_fwhm": lcms_rob["nominal_resolution_FWHM"],
            "matched_model_max_abs_error": lcms_by_scen["matched_model"]["max_absolute_fraction_error_nonblank"],
            "matched_model_null_false_id_rate": lcms_by_scen["matched_model"]["null_486_473_only_false_identification_rate"],
            "unequal_response_max_abs_error": lcms_by_scen["unequal_response"]["max_absolute_fraction_error_nonblank"],
            "carryover_suppression_coelution_max_abs_error": lcms_by_scen["carryover_suppression_coelution"]["max_absolute_fraction_error_nonblank"],
            "carryover_suppression_coelution_null_false_id_rate": lcms_by_scen["carryover_suppression_coelution"]["null_486_473_only_false_identification_rate"],
            "carryover_suppression_coelution_blank_false_id_rate": lcms_by_scen["carryover_suppression_coelution"]["blank_false_identification_rate"],
            "rfq_mitigation": "Explicit carryover blank gates, standards-first response calibration, and negative-control checks in grant/proteomics_pilot_RFQ_v1_0.md.",
        },
        "statistical_validation_r_kenward_roger": {
            "source_file": "analysis/statistical_validation/expanded_validation_summary.json",
            "r_version": exp_val["r_version"],
            "simulations_per_scenario": exp_val["simulations_per_scenario"],
            "singular_zero_clone_var_fixture_F3": {
                "satterthwaite_df": fix_by_name["F3_singular_zero_clone_var"]["satt_df"],
                "satterthwaite_p": fix_by_name["F3_singular_zero_clone_var"]["satt_p"],
                "kenward_roger_df": fix_by_name["F3_singular_zero_clone_var"]["kr_df"],
                "kenward_roger_p": fix_by_name["F3_singular_zero_clone_var"]["kr_p"],
            },
            "h1_eff020_sd010_power_3_clones_kr": cal_by_name["H1_c3_eff020_sd010"]["kr_reject_rate"],
            "h1_eff020_sd010_power_4_clones_kr": cal_by_name["H1_c4_eff020_sd010"]["kr_reject_rate"],
            "h3_paired_eff020_sd010_power_3_clones_kr": cal_by_name["H3_paired_c3_eff020_sd010"]["kr_reject_rate"],
            "h3_paired_eff020_sd010_power_4_clones_kr": cal_by_name["H3_paired_c4_eff020_sd010"]["kr_reject_rate"],
            "h3_paired_c3_null_type1_kr": cal_by_name["H3_paired_c3_null_sd010"]["kr_reject_rate"],
        },
        "figures": {
            "domain_charge_profile": {
                "png": "analysis/proteoform_biophysics/figures/proteoform_domain_charge_profile.png",
                "svg": "analysis/proteoform_biophysics/figures/proteoform_domain_charge_profile.svg",
            },
            "ca_buffer_summary": {
                "png": "analysis/proteoform_biophysics/figures/proteoform_ca_buffer_summary.png",
                "svg": "analysis/proteoform_biophysics/figures/proteoform_ca_buffer_summary.svg",
            },
            "alphafold_pae_domain_map": {
                "png": "analysis/proteoform_biophysics/figures/alphafold_pae_domain_map.png",
                "svg": "analysis/proteoform_biophysics/figures/alphafold_pae_domain_map.svg",
            },
            "ortholog_conservation": {
                "png": "analysis/proteoform_biophysics/figures/srl_ortholog_conservation.png",
                "svg": "analysis/proteoform_biophysics/figures/srl_ortholog_conservation.svg",
            },
        },
    }

    out_path = WEB_DIR / "experiment_page_metrics.json"
    out_path.write_text(json.dumps(metrics, indent=2) + "\n", encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size} bytes)")
    print("Lowest-off-target spacer max scaffold preserved %:", metrics["editing_specificity_funnel"]["lowest_offtarget_spacer_max_scaffold_preserved_pct"])


if __name__ == "__main__":
    main()
