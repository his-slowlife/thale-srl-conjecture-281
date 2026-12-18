#!/usr/bin/env python3
"""Verify rs58255304 QRS scales and sample sizes in Young et al. 2022."""
import argparse
import hashlib
import json
from pathlib import Path

from openpyxl import load_workbook

DOI = "10.1038/s41467-022-32821-z"
WORKBOOK = "41467_2022_32821_MOESM4_ESM.xlsx"
DOWNLOAD = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-022-32821-z/"
    "MediaObjects/41467_2022_32821_MOESM4_ESM.xlsx"
)


def find_row(workbook, sheet, rsid):
    for row in workbook[sheet].iter_rows(values_only=True):
        if rsid in row:
            return row
    raise AssertionError(f"{rsid} not found in {sheet}")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--xlsx", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    source_sha256 = hashlib.sha256(args.xlsx.read_bytes()).hexdigest()
    wb = load_workbook(args.xlsx, read_only=True, data_only=True)
    multi = find_row(wb, "Data 8", "rs58255304")
    conditional = find_row(wb, "Data 6", "rs58255304")

    # Supplementary Data 8 columns are defined in row 6.
    assert multi[1] == "rs58255304"
    assert multi[2] == "16:4256755:T:TC"
    assert multi[3] == "SRL" and multi[4] == 16 and multi[5] == 4256755
    assert multi[6] == "T" and multi[7] == "TC"
    assert multi[8] == 0.4881 and multi[9] == 0.0267 and multi[10] == 0.0038
    assert multi[11] == 2.487e-12 and multi[12] == 0.2097
    assert multi[13] == 12 and multi[14] == 142414
    assert multi[15] == 8.795e-11 and multi[16] == 172518

    # Supplementary Data 6 is the European conditional-analysis table.
    assert conditional[0] == "rs58255304" and conditional[1] == "Lead"
    assert conditional[2] == "16:4256755:T:TC" and conditional[5] == "D"
    assert conditional[6] == 0.4881 and conditional[7] == 0.0267
    assert conditional[8] == 0.0038 and conditional[9] == 2.487e-12
    assert conditional[10] == 171334

    result = {
        "evidence_label": "primary_supplement_verification",
        "publication": {
            "authors": "Young et al.",
            "year": 2022,
            "doi": DOI,
            "pmid": "36050321",
            "pmcid": "PMC9436946",
        },
        "source": {
            "workbook": WORKBOOK,
            "download": DOWNLOAD,
            "sha256": source_sha256,
            "workbook_committed": False,
        },
        "variant": {
            "rsid": "rs58255304",
            "grch37_identifier": "16:4256755:T:TC",
            "effect_allele": "T",
            "other_allele": "TC",
            "effect_allele_interpretation": "one-base deletion (DEL); TC is INS/reference in this table",
            "effect_allele_frequency": 0.4881,
        },
        "multi_ancestry_qrs": {
            "sheet": "Data 8",
            "row": 139,
            "beta_inverse_normal_transformed_sd": 0.0267,
            "se": 0.0038,
            "p_value": 2.487e-12,
            "beta_untransformed_ms": 0.2097,
            "heterogeneity_i2_percent": 12,
            "variant_specific_sample_size": 142414,
            "european_p_value": 8.795e-11,
            "european_variant_specific_sample_size": 172518,
        },
        "european_conditional_table": {
            "sheet": "Data 6",
            "row": 243,
            "effect_allele_code": "D",
            "beta_inverse_normal_transformed_sd": 0.0267,
            "se": 0.0038,
            "p_value": 2.487e-12,
            "sample_size": 171334,
        },
        "study_wide_maximum": {
            "european_sample_size": 212199,
            "source": "Main article Table 1 and GWAS Catalog GCST90179162",
            "interpretation": "Maximum European meta-analysis size, not the rs58255304-specific denominator",
        },
        "scale_rule": (
            "The publication analyzed both raw millisecond phenotypes and rank-based inverse-normal-transformed "
            "phenotypes. Beta=0.0267 is on the SD scale; Beta(ms)=0.2097 is the separately meta-analyzed "
            "untransformed effect. Neither value is obtained by converting the other."
        ),
        "resolved_wording": (
            "In Young et al. 2022 Supplementary Data 8, rs58255304 DEL was associated with +0.0267 SD and "
            "+0.2097 ms QRS duration in the multi-ancestry variant-specific analysis (N=142,414; "
            "P=2.487e-12). Thus INS/reference corresponds to approximately -0.2097 ms per allele. "
            "The European variant-specific analysis had N=172,518 and P=8.795e-11; Supplementary Data 6 "
            "lists N=171,334 in the European conditional-analysis table. The study-wide European maximum "
            "N=212,199 is not a contradictory rs58255304-specific denominator."
        ),
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
