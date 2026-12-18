#!/usr/bin/env python3
"""Verify the QRS study and rs58255304 association in GWAS Catalog."""
import argparse
import json
from pathlib import Path

import requests

STUDY = "https://www.ebi.ac.uk/gwas/rest/api/v2/studies/GCST90179162"
ASSOCIATIONS = "https://www.ebi.ac.uk/gwas/api/v2/studies/GCST90179162/associations?size=500"


def get_json(url):
    response = requests.get(url, timeout=120)
    response.raise_for_status()
    return response.json()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    study = get_json(STUDY)
    associations = get_json(ASSOCIATIONS)
    (args.output_dir / "gwas_GCST90179162_study.json").write_text(
        json.dumps(study, indent=2) + "\n"
    )
    (args.output_dir / "gwas_GCST90179162_associations.json").write_text(
        json.dumps(associations, indent=2) + "\n"
    )
    rows = associations["_embedded"]["associations"]
    target = next(
        row
        for row in rows
        if any(allele["key"] == "rs58255304" for allele in row["riskAllele"])
    )
    result = {
        "evidence_label": "primary_catalog_verification",
        "accession": "GCST90179162",
        "trait": study["disease_trait"],
        "initial_sample_size": study["initial_sample_size"],
        "discovery_ancestry": study["discovery_ancestry"],
        "full_summary_stats_available": study["full_summary_stats_available"],
        "association": target,
        "interpretation": [
            "The catalog's 212,199 is the study-wide European maximum. young_qrs_supplement_verification.json verifies 142,414 as the multi-ancestry variant-specific N and 172,518 as the European variant-specific N; these denominators are distinct and reconciled.",
            "The catalog reports +0.0267 units per deletion allele. young_qrs_supplement_verification.json verifies that this is an inverse-normalized SD effect and separately reports +0.2097 ms in the untransformed analysis; the scales are not interconverted.",
            "The 2026 correction (10.1038/s41467-026-80240-1) changes an author name, not the reported genetic results.",
        ],
    }
    assert study["initial_sample_size"] == "212,199 European ancestry individuals"
    assert target["beta"] == "0.0267 unit increase"
    assert target["pValue"] == 2 and target["pValueExponent"] == -12
    (args.output_dir / "gwas_verification.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
