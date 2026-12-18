#!/usr/bin/env python3
"""Exploratory AlphaGenome 2 scoring for the locked SRL one-base deletion.

Requires the official alphagenome package and ALPHAGENOME_API_KEY. No API key or
prediction is embedded in this repository.
"""
import argparse
import importlib.metadata
import json
import os
import re
from pathlib import Path


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--condition", action="append", default=[], help="Supported condition CURIE; repeat for multiple conditions")
    parser.add_argument("--list-conditions", action="store_true")
    parser.add_argument("--output", type=Path, default=Path("results/alphagenome"))
    args = parser.parse_args()

    key = os.environ.get("ALPHAGENOME_API_KEY")
    if not key:
        raise RuntimeError("Set ALPHAGENOME_API_KEY in the environment; do not place it in files or shell history")

    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client, variant_scorers

    model = dna_client.create(key)
    supported = model.supported_conditions()
    args.output.mkdir(parents=True, exist_ok=True)
    supported.to_csv(args.output / "supported_conditions.csv", index=False)

    if args.list_conditions or not args.condition:
        mask = supported.astype(str).apply(
            lambda column: column.str.contains("cardi|heart|myocyte|muscle", case=False, regex=True)
        ).any(axis=1)
        print(supported.loc[mask].to_string(index=False))
        if not args.condition:
            print("Select and verify a supported condition before scoring.")
            return

    requested = set(args.condition)
    available = set(supported["condition"].astype(str))
    missing = requested - available
    if missing:
        raise ValueError(f"Unsupported conditions: {sorted(missing)}")

    # Left-anchored plus-strand VCF representation of the one-base deletion.
    variant = genome.Variant(
        chromosome="chr16", position=4206754, reference_bases="TC", alternate_bases="T"
    )
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    scorer_names = ["RNA_SEQ", "SPLICE_SITES", "SPLICE_SITE_USAGE", "SPLICE_JUNCTIONS"]
    scorers = [variant_scorers.RECOMMENDED_VARIANT_SCORERS[name] for name in scorer_names]

    provenance = {
        "model": "AlphaGenome 2",
        "alphagenome_package_version": importlib.metadata.version("alphagenome"),
        "variant": {"chromosome": "chr16", "position": 4206754,
                    "reference_bases": "TC", "alternate_bases": "T"},
        "hgvsg": "NC_000016.10:g.4206759del",
        "scorers": scorer_names,
        "conditions": args.condition,
        "status": "exploratory_not_confirmatory",
    }
    (args.output / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")

    for condition in args.condition:
        scores = model.score_variant(
            interval=interval, variant=variant, variant_scorers=scorers, condition=condition
        )
        tidy = variant_scorers.tidy_scores(scores)
        safe_name = re.sub(r"[^A-Za-z0-9_.-]+", "_", condition)
        tidy.to_csv(args.output / f"{safe_name}.scores.csv", index=False)
        print(f"{condition}: {len(tidy)} score rows; imputation metadata retained where returned")


if __name__ == "__main__":
    main()
