#!/usr/bin/env python3
"""Extract signed REF/ALT SRL junction predictions from AlphaGenome 2.

Requires the official package and ALPHAGENOME_API_KEY. Junction coordinates are
already reference-aligned by the API for indels; no manual track alignment is used.
"""
import argparse
import json
import os
from pathlib import Path
import numpy as np
import pandas as pd


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--condition", action="append", required=True)
    parser.add_argument("--output", type=Path, default=Path("results/alphagenome_junctions"))
    args = parser.parse_args()
    key = os.environ.get("ALPHAGENOME_API_KEY")
    if not key:
        raise RuntimeError("Set ALPHAGENOME_API_KEY in the environment; never write it to files")

    from alphagenome.data import genome
    from alphagenome.models.v2 import dna_client
    model = dna_client.create(key)
    variant = genome.Variant(chromosome="chr16", position=4206754,
                             reference_bases="TC", alternate_bases="T")
    interval = variant.reference_interval.resize(dna_client.SEQUENCE_LENGTH_1MB)
    args.output.mkdir(parents=True, exist_ok=True)
    all_targets = []

    for condition in args.condition:
        output = model.predict_variant(
            interval=interval, variant=variant, condition=condition,
            requested_outputs=[dna_client.OutputType.SPLICE_SITES,
                               dna_client.OutputType.SPLICE_SITE_USAGE,
                               dna_client.OutputType.SPLICE_JUNCTIONS],
        )
        ref = output.reference.splice_junctions
        alt = output.alternate.splice_junctions
        assert [str(x) for x in ref.junctions] == [str(x) for x in alt.junctions]
        delta = alt.values - ref.values
        rows = []
        for index, junction in enumerate(ref.junctions):
            if junction.chromosome != "chr16" or not 4189000 <= junction.start <= 4243000:
                continue
            for track_index, metadata in ref.metadata.iterrows():
                ref_count = float(ref.values[index, track_index])
                alt_count = float(alt.values[index, track_index])
                rows.append({
                    "condition": condition, "junction": str(junction),
                    "start": junction.start, "end": junction.end, "strand": junction.strand,
                    "track": metadata["name"], "imputation_mode": metadata["imputation_mode"],
                    "ref_count": ref_count, "alt_count": alt_count,
                    "delta_alt_minus_ref": float(delta[index, track_index]),
                    "log_alt_ref": float(np.log((alt_count + 1e-12) / (ref_count + 1e-12))),
                })
        frame = pd.DataFrame(rows)
        frame.to_csv(args.output / f"{condition.replace(':', '_')}.junction_predictions.csv", index=False)
        target = frame[(frame.start == 4204634) & (frame.end == 4206952)]
        all_targets.append(target)
        print(target[["track", "imputation_mode", "ref_count", "alt_count", "log_alt_ref"]].to_string(index=False))

    pd.concat(all_targets).to_csv(args.output / "target_upstream_junction_summary.csv", index=False)


if __name__ == "__main__":
    main()
