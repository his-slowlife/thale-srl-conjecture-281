#!/usr/bin/env python3
"""Run MMSplice on the locked SRL deletion and save every returned exon row."""
import argparse
from pathlib import Path

from mmsplice import MMSplice, predict_all_table
from mmsplice.vcf_dataloader import SplicingVCFDataloader


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gtf", required=True)
    parser.add_argument("--reference", required=True)
    parser.add_argument("--vcf", required=True)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    dataloader = SplicingVCFDataloader(
        args.gtf, args.reference, args.vcf, tissue_specific=False,
    )
    predictions = predict_all_table(
        MMSplice(), dataloader, pathogenicity=True, splicing_efficiency=True,
    )
    if predictions.empty:
        raise RuntimeError("MMSplice returned no scored exons; do not interpret this as a zero effect")
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    predictions.to_csv(output, index=False)
    print(predictions.to_string(index=False))


if __name__ == "__main__":
    main()
