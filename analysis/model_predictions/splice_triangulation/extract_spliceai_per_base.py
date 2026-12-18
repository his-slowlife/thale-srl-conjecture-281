#!/usr/bin/env python3
"""Extract full-precision SpliceAI REF/ALT tracks using official model utilities."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from spliceai.utils import Annotator, one_hot_encode, normalise_chrom


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", required=True)
    parser.add_argument("--annotation", default="grch38")
    parser.add_argument("--chrom", default="chr16")
    parser.add_argument("--pos", type=int, default=4206754)
    parser.add_argument("--ref", default="TC")
    parser.add_argument("--alt", default="T")
    parser.add_argument("--distance", type=int, default=500)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    ann = Annotator(args.reference, args.annotation)
    genes, strands, idxs = ann.get_name_and_strand(args.chrom, args.pos)
    if len(idxs) != 1 or genes[0] != "SRL" or strands[0] != "-":
        raise ValueError(f"Expected one minus-strand SRL annotation, got {genes}, {strands}")

    cov = 2 * args.distance + 1
    wid = 10000 + cov
    chrom = normalise_chrom(args.chrom, list(ann.ref_fasta.keys())[0])
    seq = ann.ref_fasta[chrom][args.pos - wid // 2 - 1:args.pos + wid // 2].seq
    if seq[wid // 2:wid // 2 + len(args.ref)].upper() != args.ref:
        raise ValueError("Reference allele mismatch")
    if len(seq) != wid:
        raise ValueError("Incomplete reference context")

    dist_ann = ann.get_pos_data(idxs[0], args.pos)
    pad_size = [max(wid // 2 + dist_ann[0], 0), max(wid // 2 - dist_ann[1], 0)]
    x_ref = "N" * pad_size[0] + seq[pad_size[0]:wid - pad_size[1]] + "N" * pad_size[1]
    x_alt = x_ref[:wid // 2] + args.alt + x_ref[wid // 2 + len(args.ref):]
    x_ref = one_hot_encode(x_ref)[None, :]
    x_alt = one_hot_encode(x_alt)[None, :]
    x_ref = x_ref[:, ::-1, ::-1]
    x_alt = x_alt[:, ::-1, ::-1]

    y_ref = np.mean([model.predict(x_ref, verbose=0) for model in ann.models], axis=0)
    y_alt = np.mean([model.predict(x_alt, verbose=0) for model in ann.models], axis=0)
    y_ref = y_ref[:, ::-1]
    y_alt = y_alt[:, ::-1]

    del_len = len(args.ref) - len(args.alt)
    if del_len > 0:
        y_alt = np.concatenate([
            y_alt[:, :cov // 2 + len(args.alt)],
            np.zeros((1, del_len, 3)),
            y_alt[:, cov // 2 + len(args.alt):],
        ], axis=1)
    elif del_len < 0:
        raise ValueError("This locked extraction script currently supports the specified deletion only")

    rows = []
    for i in range(cov):
        relative_position = i - cov // 2
        rows.append({
            "chrom": args.chrom,
            "variant_pos": args.pos,
            "relative_position": relative_position,
            "predicted_pos": args.pos + relative_position,
            "ref_acceptor": y_ref[0, i, 1],
            "alt_acceptor_aligned": y_alt[0, i, 1],
            "delta_acceptor_alt_minus_ref": y_alt[0, i, 1] - y_ref[0, i, 1],
            "ref_donor": y_ref[0, i, 2],
            "alt_donor_aligned": y_alt[0, i, 2],
            "delta_donor_alt_minus_ref": y_alt[0, i, 2] - y_ref[0, i, 2],
            "deletion_padding_position": relative_position == 1,
        })
    frame = pd.DataFrame(rows)
    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(output, index=False)

    checks = {
        "donor_loss": frame.loc[frame.delta_donor_alt_minus_ref.idxmin()].to_dict(),
        "donor_gain": frame.loc[frame.delta_donor_alt_minus_ref.idxmax()].to_dict(),
        "acceptor_loss": frame.loc[frame.delta_acceptor_alt_minus_ref.idxmin()].to_dict(),
        "acceptor_gain": frame.loc[frame.delta_acceptor_alt_minus_ref.idxmax()].to_dict(),
        "target_plus_199": frame.loc[frame.relative_position == 199].iloc[0].to_dict(),
    }
    for key, value in checks.items():
        print(key, value)


if __name__ == "__main__":
    main()
