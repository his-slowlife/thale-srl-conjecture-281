#!/usr/bin/env python3
"""Per-tissue Pangolin P(splice) REF/ALT scoring using official model code."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
import pyfastx
import torch
from pkg_resources import resource_filename
from pangolin.model import Pangolin, L, W, AR
from pangolin.pangolin import one_hot_encode

CHANNELS = {0: 1, 2: 4, 4: 7, 6: 10}
TISSUES = {0: "heart", 2: "liver", 4: "brain", 6: "testis"}


def align_alt(ref, alt, distance):
    """Reproduce the official Pangolin CLI indel score alignment."""
    length = 2 * distance + 1
    ndiff = abs(len(ref) - len(alt))
    if len(ref) > len(alt):
        alt = np.concatenate([alt[:length // 2 + 1], np.zeros(ndiff), alt[length // 2 + 1:]])
    elif len(ref) < len(alt):
        alt = np.concatenate([
            alt[:length // 2],
            np.max(alt[length // 2:length // 2 + ndiff + 1], keepdims=True),
            alt[length // 2 + ndiff + 1:],
        ])
    assert ref.shape == alt.shape
    return alt


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference", required=True)
    parser.add_argument("--chrom", default="chr16")
    parser.add_argument("--pos", type=int, default=4206754)
    parser.add_argument("--ref", default="TC")
    parser.add_argument("--alt", default="T")
    parser.add_argument("--strand", default="-")
    parser.add_argument("--distance", type=int, default=500)
    parser.add_argument("--output", required=True)
    args = parser.parse_args()

    d = args.distance
    fasta = pyfastx.Fasta(args.reference)
    seq = fasta[args.chrom][args.pos - 5001 - d:args.pos + len(args.ref) + 4999 + d].seq
    observed_ref = seq[5000 + d:5000 + d + len(args.ref)]
    if observed_ref != args.ref:
        raise ValueError(f"Reference mismatch: FASTA={observed_ref}, VCF={args.ref}")
    ref_seq = seq
    alt_seq = seq[:5000 + d] + args.alt + seq[5000 + d + len(args.ref):]

    encoded = {}
    for label, sequence in (("ref", ref_seq), ("alt", alt_seq)):
        array = one_hot_encode(sequence, args.strand).T
        tensor = torch.from_numpy(np.expand_dims(array, axis=0)).float()
        encoded[label] = tensor.to(torch.device("cuda") if torch.cuda.is_available() else "cpu")

    rows = []
    for model_num, channel in CHANNELS.items():
        tissue_rows = []
        for ensemble_member in range(1, 4):
            model = Pangolin(L, W, AR)
            if torch.cuda.is_available():
                model.cuda()
            weights = torch.load(
                resource_filename("pangolin", f"models/final.{ensemble_member}.{model_num}.3.v2"),
                map_location=torch.device("cpu") if not torch.cuda.is_available() else None,
            )
            model.load_state_dict(weights)
            model.eval()
            with torch.no_grad():
                ref = model(encoded["ref"])[0][channel, :].cpu().numpy()
                alt = model(encoded["alt"])[0][channel, :].cpu().numpy()
            if args.strand == "-":
                ref = ref[::-1]
                alt = alt[::-1]
            alt = align_alt(ref, alt, d)
            tissue_rows.append((ref, alt))
        ref_mean = np.mean([x[0] for x in tissue_rows], axis=0)
        alt_mean = np.mean([x[1] for x in tissue_rows], axis=0)
        for i, (ref_value, alt_value) in enumerate(zip(ref_mean, alt_mean)):
            relative_position = i - d
            rows.append({
                "chrom": args.chrom,
                "variant_pos": args.pos,
                "relative_position": relative_position,
                "predicted_pos": args.pos + relative_position,
                "tissue": TISSUES[model_num],
                "model_num": model_num,
                "ensemble_members": 3,
                "ref_splice_probability": ref_value,
                "alt_splice_probability_aligned": alt_value,
                "delta_alt_minus_ref": alt_value - ref_value,
                "deletion_padding_position": bool(args.ref != args.alt and relative_position == 1 and len(args.ref) > len(args.alt)),
            })

    output = Path(args.output)
    output.parent.mkdir(parents=True, exist_ok=True)
    frame = pd.DataFrame(rows)
    frame.to_csv(output, index=False)
    summary = {}
    for tissue, group in frame.groupby("tissue", sort=False):
        summary[tissue] = {
            "max_gain": group.loc[group.delta_alt_minus_ref.idxmax()].to_dict(),
            "max_loss": group.loc[group.delta_alt_minus_ref.idxmin()].to_dict(),
            "target_plus_199": group.loc[group.relative_position == 199].iloc[0].to_dict(),
        }
    output.with_suffix(".summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2, default=str))


if __name__ == "__main__":
    main()
