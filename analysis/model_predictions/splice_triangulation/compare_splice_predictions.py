#!/usr/bin/env python3
"""Validate raw outputs and build the non-confirmatory splice comparison table."""
import csv
from pathlib import Path

HERE = Path(__file__).resolve().parent
FIELDS = [
    "model", "version", "context", "annotation_or_track", "feature",
    "coordinate", "relative_position", "reference_output", "deletion_output",
    "effect_metric", "effect_value", "direction_for_DEL", "mask", "limitation",
]


def read_csv(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle))


def spliceai_info(path):
    for line in path.read_text().splitlines():
        if line.startswith("chr"):
            record = line.split("\t")
            assert record[:5] == ["chr16", "4206754", "rs58255304", "TC", "T"]
            return record[7].split("=")[1].split("|")
    raise AssertionError("No SpliceAI variant record")


def pangolin_cli(path):
    row = read_csv(path)[0]
    values = []
    for item in row["Pangolin"].split("|")[1:]:
        if item.startswith("Warnings:") or ":" not in item:
            continue
        position, value = item.rsplit(":", 1)
        values.append((int(position), float(value)))
    return values


def add(rows, **kwargs):
    row = {key: "" for key in FIELDS}
    row.update(kwargs)
    assert set(row) == set(FIELDS)
    rows.append(row)


def main():
    raw_spliceai = spliceai_info(HERE / "raw/spliceai_rs58255304.vcf")
    masked_spliceai = spliceai_info(HERE / "raw/spliceai_rs58255304_masked.vcf")
    assert raw_spliceai[0] == "T" and raw_spliceai[1] == "SRL"
    assert raw_spliceai[5] == "0.14" and raw_spliceai[9] == "199"
    assert raw_spliceai[5] != masked_spliceai[5] and masked_spliceai[5] == "0.00"

    sa = read_csv(HERE / "spliceai_rs58255304_per_base.csv")
    sa_target = next(x for x in sa if int(x["relative_position"]) == 199)
    sa_full = next(x for x in sa if int(x["relative_position"]) == -27)
    assert round(-float(sa_target["delta_donor_alt_minus_ref"]), 2) == 0.14
    assert round(-float(sa_full["delta_donor_alt_minus_ref"]), 2) == -0.04

    pangolin_raw = pangolin_cli(HERE / "raw/pangolin_rs58255304.csv")
    pangolin_masked = pangolin_cli(HERE / "raw/pangolin_rs58255304_masked.csv")
    assert max(pangolin_raw, key=lambda x: x[1]) == (-27, 0.22)
    assert min(pangolin_raw, key=lambda x: x[1]) == (199, -0.06)
    assert max(pangolin_masked, key=lambda x: x[1]) == (-27, 0.22)
    assert min(pangolin_masked, key=lambda x: x[1])[1] == 0
    assert all(position != 199 for position, _ in pangolin_masked)

    pangolin = read_csv(HERE / "pangolin_rs58255304_per_tissue.csv")
    assert len(pangolin) == 4008  # Official pyfastx inclusive slice yields 1002 scored positions per tissue.
    for tissue in ("heart", "liver", "brain", "testis"):
        target = next(x for x in pangolin if x["tissue"] == tissue and int(x["relative_position"]) == 199)
        assert float(target["delta_alt_minus_ref"]) < 0
    assert round(min(float(x["delta_alt_minus_ref"]) for x in pangolin
                     if int(x["relative_position"]) == 199), 2) == -0.06
    assert round(max(float(x["delta_alt_minus_ref"]) for x in pangolin
                     if int(x["relative_position"]) == -27), 2) == 0.22
    padding = [x for x in pangolin if int(x["relative_position"]) == 1]
    assert all(x["deletion_padding_position"] == "True" and float(x["alt_splice_probability_aligned"]) == 0
               for x in padding)

    mmsplice = read_csv(HERE / "raw/mmsplice_rs58255304.csv")
    assert len(mmsplice) == 1
    mm = mmsplice[0]
    assert mm["ID"] == "chr16:4206754:TC>T" and mm["transcript_id"] == "ENST00000572111.1"
    assert abs(float(mm["delta_logit_psi"])) < 0.03

    rows = []
    for label, record, feature in (
        ("upstream donor at reconstructed 857-aa junction", sa_target, "upstream_donor"),
        ("full-exon donor", sa_full, "full_exon_donor"),
    ):
        add(rows, model="SpliceAI", version="1.3.1", context="sequence-only; no tissue",
            annotation_or_track="bundled GENCODE v24 canonical SRL", feature=feature,
            coordinate=f"chr16:{record['predicted_pos']}", relative_position=record["relative_position"],
            reference_output=record["ref_donor"], deletion_output=record["alt_donor_aligned"],
            effect_metric="delta_donor_probability_ALT_minus_REF",
            effect_value=record["delta_donor_alt_minus_ref"],
            direction_for_DEL="decrease" if float(record["delta_donor_alt_minus_ref"]) < 0 else "increase",
            mask="raw", limitation="Site probability change; not junction usage or measured RNA")

    for tissue in ("heart", "liver", "brain", "testis"):
        for relative, feature in ((199, "upstream_donor"), (-27, "full_exon_donor")):
            record = next(x for x in pangolin if x["tissue"] == tissue
                          and int(x["relative_position"]) == relative)
            add(rows, model="Pangolin", version="1.0.2", context=f"{tissue} P(splice), 3-model ensemble",
                annotation_or_track="GENCODE v38 Ensembl_canonical SRL", feature=feature,
                coordinate=f"chr16:{record['predicted_pos']}", relative_position=relative,
                reference_output=record["ref_splice_probability"],
                deletion_output=record["alt_splice_probability_aligned"],
                effect_metric="delta_splice_probability_ALT_minus_REF",
                effect_value=record["delta_alt_minus_ref"],
                direction_for_DEL="decrease" if float(record["delta_alt_minus_ref"]) < 0 else "increase",
                mask="raw", limitation="Splice probability, not donor/acceptor classification or measured junction use")

    add(rows, model="MMSplice", version="2.3.0", context="sequence-only; no tissue",
        annotation_or_track="GENCODE v38 SRL, all included transcripts", feature="exon_inclusion",
        coordinate=mm["exons"], relative_position="",
        effect_metric="delta_logit_psi", effect_value=mm["delta_logit_psi"],
        direction_for_DEL="near-zero increase in exon-inclusion score", mask="not_applicable",
        limitation="Scores inclusion of the ENST00000572111.1 exon, not the reconstructed upstream junction")

    # The canonical AlphaGenome table is one directory above the splice package after installation.
    alpha_path = HERE.parent / "target_upstream_junction_summary.csv"
    if alpha_path.exists():
        alpha = [x for x in read_csv(alpha_path) if x["imputation_mode"] == "observed"]
        assert len(alpha) == 3
        for record in alpha:
            add(rows, model="AlphaGenome 2", version="client 2.1.0", context=record["condition"],
                annotation_or_track=record["track"], feature="upstream_junction",
                coordinate=record["junction"], relative_position="199 from variant to alternative exon start",
                reference_output=record["ref_count"], deletion_output=record["alt_count"],
                effect_metric="log_ALT_REF_junction_count", effect_value=record["log_alt_ref"],
                direction_for_DEL="decrease", mask="not_applicable",
                limitation="Predicted count with track-specific pseudocount and calibration; low-count fragility")

    output = HERE / "splice_prediction_comparison.csv"
    with open(output, "w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=FIELDS, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    print(f"Wrote {len(rows)} comparison rows to {output}")
    print("PASS raw/full-precision concordance, masking sensitivity, target direction, and MMSplice near-zero check")


if __name__ == "__main__":
    main()
