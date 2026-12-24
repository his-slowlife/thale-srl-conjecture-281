#!/usr/bin/env python3
"""Compile a reproducible short-RTT (13-24 nt) pegRNA inventory for the top 3
consensus spacers from the committed PRIDICT2.0 raw outputs, GRCh38 off-target
screen, and PrimeDesign lead PE3/PE3b ngRNAs.

Outputs:
    analysis/prehost_design/second_tool_comparison/short_rtt_inventory.csv
"""

from __future__ import annotations

import csv
import gzip
import pathlib
from typing import Dict, List, Tuple

BASE = pathlib.Path(__file__).resolve().parent
RAW_PRIDICT = BASE / "raw_outputs" / "pridict2"
OFFTARGET_CSV = BASE / "offtarget_new_candidates" / "candidate_offtarget_summary.csv"
OUT_CSV = BASE / "short_rtt_inventory.csv"

# Top 3 consensus spacers (genomic 5->3) and their PRIDICT2.0 U6-5'G forms.
# Minus-strand SpCas9 nick sits 3 bp 5' of PAM (on minus strand = footprint_start + 3).
# Coordinates on GRCh38 chr16: rs58255304 G-run = 4206755-4206759; rs76859811 = 4206753.
SPACER_META: Dict[str, Dict[str, object]] = {
    "GGCCCGAGGAGGGACATCAG": {
        "genomic_spacer": "AGCCCGAGGAGGGACATCAG",
        "footprint": "4206759-4206778(minus)",
        "nick_pos_grch38": 4206761,  # 3 bp upstream of PAM (4206756-4206758); RTT extends downward from 4206761
        "homopolymer_note": "Rank #1 K562 in both right-aligned (4206759) and left-aligned (4206755) INS->DEL encodings; 5'-A replaced by G for U6 transcription in PRIDICT2.0",
    },
    "GGAGCCCGAGGAGGGACATC": {
        "genomic_spacer": "GGAGCCCGAGGAGGGACATC",
        "footprint": "4206761-4206780(minus)",
        "nick_pos_grch38": 4206763,
        "homopolymer_note": "Rank #1 HEK293T in both right-aligned (4206759) and left-aligned (4206755) INS->DEL encodings",
    },
    "GAGCCCGAGGAGGGACATCA": {
        "genomic_spacer": "GAGCCCGAGGAGGGACATCA",
        "footprint": "4206760-4206779(minus)",
        "nick_pos_grch38": 4206762,
        "homopolymer_note": "Top-3 K562 in both directions; intermediate nick distance (3 nt)",
    },
}

FILES: List[Tuple[str, str]] = [
    ("INS_to_DEL_right_aligned", "SRL_INS_reference_to_DEL_pegRNA_Pridict_full.csv.gz"),
    ("INS_to_DEL_left_aligned", "SRL_INS_reference_to_DEL_left_aligned_pegRNA_Pridict_full.csv.gz"),
    ("DEL_to_INS", "SRL_DEL_to_INS_reference_pegRNA_Pridict_full.csv.gz"),
]

PBS_KEEP = {10, 12, 13, 14, 15}
RTT_MIN, RTT_MAX = 13, 24
RS76859811_POS = 4206753
RECOMMENDED_NGRNAS = "TCCCCCTGATGTCCCTCCTC (PE3b, 0 NGG<=2mm, 0 seed0); ACTCTGTATTCAATTCCTCC (PE3 +56/+57, 0 NGG<=2mm, 1 seed0 chrX:12922423 TLR8); CCCCTACACACAAGACTTCC (PE3 -75/-76, 0 NGG<=2mm, 1 seed0 chr11:128039798 intergenic)"


def load_offtarget_summary() -> Dict[str, str]:
    out: Dict[str, str] = {}
    with open(OFFTARGET_CSV, encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            seq = row["query_sequence"]
            ngg_le2 = row["exhaustive_ot_ngg_mm_le2"]
            seed0 = row["exhaustive_ot_ngg_seed0_mm_le3"]
            total = row["exhaustive_offtarget_total_le3_ngg_nag"]
            notable = row["exhaustive_notable_offtargets_NGG_le2mm_or_seedexact3mm"] or "none"
            out[seq] = f"NGG<=2mm={ngg_le2}; seed0_<=3mm={seed0}; total_<=3mm(NGG+NAG)={total}; notable={notable}"
    return out


def main() -> None:
    ot_map = load_offtarget_summary()
    rows_out: List[dict] = []

    for direction, fname in FILES:
        fpath = RAW_PRIDICT / fname
        with gzip.open(fpath, "rt", encoding="utf-8") as fh:
            for row in csv.DictReader(fh):
                sp_pridict = row["Spacer-Sequence"]
                if sp_pridict not in SPACER_META:
                    continue
                pbs = int(row["PBSlength"])
                rtt = int(row["RTlength"])
                if pbs not in PBS_KEEP or not (RTT_MIN <= rtt <= RTT_MAX):
                    continue
                meta = SPACER_META[sp_pridict]
                genomic_sp = str(meta["genomic_spacer"])
                nick_pos = int(meta["nick_pos_grch38"])
                # On minus strand, RTT anneals 3' of the nick toward decreasing chr16 coordinates.
                # For DEL_to_INS (+1 bp insertion in RTT), genomic span is rtt - 1; for INS_to_DEL (-1 bp deletion), genomic span is rtt + 1.
                genomic_span = (rtt - 1) if direction == "DEL_to_INS" else (rtt + 1)
                rtt_3prime_grch38 = nick_pos - genomic_span + 1
                overlaps_rs76859811 = rtt_3prime_grch38 <= RS76859811_POS
                rows_out.append(
                    {
                        "direction": direction,
                        "genomic_spacer_5_3": genomic_sp,
                        "pridict2_spacer_5_3": sp_pridict,
                        "grch38_footprint": meta["footprint"],
                        "pbs_length_nt": pbs,
                        "rtt_length_nt": rtt,
                        "rt_overhang_nt": int(row["RToverhanglength"]),
                        "pridict2_hek293t_score": round(float(row["PRIDICT2_0_editing_Score_deep_HEK"]), 3),
                        "pridict2_k562_score": round(float(row["PRIDICT2_0_editing_Score_deep_K562"]), 3),
                        "hek293t_rank_in_run": int(row["HEK_rank"]),
                        "k562_rank_in_run": int(row["K562_rank"]),
                        "rtt_3prime_grch38_pos": rtt_3prime_grch38,
                        "overlaps_rs76859811_chr16_4206753": overlaps_rs76859811,
                        "homopolymer_alignment_note": meta["homopolymer_note"],
                        "grch38_offtarget_summary": ot_map.get(genomic_sp, "not_found"),
                        "recommended_paired_ngrnas": RECOMMENDED_NGRNAS,
                        "pbs_revcomp_5_3": row["PBSrevcomp"],
                        "rtt_revcomp_5_3": row["RTrevcomp"],
                    }
                )

    rows_out.sort(
        key=lambda r: (r["direction"], r["genomic_spacer_5_3"], r["rtt_length_nt"], r["pbs_length_nt"])
    )
    fieldnames = list(rows_out[0].keys())
    with open(OUT_CSV, "w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(rows_out)

    # Print concise summary
    print(f"Wrote {len(rows_out)} rows -> {OUT_CSV}")
    by_dir_sp: Dict[Tuple[str, str], List[dict]] = {}
    for r in rows_out:
        by_dir_sp.setdefault((r["direction"], r["genomic_spacer_5_3"]), []).append(r)
    for (d, sp), grp in sorted(by_dir_sp.items()):
        best_hek = max(grp, key=lambda x: x["pridict2_hek293t_score"])
        best_k562 = max(grp, key=lambda x: x["pridict2_k562_score"])
        rtts = sorted({x["rtt_length_nt"] for x in grp})
        n_rs = sum(1 for x in grp if x["overlaps_rs76859811_chr16_4206753"])
        print(
            f"  {d} | {sp}: n={len(grp)}, RTT={min(rtts)}..{max(rtts)}, rs76859811_overlap={n_rs}/{len(grp)} | "
            f"best HEK={best_hek['pridict2_hek293t_score']} (PBS={best_hek['pbs_length_nt']},RTT={best_hek['rtt_length_nt']}) | "
            f"best K562={best_k562['pridict2_k562_score']} (PBS={best_k562['pbs_length_nt']},RTT={best_k562['rtt_length_nt']})"
        )


if __name__ == "__main__":
    main()
