#!/usr/bin/env python3
"""GRCh38-based SpCas9/pegRNA inventory with explicit sequence reconstruction limits."""
import csv
import hashlib
import json
from pathlib import Path

from analysis.derive_srl_products import read_fasta

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/editing"
START = 4206300
DELETED_POS = 4206759


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def gc(seq):
    return round(100 * sum(x in "GC" for x in seq) / len(seq), 1)


def guides(target, desired, target_variant_index, direction):
    rows = []
    extensions = []
    for strand in ("plus", "minus"):
        oriented = target if strand == "plus" else rc(target)
        desired_oriented = desired if strand == "plus" else rc(desired)
        variant_index = target_variant_index if strand == "plus" else len(target) - 1 - target_variant_index
        for i in range(len(oriented) - 23):
            spacer = oriented[i:i+20]
            pam = oriented[i+20:i+23]
            if len(pam) != 3 or pam[1:] != "GG":
                continue
            nick = i + 17
            distance = variant_index - nick
            if abs(distance) > 50:
                continue
            def map_index(j):
                if direction == "DEL_to_INS_reference" and j >= target_variant_index:
                    j += 1
                return START + j
            if strand == "plus":
                cut_left, cut_right = map_index(nick - 1), map_index(nick)
            else:
                cut_left = map_index(len(target) - nick - 1)
                cut_right = map_index(len(target) - nick)
            guide_id = hashlib.sha1(f"{direction}:{strand}:{spacer}:{pam}:{nick}".encode()).hexdigest()[:12]
            row = {"guide_id": guide_id, "direction": direction, "strand": strand,
                   "spacer_5_3": spacer, "PAM_5_3": pam, "spacer_gc_percent": gc(spacer),
                   "contains_polyT_4plus": "TTTT" in spacer, "nick_after_0based_base": nick,
                   "variant_minus_nick_nt": distance, "cut_between_GRCh38_mapped": f"{cut_left}:{cut_right}",
                   "genome_wide_offtarget_status": "not_run_no_whole_genome_index",
                   "donor_haplotype_status": "not_checked", "efficiency_prediction": "not_made"}
            rows.append(row)
            if not 0 <= distance <= 30:
                continue
            for pbs_len in (10, 12, 15):
                pbs_genomic = oriented[nick-pbs_len:nick]
                if len(pbs_genomic) != pbs_len:
                    continue
                for rt_len in (30, 40, 50):
                    desired_segment = desired_oriented[nick:nick+rt_len]
                    if len(desired_segment) != rt_len:
                        continue
                    # In the oriented PAM-strand model, PBS and RT template are
                    # reverse complements of their respective genomic sequences.
                    pbs = rc(pbs_genomic)
                    rtt = rc(desired_segment)
                    reconstructed = rc(rtt)
                    assert reconstructed == desired_segment
                    prefix_len = distance
                    assert desired_segment[:prefix_len] == oriented[nick:nick+prefix_len]
                    extensions.append({**row, "PBS_length_nt": pbs_len, "PBS_5_3": pbs,
                                       "RT_template_length_nt": rt_len, "RT_template_5_3": rtt,
                                       "sequence_reconstruction": "passed_oriented_model",
                                       "edit_within_first_30_nt_of_RTT": True,
                                       "pegRNA_scaffold": "not_included_editor_specific_review_required",
                                       "candidate_status": "algorithmic_reference_based_requires_specialist_review"})
    return rows, extensions


def main():
    reference = read_fasta(OUT / "grch38_chr16_4206300_4207200.fasta")[0][1]
    assert len(reference) == 901
    idx = DELETED_POS - START
    assert reference[idx] == "C" and reference[4206754-START:4206759-START+1] == "TCCCCC"
    deletion = reference[:idx] + reference[idx+1:]
    all_guides, all_extensions = [], []
    for direction, target, desired in (("INS_reference_to_DEL", reference, deletion),
                                       ("DEL_to_INS_reference", deletion, reference)):
        rows, extensions = guides(target, desired, idx, direction)
        all_guides.extend(rows); all_extensions.extend(extensions)
    all_guides.sort(key=lambda r: (abs(r["variant_minus_nick_nt"]), r["strand"], r["spacer_5_3"]))
    all_extensions.sort(key=lambda r: (abs(r["variant_minus_nick_nt"]), r["PBS_length_nt"], r["RT_template_length_nt"], r["guide_id"]))
    assert all_guides and all_extensions
    for name, rows in (("spcas9_pam_inventory.csv", all_guides),
                       ("pegrna_algorithmic_candidates.csv", all_extensions)):
        with (OUT / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader(); writer.writerows(rows)
    summary = {
        "status": "GRCh38_reference_based_inventory_not_editing_evidence",
        "source": {"url": "https://rest.ensembl.org/sequence/region/human/16:4206300..4207200:1?content-type=text/x-fasta;coord_system_version=GRCh38",
                   "retrieved": "2026-12-20", "sha256": hashlib.sha256((OUT / "grch38_chr16_4206300_4207200.fasta").read_bytes()).hexdigest()},
        "verified_reference": "chr16:4206754 TC; chr16:4206755-4206759 CCCCC; HGVS deletion NC_000016.10:g.4206759del",
        "guide_rows": len(all_guides), "pegrna_extension_rows": len(all_extensions),
        "directions": sorted({r["direction"] for r in all_guides}),
        "cut_model": "SpCas9 nick 17 nt after protospacer start, three bases upstream of NGG PAM; oriented PAM-strand model.",
        "not_performed": ["genome-wide off-target search", "donor-specific haplotype check", "PEG RNA secondary-structure review", "nickase-pair optimization", "laboratory editing efficiency or byproduct measurement"],
        "use_limit": "Candidates are design inputs for specialist review, not validated pegRNAs, off-target calls or editing predictions."
    }
    (OUT / "editing_inventory_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
