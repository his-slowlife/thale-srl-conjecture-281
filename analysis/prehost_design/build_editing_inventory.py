#!/usr/bin/env python3
"""GRCh38 SpCas9/pegRNA inventory with full-haplotype reconstruction tests."""
import csv
import hashlib
import json
from pathlib import Path

from analysis.derive_srl_products import read_fasta
from analysis.prehost_design.editing_reconstruction import (
    rc, reconstruct_edited_haplotype, run_self_tests, sha256,
)

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/editing"
START = 4206300
DELETED_POS = 4206759


def gc(seq):
    return round(100 * sum(x in "GC" for x in seq) / len(seq), 1)


def max_homopolymer(seq):
    best = current = 1
    for a, b in zip(seq, seq[1:]):
        current = current + 1 if a == b else 1
        best = max(best, current)
    return best


def guides(target, desired, target_variant_index, direction):
    rows = []
    extensions = []
    for strand in ("plus", "minus"):
        oriented = target if strand == "plus" else rc(target)
        desired_oriented = desired if strand == "plus" else rc(desired)
        if strand == "plus":
            variant_index = target_variant_index
        elif direction == "INS_reference_to_DEL":
            # Existing deleted base: N_target-1-plus_index.
            variant_index = len(target) - 1 - target_variant_index
        else:
            # Reverse insertion is an inter-base target edit. The inserted base
            # in the desired product is N_desired-1-plus_index == N_target-plus_index.
            variant_index = len(target) - target_variant_index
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
                   "genome_wide_offtarget_status": "not_run_no_whole_genome_offtarget_alignment",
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
                    pbs = rc(pbs_genomic)
                    rtt = rc(desired_segment)
                    reconstructed = reconstruct_edited_haplotype(oriented, nick, pbs, rtt)
                    product = reconstructed["sequence"]
                    passed = product == desired_oriented
                    if reconstructed["status"] == "reconstructed" and not passed:
                        failure = "full_haplotype_differs_from_desired_sequence"
                    else:
                        failure = reconstructed["failure"]
                    extensions.append({
                        **row, "PBS_length_nt": pbs_len, "PBS_5_3": pbs,
                        "PBS_gc_percent": gc(pbs), "RT_template_length_nt": rt_len,
                        "RT_template_5_3": rtt, "RTT_max_homopolymer_nt": max_homopolymer(rtt),
                        "sequence_reconstruction": "passed_full_haplotype" if passed else "failed_full_haplotype",
                        "reconstruction_failure": failure,
                        "terminal_anchor_length_nt": reconstructed["anchor_length_nt"],
                        "terminal_anchor_oriented_start": reconstructed["anchor_oriented_start"],
                        "reconstructed_haplotype_sha256": sha256(product) if product is not None else "",
                        "desired_haplotype_sha256": sha256(desired_oriented),
                        "edit_within_first_30_nt_of_RTT": True,
                        "algorithmic_screen_rank": "",
                        "pegRNA_scaffold": "not_included_editor_specific_review_required",
                        "candidate_status": ("algorithmic_sequence_reconstruction_passed_requires_independent_tool_donor_offtarget_review"
                                             if passed else "archive_only_failed_full_haplotype_reconstruction"),
                    })
    return rows, extensions


def main():
    self_tests = run_self_tests()
    reference = read_fasta(OUT / "grch38_chr16_4206300_4207200.fasta")[0][1]
    assert len(reference) == 901
    idx = DELETED_POS - START
    assert reference[idx] == "C" and reference[4206754-START:4206759-START+1] == "TCCCCC"
    deletion = reference[:idx] + reference[idx+1:]
    all_guides, all_extensions = [], []
    for direction, target, desired in (("INS_reference_to_DEL", reference, deletion),
                                       ("DEL_to_INS_reference", deletion, reference)):
        rows, extensions = guides(target, desired, idx, direction)
        all_guides.extend(rows)
        all_extensions.extend(extensions)

    # Transparent heuristic ordering only; it is not an efficiency prediction.
    for direction in ("INS_reference_to_DEL", "DEL_to_INS_reference"):
        rankable = [r for r in all_extensions if r["direction"] == direction
                    and r["sequence_reconstruction"] == "passed_full_haplotype"]
        rankable.sort(key=lambda r: (r["contains_polyT_4plus"], abs(r["variant_minus_nick_nt"]),
                                     abs(r["PBS_length_nt"] - 12), r["RT_template_length_nt"],
                                     -r["terminal_anchor_length_nt"], r["guide_id"]))
        for rank, row in enumerate(rankable, 1):
            row["algorithmic_screen_rank"] = rank
    all_guides.sort(key=lambda r: (r["direction"], abs(r["variant_minus_nick_nt"]),
                                   r["strand"], r["spacer_5_3"]))
    all_extensions.sort(key=lambda r: (r["direction"],
                                       r["sequence_reconstruction"] != "passed_full_haplotype",
                                       r["algorithmic_screen_rank"] if r["algorithmic_screen_rank"] != "" else 10**9,
                                       r["guide_id"], r["PBS_length_nt"], r["RT_template_length_nt"]))
    assert all_guides and all_extensions
    for name, rows in (("spcas9_pam_inventory.csv", all_guides),
                       ("pegrna_algorithmic_candidates.csv", all_extensions)):
        with (OUT / name).open("w", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)

    passed = [r for r in all_extensions if r["sequence_reconstruction"] == "passed_full_haplotype"]
    failed = [r for r in all_extensions if r["sequence_reconstruction"] != "passed_full_haplotype"]
    summary = {
        "status": "GRCh38_reference_based_inventory_not_editing_evidence",
        "source": {"url": "https://rest.ensembl.org/sequence/region/human/16:4206300..4207200:1?content-type=text/x-fasta;coord_system_version=GRCh38",
                   "retrieved": "2026-12-20", "sha256": hashlib.sha256((OUT / "grch38_chr16_4206300_4207200.fasta").read_bytes()).hexdigest()},
        "verified_reference": "chr16:4206754 TC; chr16:4206755-4206759 CCCCC; HGVS deletion NC_000016.10:g.4206759del",
        "guide_rows": len(all_guides), "pegrna_extension_rows": len(all_extensions),
        "full_haplotype_reconstruction": {"passed": len(passed), "failed_or_ambiguous": len(failed),
            "method": "PBS target check; reverse-complemented RTT; unique longest exact terminal homology anchor; complete oriented target-prefix/RT-extension/target-suffix reconstruction; exact comparison with independently constructed desired haplotype.",
            "synthetic_self_tests": self_tests},
        "directions": sorted({r["direction"] for r in all_guides}),
        "cut_model": "SpCas9 nick 17 nt after protospacer start, three bases upstream of NGG PAM; oriented PAM-strand model.",
        "ranking_limit": "Algorithmic screen rank uses only sequence geometry, distance, PBS/RTT length, polyT and terminal anchor. It is not an editing-efficiency prediction.",
        "not_performed": ["genome-wide off-target alignment", "donor-specific haplotype check", "independent prime-editing design tool comparison", "pegRNA scaffold/secondary-structure review", "nickase-pair optimization", "laboratory editing efficiency or byproduct measurement"],
        "use_limit": "Even full-haplotype-passing rows are algorithmic candidates for specialist review, not validated pegRNAs, off-target calls or editing predictions. Failed rows are archive-only and must not be ordered."
    }
    (OUT / "editing_inventory_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
