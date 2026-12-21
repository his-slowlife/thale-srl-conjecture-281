#!/usr/bin/env python3
"""Genome-wide GRCh38 BLAST spacer off-target screen and ViennaRNA 2.8.0 secondary-structure triage
for the 165 full-haplotype-reconstructed SRL rs58255304 pegRNA candidates.

This script requires an external local GRCh38 FASTA and BLAST database (e.g., NCBI
GCA_000001405.15_GRCh38_no_alt_analysis_set.fna) and ViennaRNA. It is not rerun in CI;
its compact outputs under analysis/prehost_design/editing/offtarget/ are hash-checked.
"""
from __future__ import annotations

import argparse
import csv
import datetime as dt
import hashlib
import json
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path

import RNA  # ViennaRNA

ROOT = Path(__file__).resolve().parents[2]
EDITING_DIR = ROOT / "analysis/prehost_design/editing"
OUT_DIR = EDITING_DIR / "offtarget"

# Standard 76-nt SpCas9 pegRNA scaffold (Anzalone et al. 2019; without epegRNA 3' tevopreQ1 motif)
SPCAS9_SCAFFOLD_DNA = "GTTTTAGAGCTAGAAATAGCAAGTTAAAATAAGGCTAGTCCGTTATCAACTTGAAAAAGTGGCACCGAGTCGGTGC"

COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")


def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]


def pair_table_to_dict(dotbracket: str) -> dict[int, int]:
    stack = []
    pairs = {}
    for i, ch in enumerate(dotbracket):
        if ch == "(":
            stack.append(i)
        elif ch == ")":
            j = stack.pop()
            pairs[j] = i
            pairs[i] = j
    return pairs


def load_fasta_dict(fasta_path: Path) -> dict[str, str]:
    seqs: dict[str, list[str]] = {}
    cur = None
    with fasta_path.open() as fh:
        for line in fh:
            if line.startswith(">"):
                cur = line[1:].split()[0]
                seqs[cur] = []
            elif cur is not None:
                seqs[cur].append(line.strip().upper())
    return {k: "".join(v) for k, v in seqs.items()}


def run_blast_screen(spacers: list[str], db_path: Path, fasta_path: Path, word_size: int = 7) -> dict[str, dict]:
    print(f"Loading GRCh38 FASTA from {fasta_path}...", flush=True)
    genome = load_fasta_dict(fasta_path)
    print(f"Loaded {len(genome)} reference sequences.", flush=True)

    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        qpath = Path(tf.name)
        for i, sp in enumerate(spacers):
            tf.write(f">sp_{i}_{sp}\n{sp}\n")

    cmd = [
        "blastn",
        "-task", "blastn-short",
        "-db", str(db_path),
        "-query", str(qpath),
        "-word_size", str(word_size),
        "-dust", "no",
        "-soft_masking", "false",
        "-evalue", "1000",
        "-max_target_seqs", "50000",
        "-perc_identity", "75",
        "-num_threads", "4",
        "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore",
    ]
    print("Running blastn-short...", flush=True)
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    qpath.unlink(missing_ok=True)

    # Deduplicate candidate genomic 20-nt protospacer + 3-nt PAM sites per spacer
    seen_sites: dict[str, set[tuple[str, int, str]]] = defaultdict(set)
    hits_by_spacer: dict[str, list[dict]] = {sp: [] for sp in spacers}

    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 12:
            continue
        qid, sseqid = parts[0], parts[1]
        gapopen = int(parts[5])
        if gapopen != 0:
            continue
        sp = qid.split("_", 2)[2]
        qstart, qend = int(parts[6]), int(parts[7])
        sstart, send = int(parts[8]), int(parts[9])
        seq = genome.get(sseqid)
        if seq is None:
            continue

        if sstart <= send:
            strand = "+"
            # 0-based start of the 20-nt protospacer corresponding to qstart=1
            p0 = (sstart - 1) - (qstart - 1)
            if p0 < 0 or p0 + 23 > len(seq):
                continue
            key = (sseqid, p0, strand)
            if key in seen_sites[sp]:
                continue
            seen_sites[sp].add(key)
            proto = seq[p0:p0 + 20]
            pam = seq[p0 + 20:p0 + 23]
            pos1 = p0 + 1
        else:
            strand = "-"
            # sstart corresponds to qstart on minus strand; qstart=1 is at 0-based sstart-1 + (qstart-1)
            p_end_excl = sstart + (qstart - 1)
            p0 = p_end_excl - 20
            if p0 - 3 < 0 or p_end_excl > len(seq):
                continue
            key = (sseqid, p0, strand)
            if key in seen_sites[sp]:
                continue
            seen_sites[sp].add(key)
            proto = revcomp(seq[p0:p_end_excl])
            pam = revcomp(seq[p0 - 3:p0])
            pos1 = p0 + 1

        if len(proto) != 20 or len(pam) != 3 or "N" in proto or "N" in pam:
            continue
        mm_total = sum(1 for a, b in zip(sp, proto) if a != b)
        if mm_total > 3:
            continue
        mm_seed = sum(1 for a, b in zip(sp[8:], proto[8:]) if a != b)  # 12-nt PAM-proximal seed
        pam_class = "NGG" if pam[1:] == "GG" else ("NAG" if pam[1:] == "AG" else "other")
        if pam_class == "other":
            continue
        on_target = (sseqid == "chr16" and 4206600 <= pos1 <= 4206900)
        hits_by_spacer[sp].append({
            "chrom": sseqid,
            "pos_1based": pos1,
            "strand": strand,
            "protospacer": proto,
            "pam": pam,
            "pam_class": pam_class,
            "mm_total": mm_total,
            "mm_seed_12nt": mm_seed,
            "on_target": on_target,
        })

    summaries = {}
    for sp in spacers:
        all_h = hits_by_spacer[sp]
        ot_h = [h for h in all_h if not h["on_target"]]
        on_h = [h for h in all_h if h["on_target"]]
        counts = {
            "on_target_hits_mm0_ngg": sum(1 for h in on_h if h["mm_total"] == 0 and h["pam_class"] == "NGG"),
            "on_target_hits_mm1_ngg": sum(1 for h in on_h if h["mm_total"] == 1 and h["pam_class"] == "NGG"),
            "ot_ngg_mm0": sum(1 for h in ot_h if h["pam_class"] == "NGG" and h["mm_total"] == 0),
            "ot_ngg_mm1": sum(1 for h in ot_h if h["pam_class"] == "NGG" and h["mm_total"] == 1),
            "ot_ngg_mm2": sum(1 for h in ot_h if h["pam_class"] == "NGG" and h["mm_total"] == 2),
            "ot_ngg_mm3": sum(1 for h in ot_h if h["pam_class"] == "NGG" and h["mm_total"] == 3),
            "ot_nag_mm0": sum(1 for h in ot_h if h["pam_class"] == "NAG" and h["mm_total"] == 0),
            "ot_nag_mm1": sum(1 for h in ot_h if h["pam_class"] == "NAG" and h["mm_total"] == 1),
            "ot_nag_mm2": sum(1 for h in ot_h if h["pam_class"] == "NAG" and h["mm_total"] == 2),
            "ot_nag_mm3": sum(1 for h in ot_h if h["pam_class"] == "NAG" and h["mm_total"] == 3),
            "ot_ngg_seed0_mm_le3": sum(1 for h in ot_h if h["pam_class"] == "NGG" and h["mm_seed_12nt"] == 0),
        }
        ot_sorted = sorted(ot_h, key=lambda h: (0 if h["pam_class"] == "NGG" else 1, h["mm_total"], h["mm_seed_12nt"], h["chrom"], h["pos_1based"]))
        top_ot = "; ".join(
            f"{h['chrom']}:{h['pos_1based']}({h['strand']},{h['pam_class']},mm={h['mm_total']},seed_mm={h['mm_seed_12nt']})"
            for h in ot_sorted[:3]
        )
        summaries[sp] = {**counts, "top_offtargets": top_ot, "offtarget_total_le3_ngg_nag": len(ot_h)}
    return summaries


def fold_pegrna(spacer: str, rtt: str, pbs: str, native_scaf_pairs: set[tuple[int, int]]) -> dict:
    # Full pegRNA: 5'- spacer (20) + scaffold (76) + RTT + PBS -3'
    full_dna = spacer + SPCAS9_SCAFFOLD_DNA + rtt + pbs
    full_rna = full_dna.replace("T", "U")
    ext_rna = (rtt + pbs).replace("T", "U")

    fc = RNA.fold_compound(full_rna)
    struct, mfe = fc.mfe()
    fc.exp_params_rescale(mfe)
    _, pf_energy = fc.pf()
    ens_div = fc.mean_bp_distance()
    bpp = fc.bpp()  # 1-indexed triangular matrix

    ext_struct, ext_mfe = RNA.fold(ext_rna)

    pairs = pair_table_to_dict(struct)
    sp_start, sp_end = 0, len(spacer)
    scaf_start, scaf_end = sp_end, sp_end + len(SPCAS9_SCAFFOLD_DNA)
    rtt_start, rtt_end = scaf_end, scaf_end + len(rtt)
    pbs_start, pbs_end = rtt_end, rtt_end + len(pbs)

    # Spacer-to-extension (RTT+PBS) pairing in MFE
    sp_ext_bp = sum(1 for i in range(sp_start, sp_end) if i in pairs and pairs[i] >= rtt_start)
    sp_pbs_bp = sum(1 for i in range(sp_start, sp_end) if i in pairs and pairs[i] >= pbs_start)
    pbs_unpaired_mfe = sum(1 for i in range(pbs_start, pbs_end) if i not in pairs)

    # Partition-function mean unpaired probability across PBS
    n = len(full_rna)
    pbs_unpaired_probs = []
    for pos0 in range(pbs_start, pbs_end):
        i = pos0 + 1
        p_paired = 0.0
        for j in range(1, i):
            p_paired += bpp[j][i]
        for j in range(i + 1, n + 1):
            p_paired += bpp[i][j]
        pbs_unpaired_probs.append(max(0.0, 1.0 - p_paired))
    pbs_mean_unpaired_prob = sum(pbs_unpaired_probs) / len(pbs_unpaired_probs)

    # Scaffold native base-pair retention
    retained = 0
    for a, b in native_scaf_pairs:
        if pairs.get(scaf_start + a) == scaf_start + b:
            retained += 1
    scaf_retention = retained / len(native_scaf_pairs) if native_scaf_pairs else 1.0

    return {
        "pegrna_length_nt": len(full_rna),
        "mfe_kcal_mol": round(mfe, 2),
        "ext_mfe_kcal_mol": round(ext_mfe, 2),
        "ensemble_diversity": round(ens_div, 2),
        "spacer_ext_bp_count": sp_ext_bp,
        "spacer_pbs_bp_count": sp_pbs_bp,
        "spacer_ext_bp_frac": round(sp_ext_bp / len(spacer), 4),
        "pbs_unpaired_frac_mfe": round(pbs_unpaired_mfe / len(pbs), 4),
        "pbs_mean_unpaired_prob_pf": round(pbs_mean_unpaired_prob, 4),
        "scaffold_native_bp_retention": round(scaf_retention, 4),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--db", type=Path, default=Path("/tmp/grch38_ref/grch38_db"))
    parser.add_argument("--fasta", type=Path, default=Path("/tmp/grch38_ref/GRCh38_no_alt.fna"))
    parser.add_argument("--gzip-sha256", type=str, default="fb4243ebb014caf27111f24dd62b7ce42160f28581da6f8fcd6cba5977778d02")
    parser.add_argument("--word-size", type=int, default=7)
    args = parser.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    with (EDITING_DIR / "pegrna_algorithmic_candidates.csv").open() as fh:
        all_rows = list(csv.DictReader(fh))
    passed_rows = [r for r in all_rows if r["sequence_reconstruction"] == "passed_full_haplotype"]
    assert len(passed_rows) == 165, f"Expected 165 passing pegRNAs, got {len(passed_rows)}"

    unique_spacers = sorted({r["spacer_5_3"] for r in passed_rows})
    print(f"Screening {len(unique_spacers)} unique spacers across {len(passed_rows)} passing pegRNAs...", flush=True)

    blast_ver = subprocess.run(["blastn", "-version"], capture_output=True, text=True, check=True).stdout.splitlines()[0].strip()
    ot_by_spacer = run_blast_screen(unique_spacers, args.db, args.fasta, word_size=args.word_size)

    # Native scaffold structure
    scaf_struct, scaf_mfe = RNA.fold(SPCAS9_SCAFFOLD_DNA.replace("T", "U"))
    scaf_pair_dict = pair_table_to_dict(scaf_struct)
    native_scaf_pairs = {(a, b) for a, b in scaf_pair_dict.items() if a < b}

    # Write per-spacer CSV
    sp_rows = []
    for sp in unique_spacers:
        dirs = sorted({r["direction"] for r in passed_rows if r["spacer_5_3"] == sp})
        n_cands = sum(1 for r in passed_rows if r["spacer_5_3"] == sp)
        sp_rows.append({
            "spacer_5_3": sp,
            "directions": ";".join(dirs),
            "passing_pegrna_candidates": n_cands,
            **ot_by_spacer[sp],
        })
    with (OUT_DIR / "editing_spacer_offtargets.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, lineterminator="\n", fieldnames=list(sp_rows[0].keys()))
        w.writeheader()
        w.writerows(sp_rows)

    # Fold all 165 pegRNAs and combine
    combined_rows = []
    for r in passed_rows:
        sp = r["spacer_5_3"]
        ot = ot_by_spacer[sp]
        st = fold_pegrna(sp, r["RT_template_5_3"], r["PBS_5_3"], native_scaf_pairs)
        flags = []
        if ot["ot_ngg_mm0"] + ot["ot_ngg_mm1"] + ot["ot_ngg_mm2"] > 0:
            flags.append("offtarget_ngg_le2mm")
        if ot["ot_ngg_seed0_mm_le3"] > 0:
            flags.append("offtarget_ngg_seed_exact")
        if st["spacer_pbs_bp_count"] >= 6:
            flags.append("high_spacer_pbs_self_pairing")
        if st["pbs_mean_unpaired_prob_pf"] < 0.20:
            flags.append("low_pbs_accessibility_pf")
        if st["scaffold_native_bp_retention"] < 0.80:
            flags.append("disrupted_scaffold_fold")
        if r["contains_polyT_4plus"] == "True":
            flags.append("polyT_4plus")

        combined_rows.append({
            "guide_id": r["guide_id"],
            "direction": r["direction"],
            "algorithmic_screen_rank": int(r["algorithmic_screen_rank"]),
            "strand": r["strand"],
            "spacer_5_3": sp,
            "PAM_5_3": r["PAM_5_3"],
            "PBS_length_nt": int(r["PBS_length_nt"]),
            "RT_template_length_nt": int(r["RT_template_length_nt"]),
            "ot_ngg_mm0": ot["ot_ngg_mm0"],
            "ot_ngg_mm1": ot["ot_ngg_mm1"],
            "ot_ngg_mm2": ot["ot_ngg_mm2"],
            "ot_ngg_mm3": ot["ot_ngg_mm3"],
            "ot_nag_mm0_to_2": ot["ot_nag_mm0"] + ot["ot_nag_mm1"] + ot["ot_nag_mm2"],
            "ot_ngg_seed0_mm_le3": ot["ot_ngg_seed0_mm_le3"],
            **st,
            "triage_flag_count": len(flags),
            "triage_flags": ";".join(flags) if flags else "none",
        })

    combined_rows.sort(key=lambda x: (x["direction"], x["triage_flag_count"], x["ot_ngg_mm0"] + x["ot_ngg_mm1"] + x["ot_ngg_mm2"], -x["pbs_mean_unpaired_prob_pf"], x["algorithmic_screen_rank"]))
    with (OUT_DIR / "editing_offtarget_and_structure.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, lineterminator="\n", fieldnames=list(combined_rows[0].keys()))
        w.writeheader()
        w.writerows(combined_rows)

    summary = {
        "status": "computational_offtarget_and_secondary_structure_triage_not_cellular_validation",
        "generated_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "reference_genome": {
            "name": "NCBI GCA_000001405.15_GRCh38_no_alt_analysis_set",
            "url": "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz",
            "compressed_sha256": args.gzip_sha256,
            "sequences": 195,
        },
        "tools": {
            "blastn": blast_ver,
            "blast_parameters": f"-task blastn-short -word_size {args.word_size} -dust no -soft_masking false -evalue 1000 -max_target_seqs 50000 -perc_identity 75",
            "blast_sensitivity_note": "word_size=7 guarantees exact recall of all 0- and 1-mismatch 20-nt hits and nearly all 2-mismatch hits (a 2-mismatch hit with mismatches at positions 7 and 14 has max exact run 6 nt); gapped bulge off-targets are not scored.",
            "viennarna_version": RNA.__version__,
            "scaffold_sequence_dna_76nt": SPCAS9_SCAFFOLD_DNA,
            "scaffold_native_mfe_kcal_mol": round(scaf_mfe, 2),
            "scaffold_native_bp_count": len(native_scaf_pairs),
            "epegRNA_3prime_motif_included": False,
        },
        "counts": {
            "passing_pegrna_candidates": len(combined_rows),
            "unique_spacers_screened": len(unique_spacers),
            "spacers_with_zero_ngg_le2mm_offtargets": sum(1 for r in sp_rows if r["ot_ngg_mm0"] + r["ot_ngg_mm1"] + r["ot_ngg_mm2"] == 0),
            "spacers_with_ngg_mm0_offtargets": sum(1 for r in sp_rows if r["ot_ngg_mm0"] > 0),
            "spacers_with_ngg_mm1_offtargets": sum(1 for r in sp_rows if r["ot_ngg_mm1"] > 0),
            "spacers_with_ngg_mm2_offtargets": sum(1 for r in sp_rows if r["ot_ngg_mm2"] > 0),
            "candidates_with_zero_triage_flags": sum(1 for r in combined_rows if r["triage_flag_count"] == 0),
            "candidates_with_intact_scaffold_ge_0_80": sum(1 for r in combined_rows if r["scaffold_native_bp_retention"] >= 0.80),
            "candidates_with_high_spacer_pbs_pairing_ge_6bp": sum(1 for r in combined_rows if r["spacer_pbs_bp_count"] >= 6),
        },
        "spacer_offtarget_table": sp_rows,
        "top_5_per_direction": {
            d: [r for r in combined_rows if r["direction"] == d][:5]
            for d in sorted({r["direction"] for r in combined_rows})
        },
    }
    (OUT_DIR / "editing_offtarget_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("DONE! Spacers:", len(unique_spacers), "Zero-flag candidates:", summary["counts"]["candidates_with_zero_triage_flags"])
    for r in sp_rows:
        print(f"  {r['spacer_5_3']} ({r['passing_pegrna_candidates']} cands): NGG mm0={r['ot_ngg_mm0']} mm1={r['ot_ngg_mm1']} mm2={r['ot_ngg_mm2']} mm3={r['ot_ngg_mm3']} seed0={r['ot_ngg_seed0_mm_le3']} | NAG mm<=2={r['ot_nag_mm0']+r['ot_nag_mm1']+r['ot_nag_mm2']}")


if __name__ == "__main__":
    main()
