#!/usr/bin/env python3
"""Reference-wide RNA oligo and in-silico-PCR specificity screening.

This is a BLAST-based sequence screen, not thermodynamic or laboratory proof
of specificity. It uses full-length ungapped alignments with at most two
mismatches. Predicted primer-pair amplicons additionally require an exact
3-prime five-base match, correct orientation and a 50--2500 bp product.
"""
import argparse
import bisect
import csv
import gzip
import hashlib
import json
from pathlib import Path
import shutil
import subprocess

ROOT = Path(__file__).resolve().parents[2]
RNA = ROOT / "analysis/prehost_design/rna"
OUT = RNA / "specificity"
TRANSCRIPT_URL = "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.transcripts.fa.gz"
GENOME_URL = "https://ftp.ensembl.org/pub/release-113/fasta/homo_sapiens/dna/Homo_sapiens.GRCh38.dna.primary_assembly.fa.gz"
OUTFMT = "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen sstrand qseq sseq"
FIELDS = OUTFMT.split()[1:]


def rc(seq):
    return seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(8 * 1024 * 1024):
            h.update(block)
    return h.hexdigest()


def fasta_headers(path):
    headers = {}
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rt") as handle:
        for line in handle:
            if line.startswith(">"):
                header = line[1:].strip()
                headers[header.split()[0].split("|")[0]] = header
    return headers


def read_csv(path):
    with path.open(newline="") as handle:
        return list(csv.DictReader(handle))


def write_csv(path, rows, fieldnames=None):
    if not rows and not fieldnames:
        raise ValueError(f"No rows or columns for {path}")
    columns = fieldnames or list(rows[0])
    with path.open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=columns, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def collect_oligos():
    queries = {}
    pairs = []

    def add(seq, role):
        qid = "O" + hashlib.sha1(seq.encode()).hexdigest()[:16]
        queries.setdefault(qid, {"query_id": qid, "sequence_5_3": seq, "roles": set()})
        queries[qid]["roles"].add(role)
        return qid

    for prefix, filename in (("dpcr", "dpcr_common_primer_pairs.csv"),
                             ("targeted_rnaseq", "targeted_rnaseq_common_primer_pairs.csv")):
        for row in read_csv(RNA / filename):
            assay = f"{prefix}_rank_{row['rank']}"
            left = add(row["left_primer_5_3"], f"{assay}_left_primer")
            right = add(row["right_primer_and_rt_primer_5_3"], f"{assay}_right_primer")
            pairs.append({"assay_id": assay, "architecture": prefix, "left_query_id": left,
                          "right_query_id": right,
                          "expected_upstream_bp": row["upstream_amplicon_bp"],
                          "expected_full_DEL_bp": row["full_DEL_amplicon_bp"]})
    for row in read_csv(RNA / "junction_probe_candidates.csv"):
        add(row["probe_5_3"], f"{row['route']}_junction_probe")
    for row in read_csv(RNA / "short_route_amplicon_alternatives.csv"):
        assay = f"short_{row['route']}"
        left = add(row["left_primer_5_3"], f"{assay}_left_primer")
        right = add(row["right_primer_and_rt_primer_5_3"], f"{assay}_right_primer")
        add(row["probe_5_3"], f"{assay}_junction_probe")
        pairs.append({"assay_id": assay, "architecture": "short_probe_based", "left_query_id": left,
                      "right_query_id": right, "expected_upstream_bp": "", "expected_full_DEL_bp": ""})
    return queries, pairs


def run_blast(query_fasta, database, output, threads):
    command = ["blastn", "-query", str(query_fasta), "-db", str(database),
               "-task", "blastn-short", "-word_size", "7", "-dust", "no",
               "-soft_masking", "false", "-evalue", "1000", "-ungapped",
               "-num_threads", str(threads), "-max_target_seqs", "100000",
               "-max_hsps", "100000", "-outfmt", OUTFMT]
    with output.open("w") as handle:
        subprocess.run(command, stdout=handle, check=True)
    return command


def load_hits(path, queries, reference):
    hits = []
    with path.open(newline="") as handle:
        reader = csv.DictReader(handle, fieldnames=FIELDS, delimiter="\t")
        for raw in reader:
            qlen = int(raw["qlen"])
            if (int(raw["qstart"]) != 1 or int(raw["qend"]) != qlen
                    or int(raw["length"]) != qlen or int(raw["gapopen"]) != 0
                    or int(raw["mismatch"]) > 2):
                continue
            sstart, send = int(raw["sstart"]), int(raw["send"])
            start0, end0 = min(sstart, send) - 1, max(sstart, send)
            hits.append({"reference": reference, "query_id": raw["qseqid"],
                         "sequence_5_3": queries[raw["qseqid"]]["sequence_5_3"],
                         "roles": ";".join(sorted(queries[raw["qseqid"]]["roles"])),
                         "subject_id": raw["sseqid"].split()[0].split("|")[0], "subject_start_0based": start0,
                         "subject_end_0based": end0, "subject_strand": raw["sstrand"],
                         "mismatches": int(raw["mismatch"]), "aligned_length": qlen,
                         "three_prime_5_exact": raw["qseq"][-5:] == raw["sseq"][-5:],
                         "percent_identity": raw["pident"], "evalue": raw["evalue"]})
    hits.sort(key=lambda h: (h["query_id"], h["subject_id"], h["subject_start_0based"], h["subject_strand"]))
    return hits


def predicted_amplicons(pairs, hits, reference, headers):
    by_query_subject = {}
    for hit in hits:
        if hit["three_prime_5_exact"]:
            by_query_subject.setdefault((hit["query_id"], hit["subject_id"]), []).append(hit)
    for values in by_query_subject.values():
        values.sort(key=lambda h: h["subject_start_0based"])
    rows = []
    for pair in pairs:
        subjects = {h["subject_id"] for h in hits if h["query_id"] in
                    (pair["left_query_id"], pair["right_query_id"])}
        pair_count = 0
        for subject in sorted(subjects):
            left = by_query_subject.get((pair["left_query_id"], subject), [])
            right = by_query_subject.get((pair["right_query_id"], subject), [])
            for forward in (True, False):
                first, second = (left, right) if forward else (right, left)
                first_strand, second_strand = ("plus", "minus") if forward else ("minus", "plus")
                second = [h for h in second if h["subject_strand"] == second_strand]
                starts = [h["subject_start_0based"] for h in second]
                for a in first:
                    if a["subject_strand"] != first_strand:
                        continue
                    lo = bisect.bisect_right(starts, a["subject_start_0based"])
                    hi = bisect.bisect_right(starts, a["subject_start_0based"] + 2500)
                    for b in second[lo:hi]:
                        size = b["subject_end_0based"] - a["subject_start_0based"]
                        if not 50 <= size <= 2500 or b["subject_start_0based"] <= a["subject_start_0based"]:
                            continue
                        header = headers.get(subject, subject)
                        on_target = ((reference == "transcriptome" and "|SRL|" in header)
                                     or (reference == "genome" and subject == "16"
                                         and 4206000 <= a["subject_start_0based"] + 1 <= 4207500))
                        rows.append({"reference": reference, **pair, "subject_id": subject,
                                     "subject_header": header, "amplicon_strand": "plus" if forward else "minus",
                                     "amplicon_start_1based": a["subject_start_0based"] + 1,
                                     "amplicon_end_1based": b["subject_end_0based"],
                                     "amplicon_bp": size,
                                     "left_mismatches": a["mismatches"] if forward else b["mismatches"],
                                     "right_mismatches": b["mismatches"] if forward else a["mismatches"],
                                     "SRL_on_target_region": on_target,
                                     "interpretation": "sequence_predicted_amplicon_not_experimental_specificity"})
                        pair_count += 1
                        if pair_count > 10000:
                            raise RuntimeError(f"Excessive predicted amplicons for {pair['assay_id']} {reference}; review low-complexity hits")
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--transcriptome", type=Path, required=True, help="Plain GENCODE v47 transcript FASTA")
    parser.add_argument("--genome", type=Path, required=True, help="Plain Ensembl 113 GRCh38 primary-assembly FASTA")
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--transcriptome-source-sha256", required=True)
    parser.add_argument("--genome-source-sha256", required=True)
    parser.add_argument("--threads", type=int, default=4)
    args = parser.parse_args()
    if not shutil.which("blastn") or not shutil.which("makeblastdb"):
        raise RuntimeError("NCBI blastn and makeblastdb are required")
    OUT.mkdir(parents=True, exist_ok=True)
    args.work_dir.mkdir(parents=True, exist_ok=True)

    queries, pairs = collect_oligos()
    query_rows = [{**q, "roles": ";".join(sorted(q["roles"]))} for q in queries.values()]
    query_rows.sort(key=lambda q: q["query_id"])
    query_fasta = OUT / "oligo_specificity_queries.fasta"
    query_fasta.write_text("".join(f">{q['query_id']}\n{q['sequence_5_3']}\n" for q in query_rows))
    write_csv(OUT / "oligo_query_manifest.csv", query_rows)
    write_csv(OUT / "assay_pair_manifest.csv", pairs)

    headers_by_ref = {"transcriptome": fasta_headers(args.transcriptome), "genome": fasta_headers(args.genome)}
    commands = {}
    all_hits = []
    for reference, fasta in (("transcriptome", args.transcriptome), ("genome", args.genome)):
        database = args.work_dir / reference
        if not (args.work_dir / f"{reference}.nin").exists():
            subprocess.run(["makeblastdb", "-in", str(fasta), "-dbtype", "nucl",
                            "-out", str(database), "-title", f"Thale {reference}"], check=True)
        raw = args.work_dir / f"{reference}_hits.tsv"
        commands[reference] = run_blast(query_fasta, database, raw, args.threads)
        all_hits.extend(load_hits(raw, queries, reference))

    hit_columns = ["reference", "query_id", "sequence_5_3", "roles", "subject_id",
                   "subject_start_0based", "subject_end_0based", "subject_strand", "mismatches",
                   "aligned_length", "three_prime_5_exact", "percent_identity", "evalue"]
    write_csv(OUT / "rna_oligo_specificity_hits.csv", all_hits, hit_columns)
    amplicons = []
    for reference in ("transcriptome", "genome"):
        ref_hits = [h for h in all_hits if h["reference"] == reference]
        amplicons.extend(predicted_amplicons(pairs, ref_hits, reference, headers_by_ref[reference]))
    amp_columns = ["reference", "assay_id", "architecture", "left_query_id", "right_query_id",
                   "expected_upstream_bp", "expected_full_DEL_bp", "subject_id", "subject_header",
                   "amplicon_strand", "amplicon_start_1based", "amplicon_end_1based", "amplicon_bp",
                   "left_mismatches", "right_mismatches", "SRL_on_target_region", "interpretation"]
    write_csv(OUT / "rna_predicted_amplicons.csv", amplicons, amp_columns)

    srl_hits = [h for h in all_hits if h["reference"] == "transcriptome"
                and "|SRL|" in headers_by_ref["transcriptome"].get(h["subject_id"], "")]
    srl_rows = []
    for hit in srl_hits:
        srl_rows.append({**hit, "subject_header": headers_by_ref["transcriptome"][hit["subject_id"]]})
    write_csv(OUT / "srl_transcript_oligo_hits.csv", srl_rows,
              hit_columns[:5] + ["subject_header"] + hit_columns[5:])

    design = json.loads((RNA / "rna_design_summary.json").read_text())
    sequence_to_qid = {q["sequence_5_3"]: qid for qid, q in queries.items()}
    probe_rows = []
    for probe_name in ("full_exon_probe", "upstream_bypass_probe"):
        sequence = design["recommended_screening_set"][probe_name]
        qid = sequence_to_qid[sequence]
        selected_hits = [h for h in all_hits if h["query_id"] == qid]
        transcript_hits = [h for h in selected_hits if h["reference"] == "transcriptome"]
        genome_hits = [h for h in selected_hits if h["reference"] == "genome"]
        probe_rows.append({"probe": probe_name, "query_id": qid, "sequence_5_3": sequence,
            "transcriptome_SRL_hits": sum("|SRL|" in headers_by_ref["transcriptome"].get(h["subject_id"], "") for h in transcript_hits),
            "transcriptome_non_SRL_hits": sum("|SRL|" not in headers_by_ref["transcriptome"].get(h["subject_id"], "") for h in transcript_hits),
            "genome_hits": len(genome_hits),
            "genome_non_SRL_region_hits": sum(not (h["subject_id"] == "16" and 4206000 <= h["subject_start_0based"] + 1 <= 4207500) for h in genome_hits),
            "hit_subjects": ";".join(sorted({h["reference"] + ":" + h["subject_id"] for h in selected_hits})) or "none",
            "interpretation": "Near-match sequence screen only; novel exon-exon junction probes may have no contiguous reference hit."})
    write_csv(OUT / "selected_probe_specificity.csv", probe_rows)

    assay_summary = []
    for pair in pairs:
        amps = [a for a in amplicons if a["assay_id"] == pair["assay_id"]]
        assay_summary.append({**pair,
            "transcriptome_SRL_amplicons": sum(a["reference"] == "transcriptome" and a["SRL_on_target_region"] for a in amps),
            "transcriptome_offtarget_amplicons": sum(a["reference"] == "transcriptome" and not a["SRL_on_target_region"] for a in amps),
            "genome_SRL_region_amplicons": sum(a["reference"] == "genome" and a["SRL_on_target_region"] for a in amps),
            "genome_offtarget_amplicons": sum(a["reference"] == "genome" and not a["SRL_on_target_region"] for a in amps),
            "screen_status": "sequence_screen_only_laboratory_specificity_unvalidated"})
    write_csv(OUT / "assay_specificity_summary.csv", assay_summary)

    selected = [r for r in assay_summary if r["assay_id"] in
                {"dpcr_rank_17", "targeted_rnaseq_rank_1", "short_full_exon_DEL", "short_upstream_bypass"}]
    summary = {
        "status": "reference_wide_sequence_specificity_screen_not_laboratory_validation",
        "references": {
            "transcriptome": {"name": "GENCODE v47 human transcripts", "url": TRANSCRIPT_URL,
                              "compressed_source_sha256": args.transcriptome_source_sha256,
                              "plain_fasta_sha256": sha(args.transcriptome), "records": len(headers_by_ref["transcriptome"])},
            "genome": {"name": "Ensembl 113 GRCh38 primary assembly", "url": GENOME_URL,
                       "compressed_source_sha256": args.genome_source_sha256,
                       "plain_fasta_sha256": sha(args.genome), "records": len(headers_by_ref["genome"])}},
        "retrieved": "2026-12-20",
        "blast_version": subprocess.check_output(["blastn", "-version"], text=True).splitlines()[0],
        "commands": commands,
        "screen_rules": {"alignment": "full-length ungapped, <=2 mismatches",
                         "primer_pair": "exact query 3-prime 5 bases, correct orientation, 50-2500 bp product",
                         "max_target_seqs": 100000, "max_hsps": 100000},
        "unique_oligos": len(queries), "assay_pairs": len(pairs),
        "full_length_near_match_hits": {"transcriptome": sum(h["reference"] == "transcriptome" for h in all_hits),
                                        "genome": sum(h["reference"] == "genome" for h in all_hits)},
        "SRL_transcripts_with_oligo_hits": sorted({h["subject_id"] for h in srl_hits}),
        "selected_assay_results": selected,
        "selected_probe_results": probe_rows,
        "alternative_SRL_transcript_status": "Screened through GENCODE v47; hits are listed per oligo in srl_transcript_oligo_hits.csv. Absence of a hit does not establish amplification specificity.",
        "interpretation_limit": "BLAST sequence hits and predicted amplicons are specificity screen results, not proof of assay exclusivity, RT efficiency, probe cross-reactivity or laboratory performance."
    }
    (OUT / "specificity_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    design_path = RNA / "rna_design_summary.json"
    design = json.loads(design_path.read_text())
    design["specificity_scope"] = "GENCODE v47 transcriptome and Ensembl 113 GRCh38 full-length BLAST near-match and primer-pair screen. Sequence screening only; no laboratory specificity claim."
    design["reference_wide_specificity"] = {"summary": "specificity/specificity_summary.json",
        "selected_assays": selected, "selected_probes": probe_rows,
        "alternative_SRL_transcripts": summary["SRL_transcripts_with_oligo_hits"]}
    design_path.write_text(json.dumps(design, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
