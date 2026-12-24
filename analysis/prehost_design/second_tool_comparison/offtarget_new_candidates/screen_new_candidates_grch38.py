#!/usr/bin/env python3
"""GRCh38 off-target screen for newly proposed PrimeDesign PE3/PE3b ngRNAs and 4 distant
PrimeDesign spacers, using the exact methodology of
analysis/prehost_design/build_editing_offtarget.py (repo thale-srl-conjecture-281, HEAD 6cbdf93).

The BLAST/hit-extraction logic below is copied verbatim from run_blast_screen() of that script
(blastn-short, word_size 7, dust no, soft_masking false, evalue 1000, max_target_seqs 50000,
perc_identity 75; ungapped hits; 20-nt protospacer + 3-nt PAM; <=3 mismatches; NGG/NAG only;
12-nt PAM-proximal seed; on-target locus = chr16:4206600-4206900).

Additionally (clearly separated from the repo counts): an exhaustive brute-force scan of all
195 GRCh38 no-alt sequences for every ungapped 20-nt window with <=3 mismatches and NGG/NAG PAM,
used to (a) recover the 2-mismatch hits that word_size=7 can miss and (b) verify BLAST recall.
"""
from __future__ import annotations

import argparse, csv, datetime as dt, hashlib, json, platform, subprocess, sys, tempfile
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]  # repository root
SECOND = HERE.parent
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")

def revcomp(s: str) -> str:
    return s.translate(COMP)[::-1]

def sha256(p: Path) -> str:
    h = hashlib.sha256()
    with p.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 22), b""):
            h.update(chunk)
    return h.hexdigest()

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

BLAST_CMD_TAIL = ["-task", "blastn-short", "-word_size", "7", "-dust", "no", "-soft_masking", "false",
                  "-evalue", "1000", "-max_target_seqs", "50000", "-perc_identity", "75", "-num_threads", "4",
                  "-outfmt", "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore"]

def run_blast_screen(spacers, db_path, genome, raw_out: Path):
    with tempfile.NamedTemporaryFile("w", suffix=".fa", delete=False) as tf:
        qpath = Path(tf.name)
        for i, sp in enumerate(spacers):
            tf.write(f">sp_{i}_{sp}\n{sp}\n")
    cmd = ["blastn", "-db", str(db_path), "-query", str(qpath)] + BLAST_CMD_TAIL
    res = subprocess.run(cmd, capture_output=True, text=True, check=True)
    qpath.unlink(missing_ok=True)
    raw_out.write_text(res.stdout)
    seen_sites = defaultdict(set)
    hits_by_spacer = {sp: [] for sp in spacers}
    for line in res.stdout.splitlines():
        parts = line.split("\t")
        if len(parts) < 12:
            continue
        qid, sseqid = parts[0], parts[1]
        if int(parts[5]) != 0:
            continue
        sp = qid.split("_", 2)[2]
        qstart, qend = int(parts[6]), int(parts[7])
        sstart, send = int(parts[8]), int(parts[9])
        seq = genome.get(sseqid)
        if seq is None:
            continue
        if sstart <= send:
            strand = "+"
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
        mm_seed = sum(1 for a, b in zip(sp[8:], proto[8:]) if a != b)
        pam_class = "NGG" if pam[1:] == "GG" else ("NAG" if pam[1:] == "AG" else "other")
        if pam_class == "other":
            continue
        on_target = (sseqid == "chr16" and 4206600 <= pos1 <= 4206900)
        hits_by_spacer[sp].append(dict(chrom=sseqid, pos_1based=pos1, strand=strand, protospacer=proto, pam=pam,
                                       pam_class=pam_class, mm_total=mm_total, mm_seed_12nt=mm_seed, on_target=on_target))
    return hits_by_spacer, cmd

def summarize(sp, all_h):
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
    top_ot = "; ".join(f"{h['chrom']}:{h['pos_1based']}({h['strand']},{h['pam_class']},mm={h['mm_total']},seed_mm={h['mm_seed_12nt']})" for h in ot_sorted[:3])
    return {**counts, "top_offtargets": top_ot, "offtarget_total_le3_ngg_nag": len(ot_h)}

def brute_force(spacers, genome):
    """Exhaustive ungapped scan: every 20-nt window on both strands, <=3 mismatches, NGG/NAG PAM."""
    import numpy as np
    lut = np.full(256, 5, dtype=np.uint8)
    for i, b in enumerate(b"ACGT"):
        lut[b] = i
    enc = {c: np.frombuffer(s.encode(), dtype=np.uint8) for c, s in genome.items()}
    out = {sp: [] for sp in spacers}
    for sp in spacers:
        q = lut[np.frombuffer(sp.encode(), dtype=np.uint8)]
        for chrom, arr in enc.items():
            n = len(arr)
            if n < 23:
                continue
            e = lut[arr]
            # plus strand: protospacer arr[p0:p0+20], PAM arr[p0+20:p0+23]
            m = n - 22
            mm = np.zeros(m, dtype=np.uint8)
            seed = np.zeros(m, dtype=np.uint8)
            for k in range(20):
                d = (e[k:k + m] != q[k]).astype(np.uint8)
                mm += d
                if k >= 8:
                    seed += d
            pam_ok_gg = e[21:21 + m] == 2
            pam_ok_gg &= e[22:22 + m] == 2
            pam_ok_ag = (e[21:21 + m] == 0) & (e[22:22 + m] == 2)
            idx = np.nonzero((mm <= 3) & (pam_ok_gg | pam_ok_ag))[0]
            for p0 in idx.tolist():
                proto = genome[chrom][p0:p0 + 20]
                pam = genome[chrom][p0 + 20:p0 + 23]
                if "N" in proto or "N" in pam:
                    continue
                out[sp].append(dict(chrom=chrom, pos_1based=p0 + 1, strand="+", protospacer=proto, pam=pam,
                                    pam_class="NGG" if pam[1:] == "GG" else "NAG", mm_total=int(mm[p0]), mm_seed_12nt=int(seed[p0]),
                                    on_target=(chrom == "chr16" and 4206600 <= p0 + 1 <= 4206900)))
            # minus strand: window arr[w:w+20] on plus; protospacer = revcomp; PAM = revcomp(arr[w-3:w]); pos_1based = w+1
            rc = sp.translate(COMP)[::-1]
            qr = lut[np.frombuffer(rc.encode(), dtype=np.uint8)]  # compare plus-strand window to revcomp(spacer)
            m2 = n - 3 - 19  # w from 3 .. n-20
            W = n - 22  # number of windows
            mm = np.zeros(W, dtype=np.uint8)
            seed = np.zeros(W, dtype=np.uint8)
            # window index j -> w = j+3 ; plus window base k corresponds to protospacer position 19-k
            for k in range(20):
                d = (e[3 + k:3 + k + W] != qr[k]).astype(np.uint8)
                mm += d
                if (19 - k) >= 8:
                    seed += d
            # PAM plus = arr[w-3:w] = arr[j:j+3]; revcomp PAM = comp of reversed: PAM[1:]==GG means plus[0]==C and plus[1]==C ; NAG -> plus[0]==C plus[1]==T
            p0b, p1b = e[0:W], e[1:1 + W]
            ngg = (p0b == 1) & (p1b == 1)
            nag = (p0b == 1) & (p1b == 3)
            idx = np.nonzero((mm <= 3) & (ngg | nag))[0]
            for j in idx.tolist():
                w = j + 3
                proto = revcomp(genome[chrom][w:w + 20])
                pam = revcomp(genome[chrom][w - 3:w])
                if "N" in proto or "N" in pam:
                    continue
                out[sp].append(dict(chrom=chrom, pos_1based=w + 1, strand="-", protospacer=proto, pam=pam,
                                    pam_class="NGG" if pam[1:] == "GG" else "NAG", mm_total=int(mm[j]), mm_seed_12nt=int(seed[j]),
                                    on_target=(chrom == "chr16" and 4206600 <= w + 1 <= 4206900)))
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--db", default="/workspace/srl_grch38_ref/grch38_db")
    ap.add_argument("--fasta", default="/workspace/srl_grch38_ref/GRCh38_no_alt.fna")
    ap.add_argument("--out", default=str(HERE))
    a = ap.parse_args()
    out = Path(a.out); raw = out / "raw"; raw.mkdir(parents=True, exist_ok=True)
    started = dt.datetime.now(dt.timezone.utc)

    genome = load_fasta_dict(Path(a.fasta))
    chr16 = genome["chr16"]
    # verify locus FASTA in repo
    repo_loc = "".join(l.strip() for l in (REPO / "analysis/prehost_design/editing/grch38_chr16_4206300_4207200.fasta").open() if not l.startswith(">")).upper()
    assert chr16[4206299:4207200] == repo_loc, "locus FASTA mismatch"

    # ---------- candidate inventory ----------
    lead = list(csv.DictReader((SECOND / "primedesign_lead_ngrnas.csv").open()))
    repo_ot = {r["spacer_5_3"]: r for r in csv.DictReader((REPO / "analysis/prehost_design/editing/offtarget/editing_spacer_offtargets.csv").open())}
    cand = {}  # query_seq -> info
    def add(seq, role, **kw):
        c = cand.setdefault(seq, dict(query_sequence=seq, roles=set(), notes=[]))
        c["roles"].add(role)
        for k, v in kw.items():
            c.setdefault(k, v)
        return c
    ng_rows = []
    for r in lead:
        s = r["ngRNA_spacer_5_3"]
        role = "lead_ngRNA_already_screened_in_repo" if s in repo_ot else "lead_PE3_PE3b_ngRNA_new"
        add(s.upper(), role)
        ng_rows.append(r)
    for s in ["AGGGAATTAATTCCTACCCT", "TAGGGAATTAATTCCTACCC", "CAGTGAGACCCTGGATATGA", "GTCCATGGGCAGTGAGACCC"]:
        add(s, "distant_PrimeDesign_spacer_new")
    add("AGCCCGAGGAGGGACATCAG", "control_repo_spacer")
    add("GGAGCCCGAGGAGGGACATC", "control_repo_spacer")
    add("GAGCCCGAGGAGGGACATCA", "control_repo_spacer")

    # allele mapping on chr16 locus
    loc = chr16[4206299:4207200]
    def find_all(q, hay, off):
        res = []; i = hay.find(q)
        while i != -1:
            res.append(off + i); i = hay.find(q, i + 1)
        return res
    # DEL allele locus: GRCh38 (INS, C5 at 4206755-4206759) minus one C (remove 4206759)
    del_loc = chr16[4206299:4206758] + chr16[4206759:4207200]
    allele_rows = []
    for seq, c in cand.items():
        ins_hits = [("chr16", p, "+") for p in find_all(seq, loc, 4206300)] + [("chr16", p, "-") for p in find_all(revcomp(seq), loc, 4206300)]
        del_hits = [("chr16", p, "+") for p in find_all(seq, del_loc, 4206300)] + [("chr16", p, "-") for p in find_all(revcomp(seq), del_loc, 4206300)]
        c["matches_INS_reference_locus"] = bool(ins_hits)
        c["matches_DEL_allele_locus"] = bool(del_hits)
        c["locus_plus_start_INS"] = ins_hits[0][1] if ins_hits else ""
        c["locus_strand"] = (ins_hits or del_hits or [(None, None, "")])[0][2]
    # PE3b allele counterparts
    pe3b_pairs = [
        # (INS-allele (GRCh38) 20-mer, DEL-allele 20-mer, PAM)
        ("CTCCCCCTGATGTCCCTCCT", "CCTCCCCTGATGTCCCTCCT", "CGG"),
        ("TCCCCCTGATGTCCCTCCTC", "CTCCCCTGATGTCCCTCCTC", "GGG"),
    ]
    for ins_v, del_v, pam in pe3b_pairs:
        assert ins_v in cand and del_v in cand
        cand[ins_v]["allele_version"] = "INS (GRCh38 reference; post-edit allele for DEL->INS)"
        cand[ins_v]["allele_counterpart"] = del_v
        cand[del_v]["allele_version"] = "DEL (post-edit allele for INS->DEL; absent from GRCh38 reference)"
        cand[del_v]["allele_counterpart"] = ins_v
    for s, c in cand.items():
        c.setdefault("allele_version", "allele-independent (does not span rs58255304 C-run)")
        c.setdefault("allele_counterpart", "")

    spacers = sorted(cand)
    blast_hits, cmd = run_blast_screen(spacers, Path(a.db), genome, raw / "blastn_short_raw.tsv")
    bf_hits = brute_force(spacers, genome)

    # ---------- write hit tables ----------
    def key(h): return (h["chrom"], h["pos_1based"], h["strand"])
    hit_rows = []
    cand_rows = []
    for sp in spacers:
        b = {key(h): h for h in blast_hits[sp]}
        f = {key(h): h for h in bf_hits[sp]}
        s_b = summarize(sp, list(b.values()))
        s_f = summarize(sp, list(f.values()))
        for k in sorted(set(b) | set(f), key=lambda k: (k[0], k[1], k[2])):
            h = f.get(k) or b.get(k)
            hit_rows.append(dict(query_sequence=sp, **{x: h[x] for x in ["chrom", "pos_1based", "strand", "protospacer", "pam", "pam_class", "mm_total", "mm_seed_12nt", "on_target"]},
                                 found_by_repo_blastn=("yes" if k in b else "no"), found_by_exhaustive_scan=("yes" if k in f else "no"),
                                 mismatch_positions_1based_5to3=";".join(str(i + 1) for i, (x, y) in enumerate(zip(sp, h["protospacer"])) if x != y)))
        c = cand[sp]
        row = dict(query_sequence=sp, roles=";".join(sorted(c["roles"])), allele_version=c["allele_version"], allele_counterpart=c["allele_counterpart"],
                   matches_INS_reference_locus=c["matches_INS_reference_locus"], matches_DEL_allele_locus=c["matches_DEL_allele_locus"],
                   locus_strand=c["locus_strand"])
        for k2, v in s_b.items():
            row["blast_" + k2] = v
        for k2, v in s_f.items():
            row["exhaustive_" + k2] = v
        row["exhaustive_only_hits"] = len(set(f) - set(b))
        row["blast_only_hits"] = len(set(b) - set(f))
        if sp in repo_ot:
            rr = repo_ot[sp]
            same = all(str(s_b[k2]) == rr[k2] for k2 in s_b)
            row["repo_reference_counts_identical"] = same
            row["repo_top_offtargets"] = rr["top_offtargets"]
        else:
            row["repo_reference_counts_identical"] = "n/a (not in repo)"
            row["repo_top_offtargets"] = ""
        cand_rows.append(row)

    with (out / "offtarget_candidate_summary.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(cand_rows[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(cand_rows)
    with (out / "offtarget_hits_detailed.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(hit_rows[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(hit_rows)
    json.dump(dict(candidates=cand_rows, hits=hit_rows), (out / "offtarget_results.json").open("w"), indent=1, default=list)

    meta = dict(started_utc=started.strftime("%Y-%m-%dT%H:%M:%SZ"), finished_utc=dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                blast_command=" ".join(cmd).replace(str(Path(a.db)), "<db>"),
                blastn_version=subprocess.run(["blastn", "-version"], capture_output=True, text=True).stdout.splitlines()[0].strip(),
                python=platform.python_version(), n_queries=len(spacers), queries=spacers,
                reference=dict(name="NCBI GCA_000001405.15_GRCh38_no_alt_analysis_set", sequences=len(genome),
                               gz_sha256=sha256(Path(a.fasta + ".gz")) if Path(a.fasta + ".gz").exists() else None,
                               fasta_sha256=sha256(Path(a.fasta))),
                inputs_sha256={str(p): sha256(p) for p in [SECOND / "primedesign_lead_ngrnas.csv", SECOND / "spacer_level_comparison.csv", SECOND / "comparison_summary.json",
                               REPO / "analysis/prehost_design/build_editing_offtarget.py", REPO / "analysis/prehost_design/editing/offtarget/editing_spacer_offtargets.csv",
                               REPO / "analysis/donor_haplotype_screening/overlapping_variants_all.csv", REPO / "analysis/donor_haplotype_screening/donor_haplotype_summary.json"]})
    json.dump(meta, (out / "metadata_screen.json").open("w"), indent=1)
    for r in cand_rows:
        print(r["query_sequence"], r["roles"], "| blast NGG", r["blast_ot_ngg_mm0"], r["blast_ot_ngg_mm1"], r["blast_ot_ngg_mm2"], r["blast_ot_ngg_mm3"], "seed0", r["blast_ot_ngg_seed0_mm_le3"],
              "| exh NGG", r["exhaustive_ot_ngg_mm0"], r["exhaustive_ot_ngg_mm1"], r["exhaustive_ot_ngg_mm2"], r["exhaustive_ot_ngg_mm3"], "seed0", r["exhaustive_ot_ngg_seed0_mm_le3"],
              "| NAG<=2 exh", r["exhaustive_ot_nag_mm0"] + r["exhaustive_ot_nag_mm1"] + r["exhaustive_ot_nag_mm2"], "| on mm0/mm1", r["exhaustive_on_target_hits_mm0_ngg"], r["exhaustive_on_target_hits_mm1_ngg"],
              "| repo_same", r["repo_reference_counts_identical"], "| exh_only", r["exhaustive_only_hits"], r["blast_only_hits"])
        print("    top:", r["exhaustive_top_offtargets"])

if __name__ == "__main__":
    main()
