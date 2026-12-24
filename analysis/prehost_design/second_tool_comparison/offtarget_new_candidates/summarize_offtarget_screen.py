#!/usr/bin/env python3
"""Summarize GRCh38 off-target screen for new PrimeDesign PE3/PE3b ngRNAs and distant spacers.

Inputs (reused, blastn is NOT re-run):
  raw/blastn_short_raw.tsv   - blastn-short output (repo parameters) for the 27 queries
  raw/exhaustive_hits.tsv    - output of exhaustive_grch38_scan (C, exhaustive ungapped scan)
Parsing of BLAST hits is copied from screen_new_candidates_grch38.py (= repo build_editing_offtarget.py logic).
"""
from __future__ import annotations
import gzip, os, csv, json, hashlib, datetime as dt, subprocess, platform, time, sys, urllib.request
from collections import defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]  # repository root
SECOND = HERE.parent
FASTA = Path(os.environ.get("GRCH38_FASTA", "/workspace/srl_grch38_ref/GRCh38_no_alt.fna"))
COMP = str.maketrans("ACGTNacgtn", "TGCANtgcan")
def _open_text(path):
    path = Path(path)
    if path.exists():
        return path.open()
    return gzip.open(str(path) + ".gz", "rt")

def revcomp(s): return s.translate(COMP)[::-1]
def _stored(p):
    """Return the committed path: plain file, or its gzip-compressed copy (*.gz)."""
    p = Path(p)
    return p if p.exists() else Path(str(p) + ".gz")

def sha256(p):
    """SHA-256 of the uncompressed content (gzip members are decompressed first)."""
    p = _stored(p)
    h = hashlib.sha256()
    opener = gzip.open if p.suffix == ".gz" else open
    with opener(p, "rb") as fh:
        for c in iter(lambda: fh.read(1 << 22), b""): h.update(c)
    return h.hexdigest()

T0 = time.time()
genome = {}
cur = None
with FASTA.open() as fh:
    for line in fh:
        if line.startswith(">"):
            cur = line[1:].split()[0]; genome[cur] = []
        else:
            genome[cur].append(line.strip().upper())
genome = {k: "".join(v) for k, v in genome.items()}
chr16 = genome["chr16"]
repo_loc = "".join(l.strip() for l in (REPO/"analysis/prehost_design/editing/grch38_chr16_4206300_4207200.fasta").open() if not l.startswith(">")).upper()
assert chr16[4206299:4207200] == repo_loc, "locus FASTA mismatch"

# ---------- candidates ----------
lead = list(csv.DictReader((SECOND/"primedesign_lead_ngrnas.csv").open()))
repo_ot = {r["spacer_5_3"]: r for r in csv.DictReader((REPO/"analysis/prehost_design/editing/offtarget/editing_spacer_offtargets.csv").open())}
qids = {}
for line in _open_text(HERE/"raw/blastn_short_raw.tsv"):
    q = line.split("\t", 1)[0]
    qids[q.split("_", 2)[2]] = q
spacers = sorted(qids)
DISTANT = ["AGGGAATTAATTCCTACCCT", "TAGGGAATTAATTCCTACCC", "CAGTGAGACCCTGGATATGA", "GTCCATGGGCAGTGAGACCC"]
CONTROLS = ["AGCCCGAGGAGGGACATCAG", "GGAGCCCGAGGAGGGACATC", "GAGCCCGAGGAGGGACATCA"]
lead_info = defaultdict(list)
for r in lead:
    lead_info[r["ngRNA_spacer_5_3"].upper()].append(r)
# raw (possibly lowercase / allele-specific) ngRNA strings from PrimeDesign table
raw_ng = defaultdict(set)
for r in lead: raw_ng[r["ngRNA_spacer_5_3"].upper()].add(r["ngRNA_spacer_5_3"])

def role(sp):
    roles = []
    if sp in CONTROLS: roles.append("control_repo_pegRNA_spacer")
    if sp in DISTANT: roles.append("distant_PrimeDesign_spacer_new")
    if sp in lead_info:
        if sp in repo_ot and sp not in CONTROLS: roles.append("lead_ngRNA_already_screened_in_repo")
        elif sp not in CONTROLS: roles.append("lead_PE3_PE3b_ngRNA_new")
    if sp in repo_ot and sp not in CONTROLS and sp not in lead_info: roles.append("repo_spacer")
    return ";".join(roles) or "other"

# ---------- allele mapping ----------
loc = chr16[4206299:4207200]
del_loc = chr16[4206299:4206758] + chr16[4206759:4207200]   # DEL allele: remove C at 4206759
def find_all(q, hay, off):
    res = []; i = hay.find(q)
    while i != -1:
        res.append(off + i); i = hay.find(q, i + 1)
    return res

# ---------- BLAST parse (verbatim logic) ----------
def parse_blast(path):
    seen = defaultdict(set); hits = {sp: [] for sp in spacers}
    for line in _open_text(path):
        p = line.rstrip("\n").split("\t")
        if len(p) < 12 or int(p[5]) != 0: continue
        sp = p[0].split("_", 2)[2]; chrom = p[1]
        qstart, qend = int(p[6]), int(p[7]); sstart, send = int(p[8]), int(p[9])
        seq = genome.get(chrom)
        if seq is None: continue
        if sstart <= send:
            strand = "+"; p0 = (sstart - 1) - (qstart - 1)
            if p0 < 0 or p0 + 23 > len(seq): continue
            key = (chrom, p0, strand)
            if key in seen[sp]: continue
            seen[sp].add(key)
            proto = seq[p0:p0+20]; pam = seq[p0+20:p0+23]; pos1 = p0 + 1
        else:
            strand = "-"; p_end_excl = sstart + (qstart - 1); p0 = p_end_excl - 20
            if p0 - 3 < 0 or p_end_excl > len(seq): continue
            key = (chrom, p0, strand)
            if key in seen[sp]: continue
            seen[sp].add(key)
            proto = revcomp(seq[p0:p_end_excl]); pam = revcomp(seq[p0-3:p0]); pos1 = p0 + 1
        if len(proto) != 20 or len(pam) != 3 or "N" in proto or "N" in pam: continue
        mm = sum(1 for a, b in zip(sp, proto) if a != b)
        if mm > 3: continue
        seed = sum(1 for a, b in zip(sp[8:], proto[8:]) if a != b)
        pc = "NGG" if pam[1:] == "GG" else ("NAG" if pam[1:] == "AG" else "other")
        if pc == "other": continue
        hits[sp].append(dict(chrom=chrom, pos_1based=pos1, strand=strand, protospacer=proto, pam=pam, pam_class=pc,
                             mm_total=mm, mm_seed_12nt=seed, on_target=(chrom == "chr16" and 4206600 <= pos1 <= 4206900)))
    return hits

blast = parse_blast(HERE/"raw/blastn_short_raw.tsv")

# ---------- exhaustive ----------
exh = {sp: [] for sp in spacers}
for r in csv.DictReader((HERE/"raw/exhaustive_hits.tsv").open(), delimiter="\t"):
    sp = r["spacer"]; pos1 = int(r["pos_1based"]); st = r["strand"]; seq = genome[r["chrom"]]; p0 = pos1 - 1
    if st == "+":
        proto = seq[p0:p0+20]; pam = seq[p0+20:p0+23]
    else:
        proto = revcomp(seq[p0:p0+20]); pam = revcomp(seq[p0-3:p0])
    mm = sum(1 for a, b in zip(sp, proto) if a != b)
    seed = sum(1 for a, b in zip(sp[8:], proto[8:]) if a != b)
    pc = "NGG" if pam[1:] == "GG" else ("NAG" if pam[1:] == "AG" else "other")
    assert mm == int(r["mm_total"]) and seed == int(r["mm_seed_12nt"]) and pc == r["pam_class"], (r, proto, pam)
    exh[sp].append(dict(chrom=r["chrom"], pos_1based=pos1, strand=st, protospacer=proto, pam=pam, pam_class=pc,
                        mm_total=mm, mm_seed_12nt=seed, on_target=(r["chrom"] == "chr16" and 4206600 <= pos1 <= 4206900)))

def summarize(all_h):
    ot = [h for h in all_h if not h["on_target"]]; on = [h for h in all_h if h["on_target"]]
    c = {"on_target_hits_mm0_ngg": sum(1 for h in on if h["mm_total"] == 0 and h["pam_class"] == "NGG"),
         "on_target_hits_mm1_ngg": sum(1 for h in on if h["mm_total"] == 1 and h["pam_class"] == "NGG")}
    for pc in ("ngg", "nag"):
        for m in range(4):
            c[f"ot_{pc}_mm{m}"] = sum(1 for h in ot if h["pam_class"] == pc.upper() and h["mm_total"] == m)
    c["ot_ngg_seed0_mm_le3"] = sum(1 for h in ot if h["pam_class"] == "NGG" and h["mm_seed_12nt"] == 0)
    ots = sorted(ot, key=lambda h: (0 if h["pam_class"] == "NGG" else 1, h["mm_total"], h["mm_seed_12nt"], h["chrom"], h["pos_1based"]))
    c["top_offtargets"] = "; ".join(f"{h['chrom']}:{h['pos_1based']}({h['strand']},{h['pam_class']},mm={h['mm_total']},seed_mm={h['mm_seed_12nt']})" for h in ots[:3])
    c["offtarget_total_le3_ngg_nag"] = len(ot)
    return c

key = lambda h: (h["chrom"], h["pos_1based"], h["strand"])

# ---------- donor variants ----------
dv = list(csv.DictReader((REPO/"analysis/donor_haplotype_screening/overlapping_variants_all.csv").open()))
def donor_overlaps(intervals):
    out = []
    for v in dv:
        vs, ve = int(v["grch38_start"]), int(v["grch38_end"])
        for (a, b, lab) in intervals:
            if vs <= b and ve >= a:
                maf = v["max_any_maf"]
                out.append((v["rsid"], vs, ve, maf, lab, float(maf) if maf else 0.0))
                break
    return out

rows = []; hit_rows = []; detail = {}
for sp in spacers:
    b = {key(h): h for h in blast[sp]}; f = {key(h): h for h in exh[sp]}
    sb = summarize(list(b.values())); sf = summarize(list(f.values()))
    for k in sorted(set(b) | set(f)):
        h = f.get(k) or b.get(k)
        src = "both" if (k in b and k in f) else ("blast_only" if k in b else "exhaustive_only")
        hit_rows.append(dict(query_sequence=sp, query_id=qids[sp], role=role(sp), chrom=h["chrom"], pos_1based=h["pos_1based"], strand=h["strand"],
                             protospacer=h["protospacer"], pam=h["pam"], pam_class=h["pam_class"], mm_total=h["mm_total"], mm_seed_12nt=h["mm_seed_12nt"],
                             mismatch_positions_1based_5to3=";".join(str(i+1) for i, (x, y) in enumerate(zip(sp, h["protospacer"])) if x != y),
                             on_target_locus="yes" if h["on_target"] else "no", source=src))
    ins_hits = [(p, "+") for p in find_all(sp, loc, 4206300)] + [(p, "-") for p in find_all(revcomp(sp), loc, 4206300)]
    del_hits = [(p, "+") for p in find_all(sp, del_loc, 4206300)] + [(p, "-") for p in find_all(revcomp(sp), del_loc, 4206300)]
    # footprint intervals on GRCh38 (INS reference coordinates). For DEL-only allele versions, map back: DEL coords >= 4206759 shift +1.
    ivals = []
    for p, st in ins_hits:
        ivals.append((p, p+19, "protospacer")); 
        ivals.append((p+20, p+22, "PAM") if st == "+" else (p-3, p-1, "PAM"))
    del_ivals = []
    if not ins_hits:
        for p, st in del_hits:
            sh = lambda x: x + 1 if x >= 4206759 else x
            del_ivals.append((sh(p), sh(p+19), "protospacer(DEL allele, mapped to GRCh38)"))
            pa = (p+20, p+22) if st == "+" else (p-3, p-1)
            del_ivals.append((sh(pa[0]), sh(pa[1]), "PAM(DEL allele, mapped to GRCh38)"))
    dov = donor_overlaps(ivals if ins_hits else del_ivals)
    dov_proto = [d for d in dov if d[4].startswith("protospacer")]
    li = lead_info.get(sp, [])
    row = dict(query_sequence=sp, query_id=qids[sp], role=role(sp),
               primedesign_raw_strings=";".join(sorted(raw_ng.get(sp, []))),
               ngRNA_annotation=";".join(sorted({x["annotation"] for x in li})),
               directions=";".join(sorted({x["direction"] for x in li})),
               nick_distance_nt=";".join(f"{x['direction'].split('_')[0]}:{x['nick_distance_nt']}" for x in li),
               primedesign_non_target_donor_vars=";".join(sorted({x["non_target_donor_vars"] for x in li})),
               matches_INS_reference_locus=";".join(f"chr16:{p}({st})" for p, st in ins_hits),
               matches_DEL_allele_locus=";".join(f"DEL:{p}({st})" for p, st in del_hits))
    for k2, v in sb.items(): row["blast_" + k2] = v
    for k2, v in sf.items(): row["exhaustive_" + k2] = v
    row["exhaustive_only_hits"] = len(set(f) - set(b)); row["blast_only_hits"] = len(set(b) - set(f))
    row["exhaustive_only_list"] = "; ".join(f"{k[0]}:{k[1]}({k[2]},{f[k]['pam_class']},mm={f[k]['mm_total']},seed_mm={f[k]['mm_seed_12nt']}{',on_target' if f[k]['on_target'] else ''})" for k in sorted(set(f) - set(b)))
    if sp in repo_ot:
        rr = repo_ot[sp]
        row["repo_reference_counts_identical"] = all(str(sb[k2]) == rr[k2] for k2 in sb)
        row["repo_exhaustive_counts_identical"] = all(str(sf[k2]) == rr[k2] for k2 in sf)
        row["repo_top_offtargets"] = rr["top_offtargets"]
        row["repo_counts_ngg_mm0_1_2_3"] = "/".join(rr[f"ot_ngg_mm{m}"] for m in range(4))
    else:
        row["repo_reference_counts_identical"] = "n/a (not in repo)"; row["repo_exhaustive_counts_identical"] = "n/a (not in repo)"
        row["repo_top_offtargets"] = ""; row["repo_counts_ngg_mm0_1_2_3"] = ""
    row["donor_variants_overlapping_protospacer_or_PAM"] = "; ".join(f"{d[0]}({d[1]}-{d[2]},{d[4]},maxMAF={d[3] or 'NA'})" for d in dov) or "none"
    row["donor_variants_overlapping_protospacer"] = "; ".join(f"{d[0]}(maxMAF={d[3] or 'NA'})" for d in dov_proto) or "none"
    row["donor_common_variants_MAF_ge_1pct"] = "; ".join(f"{d[0]}({d[4]},maxMAF={d[3]})" for d in dov if d[5] >= 0.01) or "none"
    rows.append(row)

with (HERE/"candidate_offtarget_summary.csv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(rows)
with (HERE/"offtarget_hits_detailed.tsv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(hit_rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(hit_rows)
json.dump(dict(rows=rows), (HERE/"raw/summary_rows.json").open("w"), indent=1)

for r in rows:
    print(r["query_id"], r["query_sequence"], r["role"], "| INS", r["matches_INS_reference_locus"] or "-", "| DEL", r["matches_DEL_allele_locus"] or "-",
          "| blast NGG", *[r[f"blast_ot_ngg_mm{m}"] for m in range(4)], "seed0", r["blast_ot_ngg_seed0_mm_le3"], "NAG", *[r[f"blast_ot_nag_mm{m}"] for m in range(4)],
          "| exh NGG", *[r[f"exhaustive_ot_ngg_mm{m}"] for m in range(4)], "seed0", r["exhaustive_ot_ngg_seed0_mm_le3"], "NAG", *[r[f"exhaustive_ot_nag_mm{m}"] for m in range(4)],
          "| on mm0/mm1", r["exhaustive_on_target_hits_mm0_ngg"], r["exhaustive_on_target_hits_mm1_ngg"],
          "| repo", r["repo_reference_counts_identical"], r["repo_exhaustive_counts_identical"], "| exh_only", r["exhaustive_only_hits"], "blast_only", r["blast_only_hits"])
    print("    top_exh:", r["exhaustive_top_offtargets"], "| repo_top:", r["repo_top_offtargets"])
    if r["exhaustive_only_list"]: print("    exh_only:", r["exhaustive_only_list"])
    print("    donor:", r["donor_variants_overlapping_protospacer_or_PAM"], "| PD:", r["primedesign_non_target_donor_vars"], "| ann:", r["ngRNA_annotation"], r["nick_distance_nt"])
print("elapsed_s", round(time.time()-T0, 1), "hit_rows", len(hit_rows))

# ---------- gene annotation (Ensembl REST, precomputed in raw/ensembl_gene_overlap.json) ----------
ann_path = HERE/"raw/ensembl_gene_overlap.json"
ann = json.load(ann_path.open()) if ann_path.exists() else {}
for h in hit_rows:
    k = f"{h['chrom']}|{h['pos_1based']}|{h['strand']}"
    h["overlapping_genes_ensembl"] = (",".join(ann[k]) or "intergenic") if k in ann else ""
with (HERE/"offtarget_hits_detailed.tsv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(hit_rows[0].keys()), delimiter="\t", lineterminator="\n"); w.writeheader(); w.writerows(hit_rows)

def notable(sp):
    res = []
    for h in hit_rows:
        if h["query_sequence"] != sp or h["on_target_locus"] == "yes": continue
        m = int(h["mm_total"])
        if (h["pam_class"] == "NGG" and (m <= 2 or int(h["mm_seed_12nt"]) == 0)):
            res.append(f"{h['chrom']}:{h['pos_1based']}({h['strand']},{h['pam']},mm={m},seed_mm={h['mm_seed_12nt']},{h['source']},{h['overlapping_genes_ensembl'] or 'NA'})")
    return "; ".join(res) or "none"
for r in rows:
    r["exhaustive_notable_offtargets_NGG_le2mm_or_seedexact3mm"] = notable(r["query_sequence"])
    ot = [h for h in hit_rows if h["query_sequence"] == r["query_sequence"] and h["on_target_locus"] == "no"]
    r["exhaustive_ot_ngg_mm_le2"] = sum(1 for h in ot if h["pam_class"] == "NGG" and int(h["mm_total"]) <= 2)
    r["exhaustive_ot_nag_mm_le2"] = sum(1 for h in ot if h["pam_class"] == "NAG" and int(h["mm_total"]) <= 2)
    r["exhaustive_only_ngg_mm_le2"] = sum(1 for h in ot if h["source"] == "exhaustive_only" and h["pam_class"] == "NGG" and int(h["mm_total"]) <= 2)
    r["exhaustive_only_mm3"] = sum(1 for h in ot if h["source"] == "exhaustive_only" and int(h["mm_total"]) == 3)
with (HERE/"candidate_offtarget_summary.csv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()), lineterminator="\n"); w.writeheader(); w.writerows(rows)

scan_rt = None
rt_file = HERE/"raw/exhaustive_scan_runtime.txt"
if rt_file.exists(): scan_rt = rt_file.read_text().strip()
meta = dict(
    generated_local=dt.datetime.now().astimezone().isoformat(timespec="seconds"),
    blast_rerun=False, blast_raw_reused=str(_stored(HERE/"raw/blastn_short_raw.tsv")),
    blastn_version=subprocess.run(["blastn", "-version"], capture_output=True, text=True).stdout.splitlines()[0].strip(),
    blast_parameters="blastn-short, word_size 7, dust no, soft_masking false, evalue 1000, max_target_seqs 50000, perc_identity 75 (repo build_editing_offtarget.py)",
    exhaustive_scanner=dict(source=str(HERE/"exhaustive_grch38_scan.c"), compiler=subprocess.run(["gcc","--version"],capture_output=True,text=True).stdout.splitlines()[0],
                            flags="-O3 -march=native -pthread", runtime=scan_rt,
                            method="2-bit packed rolling 64-bit windows; PAM (NGG/NAG) checked first; XOR + popcount mismatch count; windows with N in 23-nt protospacer+PAM skipped; both strands; all 195 sequences"),
    python=platform.python_version(), n_queries=len(spacers), queries=[dict(query_id=qids[s], sequence=s, role=role(s)) for s in spacers],
    reference=dict(name="NCBI GCA_000001405.15_GRCh38_no_alt_analysis_set", path=str(FASTA), sequences=len(genome),
                   fasta_sha256=sha256(FASTA), gz_sha256=sha256(Path(str(FASTA)+".gz")) if Path(str(FASTA)+".gz").exists() else None,
                   locus_chr16_4206300_4207200_matches_repo_fasta=True),
    definitions=dict(seed="12 nt PAM-proximal (positions 9-20 of the 20-nt spacer)", on_target_locus="chr16:4206600-4206900",
                     pos_1based="1-based plus-strand start of the protospacer", hit_filter="ungapped, <=3 mismatches, PAM NGG or NAG, no N"),
    gene_annotation="Ensembl REST GET /overlap/region/human/{region}?feature=gene for 95 regions (off-target NGG <=2 mm, NGG 3 mm seed-exact, NAG <=2 mm)",
    inputs_sha256={str(p): sha256(p) for p in [HERE/"raw/blastn_short_raw.tsv", HERE/"raw/exhaustive_hits.tsv", HERE/"exhaustive_grch38_scan.c", HERE/"summarize_offtarget_screen.py",
                   SECOND/"primedesign_lead_ngrnas.csv", REPO/"analysis/prehost_design/build_editing_offtarget.py",
                   REPO/"analysis/prehost_design/editing/offtarget/editing_spacer_offtargets.csv", REPO/"analysis/donor_haplotype_screening/overlapping_variants_all.csv"]},
    summarize_runtime_s=round(time.time()-T0, 1))
json.dump(meta, (HERE/"metadata_screen.json").open("w"), indent=1)
print("annotated rows", sum(1 for h in hit_rows if h["overlapping_genes_ensembl"]))
