#!/usr/bin/env python3
"""Donor haplotype, local LD, and assay/pegRNA variant-overlap screening around SRL rs58255304.

Queries live Ensembl REST API (GRCh38) for:
  1. All annotated variants overlapping the 165 passing pegRNA footprints (spacer/PAM/PBS/RTT)
     and the committed dPCR / targeted-RNA-seq primer & probe binding sites.
  2. 1000 Genomes Phase 3 LD (EUR, AFR, EAS, SAS, AMR) with rs58255304.
  3. Population allele frequencies (gnomAD & 1000G) for overlapping variants.

Status: computational public-reference screen. Does NOT replace donor-specific Sanger or
long-read phasing/genotyping in host hiPSC lines.
"""
import csv
import hashlib
import json
import time
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/donor_haplotype_screening"
OUT.mkdir(parents=True, exist_ok=True)


def rc(seq: str) -> str:
    return seq.translate(str.maketrans("ACGTacgt", "TGCAtgca"))[::-1]


def fetch_json(url: str, data=None):
    headers = {"Accept": "application/json", "User-Agent": "thale-srl-donor-screen/1.0"}
    body = None
    if data is not None:
        headers["Content-Type"] = "application/json"
        body = json.dumps(data).encode("utf-8")
    req = urllib.request.Request(url, data=body, headers=headers)
    with urllib.request.urlopen(req, timeout=90) as resp:
        return json.loads(resp.read().decode("utf-8"))


def main():
    # 1. Fetch GRCh38 chr16:4204000-4207500 reference sequence to map primer/probe genomic coords
    seq_url = "https://rest.ensembl.org/sequence/region/human/16:4204000..4207500:1?content-type=application/json;coord_system_version=GRCh38"
    seq_rec = fetch_json(seq_url)
    genomic_seq = seq_rec["seq"].upper()
    region_start = 4204000
    assert len(genomic_seq) == 3501

    # Verify locked rs58255304 anchor at 4206754..4206759
    assert genomic_seq[4206754 - region_start : 4206760 - region_start] == "TCCCCC"

    # 2. Map unique RNA oligos (primers + probes) to genomic coordinates in 16:4204000-4207500
    oligo_manifest = list(csv.DictReader((ROOT / "analysis/prehost_design/rna/specificity/oligo_query_manifest.csv").open()))
    oligo_coords = []
    for row in oligo_manifest:
        seq = row["sequence_5_3"].upper()
        # SRL is on minus strand; forward primers (cDNA 5'->3') match RC of genomic plus strand;
        # reverse primers match genomic plus strand directly
        hits = []
        for strand_label, pat in [("plus", seq), ("minus", rc(seq))]:
            pos = genomic_seq.find(pat)
            while pos != -1:
                g_start = region_start + pos
                g_end = g_start + len(seq) - 1
                hits.append((strand_label, g_start, g_end))
                pos = genomic_seq.find(pat, pos + 1)
        oligo_coords.append({
            "query_id": row["query_id"],
            "role": row["roles"],
            "sequence_5_3": seq,
            "length": len(seq),
            "genomic_hits": hits,  # empty for exon-exon junction probes (split across intron)
        })

    # 3. Map all 165 passing pegRNA footprints on GRCh38 (window 4206300..4207200)
    edit_rows = [
        r for r in csv.DictReader((ROOT / "analysis/prehost_design/editing/pegrna_algorithmic_candidates.csv").open())
        if r["sequence_reconstruction"] == "passed_full_haplotype"
    ]
    win_start = 4206300
    win_seq = "".join(
        l.strip() for l in (ROOT / "analysis/prehost_design/editing/grch38_chr16_4206300_4207200.fasta").read_text().splitlines()
        if not l.startswith(">")
    ).upper()
    assert len(win_seq) == 901

    spacer_footprints = {}
    for r in edit_rows:
        sp = r["spacer_5_3"].upper()
        pam = r["PAM_5_3"].upper()
        strand = r["strand"]
        if sp in spacer_footprints:
            continue
        pat = (sp + pam) if strand == "plus" else rc(sp + pam)
        # Note: DEL_to_INS spacers may span the deleted C (so check both ref and del window)
        pos = win_seq.find(pat)
        if pos != -1:
            g_start = win_start + pos
            g_end = g_start + len(pat) - 1
            spacer_footprints[sp] = {"strand": strand, "pam": pam, "g_start": g_start, "g_end": g_end, "matched_in": "GRCh38_ref"}
        else:
            del_seq = win_seq[:459] + win_seq[460:]
            pos_d = del_seq.find(pat)
            if pos_d != -1:
                g_start = win_start + pos_d
                g_end = g_start + len(pat)  # +1 for the deleted base in GRCh38 coords
                spacer_footprints[sp] = {"strand": strand, "pam": pam, "g_start": g_start, "g_end": g_end, "matched_in": "DEL_allele"}
            else:
                spacer_footprints[sp] = {"strand": strand, "pam": pam, "g_start": None, "g_end": None, "matched_in": "unmapped"}

    # Define genomic intervals of interest: all mapped oligo hits + editing footprint (4206690..4206830)
    intervals = [("editing_window_140bp", 4206690, 4206830)]
    for sp, fp in spacer_footprints.items():
        if fp["g_start"]:
            intervals.append((f"spacer:{sp}", fp["g_start"], fp["g_end"]))
    for oc in oligo_coords:
        for st, gs, ge in oc["genomic_hits"]:
            intervals.append((f"oligo:{oc['query_id']}({oc['role']})", gs, ge))

    # 4. Fetch all Ensembl variations in 16:4204000-4207500
    all_vars = fetch_json("https://rest.ensembl.org/overlap/region/human/16:4204000-4207500?feature=variation")
    # Filter to variants overlapping at least one interval of interest
    overlapping_ids = {}
    for v in all_vars:
        vid = v.get("id")
        vs, ve = v.get("start"), v.get("end")
        if not vid or vs is None or ve is None:
            continue
        matched_features = []
        for label, s, e in intervals:
            if not (ve < s or vs > e):
                matched_features.append(label)
        if matched_features:
            overlapping_ids[vid] = {
                "id": vid,
                "start": vs,
                "end": ve,
                "alleles": "/".join(v.get("alleles", [])),
                "consequence": v.get("consequence_type", ""),
                "features": sorted(set(matched_features)),
            }

    # 5. Batch-fetch population allele frequencies via Ensembl POST /variation/human?pops=1
    ids_list = sorted(overlapping_ids.keys())
    pop_details = {}
    for i in range(0, len(ids_list), 100):
        chunk = ids_list[i : i + 100]
        res = fetch_json("https://rest.ensembl.org/variation/human?pops=1", data={"ids": chunk})
        pop_details.update(res)
        time.sleep(0.2)

    variant_rows = []
    common_rows = []
    for vid in ids_list:
        meta = overlapping_ids[vid]
        det = pop_details.get(vid, {})
        pops = det.get("populations", [])
        maf_global = det.get("MAF")
        # Compute max minor allele frequency across gnomAD and 1000G populations
        max_maf_gnomad = 0.0
        max_maf_1000g = 0.0
        pop_summary = []
        for p in pops:
            pname = p.get("population", "")
            freq = p.get("frequency")
            if freq is None:
                continue
            minor = min(float(freq), 1.0 - float(freq))
            if "gnomAD" in pname:
                if minor > max_maf_gnomad:
                    max_maf_gnomad = minor
                if pname.endswith(":ALL"):
                    pop_summary.append(f"{pname}:{p.get('allele')}={float(freq):.4f}")
            elif "1000GENOMES:phase_3:" in pname:
                if minor > max_maf_1000g:
                    max_maf_1000g = minor
                if pname.endswith(":ALL"):
                    pop_summary.append(f"{pname}:{p.get('allele')}={float(freq):.4f}")
        max_maf = max(max_maf_gnomad, max_maf_1000g, float(maf_global) if maf_global is not None else 0.0)
        in_editing = any(f.startswith("editing_window") or f.startswith("spacer:") for f in meta["features"])
        in_oligos = any(f.startswith("oligo:") for f in meta["features"])
        row = {
            "rsid": vid,
            "grch38_start": meta["start"],
            "grch38_end": meta["end"],
            "alleles": meta["alleles"],
            "consequence": meta["consequence"],
            "ensembl_global_maf": "" if maf_global is None else round(float(maf_global), 6),
            "max_gnomad_maf": round(max_maf_gnomad, 6),
            "max_1000g_maf": round(max_maf_1000g, 6),
            "max_any_maf": round(max_maf, 6),
            "overlaps_editing_region": in_editing,
            "overlaps_rna_oligos": in_oligos,
            "n_overlapping_features": len(meta["features"]),
            "overlapping_features": ";".join(meta["features"][:12]),
            "all_pop_summary": ";".join(sorted(set(pop_summary))[:6]),
        }
        variant_rows.append(row)
        if max_maf >= 0.01:
            common_rows.append(row)

    variant_rows.sort(key=lambda x: (-x["max_any_maf"], x["grch38_start"]))
    common_rows.sort(key=lambda x: (-x["max_any_maf"], x["grch38_start"]))

    with (OUT / "overlapping_variants_all.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(variant_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(variant_rows)

    with (OUT / "common_variants_maf_ge_1pct.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(variant_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(common_rows)

    # 6. 1000 Genomes Phase 3 LD around rs58255304 across all 5 superpopulations
    ld_rows = []
    for pop in ["EUR", "AFR", "EAS", "SAS", "AMR"]:
        pop_id = f"1000GENOMES:phase_3:{pop}"
        ld_data = fetch_json(f"https://rest.ensembl.org/ld/human/rs58255304/{pop_id}?window_size=50&r2=0.5")
        for x in ld_data:
            ld_rows.append({
                "superpopulation": pop,
                "variant_1": x.get("variation1"),
                "variant_2": x.get("variation2"),
                "r2": round(float(x.get("r2", 0.0)), 6),
                "d_prime": round(float(x.get("d_prime", 0.0)), 6),
            })
        time.sleep(0.2)
    ld_rows.sort(key=lambda x: (x["superpopulation"], -x["r2"], x["variant_2"]))
    with (OUT / "rs58255304_ld_1000g_r2_ge_05.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=["superpopulation", "variant_1", "variant_2", "r2", "d_prime"], lineterminator="\n")
        w.writeheader()
        w.writerows(ld_rows)

    # 7. Reference hiPSC line screening checklist (strictly honest: no invented genotypes)
    ipsc_lines = [
        {
            "line_name": "KOLF2.1J (iNDI reference line)",
            "source_or_registry": "Jackson Laboratory / iNDI (Pantazis et al. 2022, Cell Stem Cell)",
            "wgs_publicly_available": "Yes (ADWB / iNDI WGS portals; not queried here via raw BAM/VCF)",
            "rs58255304_genotype_status": "NOT_PUBLICLY_VERIFIED_IN_THIS_SCREEN_REQUIRES_HOST_SANGER_OR_WGS_LOOKUP",
            "local_haplotype_check_required": "Mandatory before editing: confirm rs58255304 (INS/DEL) and any MAF>=1% SNPs in pegRNA/primer footprints",
        },
        {
            "line_name": "WTC-11 (GM25256)",
            "source_or_registry": "Allen Institute for Cell Science / Coriell",
            "wgs_publicly_available": "Yes (Allen Cell / Coriell WGS datasets; not queried here via raw VCF)",
            "rs58255304_genotype_status": "NOT_PUBLICLY_VERIFIED_IN_THIS_SCREEN_REQUIRES_HOST_SANGER_OR_WGS_LOOKUP",
            "local_haplotype_check_required": "Mandatory before editing: confirm rs58255304 (INS/DEL) and local flanking variants",
        },
        {
            "line_name": "PGP1 (GM23338)",
            "source_or_registry": "Personal Genome Project / Coriell",
            "wgs_publicly_available": "Yes (PGP public genome; not queried here via raw VCF)",
            "rs58255304_genotype_status": "NOT_PUBLICLY_VERIFIED_IN_THIS_SCREEN_REQUIRES_HOST_SANGER_OR_WGS_LOOKUP",
            "local_haplotype_check_required": "Mandatory before editing: confirm rs58255304 (INS/DEL) and local flanking variants",
        },
        {
            "line_name": "H1 (WA01) / H9 (WA09) hESC controls",
            "source_or_registry": "WiCell",
            "wgs_publicly_available": "Partial / institutional",
            "rs58255304_genotype_status": "NOT_PUBLICLY_VERIFIED_IN_THIS_SCREEN_REQUIRES_HOST_SANGER_OR_WGS_LOOKUP",
            "local_haplotype_check_required": "Mandatory if used as cardiac differentiation benchmark",
        },
        {
            "line_name": "HipSci healthy donor hiPSC panel",
            "source_or_registry": "EBI HipSci (controlled-access VCFs for many donors)",
            "wgs_publicly_available": "Controlled access / EGA for individual genotypes",
            "rs58255304_genotype_status": "NOT_PUBLICLY_VERIFIED_IN_THIS_SCREEN_REQUIRES_HOST_SANGER_OR_WGS_LOOKUP",
            "local_haplotype_check_required": "Filter donor panel for one INS/INS and one DEL/DEL background without primer/pegRNA-disrupting flanking SNPs",
        },
    ]
    with (OUT / "public_ipsc_line_screening_checklist.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(ipsc_lines[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(ipsc_lines)

    summary = {
        "status": "public_reference_haplotype_and_ld_screen_no_donor_genotyping_performed",
        "query_date": "2026-12-21",
        "genome_build": "GRCh38",
        "source_api": "Ensembl REST API (overlap/region, variation/human, ld/human)",
        "total_ensembl_variants_in_locus_4204000_4207500": len(all_vars),
        "variants_overlapping_editing_or_rna_oligos": len(variant_rows),
        "common_variants_maf_ge_1pct_overlapping_editing_or_rna_oligos": len(common_rows),
        "common_variants_summary": common_rows,
        "spacer_footprints_mapped": len([v for v in spacer_footprints.values() if v["g_start"] is not None]),
        "oligos_mapped_contiguously_to_genome": len([o for o in oligo_coords if o["genomic_hits"]]),
        "oligos_unmapped_contiguously_expected_junction_probes": [o["query_id"] for o in oligo_coords if not o["genomic_hits"]],
        "ld_1000g_r2_ge_05_counts_by_superpop": {
            pop: sum(1 for r in ld_rows if r["superpopulation"] == pop) for pop in ["EUR", "AFR", "EAS", "SAS", "AMR"]
        },
        "rs9924822_ld_with_rs58255304": [r for r in ld_rows if r["variant_2"] == "rs9924822"],
        "ipsc_lines_with_verified_public_rs58255304_genotype": 0,
        "interpretation_limit": "Reference population frequencies and LD do not substitute for Sanger or long-read phasing of actual host donor hiPSC lines.",
    }
    (OUT / "donor_haplotype_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("DONE! overlapping:", len(variant_rows), "common(>=1%):", len(common_rows))
    for cr in common_rows:
        print(" COMMON:", cr["rsid"], cr["grch38_start"], cr["alleles"], "maxMAF=", cr["max_any_maf"], "edit=", cr["overlaps_editing_region"], "oligo=", cr["overlaps_rna_oligos"])
    print("rs9924822 LD:", summary["rs9924822_ld_with_rs58255304"])


if __name__ == "__main__":
    main()
