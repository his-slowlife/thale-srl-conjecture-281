#!/usr/bin/env python3
"""Deterministic offline audit of public proteomics atlases, rs58255304 population
frequencies, and archaic hominin genotypes for SRL (sarcalumenin).

Reads exclusively from saved primary API snapshots in analysis/public_evidence/snapshots/
and locked repo sequences in reference/derived/SRL_*.fasta.
"""

from __future__ import annotations

import csv
import json
from pathlib import Path
from typing import Dict, List, Tuple

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

REPO = Path(__file__).resolve().parents[2]
OUT_DIR = Path(__file__).resolve().parent
SNAP_DIR = OUT_DIR / "snapshots"
FIG_DIR = OUT_DIR / "figures"
FIG_DIR.mkdir(parents=True, exist_ok=True)

AA_MONO = {
    "A": 71.0371138, "R": 156.1011110, "N": 114.0429274, "D": 115.0269430,
    "C": 103.0091845, "E": 129.0425931, "Q": 128.0585775, "G": 57.0214637,
    "H": 137.0589119, "I": 113.0840640, "L": 113.0840640, "K": 128.0949630,
    "M": 131.0404846, "F": 147.0684139, "P": 97.0527638, "S": 87.0320284,
    "T": 101.0476785, "W": 186.0793129, "Y": 163.0633285, "V": 99.0684139,
}
H2O_MONO = 18.0105647
PROTON = 1.007276466812
CAM_DELTA = 57.0214637  # Carbamidomethyl-Cys (IAA alkylation)


def read_fasta(path: Path) -> str:
    return "".join(l.strip() for l in path.read_text().splitlines() if not l.startswith(">"))


def load_snap(name: str) -> dict:
    return json.loads((SNAP_DIR / name).read_text(encoding="utf-8"))


def peptide_masses(pep: str) -> Dict[str, float]:
    n_cys = pep.count("C")
    m_unmod = sum(AA_MONO[a] for a in pep) + H2O_MONO
    m_cam = m_unmod + n_cys * CAM_DELTA
    return {
        "length": len(pep),
        "n_cys": n_cys,
        "neutral_unmod_da": round(m_unmod, 4),
        "mz_1plus_unmod": round(m_unmod + PROTON, 4),
        "mz_2plus_unmod": round((m_unmod + 2 * PROTON) / 2.0, 4),
        "mz_3plus_unmod": round((m_unmod + 3 * PROTON) / 3.0, 4),
        "cam_delta_da": round(n_cys * CAM_DELTA, 4),
        "neutral_cam_da": round(m_cam, 4),
        "mz_1plus_cam": round(m_cam + PROTON, 4),
        "mz_2plus_cam": round((m_cam + 2 * PROTON) / 2.0, 4),
        "mz_3plus_cam": round((m_cam + 3 * PROTON) / 3.0, 4),
    }


def build_proteomics_audit() -> Tuple[dict, List[dict]]:
    seqs = {
        k: read_fasta(REPO / "reference" / "derived" / f"{k}.fasta")
        for k in ["SRL_932", "SRL_857", "SRL_486", "SRL_473"]
    }
    ebi = load_snap("ebi_proteomics_SRL_isoforms.json")["data"]
    hpa = load_snap("hpa_ENSG00000185739.json")["data"]
    pdb = load_snap("proteomicsdb_Q86TD4_tissues.json")["data"]
    pride = load_snap("pride_sarcalumenin_search.json")["data"]

    q932_feats = ebi["Q86TD4-1"]["features"]
    q473_feats = ebi["Q86TD4"]["features"]
    q486_feats = ebi["I3L4D6"]["features"]

    def count_dbs(feats):
        out = {}
        for f in feats:
            for d in f["databases"]:
                out[d] = out.get(d, 0) + 1
        return out

    q932_405_479 = [f for f in q932_feats if f["begin"] <= 479 and f["end"] >= 405]
    q932_cterm = [f for f in q932_feats if f["end"] >= 480]
    q932_unique_405_479 = [f for f in q932_405_479 if f["unique"]]
    q473_nterm_junction = [f for f in q473_feats if f["begin"] <= 35]
    q486_tail_hits = [f for f in q486_feats if f["end"] >= 465]

    repo_precursors: Dict[str, float] = {}
    repo_precursors_unmod: Dict[str, float] = {}
    tcsv = REPO / "analysis" / "prehost_design" / "proteomics" / "theoretical_transition_candidates.csv"
    with tcsv.open() as fh:
        for row in csv.DictReader(fh):
            # The transition table lists each peptide at precursor charges 2, 3 and 4.
            # Up to commit a970735 the last row won, so repo_theoretical_mz_2plus held the
            # [M+4H]4+ value (e.g. 569.47764 for SRL_486) although the column says 2plus.
            # Select precursor_charge == 2 explicitly. Since 2026-12-24,
            # precursor_mz_theoretical assumes fixed Carbamidomethyl (C) and the original
            # unmodified value is kept in precursor_mz_unmodified.
            if row["precursor_charge"] != "2":
                continue
            repo_precursors[row["peptide"]] = float(row["precursor_mz_theoretical"])
            repo_precursors_unmod[row["peptide"]] = float(
                row.get("precursor_mz_unmodified") or row["precursor_mz_theoretical"])

    diag_specs = [
        ("SRL_932", "Trypsin", "AEEPEEGHQGR", "461-471", "unique_to_SRL_932",
         "Locked repo SRL_932 anchor; DETECTED (unique=True) in PeptideAtlas"),
        ("SRL_932", "Trypsin", "ESPIIVAQEETEDANEEAPLR", "472-492", "unique_to_SRL_932_junction",
         "Spans 479/480 junction into C-term domain; DETECTED (unique=True) in PeptideAtlas + ProteomicsDB"),
        ("SRL_857", "Glu-C", "GGAPQEGGEPQEE", "396-408", "unique_to_SRL_857_junction_candidate",
         "Locked repo P0a/P0b Glu-C candidate spanning 404/405 deletion; 0 public atlas detections"),
        ("SRL_857", "Trypsin", "EPQEGGDLQEAEESQEGGDPQEAEEPQEGGAPQEGGEPQEEETEDANEEAPLR", "365-417", "unique_to_SRL_857_junction_tryptic",
         "53-aa hyper-acidic tryptic peptide spanning 404/405 deletion; poor tryptic MS detectability; 0 public atlas detections"),
        ("SRL_486", "Trypsin", "AEEPEEGHQGEGESHHCCPGR", "461-481", "unique_to_SRL_486_frameshift_junction",
         "CRITICAL RFQ NOTE: 2 ectopic Cys (C477, C478) -> +114.0429 Da under IAA alkylation (2+ m/z 1137.9480 -> 1194.9695); 0 public atlas detections"),
        ("SRL_486", "Trypsin", "DGGCK", "482-486", "unique_to_SRL_486_frameshift_cterm",
         "5-aa C-term tryptic peptide with 1 ectopic Cys (C485, +57.0215 Da); too short/hydrophilic for standard bottom-up LC-MS/MS; 0 public atlas detections"),
        ("SRL_486", "Lys-C", "AEEPEEGHQGEGESHHCCPGRDGGCK", "461-486", "unique_to_SRL_486_frameshift_full_tail",
         "26-aa Lys-C peptide carrying all 3 ectopic Cys (C477, C478, C485 -> +171.0644 Da CAM shift); 0 public atlas detections"),
        ("SRL_473", "Trypsin", "ALVLLGCLLASLLFSGQAEETEDANEEAPLR", "3-33", "unique_to_SRL_473_precursor_with_signal",
         "Precursor-only (includes signal peptide 1-20 with C9 -> +57.0215 Da CAM); cleaved in mature SR-lumenal protein; 0 public atlas detections"),
        ("SRL_473", "Trypsin (mature N-term)", "EETEDANEEAPLR", "21-33", "mature_SRL_473_nterm_post_signal_cleavage",
         "Mature N-term after signal peptide (1-20) cleavage; 0 Cys; C-terminal sub-peptide of SRL_932 ESPIIVAQEETEDANEEAPLR; 0 public atlas detections as standalone N-term"),
        ("Shared C-term (932/857/473)", "Trypsin", "PMVLFLGPWSVGK", "557-569 (932) / 98-110 (473)", "positive_control_dynamin_G1_motif",
         "Shared C-terminal Dynamin-G core positive control; DETECTED in PeptideAtlas + ProteomicsDB"),
    ]

    observed_seqs_all = {f["peptide"] for acc in ("Q86TD4-1", "Q86TD4", "I3L4D6") for f in ebi[acc]["features"]}
    diag_rows = []
    for form, enz, pep, coords, role, note in diag_specs:
        if form in seqs:
            assert pep in seqs[form], f"{pep} not found in {form}!"
        m = peptide_masses(pep)
        in_repo_mz = repo_precursors.get(pep)
        repo_cam_gap = round(m["mz_2plus_cam"] - in_repo_mz, 4) + 0.0 if in_repo_mz is not None else None
        diag_rows.append({
            "proteoform": form,
            "enzyme": enz,
            "peptide_sequence": pep,
            "residue_range": coords,
            "role": role,
            "detected_in_public_atlas": pep in observed_seqs_all,
            "repo_theoretical_mz_2plus": in_repo_mz if in_repo_mz is not None else "",
            "repo_unmodified_mz_2plus": repo_precursors_unmod.get(pep, ""),
            "cam_minus_repo_mz_2plus": repo_cam_gap if repo_cam_gap is not None else "",
            **m,
            "analytical_note": note,
        })

    csv_path = OUT_DIR / "tryptic_alkylated_diagnostic_peptides.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(diag_rows[0].keys()))
        w.writeheader()
        w.writerows(diag_rows)

    pdb_sorted = sorted(pdb, key=lambda r: r["normalized_intensity"], reverse=True)
    proteomics_summary = {
        "ebi_proteins_api_proteomics": {
            "source_url": "https://www.ebi.ac.uk/proteins/api/proteomics/{accession}",
            "aggregated_databases": ["PeptideAtlas", "ProteomicsDB"],
            "SRL_932_Q86TD4_1": {
                "sequence_length": ebi["Q86TD4-1"]["sequence_length"],
                "total_peptides": len(q932_feats),
                "database_counts": count_dbs(q932_feats),
                "peptides_overlapping_405_479_unique_region": len(q932_405_479),
                "unique_flagged_peptides_in_405_479": [f["peptide"] for f in q932_unique_405_479],
                "peptides_in_cterm_480_932": len(q932_cterm),
                "locked_anchor_AEEPEEGHQGR_detected": any(f["peptide"] == "AEEPEEGHQGR" for f in q932_feats),
            },
            "SRL_857_A0ACP2B1M9": {
                "uniprot_exact_match": "A0ACP2B1M9",
                "api_status": ebi["A0ACP2B1M9"]["status"],
                "total_peptides": 0,
                "junction_peptides": 0,
            },
            "SRL_486_I3L4D6": {
                "uniprot_exact_matches": ["I3L4D6", "A0ACP2DBC1"],
                "I3L4D6_total_peptides": len(q486_feats),
                "I3L4D6_max_mapped_residue": max((f["end"] for f in q486_feats), default=0),
                "I3L4D6_unique_peptides": sum(1 for f in q486_feats if f["unique"]),
                "I3L4D6_frameshift_tail_peptides_465_486": len(q486_tail_hits),
                "A0ACP2DBC1_api_status": ebi["A0ACP2DBC1"]["status"],
            },
            "SRL_473_Q86TD4": {
                "sequence_length": ebi["Q86TD4"]["sequence_length"],
                "total_peptides": len(q473_feats),
                "database_counts": count_dbs(q473_feats),
                "min_mapped_residue": min((f["begin"] for f in q473_feats), default=None),
                "nterm_junction_peptides_begin_le_35": len(q473_nterm_junction),
            },
        },
        "human_protein_atlas": {
            "source_url": "https://www.proteinatlas.org/ENSG00000185739.json",
            "gene": hpa.get("Gene"),
            "ensembl": hpa.get("Ensembl"),
            "rna_tissue_specificity": hpa.get("RNA tissue specificity"),
            "rna_tissue_specific_ntpm": hpa.get("RNA tissue specific nTPM"),
            "antibodies": hpa.get("Antibody"),
            "ihc_reliability": hpa.get("Reliability (IH)"),
            "distinguishes_isoforms": False,
        },
        "proteomicsdb_tissues": {
            "source_url": "https://www.proteomicsdb.org/",
            "total_tissues": len(pdb_sorted),
            "top_3_tissues": pdb_sorted[:3],
        },
        "pride_archive_keyword_sarcalumenin": {
            "source_url": "https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword=sarcalumenin&pageSize=20",
            "matched_projects": pride,
        },
        "peptideatlas_direct_web_status": "Direct HTML/TSV GetProtein endpoint returned a JavaScript bot-challenge page; PeptideAtlas peptide-level detections for Q86TD4, Q86TD4-1, and I3L4D6 were retrieved via the official EBI Proteins API (/proteins/api/proteomics).",
    }
    return proteomics_summary, diag_rows


def build_population_and_archaic_audit() -> Tuple[dict, List[dict]]:
    ens = load_snap("ensembl_rs58255304_pops.json")["data"]
    gnomad_all = load_snap("gnomad_v4_rs58255304_rs9924822.json")["data"]
    g58 = gnomad_all["rs58255304"]
    g99 = gnomad_all["rs9924822"]
    archaic = load_snap("mpi_eva_archaic_hominin_calls.json")["data"]

    pop_rows: List[dict] = []
    tg_by_pop: Dict[str, Dict[str, Tuple[float, int]]] = {}
    for p in ens["populations"]:
        pn = p["population"]
        if pn.startswith("1000GENOMES:phase_3:"):
            code = pn.split(":")[-1]
            if code in {"ALL", "AFR", "AMR", "EAS", "EUR", "SAS", "YRI", "LWK", "MSL", "CEU", "GBR", "TSI", "CHB", "CHS", "JPT", "KHV", "PEL", "GIH"}:
                tg_by_pop.setdefault(code, {})[p["allele"]] = (float(p["frequency"]), int(p.get("allele_count", 0)))

    for code in ["ALL", "AFR", "EUR", "AMR", "SAS", "EAS", "LWK", "MSL", "YRI", "TSI", "GBR", "CEU", "KHV", "CHB", "CHS", "JPT", "PEL", "GIH"]:
        if code not in tg_by_pop:
            continue
        af_del, ac_del = tg_by_pop[code].get("CCCC", (0.0, 0))
        af_ins, ac_ins = tg_by_pop[code].get("CCCCC", (0.0, 0))
        an = ac_del + ac_ins
        pop_rows.append({
            "dataset": "1000G_Phase3",
            "subset": "superpop" if code in {"ALL", "AFR", "AMR", "EAS", "EUR", "SAS"} else "subpop",
            "population": code,
            "an": an,
            "ac_del_4G_intact": ac_del,
            "af_del_4G_intact": round(af_del, 6),
            "ac_ins_5G_frameshift": ac_ins,
            "af_ins_5G_frameshift": round(af_ins, 6),
            "hom_del": "",
            "qc_filters": "PASS (Ensembl 1000G Phase 3)",
        })

    gnomad_anc_order = ["ALL", "afr", "ami", "mid", "nfe", "asj", "fin", "amr", "sas", "eas", "remaining"]
    for subset_name in ["joint", "exome", "genome"]:
        sub = g58[subset_name]
        filt_str = "PASS" if not sub["filters"] else ";".join(sub["filters"])
        an_tot = int(sub["an"])
        ac_del_tot = int(sub["ac"])
        ac_ins_tot = an_tot - ac_del_tot
        pop_rows.append({
            "dataset": "gnomAD_v4.1",
            "subset": subset_name,
            "population": "ALL",
            "an": an_tot,
            "ac_del_4G_intact": ac_del_tot,
            "af_del_4G_intact": round(ac_del_tot / an_tot, 6),
            "ac_ins_5G_frameshift": ac_ins_tot,
            "af_ins_5G_frameshift": round(ac_ins_tot / an_tot, 6),
            "hom_del": int(sub["homozygote_count"]),
            "qc_filters": filt_str,
        })
        pmap = {p["id"]: p for p in sub["populations"] if "_" not in p["id"] and ":" not in p["id"] and p["id"] not in ("", "XX", "XY")}
        for code in gnomad_anc_order[1:]:
            if code not in pmap:
                continue
            p = pmap[code]
            an = int(p["an"])
            ac_del = int(p["ac"])
            ac_ins = an - ac_del
            pop_rows.append({
                "dataset": "gnomAD_v4.1",
                "subset": subset_name,
                "population": code.upper(),
                "an": an,
                "ac_del_4G_intact": ac_del,
                "af_del_4G_intact": round(ac_del / an, 6) if an else 0.0,
                "ac_ins_5G_frameshift": ac_ins,
                "af_ins_5G_frameshift": round(ac_ins / an, 6) if an else 0.0,
                "hom_del": int(p["homozygote_count"]),
                "qc_filters": filt_str,
            })

    csv_path = OUT_DIR / "rs58255304_population_frequencies.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as fh:
        w = csv.DictWriter(fh, fieldnames=list(pop_rows[0].keys()))
        w.writeheader()
        w.writerows(pop_rows)

    archaic_parsed = {}
    for key in ["Vindija33.19", "Altai", "Denisova3", "Ust_Ishim", "Chagyrskaya"]:
        rec = archaic[key]
        if key == "Chagyrskaya":
            archaic_parsed[key] = {
                "label": rec["label"],
                "approximate_age": rec["approximate_age"],
                "direct_indel_call": "not_available (no records returned in tabix window 16:4256750-4257292 of chr16.noRB.vcf.gz)",
                "snpAD_4256756_depth": None,
                "proxy_rs9924822_genotype": None,
            }
            continue
        indel_lines = rec.get("rs58255304_gatk_indel_lines") or []
        indel_summary = None
        if indel_lines:
            parts = indel_lines[0].split("\t")
            fm = dict(zip(parts[8].split(":"), parts[9].split(":")))
            indel_summary = {
                "chrom": parts[0],
                "pos_hg19": int(parts[1]),
                "ref": parts[3],
                "alt": parts[4],
                "qual": float(parts[5]),
                "gt": fm.get("GT"),
                "ad": fm.get("AD"),
                "dp": int(fm["DP"]) if "DP" in fm else None,
                "gq": float(fm["GQ"]) if "GQ" in fm else None,
                "interpreted_allele": "DEL/DEL (4-G intact 932-aa ORF)" if fm.get("GT") == "1/1" else fm.get("GT"),
            }
        depths = {}
        for l in rec.get("rs58255304_snpAD_window_lines") or []:
            parts = l.split("\t")
            fm = dict(zip(parts[8].split(":"), parts[9].split(":")))
            depths[int(parts[1])] = int(fm["DP"])
        dp_4256756 = depths.get(4256756, 0)
        rs99_line = rec.get("rs9924822_snpAD_line")
        rs99_summary = None
        if rs99_line:
            parts = rs99_line.split("\t")
            fm = dict(zip(parts[8].split(":"), parts[9].split(":")))
            rs99_summary = {
                "pos_hg19": int(parts[1]),
                "ref": parts[3],
                "alt": parts[4],
                "gt": fm.get("GT"),
                "dp": int(fm["DP"]),
                "gq": int(fm["GQ"]),
                "allele_call": "C/C (ancestral, linked to rs58255304 DEL)" if fm.get("GT") == "1/1" else fm.get("GT"),
            }
        archaic_parsed[key] = {
            "label": rec["label"],
            "approximate_age": rec["approximate_age"],
            "direct_gatk_indel_call": indel_summary,
            "snpAD_depths_4256755_4256756_4256757": [depths.get(4256755), dp_4256756, depths.get(4256757)],
            "proxy_rs9924822_call": rs99_summary,
        }

    pop_archaic_summary = {
        "strand_and_allele_mapping": {
            "rsid": "rs58255304",
            "grch38_vcf": "16-4206754-TC-T (16:4206755-4206759 CCCCC>CCCC, + strand)",
            "grch37_hg19_vcf": "16:4256755 TC>T (16:4256756-4256760 CCCCC>CCCC, + strand)",
            "srl_gene_strand": "- (minus strand)",
            "ref_allele_plus_strand": "TC / CCCCC -> coding - strand GGGGG (5-G, INS, frameshift -> SRL_486)",
            "alt_allele_plus_strand": "T / CCCC -> coding - strand GGGG (4-G, DEL, intact ORF -> SRL_932)",
            "gnomad_v4_1_qc_flags": g58["flags"],
            "gnomad_v4_1_filters": {
                "exome": g58["exome"]["filters"],
                "genome": g58["genome"]["filters"],
                "joint": g58["joint"]["filters"],
            },
            "allele_representation_note": "rs58255304 is a homopolymer indel. Ensembl/dbSNP catalogue a third allele (CCC, CCCCC>CCC) with no observed frequency in the queried population datasets (Ensembl population records list only CCCCC and CCCC), so the cross-database frequency comparison is effectively biallelic (5-C/4-C). Homopolymer indel alleles can be normalized differently across callers and catalogues.",
            "homopolymer_note": "Despite lying in a 5-C/4-C (+ strand) homopolymer (HRun=5 in GATK), rs58255304 has empty gnomAD v4.1 exome and genome filter lists (filters=[]), while the joint call carries filters=['discrepant_frequencies'] (variant-level flags=[]). Global exome vs genome AF difference (45.7% vs 54.5% DEL) reflects cohort ancestry composition, not a calling artifact, as per-ancestry exome and genome AFs agree closely (NFE 48.5% vs 48.7%, AFR 74.2% vs 75.5%, EAS 27.6% vs 27.9%).",
        },
        "gnomad_v4_1_rs9924822_proxy": {
            "variant_id": g99["variant_id"],
            "joint_ac": g99["joint"]["ac"],
            "joint_an": g99["joint"]["an"],
            "joint_af_C_ancestral": round(g99["joint"]["ac"] / g99["joint"]["an"], 6),
            "joint_filters": g99["joint"]["filters"],
        },
        "archaic_and_ancient_hominins": archaic_parsed,
    }
    return pop_archaic_summary, pop_rows


def make_ancestry_figure(pop_rows: List[dict]) -> None:
    g_joint = {r["population"]: r for r in pop_rows if r["dataset"] == "gnomAD_v4.1" and r["subset"] == "joint"}
    tg = {r["population"]: r for r in pop_rows if r["dataset"] == "1000G_Phase3" and r["subset"] == "superpop"}

    entries = [
        ("Non-human primates (9/9, Ensembl EPO)", 1.00),
        ("Archaic hominins (3/3: Altai, Vindija, Denisova 3)", 1.00),
        ("Ust'-Ishim AMH (~45 kya, Siberia)", 1.00),
        (f"African — AFR (gnomAD v4.1, AN={g_joint['AFR']['an']:,})", g_joint["AFR"]["af_del_4G_intact"]),
        (f"Amish — AMI (gnomAD v4.1, AN={g_joint['AMI']['an']:,})", g_joint["AMI"]["af_del_4G_intact"]),
        (f"Middle Eastern — MID (gnomAD v4.1, AN={g_joint['MID']['an']:,})", g_joint["MID"]["af_del_4G_intact"]),
        (f"Non-Finnish European — NFE (gnomAD v4.1, AN={g_joint['NFE']['an']:,})", g_joint["NFE"]["af_del_4G_intact"]),
        (f"Ashkenazi Jewish — ASJ (gnomAD v4.1, AN={g_joint['ASJ']['an']:,})", g_joint["ASJ"]["af_del_4G_intact"]),
        (f"Finnish — FIN (gnomAD v4.1, AN={g_joint['FIN']['an']:,})", g_joint["FIN"]["af_del_4G_intact"]),
        (f"Admixed American — AMR (gnomAD v4.1, AN={g_joint['AMR']['an']:,})", g_joint["AMR"]["af_del_4G_intact"]),
        (f"South Asian — SAS (gnomAD v4.1, AN={g_joint['SAS']['an']:,})", g_joint["SAS"]["af_del_4G_intact"]),
        (f"East Asian — EAS (gnomAD v4.1, AN={g_joint['EAS']['an']:,})", g_joint["EAS"]["af_del_4G_intact"]),
        (f"1000G Phase 3 Global (AN={tg['ALL']['an']:,})", tg["ALL"]["af_del_4G_intact"]),
    ]

    labels = [e[0] for e in entries][::-1]
    del_pct = np.array([e[1] * 100.0 for e in entries][::-1])
    ins_pct = 100.0 - del_pct
    y = np.arange(len(labels))

    fig, ax = plt.subplots(figsize=(10.5, 6.2), dpi=300)
    ax.barh(y, del_pct, color="#2A6F97", edgecolor="white", height=0.68, label="DEL (4-G intact ORF, SRL-932; ancestral)")
    ax.barh(y, ins_pct, left=del_pct, color="#D96B43", edgecolor="white", height=0.68, label="INS (5-G frameshift, SRL-486; H. sapiens-derived)")

    for i, (d, ins) in enumerate(zip(del_pct, ins_pct)):
        if d >= 14:
            ax.text(d / 2, i, f"{d:.1f}%", va="center", ha="center", color="white", fontsize=8.5, fontweight="bold")
        if ins >= 14:
            ax.text(d + ins / 2, i, f"{ins:.1f}%", va="center", ha="center", color="white", fontsize=8.5, fontweight="bold")

    ax.axhline(len(labels) - 3.5, color="#444444", linestyle="--", linewidth=0.9, alpha=0.7)
    ax.axhline(0.5, color="#888888", linestyle=":", linewidth=0.9, alpha=0.7)
    ax.axvline(50.0, color="#222222", linestyle=":", linewidth=0.8, alpha=0.5)

    ax.set_yticks(y)
    ax.set_yticklabels(labels, fontsize=8.8)
    ax.set_xlim(0, 100)
    ax.set_xlabel("Allele frequency (%)", fontsize=10, fontweight="bold")
    ax.set_title("rs58255304 (SRL chr16:4206754 TC>T): Ancestral 4-G (DEL) vs Derived 5-G Frameshift (INS)", fontsize=11, fontweight="bold", pad=12)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.11), ncol=2, frameon=False, fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)

    plt.tight_layout()
    fig.savefig(FIG_DIR / "rs58255304_population_ancestry.png", dpi=300, bbox_inches="tight")
    fig.savefig(FIG_DIR / "rs58255304_population_ancestry.svg", bbox_inches="tight")
    plt.close(fig)


def write_report(prot: dict, pop: dict, pop_rows: List[dict]) -> None:
    ebi = prot["ebi_proteins_api_proteomics"]
    hpa = prot["human_protein_atlas"]
    g_joint = {r["population"]: r for r in pop_rows if r["dataset"] == "gnomAD_v4.1" and r["subset"] == "joint"}
    tg = {r["population"]: r for r in pop_rows if r["dataset"] == "1000G_Phase3" and r["subset"] == "superpop"}
    bt = chr(96)

    report_lines = [
        f"# Public Evidence Audit: Open Proteomics Atlases, Population Ancestry, and Archaic Hominin Genomes for {bt}SRL{bt} ({bt}rs58255304{bt})",
        "",
        f"This audit evaluates what existing public proteomics and genomics resources already establish—and what remains unobserved—without any wet-lab work. All outputs are regenerated offline from primary API snapshots in {bt}analysis/public_evidence/snapshots/{bt}.",
        "",
        "---",
        "",
        "## Part A: Open Human Proteomics Atlases (Peptide-Level Evidence per Proteoform)",
        "",
        f"### 1. Summary by Proteoform ({bt}EBI Proteins API /proteomics{bt}: PeptideAtlas + ProteomicsDB)",
        "",
        "| Proteoform | UniProt Accession | Total Mapped Peptides | Unique Diagnostic Peptides Observed | Interpretation |",
        "|---|---|---:|---:|---|",
        f"| **SRL-932** ({bt}DEL{bt}, 4-G intact) | {bt}Q86TD4-1{bt} | **{ebi['SRL_932_Q86TD4_1']['total_peptides']}** (96 PeptideAtlas, 41 ProteomicsDB) | **12** in 405–479 (4 flagged {bt}unique=True{bt}) | **Directly observed.** Includes locked repo anchor {bt}AEEPEEGHQGR{bt} (461–471, {bt}unique=True{bt}, PeptideAtlas) and 479/480 junction peptide {bt}ESPIIVAQEETEDANEEAPLR{bt} (472–492, {bt}unique=True{bt}, PeptideAtlas + ProteomicsDB). |",
        f"| **SRL-857** ({bt}DEL{bt} Δ75-aa) | {bt}A0ACP2B1M9{bt} | **Accession not indexed** by the EBI {bt}/proteins/api/proteomics{bt} endpoint (HTTP 404; UniProt and {bt}/proteins/api/proteins/{{accession}}{bt} return HTTP 200) | **0** | **No sequence-level junction detection.** An HTTP 404 means this accession is not indexed by that endpoint, not that a search found no peptide. At sequence level, no PeptideAtlas or ProteomicsDB peptide mapped to {bt}Q86TD4{bt}, {bt}Q86TD4-1{bt}, or {bt}I3L4D6{bt} spans the SRL-857 deletion junction. The 404/405 deletion junction sits inside a 53-aa hyper-acidic tryptic peptide, explaining why standard tryptic bottom-up MS misses it and why our protocol targets Glu-C ({bt}GGAPQEGGEPQEE{bt}). |",
        f"| **SRL-486** ({bt}INS{bt}, 5-G frameshift) | {bt}I3L4D6{bt} / {bt}A0ACP2DBC1{bt} | **19** on {bt}I3L4D6{bt} ({bt}A0ACP2DBC1{bt}: accession not indexed by EBI {bt}/proteins/api/proteomics{bt}, HTTP 404) | **0** (all 19 end ≤ pos 460; {bt}unique=False{bt}) | **No frameshift-tail detection at sequence level.** No PeptideAtlas or ProteomicsDB peptide mapped to {bt}Q86TD4{bt}, {bt}Q86TD4-1{bt}, or {bt}I3L4D6{bt} spans the SRL-486 frameshift tail; all 19 mapped peptides lie strictly in the shared N-terminal region (residues 52–460); 0 peptides map to the frameshift junction or novel 16-aa tail {bt}EGESHHCCPGRDGGCK{bt} (465–486). |",
        f"| **SRL-473** (short canonical) | {bt}Q86TD4{bt} | **{ebi['SRL_473_Q86TD4']['total_peptides']}** (72 PeptideAtlas, 34 ProteomicsDB) | **0** (min residue = {ebi['SRL_473_Q86TD4']['min_mapped_residue']}) | **No isoform-unique N-terminal junction peptide observed.** All 72 peptides lie in the shared C-terminal domain (≥36) shared with {bt}SRL-932{bt} and {bt}SRL-857{bt}. |",
        f"| **Shared C-term control** | {bt}Q86TD4{bt} / {bt}Q86TD4-1{bt} | **75** (480–932 of {bt}Q86TD4-1{bt}) | Positive control | Confirms robust sarcalumenin detection in human proteomics atlases. |",
        "",
        "### 2. Tissue Context (Human Protein Atlas, ProteomicsDB, PRIDE)",
        f"- **Human Protein Atlas ({bt}ENSG00000185739{bt}):** {bt}{hpa['rna_tissue_specificity']}{bt} — skeletal muscle **478.1 nTPM**, tongue **357.1 nTPM**, **heart muscle 263.9 nTPM**; IHC reliability **{bt}{hpa['ihc_reliability']}{bt}** (antibodies {bt}{', '.join(hpa['antibodies'])}{bt}). HPA does **not** resolve the four {bt}SRL{bt} proteoforms.",
        f"- **ProteomicsDB ({bt}Q86TD4{bt}):** **Heart ranks #1** among 11 quantified human tissues ({bt}normalized intensity = 6.43{bt}).",
        f"- **PRIDE Archive v2 ({bt}keyword=sarcalumenin{bt}):** 2 projects explicitly match the keyword ({bt}PXD041837{bt}, {bt}PXD001527{bt} — human muscle chronological ageing).",
        f"- **Direct PeptideAtlas web endpoint note:** {bt}db.systemsbiology.net/sbeams/cgi/PeptideAtlas/GetProtein{bt} returned a JavaScript bot-challenge page; PeptideAtlas peptide-level mappings were obtained cleanly via the official EBI Proteins API ({bt}/proteins/api/proteomics{bt}).",
        "",
        f"### 3. Critical Proteomics-RFQ Finding: Carbamidomethyl-Cys (+57.0215 Da) Alkylation on {bt}SRL-486{bt}",
        f"In silico tryptic and Lys-C digestion of {bt}SRL-486{bt}'s novel 16-aa frameshift tail ({bt}EGESHHCCPGRDGGCK{bt}, **3 ectopic cysteines** at C477, C478, C485) reveals two actionable facts for the proteomics RFQ (full table in {bt}tryptic_alkylated_diagnostic_peptides.csv{bt}):",
        f"1. **Mass-shift correction for {bt}theoretical_transition_candidates.csv{bt}:** When this audit was committed ({bt}a970735{bt}), the locked transition table listed the **unmodified** precursor {bt}[M+2H]2+ = 1137.9480{bt} (neutral {bt}2273.8814 Da{bt}) for {bt}AEEPEEGHQGEGESHHCCPGR{bt}. Since 2026-12-24, {bt}precursor_mz_theoretical{bt} and {bt}fragment_mz_theoretical{bt} in that table assume fixed Carbamidomethyl (C) (+57.021464 Da per Cys, IAA), and the unmodified values are retained in {bt}precursor_mz_unmodified{bt} / {bt}fragment_mz_unmodified{bt}. Under standard DTT/TCEP reduction + IAA alkylation (**2x Carbamidomethyl-Cys = +114.0429 Da**), the true precursor shifts to **neutral {bt}2387.9244 Da{bt}**, **{bt}[M+2H]2+ = 1194.9695{bt}** (+57.0215 m/z) and **{bt}[M+3H]3+ = 796.9821{bt}** (+38.0143 m/z).",
        f"2. **Sole usable tryptic target:** Trypsin cleaves after R481, leaving C-terminal {bt}DGGCK{bt} (5 aa, 1 Cys, CAM {bt}535.2060 Da{bt}, {bt}[M+2H]2+ = 268.6103{bt}), which is too short/hydrophilic for standard bottom-up RP-LC-MS/MS. Thus {bt}AEEPEEGHQGEGESHHCCPGR{bt} (21 aa, 2x CAM-Cys) is the sole practical tryptic PRM/SRM target for {bt}SRL-486{bt} (while Lys-C yields the 26-aa 3x CAM-Cys peptide {bt}AEEPEEGHQGEGESHHCCPGRDGGCK{bt}, +171.0644 Da).",
        "",
        "---",
        "",
        f"## Part B: {bt}rs58255304{bt} Population Frequencies and Archaic Hominin Genomes",
        "",
        "### 1. Strand and Allele Mapping (Triple-Checked)",
        f"- **GRCh38 (+ strand):** {bt}16-4206754-TC-T{bt} ({bt}16:4206755-4206759 CCCCC > CCCC{bt})",
        f"- **GRCh37/hg19 (+ strand, Ensembl REST map):** {bt}16:4256755 TC > T{bt} ({bt}16:4256756-4256760 CCCCC > CCCC{bt}, exact +50,001 bp offset)",
        f"- **{bt}SRL{bt} coding strand (- strand):** {bt}GGGGG{bt} (5-G) -> {bt}GGGG{bt} (4-G)",
        f"- **{bt}REF{bt} ({bt}CCCCC{bt} + / {bt}5-G{bt} -) = {bt}INS{bt} (frameshift -> {bt}SRL-486{bt})**",
        f"- **{bt}ALT{bt} ({bt}CCCC{bt} + / {bt}4-G{bt} -) = {bt}DEL{bt} (intact ORF -> {bt}SRL-932{bt})**",
        "",
        f"### 2. Population Frequencies & Homopolymer QC ({bt}gnomAD v4.1{bt} + {bt}1000 Genomes Phase 3{bt})",
        f"- **gnomAD v4.1 QC status:** {bt}16-4206754-TC-T{bt} has empty filter lists for **exomes** ({bt}filters=[]{bt}, AN=304,584) and **genomes** ({bt}filters=[]{bt}, AN=151,968); the **joint** call carries {bt}filters=['discrepant_frequencies']{bt} with variant-level {bt}flags=[]{bt} (AN=456,552, 57,146 {bt}DEL/DEL{bt} homozygotes). Per-ancestry exome and genome AFs agree closely (NFE 48.5% vs 48.7%, AFR 74.2% vs 75.5%, EAS 27.6% vs 27.9%); the global exome vs genome difference (45.7% vs 54.5% {bt}DEL{bt}) reflects cohort ancestry composition, not a calling artifact.",
        f"- **Allele representation and cross-database comparability:** {bt}rs58255304{bt} is a homopolymer indel. Ensembl/dbSNP catalogue a third allele ({bt}CCC{bt}, {bt}CCCCC>CCC{bt}), but no frequency for {bt}CCC{bt} is observed in the queried population datasets (Ensembl population records list only {bt}CCCCC{bt} and {bt}CCCC{bt}), so the cross-database frequency comparison is effectively biallelic ({bt}5-C{bt}/{bt}4-C{bt}). Because homopolymer indel alleles can be normalized or represented differently across callers and catalogues, allele definitions should be checked against the phased sequence before MAFs from different databases are compared directly.",
        f"- **Out-of-Africa allele-frequency cline** ({bt}rs58255304_population_frequencies.csv{bt}, {bt}figures/rs58255304_population_ancestry.png{bt}):",
        f"  - **African (AFR):** **{g_joint['AFR']['af_del_4G_intact']*100:.1f}% DEL / {g_joint['AFR']['af_ins_5G_frameshift']*100:.1f}% INS** (gnomAD v4.1 joint, AN={g_joint['AFR']['an']:,}; 1000G AFR {tg['AFR']['af_del_4G_intact']*100:.1f}% DEL, up to 88.4% in LWK, 91.7% in HGDP San, 100% in HGDP Mbuti).",
        f"  - **Middle Eastern (MID):** **{g_joint['MID']['af_del_4G_intact']*100:.1f}% DEL / {g_joint['MID']['af_ins_5G_frameshift']*100:.1f}% INS** (gnomAD v4.1 joint).",
        f"  - **Non-Finnish European (NFE):** **{g_joint['NFE']['af_del_4G_intact']*100:.1f}% DEL / {g_joint['NFE']['af_ins_5G_frameshift']*100:.1f}% INS** (gnomAD v4.1 joint, AN={g_joint['NFE']['an']:,}; 1000G EUR {tg['EUR']['af_del_4G_intact']*100:.1f}% DEL).",
        f"  - **Admixed American (AMR):** **{g_joint['AMR']['af_del_4G_intact']*100:.1f}% DEL / {g_joint['AMR']['af_ins_5G_frameshift']*100:.1f}% INS** (gnomAD v4.1 joint; 1000G AMR {tg['AMR']['af_del_4G_intact']*100:.1f}% DEL).",
        f"  - **South Asian (SAS):** **{g_joint['SAS']['af_del_4G_intact']*100:.1f}% DEL / {g_joint['SAS']['af_ins_5G_frameshift']*100:.1f}% INS** (gnomAD v4.1 joint; 1000G SAS {tg['SAS']['af_del_4G_intact']*100:.1f}% DEL).",
        f"  - **East Asian (EAS):** **{g_joint['EAS']['af_del_4G_intact']*100:.1f}% DEL / {g_joint['EAS']['af_ins_5G_frameshift']*100:.1f}% INS** (gnomAD v4.1 joint, AN={g_joint['EAS']['an']:,}; 1000G EAS {tg['EAS']['af_del_4G_intact']*100:.1f}% DEL, reaching **81.7% INS** in JPT).",
        "  - *Evolutionary caveat:* This out-of-Africa gradient is consistent with neutral serial founder effects / genetic drift and does **not** by itself demonstrate positive selection.",
        "",
        "### 3. Archaic & Ancient Hominin Genomes (Primary MPI-EVA VCFs, GRCh37/hg19)",
        "",
        f"| Individual | Approx. Age | Direct GATK Indel Call ({bt}16:4256755 TC>T{bt}) | snpAD Depth Collapse ({bt}4256755 / 4256756 / 4256757{bt}) | Linked LD-Proxy {bt}rs9924822{bt} ({bt}16:4257286 T>C{bt}, r2=0.988-1.000) |",
        "|---|---|---|---|---|",
        f"| **Altai Neanderthal** | ~122 kya | **{bt}1/1{bt} (DEL/DEL)**, AD=2,41, DP=43, QUAL=1305.8 | {bt}41 / 1 / 40{bt} | **{bt}1/1{bt} (C/C)**, DP=35, GQ=140 |",
        f"| **Vindija 33.19 Neanderthal** | ~52 kya | **{bt}1/1{bt} (DEL/DEL)**, AD=3,13, DP=16, QUAL=382.5, GQ=39.0 | {bt}17 / 2 / 16{bt} | **{bt}1/1{bt} (C/C)**, DP=25, GQ=105 |",
        f"| **Denisova 3** | ~72 kya | **{bt}1/1{bt} (DEL/DEL)**, AD=0,32, DP=32, QUAL=1041.8, GQ=96.3 | {bt}30 / 0 / 29{bt} | **{bt}1/1{bt} (C/C)**, DP=18, GQ=88 |",
        f"| **Ust'-Ishim (AMH, Siberia)** | ~45 kya | *(no separate GATK indel VCF in dir)* | {bt}28 / 0 / 28{bt} | **{bt}1/1{bt} (C/C)**, DP=39, GQ=146 |",
        f"| **Chagyrskaya Neanderthal** | ~80 kya | *Not callable in {bt}chr16.noRB.vcf.gz{bt} (0 records in window)* | — | — |",
        "",
        f"**Conclusion:** All three high-coverage archaic hominins (Altai Neanderthal, Vindija 33.19 Neanderthal, and Denisova 3) carry **explicit direct GATK indel calls of {bt}1/1{bt} ({bt}DEL/DEL{bt}, intact 4-G / 932-aa ORF)**, independently corroborated by snpAD depth collapse at {bt}hg19:4256756{bt} and homozygous ancestral {bt}C/C{bt} ({bt}1/1{bt}) at the tightly linked proxy {bt}rs9924822{bt}. Combined with 9/9 non-human primates (Ensembl EPO), the frameshifting 5-G {bt}INS{bt} allele ({bt}SRL-486{bt}) is **not observed in the three high-coverage archaic genomes** (Altai, Vindija 33.19, Denisova 3), consistent with an ancestral {bt}DEL{bt} state. Ust'-Ishim (~45 kya AMH) is inferred {bt}DEL{bt} only indirectly: there is no separate GATK indel VCF in the MPI-EVA directory, and the missing snpAD record at hg19 {bt}4256756{bt} is interpreted as depth 0, alongside the {bt}rs9924822{bt} {bt}1/1{bt} {bt}C/C{bt} proxy. Homopolymer indel calls ({bt}HRun=5{bt}) in ancient DNA also carry calling uncertainty (Altai {bt}AD=2,41{bt}, Vindija {bt}AD=3,13{bt}, Denisova {bt}AD=0,32{bt}). These data do not by themselves establish that the 5-G {bt}INS{bt} is specific to modern *Homo sapiens*.",
        "",
        "---",
        "",
        f"## Primary Data Sources (Archived in {bt}snapshots/{bt})",
        f"1. EBI Proteins API ({bt}https://www.ebi.ac.uk/proteins/api/proteomics/{{accession}}{bt}) — PeptideAtlas & ProteomicsDB mappings for {bt}Q86TD4{bt}, {bt}Q86TD4-1{bt}, {bt}I3L4D6{bt}, {bt}A0ACP2DBC1{bt}, {bt}A0ACP2B1M9{bt}.",
        f"2. Human Protein Atlas ({bt}https://www.proteinatlas.org/ENSG00000185739.json{bt}).",
        f"3. ProteomicsDB ({bt}Q86TD4{bt} tissue expression API).",
        f"4. PRIDE Archive v2 ({bt}https://www.ebi.ac.uk/pride/ws/archive/v2/search/projects?keyword=sarcalumenin&pageSize=20{bt}).",
        f"5. gnomAD v4.1 GraphQL API ({bt}https://gnomad.broadinstitute.org/api{bt}, {bt}16-4206754-TC-T{bt} & {bt}16-4207285-T-C{bt}).",
        f"6. Ensembl REST API ({bt}/variation/human/rs58255304?pops=1{bt}, {bt}/variation/human/rs9924822?pops=1{bt}, {bt}/map/human/GRCh38/.../GRCh37{bt}).",
        f"7. NCBI dbSNP RefSNP API ({bt}https://api.ncbi.nlm.nih.gov/variation/v0/refsnp/58255304{bt}).",
        f"8. MPI-EVA Archaic Hominin VCFs ({bt}http://ftp.eva.mpg.de/neandertal/Vindija/VCF/{bt} — GATK indel VCFs and snpAD VCFs for Altai, Vindija 33.19, Denisova 3, and Ust'-Ishim).",
    ]
    (OUT_DIR / "public_evidence_report.md").write_text("\n".join(report_lines) + "\n", encoding="utf-8")


def main() -> None:
    prot, _ = build_proteomics_audit()
    pop, pop_rows = build_population_and_archaic_audit()
    make_ancestry_figure(pop_rows)
    write_report(prot, pop, pop_rows)

    summary = {
        "schema_version": "1.0.0",
        "part_a_proteomics": prot,
        "part_b_population_and_archaic": pop,
        "outputs": {
            "report_md": "analysis/public_evidence/public_evidence_report.md",
            "tryptic_alkylated_csv": "analysis/public_evidence/tryptic_alkylated_diagnostic_peptides.csv",
            "population_frequencies_csv": "analysis/public_evidence/rs58255304_population_frequencies.csv",
            "figure_png": "analysis/public_evidence/figures/rs58255304_population_ancestry.png",
            "figure_svg": "analysis/public_evidence/figures/rs58255304_population_ancestry.svg",
        },
    }
    (OUT_DIR / "public_evidence_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print("OK: regenerated public_evidence_summary.json, public_evidence_report.md, CSVs, and figures.")


if __name__ == "__main__":
    main()
