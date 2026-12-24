#!/usr/bin/env python3
"""Rigorous comparison of existing SRL rs58255304 pegRNA design against
PrimeDesign (pinellolab/PrimeDesign) and PRIDICT2.0 (uzh-dqbm-cmi/PRIDICT2).
"""
import ast
import csv
import glob
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[2]

def raw_csv(relative: str) -> Path:
    """Committed raw tool outputs are stored gzip-compressed (*.csv.gz); fall back to plain *.csv."""
    plain = RAW / relative
    gz = RAW / (relative + ".gz")
    return plain if plain.exists() else gz
RAW = OUT / "raw_outputs"

FASTA = REPO / "analysis/prehost_design/editing/grch38_chr16_4206300_4207200.fasta"
START = 4206300
DELETED_POS = 4206759
IDX = DELETED_POS - START  # 459

def rc(s: str) -> str:
    return s.translate(str.maketrans("ACGTNacgtn", "TGCANtgcan"))[::-1]

def read_fasta_seq(path: Path) -> str:
    return "".join(l.strip() for l in path.read_text().splitlines() if l.strip() and not l.startswith(">")).upper()

def map_seq_to_grch38(seq: str, ref: str, deletion: str, direction: str):
    """Find 1-based inclusive GRCh38 [start, end] and strand of a 20-nt (or any) sequence."""
    seq = seq.upper()
    target = ref if direction == "INS_reference_to_DEL" else deletion
    hits = []
    for strand, q in (("plus", seq), ("minus", rc(seq))):
        pos = target.find(q)
        while pos != -1:
            s0 = pos
            e0 = pos + len(q) - 1
            # Map target 0-based index to GRCh38 1-based coordinate
            def to_g(j):
                if direction == "DEL_to_INS_reference" and j >= IDX:
                    j += 1
                return START + j
            hits.append((to_g(s0), to_g(e0), strand))
            pos = target.find(q, pos + 1)
    return hits

def overlapping_variants(g_start: int, g_end: int, variants: list) -> list:
    hits = []
    for v in variants:
        if not (g_end < v["grch38_start"] or g_start > v["grch38_end"]):
            hits.append(f"{v['rsid']}(pos={v['grch38_start']},maf={v['max_any_maf']:.4f})")
    return hits

def main():
    ref = read_fasta_seq(FASTA)
    deletion = ref[:IDX] + ref[IDX + 1:]

    # Load repo artifacts
    repo_peg = pd.read_csv(REPO / "analysis/prehost_design/editing/pegrna_algorithmic_candidates.csv")
    repo_passed = repo_peg[repo_peg["sequence_reconstruction"] == "passed_full_haplotype"].copy()
    repo_ot = pd.read_csv(REPO / "analysis/prehost_design/editing/offtarget/editing_spacer_offtargets.csv")
    repo_struct = pd.read_csv(REPO / "analysis/prehost_design/editing/offtarget/editing_offtarget_and_structure.csv")
    donor_json = json.loads((REPO / "analysis/donor_haplotype_screening/donor_haplotype_summary.json").read_text())
    common_vars = donor_json["common_variants_summary"]
    ot_map = repo_ot.set_index("spacer_5_3").to_dict(orient="index")

    # Load PrimeDesign outputs
    pd_def_csv = sorted((RAW / "primedesign/default_run").glob("*_PrimeDesign.csv*"))[-1]
    pd_match_csv = sorted((RAW / "primedesign/matched_grid_run").glob("*_PrimeDesign.csv*"))[-1]
    pd_def = pd.read_csv(pd_def_csv)
    pd_match = pd.read_csv(pd_match_csv)

    # Load PRIDICT2.0 outputs
    pr_ins = pd.read_csv(raw_csv("pridict2/SRL_INS_reference_to_DEL_pegRNA_Pridict_full.csv"))
    pr_del = pd.read_csv(raw_csv("pridict2/SRL_DEL_to_INS_reference_pegRNA_Pridict_full.csv"))
    pr_ins_left = pd.read_csv(raw_csv("pridict2/SRL_INS_reference_to_DEL_left_aligned_pegRNA_Pridict_full.csv"))

    # Extract true 20-nt genomic protospacer for PRIDICT2
    # Verify exact indexing of protospacerlocation_only_initial in wide_initial_target
    def add_genomic_spacer(df: pd.DataFrame, direction: str) -> pd.DataFrame:
        df = df.copy()
        gen_spacers = []
        pams = []
        for _, row in df.iterrows():
            loc = ast.literal_eval(row["protospacerlocation_only_initial"])
            w = row["wide_initial_target"]
            # Check slice [loc[0]:loc[1]+1] vs [loc[0]-1:loc[1]]
            cand1 = w[loc[0]-1 : loc[1]]  # 20 nt if loc is [10,29] -> w[9:29]
            cand2 = w[loc[0] : loc[1]+1]  # 20 nt if loc is [10,29] -> w[10:30]
            sp = row["Spacer-Sequence"]
            if len(cand2) == 20 and cand2[1:] == sp[1:]:
                gs = cand2
                pam = w[loc[1]+1 : loc[1]+4]
            elif len(cand1) == 20 and cand1[1:] == sp[1:]:
                gs = cand1
                pam = w[loc[1] : loc[1]+3]
            else:
                raise ValueError(f"Cannot align PRIDICT spacer {sp} in {w} at {loc}: cand1={cand1}, cand2={cand2}")
            gen_spacers.append(gs)
            pams.append(pam)
        df["genomic_spacer_5_3"] = gen_spacers
        df["genomic_PAM"] = pams
        df["direction"] = direction
        return df

    pr_ins = add_genomic_spacer(pr_ins, "INS_reference_to_DEL")
    pr_del = add_genomic_spacer(pr_del, "DEL_to_INS_reference")
    pr_ins_left = add_genomic_spacer(pr_ins_left, "INS_reference_to_DEL")

    summary = {"directions": {}, "homopolymer_left_vs_right_sensitivity": {}}
    spacer_rows = []
    top_consensus_rows = []
    ngrna_rows = []

    for direction, pd_name, pr_df in [
        ("INS_reference_to_DEL", "SRL_INS_reference_to_DEL", pr_ins),
        ("DEL_to_INS_reference", "SRL_DEL_to_INS_reference", pr_del),
    ]:
        r_dir = repo_passed[repo_passed["direction"] == direction].copy()
        rs_dir = repo_struct[repo_struct["direction"] == direction].copy()
        pd_d_peg = pd_def[(pd_def["Target_name"] == pd_name) & (pd_def["gRNA_type"] == "pegRNA")].copy()
        pd_m_peg = pd_match[(pd_match["Target_name"] == pd_name) & (pd_match["gRNA_type"] == "pegRNA")].copy()
        pd_d_ng = pd_def[(pd_def["Target_name"] == pd_name) & (pd_def["gRNA_type"] == "ngRNA")].copy()

        repo_spacers = set(r_dir["spacer_5_3"].unique())
        pd_def_spacers = set(pd_d_peg["Spacer_sequence"].unique())
        pd_match_spacers = set(pd_m_peg["Spacer_sequence"].unique())
        pr_spacers = set(pr_df["genomic_spacer_5_3"].unique())

        all_spacers = sorted(repo_spacers | pd_def_spacers | pd_match_spacers | pr_spacers)

        # Spacer-level table
        sp_stats = []
        for sp in all_spacers:
            in_repo = sp in repo_spacers
            in_pd_def = sp in pd_def_spacers
            in_pd_match = sp in pd_match_spacers
            in_pr = sp in pr_spacers

            r_sub = r_dir[r_dir["spacer_5_3"] == sp]
            rs_sub = rs_dir[rs_dir["spacer_5_3"] == sp]
            pr_sub = pr_df[pr_df["genomic_spacer_5_3"] == sp]
            pd_sub = pd_d_peg[pd_d_peg["Spacer_sequence"] == sp]
            pdm_sub = pd_m_peg[pd_m_peg["Spacer_sequence"] == sp]

            hits = map_seq_to_grch38(sp, ref, deletion, direction)
            g_coord = f"{hits[0][0]}-{hits[0][1]}({hits[0][2]})" if hits else "unmapped"
            var_hits = overlapping_variants(hits[0][0], hits[0][1], common_vars) if hits else []
            non_target_vars = [v for v in var_hits if not v.startswith("rs58255304")]

            ot = ot_map.get(sp)
            ot_screened = ot is not None

            rec = {
                "direction": direction,
                "genomic_spacer_5_3": sp,
                "grch38_footprint": g_coord,
                "in_repo_passed": in_repo,
                "in_primedesign_default": in_pd_def,
                "in_primedesign_matched": in_pd_match,
                "in_pridict2": in_pr,
                "repo_best_rank": int(r_sub["algorithmic_screen_rank"].min()) if in_repo else None,
                "repo_nick_dist": int(r_sub["variant_minus_nick_nt"].iloc[0]) if in_repo else None,
                "repo_max_scaffold_ret": float(rs_sub["scaffold_native_bp_retention"].max()) if len(rs_sub) else None,
                "pd_def_annotation": pd_sub["Annotation"].iloc[0] if len(pd_sub) else (pdm_sub["Annotation"].iloc[0] if len(pdm_sub) else None),
                "pd_def_edit_dist": int(pd_sub["pegRNA-to-edit_distance"].iloc[0]) if len(pd_sub) else (int(pdm_sub["pegRNA-to-edit_distance"].iloc[0]) if len(pdm_sub) else None),
                "pd_def_n_rows": int(len(pd_sub)),
                "pd_match_n_rows": int(len(pdm_sub)),
                "pridict2_n_rows": int(len(pr_sub)),
                "pridict2_best_HEK": float(pr_sub["PRIDICT2_0_editing_Score_deep_HEK"].max()) if in_pr else None,
                "pridict2_best_HEK_rank": int(pr_sub["HEK_rank"].min()) if in_pr else None,
                "pridict2_best_HEK_pct": float(pr_sub["HEK_percentile_to_librarydiverse"].max()) if in_pr else None,
                "pridict2_median_HEK": float(pr_sub["PRIDICT2_0_editing_Score_deep_HEK"].median()) if in_pr else None,
                "pridict2_best_K562": float(pr_sub["PRIDICT2_0_editing_Score_deep_K562"].max()) if in_pr else None,
                "pridict2_best_K562_rank": int(pr_sub["K562_rank"].min()) if in_pr else None,
                "pridict2_best_K562_pct": float(pr_sub["K562_percentile_to_librarydiverse"].max()) if in_pr else None,
                "pridict2_best_HEK_PBS_RTT": (
                    f"PBS={int(pr_sub.loc[pr_sub['PRIDICT2_0_editing_Score_deep_HEK'].idxmax(), 'PBSlength'])},"
                    f"RTT={int(pr_sub.loc[pr_sub['PRIDICT2_0_editing_Score_deep_HEK'].idxmax(), 'RTlength'])}"
                    f"(ovh={int(pr_sub.loc[pr_sub['PRIDICT2_0_editing_Score_deep_HEK'].idxmax(), 'RToverhanglength'])})"
                ) if in_pr else None,
                "pridict2_best_K562_PBS_RTT": (
                    f"PBS={int(pr_sub.loc[pr_sub['PRIDICT2_0_editing_Score_deep_K562'].idxmax(), 'PBSlength'])},"
                    f"RTT={int(pr_sub.loc[pr_sub['PRIDICT2_0_editing_Score_deep_K562'].idxmax(), 'RTlength'])}"
                    f"(ovh={int(pr_sub.loc[pr_sub['PRIDICT2_0_editing_Score_deep_K562'].idxmax(), 'RToverhanglength'])})"
                ) if in_pr else None,
                "offtarget_screened": ot_screened,
                "ot_ngg_le2": int(ot["ot_ngg_mm0"] + ot["ot_ngg_mm1"] + ot["ot_ngg_mm2"]) if ot_screened else None,
                "ot_ngg_mm3": int(ot["ot_ngg_mm3"]) if ot_screened else None,
                "ot_ngg_seed0_le3": int(ot["ot_ngg_seed0_mm_le3"]) if ot_screened else None,
                "ot_total_le3": int(ot["offtarget_total_le3_ngg_nag"]) if ot_screened else None,
                "donor_variants_on_spacer_all": "; ".join(var_hits) if var_hits else "none",
                "donor_variants_on_spacer_non_target": "; ".join(non_target_vars) if non_target_vars else "none",
            }
            sp_stats.append(rec)
            spacer_rows.append(rec)

        sp_df = pd.DataFrame(sp_stats)

        # Exact (spacer, PBS, RTT) overlap between repo and PRIDICT2 / PrimeDesign
        repo_keys = set(zip(r_dir["spacer_5_3"], r_dir["PBS_length_nt"], r_dir["RT_template_length_nt"]))
        pr_keys = set(zip(pr_df["genomic_spacer_5_3"], pr_df["PBSlength"], pr_df["RTlength"]))
        pdm_keys = set(zip(pd_m_peg["Spacer_sequence"], pd_m_peg["PBS_length"], pd_m_peg["RTT_length"]))

        exact_repo_pr = repo_keys & pr_keys
        exact_repo_pdm = repo_keys & pdm_keys

        # Correlations on overlapping spacers (spacer-level: repo_best_rank vs PRIDICT2 best/median HEK & K562)
        ov_sp = sp_df[sp_df["in_repo_passed"] & sp_df["in_pridict2"]].copy()
        corr = {}
        if len(ov_sp) >= 3:
            for col in ["pridict2_best_HEK", "pridict2_median_HEK", "pridict2_best_K562"]:
                rho, p_rho = spearmanr(-ov_sp["repo_best_rank"], ov_sp[col])
                r_p, p_p = pearsonr(-ov_sp["repo_best_rank"], ov_sp[col])
                corr[f"neg_repo_rank_vs_{col}"] = {
                    "n": int(len(ov_sp)),
                    "spearman_rho": round(float(rho), 4),
                    "spearman_p": round(float(p_rho), 4),
                    "pearson_r": round(float(r_p), 4),
                    "pearson_p": round(float(p_p), 4),
                }

        # Exact (spacer, PBS, RTT) correlation if n >= 3
        if len(exact_repo_pr) >= 3:
            m = pd.merge(
                r_dir[["spacer_5_3", "PBS_length_nt", "RT_template_length_nt", "algorithmic_screen_rank"]],
                pr_df[["genomic_spacer_5_3", "PBSlength", "RTlength", "PRIDICT2_0_editing_Score_deep_HEK", "PRIDICT2_0_editing_Score_deep_K562"]],
                left_on=["spacer_5_3", "PBS_length_nt", "RT_template_length_nt"],
                right_on=["genomic_spacer_5_3", "PBSlength", "RTlength"],
            )
            for col in ["PRIDICT2_0_editing_Score_deep_HEK", "PRIDICT2_0_editing_Score_deep_K562"]:
                rho, p_rho = spearmanr(-m["algorithmic_screen_rank"], m[col])
                r_p, p_p = pearsonr(-m["algorithmic_screen_rank"], m[col])
                corr[f"exact_pegrna_neg_repo_rank_vs_{col}"] = {
                    "n": int(len(m)),
                    "spearman_rho": round(float(rho), 4),
                    "spearman_p": round(float(p_rho), 4),
                    "pearson_r": round(float(r_p), 4),
                    "pearson_p": round(float(p_p), 4),
                }

        # PRIDICT2 HEK vs K562 correlation across all scored pegRNAs in this direction
        rho_hk, p_hk = spearmanr(pr_df["PRIDICT2_0_editing_Score_deep_HEK"], pr_df["PRIDICT2_0_editing_Score_deep_K562"])
        r_hk, _ = pearsonr(pr_df["PRIDICT2_0_editing_Score_deep_HEK"], pr_df["PRIDICT2_0_editing_Score_deep_K562"])
        corr["pridict2_HEK_vs_K562_all_rows"] = {
            "n": int(len(pr_df)),
            "spearman_rho": round(float(rho_hk), 4),
            "spearman_p": float(p_hk),
            "pearson_r": round(float(r_hk), 4),
        }

        # Top-K spacer overlap (top 3 & top 5 by repo_best_rank vs PRIDICT2 best_HEK & best_K562)
        repo_order = sp_df[sp_df["in_repo_passed"]].sort_values("repo_best_rank")["genomic_spacer_5_3"].tolist()
        pr_hek_order = sp_df[sp_df["in_pridict2"]].sort_values("pridict2_best_HEK", ascending=False)["genomic_spacer_5_3"].tolist()
        pr_k562_order = sp_df[sp_df["in_pridict2"]].sort_values("pridict2_best_K562", ascending=False)["genomic_spacer_5_3"].tolist()

        # Check top 5 PRIDICT2 pegRNAs (by HEK and K562) for donor variant overlap on PBS/RTT
        for metric, col in [("HEK", "PRIDICT2_0_editing_Score_deep_HEK"), ("K562", "PRIDICT2_0_editing_Score_deep_K562")]:
            top5 = pr_df.sort_values(col, ascending=False).head(5)
            for rank_i, (_, row) in enumerate(top5.iterrows(), 1):
                sp = row["genomic_spacer_5_3"]
                pbs_hits = map_seq_to_grch38(rc(row["PBSrevcomp"]), ref, deletion, direction)
                pbs_vars = overlapping_variants(pbs_hits[0][0], pbs_hits[0][1], common_vars) if pbs_hits else []
                # RTT footprint on target (approximate from RT_initial_location in wide_initial_target)
                rt_loc = ast.literal_eval(row["RT_initial_location"])
                rt_init_seq = row["wide_initial_target"][rt_loc[0]:rt_loc[1]]
                rt_hits = map_seq_to_grch38(rt_init_seq, ref, deletion, direction)
                rt_vars = overlapping_variants(rt_hits[0][0], rt_hits[0][1], common_vars) if rt_hits else []
                rt_non_target = [v for v in rt_vars if not v.startswith("rs58255304")]
                pbs_non_target = [v for v in pbs_vars if not v.startswith("rs58255304")]
                top_consensus_rows.append({
                    "direction": direction,
                    "ranking_model": f"PRIDICT2_{metric}",
                    "rank": rank_i,
                    "genomic_spacer_5_3": sp,
                    "pridict2_U6_spacer": row["Spacer-Sequence"],
                    "strand": row["Target-Strand"],
                    "editing_position": int(row["Editing_Position"]),
                    "PBS_len": int(row["PBSlength"]),
                    "RTT_len": int(row["RTlength"]),
                    "RT_overhang_len": int(row["RToverhanglength"]),
                    "HEK_score": round(float(row["PRIDICT2_0_editing_Score_deep_HEK"]), 2),
                    "HEK_pct": round(float(row["HEK_percentile_to_librarydiverse"]), 1),
                    "K562_score": round(float(row["PRIDICT2_0_editing_Score_deep_K562"]), 2),
                    "K562_pct": round(float(row["K562_percentile_to_librarydiverse"]), 1),
                    "in_repo_spacers": sp in repo_spacers,
                    "offtarget_screened": sp in ot_map,
                    "ot_ngg_le2": int(ot_map[sp]["ot_ngg_mm0"] + ot_map[sp]["ot_ngg_mm1"] + ot_map[sp]["ot_ngg_mm2"]) if sp in ot_map else None,
                    "ot_ngg_seed0_le3": int(ot_map[sp]["ot_ngg_seed0_mm_le3"]) if sp in ot_map else None,
                    "non_target_donor_vars_on_PBS": "; ".join(pbs_non_target) if pbs_non_target else "none",
                    "non_target_donor_vars_on_RTT": "; ".join(rt_non_target) if rt_non_target else "none",
                })

        # PrimeDesign ngRNAs (PE3 and PE3b) for our lead spacer AGCCCGAGGAGGGACATCAG
        lead_sp = "AGCCCGAGGAGGGACATCAG"
        lead_nums = pd_d_peg[pd_d_peg["Spacer_sequence"] == lead_sp]["pegRNA_number"].unique()
        lead_ngs = pd_d_ng[pd_d_ng["pegRNA_number"].isin(lead_nums)].drop_duplicates(subset=["Spacer_sequence", "Annotation", "ngRNA-to-pegRNA_distance"])
        for _, nrow in lead_ngs.iterrows():
            nsp = nrow["Spacer_sequence"]
            # ngRNA targets edited sequence in PE3b, or ref/edited in PE3
            nhits = map_seq_to_grch38(nsp, ref, deletion, direction)
            if not nhits:
                # Try the opposite (desired) sequence for PE3b
                opp_dir = "DEL_to_INS_reference" if direction == "INS_reference_to_DEL" else "INS_reference_to_DEL"
                nhits = map_seq_to_grch38(nsp, ref, deletion, opp_dir)
            nvars = overlapping_variants(nhits[0][0], nhits[0][1], common_vars) if nhits else []
            nvars_nt = [v for v in nvars if not v.startswith("rs58255304")]
            ngrna_rows.append({
                "direction": direction,
                "for_pegRNA_spacer": lead_sp,
                "ngRNA_spacer_5_3": nsp,
                "PAM": nrow["PAM_sequence"],
                "strand": nrow["Strand"],
                "annotation": nrow["Annotation"],
                "nick_distance_nt": int(nrow["ngRNA-to-pegRNA_distance"]),
                "grch38_footprint": f"{nhits[0][0]}-{nhits[0][1]}({nhits[0][2]})" if nhits else "edited_junction",
                "non_target_donor_vars": "; ".join(nvars_nt) if nvars_nt else "none",
                "offtarget_screened": nsp in ot_map,
            })

        summary["directions"][direction] = {
            "repo_passed_rows": int(len(r_dir)),
            "repo_unique_spacers": len(repo_spacers),
            "primedesign_default_peg_rows": int(len(pd_d_peg)),
            "primedesign_default_unique_spacers": len(pd_def_spacers),
            "primedesign_matched_peg_rows": int(len(pd_m_peg)),
            "primedesign_matched_unique_spacers": len(pd_match_spacers),
            "primedesign_default_ngrna_rows": int(len(pd_d_ng)),
            "pridict2_total_rows": int(len(pr_df)),
            "pridict2_unique_spacers": len(pr_spacers),
            "spacer_overlap_repo_vs_primedesign_default": sorted(repo_spacers & pd_def_spacers),
            "spacer_only_in_repo_vs_pd_def": sorted(repo_spacers - pd_def_spacers),
            "spacer_only_in_pd_def_vs_repo": sorted(pd_def_spacers - repo_spacers),
            "spacer_overlap_repo_vs_primedesign_matched": sorted(repo_spacers & pd_match_spacers),
            "spacer_only_in_pd_match_vs_repo": sorted(pd_match_spacers - repo_spacers),
            "spacer_overlap_repo_vs_pridict2": sorted(repo_spacers & pr_spacers),
            "spacer_only_in_repo_vs_pridict2": sorted(repo_spacers - pr_spacers),
            "spacer_only_in_pridict2_vs_repo": sorted(pr_spacers - repo_spacers),
            "exact_spacer_pbs_rtt_overlap_repo_vs_pridict2": len(exact_repo_pr),
            "exact_spacer_pbs_rtt_overlap_repo_vs_pd_matched": len(exact_repo_pdm),
            "top3_spacer_overlap_repo_vs_pridict2_HEK": sorted(set(repo_order[:3]) & set(pr_hek_order[:3])),
            "top3_spacer_overlap_repo_vs_pridict2_K562": sorted(set(repo_order[:3]) & set(pr_k562_order[:3])),
            "top5_spacer_overlap_repo_vs_pridict2_HEK": sorted(set(repo_order[:5]) & set(pr_hek_order[:5])),
            "top5_spacer_overlap_repo_vs_pridict2_K562": sorted(set(repo_order[:5]) & set(pr_k562_order[:5])),
            "correlations": corr,
        }

    # Sensitivity: INS->DEL right-aligned (4206759) vs left-aligned (4206755)
    sp_r = pr_ins.groupby("genomic_spacer_5_3")[["PRIDICT2_0_editing_Score_deep_HEK", "PRIDICT2_0_editing_Score_deep_K562"]].max()
    sp_l = pr_ins_left.groupby("genomic_spacer_5_3")[["PRIDICT2_0_editing_Score_deep_HEK", "PRIDICT2_0_editing_Score_deep_K562"]].max()
    summary["homopolymer_left_vs_right_sensitivity"] = {
        "right_aligned_4206759_spacers": len(sp_r),
        "left_aligned_4206755_spacers": len(sp_l),
        "new_spacers_only_when_left_aligned": sorted(set(sp_l.index) - set(sp_r.index)),
        "lost_spacers_when_left_aligned": sorted(set(sp_r.index) - set(sp_l.index)),
        "top_spacer_right_HEK": sp_r["PRIDICT2_0_editing_Score_deep_HEK"].idxmax(),
        "top_score_right_HEK": round(float(sp_r["PRIDICT2_0_editing_Score_deep_HEK"].max()), 2),
        "top_spacer_left_HEK": sp_l["PRIDICT2_0_editing_Score_deep_HEK"].idxmax(),
        "top_score_left_HEK": round(float(sp_l["PRIDICT2_0_editing_Score_deep_HEK"].max()), 2),
        "top_spacer_right_K562": sp_r["PRIDICT2_0_editing_Score_deep_K562"].idxmax(),
        "top_score_right_K562": round(float(sp_r["PRIDICT2_0_editing_Score_deep_K562"].max()), 2),
        "top_spacer_left_K562": sp_l["PRIDICT2_0_editing_Score_deep_K562"].idxmax(),
        "top_score_left_K562": round(float(sp_l["PRIDICT2_0_editing_Score_deep_K562"].max()), 2),
    }

    # Save tables
    pd.DataFrame(spacer_rows).to_csv(OUT / "spacer_level_comparison.csv", index=False)
    pd.DataFrame(top_consensus_rows).to_csv(OUT / "top_pegrna_consensus.csv", index=False)
    pd.DataFrame(ngrna_rows).to_csv(OUT / "primedesign_lead_ngrnas.csv", index=False)
    (OUT / "comparison_summary.json").write_text(json.dumps(summary, indent=2) + "\n")

    print("=== SUMMARY JSON ===")
    print(json.dumps(summary, indent=2))
    print("\n=== SPACER TABLE ===")
    sp_out = pd.DataFrame(spacer_rows)
    cols = ["direction", "genomic_spacer_5_3", "in_repo_passed", "in_primedesign_default", "in_pridict2",
            "repo_best_rank", "pridict2_best_HEK", "pridict2_best_HEK_rank", "pridict2_best_K562", "pridict2_best_K562_rank",
            "pridict2_best_HEK_PBS_RTT", "ot_ngg_le2", "ot_ngg_seed0_le3", "donor_variants_on_spacer_non_target"]
    print(sp_out[cols].to_string(index=False))

    print("\n=== TOP 5 PRIDICT2 PEGRNAS ===")
    print(pd.DataFrame(top_consensus_rows)[["direction", "ranking_model", "rank", "genomic_spacer_5_3", "PBS_len", "RTT_len", "HEK_score", "K562_score", "ot_ngg_le2", "non_target_donor_vars_on_PBS", "non_target_donor_vars_on_RTT"]].to_string(index=False))

    print("\n=== PRIMEDESIGN ngRNAs FOR LEAD SPACER AGCCCGAGGAGGGACATCAG ===")
    print(pd.DataFrame(ngrna_rows).to_string(index=False))

if __name__ == "__main__":
    main()
