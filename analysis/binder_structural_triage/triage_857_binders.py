#!/usr/bin/env python3
"""Structural and accessibility triage of the 144 SRL-857 junction-spanning binder windows.

Uses AlphaFold DB v6 predicted structure of human SRL 932-aa (AF-Q86TD4-1-F1) as a flanking-context
surrogate (since 857-aa deletes residues 405..479 of 932-aa and has no experimental structure).

Status: optional computational triage (if separately resourced); no 857-aa structure prediction,
no binder affinity prediction, and no experimental validation.
"""
import csv
import hashlib
import json
import re
import urllib.request
from pathlib import Path

from Bio.PDB import PDBParser
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/binder_structural_triage"
OUT.mkdir(parents=True, exist_ok=True)
CACHE_PDB = ROOT / ".cache/AF-Q86TD4-1-F1-model_v6.pdb"

AF_URL = "https://alphafold.ebi.ac.uk/files/AF-Q86TD4-1-F1-model_v6.pdb"

# Tien et al. (2013) theoretical max ASA (Angstrom^2) for relative solvent accessibility (RSA)
MAX_ASA = {
    "A": 129.0, "R": 274.0, "N": 195.0, "D": 193.0, "C": 167.0,
    "E": 223.0, "Q": 225.0, "G": 104.0, "H": 224.0, "I": 197.0,
    "L": 201.0, "K": 236.0, "M": 224.0, "F": 240.0, "P": 159.0,
    "S": 155.0, "T": 172.0, "W": 285.0, "Y": 263.0, "V": 174.0,
}


def read_fasta_seq(path: Path) -> str:
    return "".join(l.strip() for l in path.read_text().splitlines() if not l.startswith(">"))


def find_sequons(seq: str):
    # 1-based positions of N in N-X-[S/T] (X != P)
    return [m.start() + 1 for m in re.finditer(r"N[^P][ST]", seq)]


def main():
    CACHE_PDB.parent.mkdir(parents=True, exist_ok=True)
    if not CACHE_PDB.is_file():
        req = urllib.request.Request(AF_URL, headers={"User-Agent": "thale-srl-binder-triage/1.0"})
        with urllib.request.urlopen(req, timeout=120) as resp:
            CACHE_PDB.write_bytes(resp.read())
    pdb_sha256 = hashlib.sha256(CACHE_PDB.read_bytes()).hexdigest()

    seq932 = read_fasta_seq(ROOT / "reference/derived/SRL_932.fasta")
    seq857 = read_fasta_seq(ROOT / "reference/derived/SRL_857.fasta")
    assert len(seq932) == 932 and len(seq857) == 857
    assert seq857 == seq932[:404] + seq932[479:]

    parser = PDBParser(QUIET=True)
    structure = parser.get_structure("AF_Q86TD4_1", str(CACHE_PDB))
    sr = ShrakeRupley()
    sr.compute(structure, level="R")

    chain = next(structure[0].get_chains())
    residues = [r for r in chain.get_residues() if r.id[0] == " "]
    pdb_seq = "".join(seq1(r.get_resname()) for r in residues)
    assert len(pdb_seq) == 932
    seq_diffs = [{"pos_1based": i + 1, "SRL_932": a, "AFDB_Q86TD4_1": b} for i, (a, b) in enumerate(zip(seq932, pdb_seq)) if a != b]
    assert seq_diffs == [{"pos_1based": 294, "SRL_932": "N", "AFDB_Q86TD4_1": "S"}, {"pos_1based": 296, "SRL_932": "S", "AFDB_Q86TD4_1": "A"}]
    assert pdb_seq[350:550] == seq932[350:550]

    # Per-residue pLDDT (B-factor on CA) and SASA / RSA on 932-aa
    res_metrics_932 = {}
    for idx, res in enumerate(residues, 1):
        aa = seq1(res.get_resname())
        plddt = float(res["CA"].get_bfactor())
        sasa = float(res.sasa)
        rsa = min(1.0, sasa / MAX_ASA[aa])
        res_metrics_932[idx] = {"aa": aa, "plddt": plddt, "sasa": sasa, "rsa": rsa}

    sequons_857 = find_sequons(seq857)
    sequons_932 = find_sequons(seq932)

    # Map 857 1-based position -> 932 1-based position
    def map857_to_932(pos857: int) -> int:
        return pos857 if pos857 <= 404 else pos857 + 75

    windows = list(csv.DictReader((ROOT / "analysis/prehost_design/binder/junction_epitope_sequence_triage.csv").open()))
    assert len(windows) == 144

    out_rows = []
    for w in windows:
        s857 = int(w["start_aa_857"])
        e857 = int(w["end_aa_857"])
        left_res = int(w["left_junction_residues"])
        right_res = int(w["right_junction_residues"])
        mapped_positions = [map857_to_932(p) for p in range(s857, e857 + 1)]
        plddts = [res_metrics_932[p]["plddt"] for p in mapped_positions]
        sasas = [res_metrics_932[p]["sasa"] for p in mapped_positions]
        rsas = [res_metrics_932[p]["rsa"] for p in mapped_positions]

        mean_plddt = sum(plddts) / len(plddts)
        min_plddt = min(plddts)
        max_plddt = max(plddts)
        mean_sasa = sum(sasas) / len(sasas)
        mean_rsa = sum(rsas) / len(rsas)
        frac_exposed = sum(1 for x in rsas if x >= 0.25) / len(rsas)

        min_dist_seq857 = min(
            0 if s857 <= sq <= e857 else min(abs(sq - s857), abs(sq - e857))
            for sq in sequons_857
        )
        centering_min_flank = min(left_res, right_res)
        centering_balance = round(centering_min_flank / max(left_res, right_res), 4)

        charge = float(w["charge_pH7_sequence_based"])
        acidic = float(w["acidic_fraction_DE"])
        gravy = float(w["gravy"])
        max_eq = int(w["max_EQ_run"])

        flags = []
        if mean_plddt < 50.0:
            flags.append("afdb_932_very_low_pLDDT_disordered_region")
        if acidic > 0.35:
            flags.append("high_acidic_fraction_gt_35pct")
        if charge <= -7.0:
            flags.append("extreme_negative_charge_le_minus7")
        if max_eq >= 4:
            flags.append("homopolymeric_EQ_run_ge_4")
        if min_dist_seq857 <= 10:
            flags.append("near_N_glyc_sequon_le_10aa")
        if centering_min_flank < 5:
            flags.append("asymmetric_junction_flank_lt_5aa")

        out_rows.append({
            "peptide": w["peptide"],
            "length_aa": int(w["length_aa"]),
            "start_aa_857": s857,
            "end_aa_857": e857,
            "left_junction_residues": left_res,
            "right_junction_residues": right_res,
            "centering_min_flank": centering_min_flank,
            "centering_balance": centering_balance,
            "mean_metapredict_disorder": float(w["mean_metapredict_disorder"]),
            "afdb_932_flank_mean_pLDDT": round(mean_plddt, 2),
            "afdb_932_flank_min_pLDDT": round(min_plddt, 2),
            "afdb_932_flank_max_pLDDT": round(max_plddt, 2),
            "afdb_932_flank_mean_SASA_A2": round(mean_sasa, 2),
            "afdb_932_flank_mean_RSA": round(mean_rsa, 4),
            "afdb_932_flank_frac_exposed_RSA_ge_025": round(frac_exposed, 4),
            "dist_to_nearest_857_sequon_aa": min_dist_seq857,
            "acidic_fraction_DE": acidic,
            "charge_pH7": charge,
            "gravy": gravy,
            "max_EQ_run": max_eq,
            "n_risk_flags": len(flags),
            "risk_flags": ";".join(flags),
            "structure_basis": "AF-Q86TD4-1-F1_v6_932aa_flanking_surrogate_not_857aa_structure",
            "binding_affinity": "not_predicted",
        })

    # Sort by: fewest risk flags, best junction centering, lowest acidic fraction, shortest usable length
    out_rows.sort(key=lambda r: (r["n_risk_flags"], -r["centering_min_flank"], r["acidic_fraction_DE"], r["length_aa"]))

    with (OUT / "binder_structural_triage.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), lineterminator="\n")
        w.writeheader()
        w.writerows(out_rows)

    summary = {
        "status": "optional_computational_structural_triage_no_857aa_structure_or_affinity_claim",
        "optional_branch_note": "Binder development is an optional stretch branch (if separately resourced) and is not on the Stage 0-2 critical path.",
        "alphafold_db_entry": "AF-Q86TD4-1-F1",
        "alphafold_db_model_version": 6,
        "alphafold_db_url": AF_URL,
        "alphafold_db_pdb_sha256": pdb_sha256,
        "alphafold_db_sequence_identity_to_SRL_932": "930/932 exact (100% across residues 351-550); 2 polymorphism diffs at 294 (N->S) and 296 (S->A)",
        "alphafold_db_sequence_diffs": seq_diffs,
        "windows_evaluated": len(out_rows),
        "sequons_in_932_1based": sequons_932,
        "sequons_in_857_1based": sequons_857,
        "flank_pLDDT_range_across_144_windows": [
            round(min(r["afdb_932_flank_mean_pLDDT"] for r in out_rows), 2),
            round(max(r["afdb_932_flank_mean_pLDDT"] for r in out_rows), 2),
        ],
        "flank_RSA_range_across_144_windows": [
            round(min(r["afdb_932_flank_mean_RSA"] for r in out_rows), 4),
            round(max(r["afdb_932_flank_mean_RSA"] for r in out_rows), 4),
        ],
        "windows_with_afdb_932_mean_pLDDT_lt_50": sum(1 for r in out_rows if r["afdb_932_flank_mean_pLDDT"] < 50.0),
        "windows_with_afdb_932_mean_RSA_ge_050": sum(1 for r in out_rows if r["afdb_932_flank_mean_RSA"] >= 0.50),
        "min_dist_to_857_sequon_across_windows": min(r["dist_to_nearest_857_sequon_aa"] for r in out_rows),
        "top_10_ranked_windows_for_review": out_rows[:10],
        "interpretation_limit": "AF-Q86TD4-1-F1 is a predicted structure of the 932-aa isoform, not 857-aa. Low pLDDT and high RSA indicate a predicted intrinsically disordered, solvent-exposed acidic region in 932-aa; this does not predict native 857-aa conformation, Ca2+-bound folding, immunogenicity, or binder affinity.",
    }
    (OUT / "binder_structural_triage_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print("DONE! windows:", len(out_rows),
          "pLDDT range:", summary["flank_pLDDT_range_across_144_windows"],
          "RSA range:", summary["flank_RSA_range_across_144_windows"],
          "pLDDT<50:", summary["windows_with_afdb_932_mean_pLDDT_lt_50"],
          "sequons_857:", sequons_857, "min_dist_seq:", summary["min_dist_to_857_sequon_across_windows"])
    for r in out_rows[:5]:
        print(" TOP:", r["peptide"], "len=", r["length_aa"], "flanks=", f"{r['left_junction_residues']}/{r['right_junction_residues']}", "pLDDT=", r["afdb_932_flank_mean_pLDDT"], "RSA=", r["afdb_932_flank_mean_RSA"], "charge=", r["charge_pH7"], "flags=", r["n_risk_flags"])


if __name__ == "__main__":
    main()
