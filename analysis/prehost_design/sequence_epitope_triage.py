#!/usr/bin/env python3
"""Sequence-based 857 junction epitope triage; no binding or structural-accessibility claim."""
import csv
import importlib.metadata
import json
import os
import re
from pathlib import Path

import metapredict as meta
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from analysis.derive_srl_products import read_fasta

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/binder"
PROTEOME = Path(os.environ.get("THALE_PROTEOME", str(ROOT / ".cache/uniprot_human_reviewed.fasta.gz")))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    products = {name: read_fasta(ROOT / f"reference/derived/{name}.fasta")[0][1]
                for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473")}
    seq = products["SRL_857"]
    assert seq[400:410] and len(seq) == 857
    disorder = meta.predict_disorder(seq)
    candidates = []
    junction = 404  # number of residues before the reconstructed 857 junction
    for left in range(4, 16):
        for right in range(4, 16):
            peptide = seq[junction-left:junction] + seq[junction:junction+right]
            if len(peptide) != left + right:
                continue
            if any(peptide in other for name, other in products.items() if name != "SRL_857"):
                continue
            window_disorder = disorder[junction-left:junction+right]
            eq_run = max((len(x) for x in re.findall(r"[EQ]+", peptide)), default=0)
            analysis = ProteinAnalysis(peptide)
            candidates.append({"peptide": peptide, "length_aa": len(peptide),
                               "left_junction_residues": left, "right_junction_residues": right,
                               "start_aa_857": junction - left + 1, "end_aa_857": junction + right,
                               "mean_metapredict_disorder": round(float(window_disorder.mean()), 4),
                               "acidic_fraction_DE": round(sum(x in "DE" for x in peptide) / len(peptide), 4),
                               "basic_fraction_KR": round(sum(x in "KR" for x in peptide) / len(peptide), 4),
                               "charge_pH7_sequence_based": round(analysis.charge_at_pH(7.0), 3),
                               "gravy": round(analysis.gravy(), 4), "max_EQ_run": eq_run,
                               "unique_among_four_products": True,
                               "structural_accessibility": "not_predicted",
                               "binding_affinity": "not_predicted"})
    assert candidates
    proteome = read_fasta(PROTEOME)
    assert len(proteome) == 42560
    for row in candidates:
        hits = [header for header, protein in proteome if row["peptide"] in protein]
        row["reviewed_proteome_hits"] = len(hits)
        row["reviewed_proteome_hit_headers"] = ";".join(hits[:5])
    candidates.sort(key=lambda r: (r["reviewed_proteome_hits"], r["acidic_fraction_DE"],
                                   r["max_EQ_run"], abs(r["length_aa"] - 16), r["peptide"]))
    with (OUT / "junction_epitope_sequence_triage.csv").open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(candidates[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(candidates)
    with (OUT / "srl857_disorder_profile.csv").open("w", newline="") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["residue_1based", "amino_acid", "metapredict_disorder"])
        writer.writerows((i + 1, aa, round(float(score), 4)) for i, (aa, score) in enumerate(zip(seq, disorder)))
    unique = sum(r["reviewed_proteome_hits"] == 0 for r in candidates)
    summary = {
        "status": "sequence_based_epitope_triage_not_binder_design_validation",
        "junction_spanning_windows": len(candidates),
        "windows_absent_from_reviewed_proteome": unique,
        "proteome_sha256": "96a0fc42f6dbba02386eaae1d0241407eef335876bf0ddc6b1aa91144cb961ae",
        "metapredict_version": importlib.metadata.version("metapredict"),
        "full_length_structure_model_status": "not_run_no_structure_engine_or_weights_invoked",
        "interpretation_limit": "Disorder is not structural accessibility. Exact peptide absence is not binder specificity. No affinity, developability or native-protein recognition is predicted.",
        "next_experimental_step": "If separately resourced, use the table to choose epitopes for display/immunisation and test cross-reactivity against 932, 486 and 473."
    }
    (OUT / "binder_triage_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
