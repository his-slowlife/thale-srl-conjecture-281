#!/usr/bin/env python3
"""Run independent prime-editing design/scoring tools (PrimeDesign + PRIDICT2.0)
on the locked GRCh38 SRL rs58255304 locus (chr16:4206300-4207200).
"""
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

# Repository-relative defaults; external tool checkouts are located via environment variables.
HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
FASTA = REPO / "analysis/prehost_design/editing/grch38_chr16_4206300_4207200.fasta"
OUT_DIR = HERE / "raw_outputs"
PD_SCRIPT = Path(os.environ.get("PRIMEDESIGN_SCRIPT", "/workspace/pe_tools_src/PrimeDesign/PrimeDesign/command_line/primedesign.py"))
PRIDICT_SCRIPT = Path(os.environ.get("PRIDICT2_SCRIPT", "/workspace/pe_tools_src/PRIDICT2/pridict2_pegRNA_design.py"))
VENV_PE2 = os.environ.get("PE2_PYTHON", "/workspace/.venv-pe2/bin/python")

START = 4206300
DELETED_POS = 4206759
IDX = DELETED_POS - START  # 459

def read_fasta_seq(path: Path) -> str:
    lines = [l.strip() for l in path.read_text().splitlines() if l.strip() and not l.startswith(">")]
    return "".join(lines).upper()

def main():
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ref = read_fasta_seq(FASTA)
    assert len(ref) == 901, f"Unexpected length {len(ref)}"
    assert ref[IDX] == "C"
    assert ref[4206754 - START : 4206759 - START + 1] == "TCCCCC"
    deletion = ref[:IDX] + ref[IDX + 1:]
    assert len(deletion) == 900

    # Use +-150 bp flanking context around the edit (total ~300 bp, standard for both tools)
    flank = 150
    ins_to_del_pd = f"{ref[IDX-flank:IDX]}(-{ref[IDX]}){ref[IDX+1:IDX+1+flank]}"
    del_to_ins_pd = f"{deletion[IDX-flank:IDX]}(+{ref[IDX]}){deletion[IDX:IDX+flank]}"

    # Also check left-aligned homopolymer position (chr16:4206755, idx=455) for sensitivity
    idx_left = 4206755 - START
    assert ref[idx_left] == "C"
    ins_to_del_pridict = f"{ref[IDX-flank:IDX]}({ref[IDX]}/-){ref[IDX+1:IDX+1+flank]}"
    del_to_ins_pridict = f"{deletion[IDX-flank:IDX]}(-/C){deletion[IDX:IDX+flank]}"
    ins_to_del_pridict_left = f"{ref[idx_left-flank:idx_left]}({ref[idx_left]}/-){ref[idx_left+1:idx_left+1+flank]}"

    # 1. Run PrimeDesign (default PBS/RTT + ngRNAs, and matched PBS/RTT grid)
    pd_dir = OUT_DIR / "primedesign"
    pd_dir.mkdir(parents=True, exist_ok=True)
    pd_input = pd_dir / "srl_rs58255304_inputs.csv"
    pd_input.write_text(
        "target_name,target_sequence\n"
        f"SRL_INS_reference_to_DEL,{ins_to_del_pd}\n"
        f"SRL_DEL_to_INS_reference,{del_to_ins_pd}\n"
    )

    pd_def_out = pd_dir / "default_run"
    pd_def_out.mkdir(exist_ok=True)
    print(">>> Running PrimeDesign (default PBS 10-16, RTT 10-16, ngRNA 0-120)...")
    subprocess.run([
        VENV_PE2, str(PD_SCRIPT),
        "-f", str(pd_input),
        "-n_pegrnas", "50",
        "-n_ngrnas", "20",
        "-out", str(pd_def_out),
    ], check=True)

    pd_match_out = pd_dir / "matched_grid_run"
    pd_match_out.mkdir(exist_ok=True)
    print(">>> Running PrimeDesign (matched PBS 10 12 15, RTT 10 12 15 20 25 30 40 50)...")
    subprocess.run([
        VENV_PE2, str(PD_SCRIPT),
        "-f", str(pd_input),
        "-pbs", "10", "12", "15",
        "-rtt", "10", "12", "15", "20", "25", "30", "40", "50",
        "-n_pegrnas", "50",
        "-n_ngrnas", "20",
        "-out", str(pd_match_out),
    ], check=True)

    # 2. Run PRIDICT2.0 (5-fold ensemble, CPU)
    pridict_out = OUT_DIR / "pridict2"
    pridict_out.mkdir(parents=True, exist_ok=True)
    for name, seq in [
        ("SRL_INS_reference_to_DEL", ins_to_del_pridict),
        ("SRL_DEL_to_INS_reference", del_to_ins_pridict),
        ("SRL_INS_reference_to_DEL_left_aligned", ins_to_del_pridict_left),
    ]:
        print(f">>> Running PRIDICT2.0 (5-fold) on {name}...")
        subprocess.run([
            VENV_PE2, str(PRIDICT_SCRIPT), "single",
            "--sequence-name", name,
            "--sequence", seq,
            "--use_5folds",
            "--output-dir", str(pridict_out),
        ], cwd=str(PRIDICT_SCRIPT.parent), check=True)

    print("ALL INDEPENDENT TOOL RUNS COMPLETED SUCCESSFULLY.")

if __name__ == "__main__":
    main()
