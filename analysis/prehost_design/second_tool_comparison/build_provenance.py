#!/usr/bin/env python3
"""Generate environment_and_provenance.json with exact commits, versions, licenses, and SHA-256 checksums."""
import hashlib
import json
import platform
import subprocess
from datetime import datetime, timezone, timedelta
from pathlib import Path

import os

OUT = Path(__file__).resolve().parent
REPO = OUT.parents[2]
PE2_PYTHON = os.environ.get("PE2_PYTHON", "/workspace/.venv-pe2/bin/python")
PRIMEDESIGN_DIR = Path(os.environ.get("PRIMEDESIGN_DIR", "/workspace/pe_tools_src/PrimeDesign"))
PRIDICT2_DIR = Path(os.environ.get("PRIDICT2_DIR", "/workspace/pe_tools_src/PRIDICT2"))

def sha256(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()

def git_rev(p: Path) -> str:
    return subprocess.check_output(["git", "-C", str(p), "rev-parse", "HEAD"], text=True).strip()

def pkg_ver(mod: str) -> str:
    out = subprocess.check_output([PE2_PYTHON, "-c", f"import {mod}; print(getattr({mod}, '__version__', 'unknown'))"], text=True).strip()
    return out

fasta = REPO / "analysis/prehost_design/editing/grch38_chr16_4206300_4207200.fasta"
ref = "".join(l.strip() for l in fasta.read_text().splitlines() if l.strip() and not l.startswith(">")).upper()
IDX, flank = 459, 150
deletion = ref[:IDX] + ref[IDX+1:]

now_utc7 = datetime.now(timezone(timedelta(hours=7))).isoformat(timespec="seconds")

prov = {
    "generated_at_asia_saigon": now_utc7,
    "purpose": "Independent second-tool comparison for SRL rs58255304 prime-editing pegRNA candidates (computational pre-host check; not wet-lab validation).",
    "source_repo": {
        "path": str(REPO),
        "git_head": git_rev(REPO),
        "read_only_verified": True,
        "input_files_sha256": {
            "grch38_chr16_4206300_4207200.fasta": sha256(fasta),
            "pegrna_algorithmic_candidates.csv": sha256(REPO / "analysis/prehost_design/editing/pegrna_algorithmic_candidates.csv"),
            "editing_spacer_offtargets.csv": sha256(REPO / "analysis/prehost_design/editing/offtarget/editing_spacer_offtargets.csv"),
            "editing_offtarget_and_structure.csv": sha256(REPO / "analysis/prehost_design/editing/offtarget/editing_offtarget_and_structure.csv"),
            "donor_haplotype_summary.json": sha256(REPO / "analysis/donor_haplotype_screening/donor_haplotype_summary.json"),
        },
    },
    "target_locus": {
        "variant": "rs58255304",
        "hgvs": "NC_000016.10:g.4206759del",
        "genome_build": "GRCh38",
        "fasta_region": "chr16:4206300-4207200 (+ strand, 901 nt)",
        "homopolymer_context_4206754_4206759": ref[454:460],
        "flank_nt_each_side": flank,
        "inputs": {
            "primedesign_INS_reference_to_DEL": f"{ref[IDX-flank:IDX]}(-{ref[IDX]}){ref[IDX+1:IDX+1+flank]}",
            "primedesign_DEL_to_INS_reference": f"{deletion[IDX-flank:IDX]}(+{ref[IDX]}){deletion[IDX:IDX+flank]}",
            "pridict2_INS_reference_to_DEL": f"{ref[IDX-flank:IDX]}({ref[IDX]}/-){ref[IDX+1:IDX+1+flank]}",
            "pridict2_DEL_to_INS_reference": f"{deletion[IDX-flank:IDX]}(-/C){deletion[IDX:IDX+flank]}",
        },
    },
    "independent_tools": [
        {
            "name": "PrimeDesign",
            "citation": "Hsu JY, Grünewald J, Szalay R, Shih J, Anzalone AV, Lam KC, Shen MW, Petri K, Liu DR, Joung JK, Pinello L. PrimeDesign software for rapid and simplified design of prime editing guide RNAs. Nature Communications 12, 1034 (2021).",
            "repo_url": "https://github.com/pinellolab/PrimeDesign",
            "git_commit": git_rev(PRIMEDESIGN_DIR),
            "license": "Dual license: AGPL-3.0 free for academic/non-commercial researchers; commercial/for-profit use requires purchasing a license from MIT/MGH (jyhsu@mit.edu, lpinello@mgh.harvard.edu).",
            "role": "Independent edit-centric pegRNA and PE3/PE3b nicking sgRNA (ngRNA) enumerator.",
            "cli_modes_run": [
                "default_run: PBS 10-16 nt, RTT 10-16 nt, ngRNA nicking distance 0-120 nt (defaults), -n_pegrnas 50 -n_ngrnas 20",
                "matched_grid_run: -pbs 10 12 15 -rtt 10 12 15 20 25 30 40 50 -n_pegrnas 50 -n_ngrnas 20",
            ],
            "upstream_quirk_noted": "Passing -nick_dist_min/-nick_dist_max on CLI triggers a TypeError in upstream primedesign.py line 1359 due to nargs='+' returning a list; omitting those flags uses the built-in integer defaults (0 and 120). Also, CSV input requires a header row ('target_name,target_sequence').",
        },
        {
            "name": "PRIDICT2.0",
            "citation": "Mathis N, Allam A, Kissling L, Marquart KF, Schmidheini L, Solari C, Balázs Z, Krauthammer M, Schwank G. Predicting prime editing efficiency and product purity by deep learning (PRIDICT / PRIDICT2.0). Nature Biotechnology (2023/2024).",
            "repo_url": "https://github.com/uzh-dqbm-cmi/PRIDICT2",
            "git_commit": git_rev(PRIDICT2_DIR),
            "license": "MIT License (Krauthammer Lab & Schwank Lab).",
            "role": "Published deep-learning pegRNA editing efficiency predictor (5-fold ensemble models for HEK293T and K562).",
            "cli_modes_run": [
                "single --use_5folds (CPU, default PBS 7-15 nt, RT overhang 3-19 nt, windowsize_max=25) on SRL_INS_reference_to_DEL, SRL_DEL_to_INS_reference, and SRL_INS_reference_to_DEL_left_aligned (sensitivity check).",
                "Note: --nicking (DeepSpCas9 TensorFlow module) was not enabled because PE3/PE3b ngRNAs were already enumerated by PrimeDesign and DeepSpCas9 requires legacy TensorFlow 2.13.",
            ],
            "u6_spacer_convention_note": "PRIDICT2.0 replaces the 5'-most nucleotide of Spacer-Sequence with G for U6 Pol III promoter transcription (e.g., genomic AGCCCGAGGAGGGACATCAG -> U6 GGCCCGAGGAGGGACATCAG). True 20-nt genomic protospacers were extracted directly from wide_initial_target using protospacerlocation_only_initial and verified against Spacer-Sequence[1:].",
        },
    ],
    "runtime_environment": {
        "os": platform.platform(),
        "venv": "external prime-editing tools venv (PE2_PYTHON)",
        "python": subprocess.check_output([PE2_PYTHON, "--version"], text=True).strip(),
        "packages": {
            "torch": pkg_ver("torch"),
            "pandas": pkg_ver("pandas"),
            "numpy": pkg_ver("numpy"),
            "scipy": pkg_ver("scipy"),
            "biopython": pkg_ver("Bio"),
            "primer3-py": pkg_ver("primer3"),
            "scikit-learn": pkg_ver("sklearn"),
        },
    },
    "output_files_sha256": {},
}

for p in sorted(OUT.rglob("*")):
    if p.is_file() and p.name != "environment_and_provenance.json":
        prov["output_files_sha256"][str(p.relative_to(OUT))] = sha256(p)

(OUT / "environment_and_provenance.json").write_text(json.dumps(prov, indent=2) + "\n")
print("Wrote environment_and_provenance.json with", len(prov["output_files_sha256"]), "output hashes.")
