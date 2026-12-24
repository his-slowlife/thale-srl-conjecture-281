#!/usr/bin/env python3
"""Summarise an AlphaFold Server run of the 4 mature SRL proteoforms and the
4 SRL + SERCA2a complexes, and extract the small, citable parts of each
result archive into this directory.

The archives themselves are NOT committed: eight of them total ~190 MB,
almost all of it MSAs, template hits and per-atom PAE. What is committed is
the input that was submitted, the confidence metrics of all 40 models, the
rank-0 structure of each job, and checksums that tie this directory back to
the archives.

Usage (archives named <job name>.zip):

    python3 analysis/proteoform_biophysics/alphafold_server_run/summarize_alphafold_server_run.py \
        --archive-dir /path/to/af_server_outputs \
        --out-dir analysis/proteoform_biophysics/alphafold_server_run

Outputs are byte-deterministic: gzip members are written with mtime 0.

AlphaFold Server output is subject to the AlphaFold Server Output Terms of
Use; `terms_of_use.md` is copied here from the archives. Results are
exploratory in-silico structural context only.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import pathlib
import statistics as st
import zipfile
from typing import Dict, List, Tuple

JOBS = [
    "SRL_857_mature_monomer",
    "SRL_486_mature_monomer",
    "SRL_932_mature_monomer",
    "SRL_473_mature_monomer",
    "SRL_932_mature_plus_SERCA2a",
    "SRL_473_mature_plus_SERCA2a",
    "SRL_857_mature_plus_SERCA2a",
    "SRL_486_mature_plus_SERCA2a",
]

# Mature numbering = UniProt Q86TD4 numbering minus the 20-aa signal peptide.
REGIONS: Dict[str, List[Tuple[str, int, int]]] = {
    "SRL_932_mature_monomer": [
        ("acidic_IDR_mature_1_459", 1, 459),
        ("c_terminal_domain_mature_460_912", 460, 912),
    ],
    "SRL_857_mature_monomer": [
        ("acidic_IDR_mature_1_384", 1, 384),
        ("c_terminal_domain_mature_385_837", 385, 837),
    ],
    "SRL_486_mature_monomer": [("whole_chain_mature_1_466", 1, 466)],
    "SRL_473_mature_monomer": [
        ("whole_chain_mature_1_453", 1, 453),
        ("dynamin_type_G_core_mature_70_311", 70, 311),
    ],
}


def gzip_write(path: pathlib.Path, payload: bytes) -> None:
    with open(path, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
            gz.write(payload)


def ca_plddt(cif_text: str) -> Dict[Tuple[str, int], float]:
    """Cα pLDDT per residue, read from the B-factor column of an AF3 mmCIF."""
    out: Dict[Tuple[str, int], float] = {}
    for line in cif_text.splitlines():
        if not line.startswith("ATOM"):
            continue
        parts = line.split()
        if parts[3] != "CA":
            continue
        out[(parts[6], int(parts[8]))] = float(parts[14])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    args = ap.parse_args()

    adir = pathlib.Path(args.archive_dir)
    odir = pathlib.Path(args.out_dir)
    for sub in ("job_requests", "summary_confidences", "models_rank0"):
        (odir / sub).mkdir(parents=True, exist_ok=True)

    summary = {
        "status": "alphafold_server_run_summary",
        "service": "https://alphafoldserver.com/",
        "run_date": "2026-12-24",
        "model_seeds_per_job": ["1"],
        "diffusion_samples_per_job": 5,
        "license_note": (
            "AlphaFold Server output is subject to the AlphaFold Server Output Terms of Use "
            "(non-commercial research). See terms_of_use.md. Cite Abramson, J et al., "
            "Accurate structure prediction of biomolecular interactions with AlphaFold 3, Nature (2024)."
        ),
        "interpretation_limit": (
            "Exploratory in-silico structural context. Not evidence for Conjecture 281, not a binding "
            "affinity, and not proof that SRL does or does not interact with SERCA2a. The membrane plane "
            "is not modelled, so interface scores for SERCA2a are descriptive only."
        ),
        "archives_not_committed": (
            "The eight result archives (~190 MB) are not in this repository. Their SHA-256 values are "
            "recorded below so a holder of the archives can confirm these files came from them."
        ),
        "jobs": [],
    }

    plddt_rows = ["job,chain,residue_index,plddt"]
    terms_written = False

    for job in JOBS:
        zpath = adir / f"{job}.zip"
        digest = hashlib.sha256(zpath.read_bytes()).hexdigest()
        with zipfile.ZipFile(zpath) as z:
            names = z.namelist()

            jr_name = next(n for n in names if n.endswith("_job_request.json"))
            jr_bytes = z.read(jr_name)
            (odir / "job_requests" / f"{job}.json").write_bytes(jr_bytes)
            jr = json.loads(jr_bytes)
            jr_job = jr[0] if isinstance(jr, list) else jr

            models = []
            for i in range(5):
                sc_name = next(n for n in names if n.endswith(f"_summary_confidences_{i}.json"))
                sc_bytes = z.read(sc_name)
                (odir / "summary_confidences" / f"{job}_{i}.json").write_bytes(sc_bytes)
                sc = json.loads(sc_bytes)
                models.append(
                    {
                        "sample": i,
                        "ptm": sc.get("ptm"),
                        "iptm": sc.get("iptm"),
                        "ranking_score": sc.get("ranking_score"),
                        "fraction_disordered": sc.get("fraction_disordered"),
                        "has_clash": sc.get("has_clash"),
                        "chain_ptm": sc.get("chain_ptm"),
                        "chain_iptm": sc.get("chain_iptm"),
                    }
                )

            cif_name = next(n for n in names if n.endswith("_model_0.cif"))
            cif_bytes = z.read(cif_name)
            gzip_write(odir / "models_rank0" / f"{job}_model_0.cif.gz", cif_bytes)

            if not terms_written and "terms_of_use.md" in names:
                (odir / "terms_of_use.md").write_bytes(z.read("terms_of_use.md"))
                terms_written = True

        res = ca_plddt(cif_bytes.decode())
        chains = sorted({c for c, _ in res})
        per_chain = {}
        for c in chains:
            vals = [p for (cc, _), p in sorted(res.items()) if cc == c]
            per_chain[c] = {
                "n_residues": len(vals),
                "mean_plddt": round(st.mean(vals), 2),
                "percent_below_50": round(sum(1 for v in vals if v < 50) / len(vals) * 100, 2),
            }
        for (c, idx), v in sorted(res.items()):
            plddt_rows.append(f"{job},{c},{idx},{v:.2f}")

        regions = {}
        for label, lo, hi in REGIONS.get(job, []):
            vals = [p for (c, s), p in res.items() if c == chains[0] and lo <= s <= hi]
            regions[label] = {"n_residues": len(vals), "mean_plddt": round(st.mean(vals), 2)}

        summary["jobs"].append(
            {
                "name": job,
                "archive": f"{job}.zip",
                "archive_sha256": digest,
                "archive_bytes": zpath.stat().st_size,
                "model_seeds": jr_job.get("modelSeeds"),
                "chain_lengths": [len(c["proteinChain"]["sequence"]) for c in jr_job["sequences"]],
                "rank0": models[0],
                "all_samples": models,
                "rank0_plddt_by_chain": per_chain,
                "rank0_plddt_by_region": regions,
            }
        )

    (odir / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    gzip_write(odir / "per_residue_plddt_rank0.csv.gz", ("\n".join(plddt_rows) + "\n").encode())
    print(f"Summarised {len(JOBS)} AlphaFold Server jobs -> {odir}")


if __name__ == "__main__":
    main()
