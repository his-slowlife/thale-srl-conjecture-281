#!/usr/bin/env python3
"""Summarise an AlphaFold Server run of the 4 mature SRL proteoforms and the
4 SRL + SERCA2a complexes, and extract the small, citable parts of each
result archive into this directory.

The archives themselves are NOT committed: eight of them total ~190 MB,
almost all of it MSAs, template hits and per-atom PAE. What is committed is
the input that was submitted, the confidence metrics of all 40 models, the
rank-0 structure of each job, and checksums that tie this directory back to
the archives.

Usage (from raw archives named <job name>.zip):

    python3 analysis/proteoform_biophysics/alphafold_server_run/summarize_alphafold_server_run.py \
        --archive-dir /path/to/af_server_outputs \
        --out-dir analysis/proteoform_biophysics/alphafold_server_run

Or rebuild run_summary.json from the already-committed extracted files
(preserving recorded archive SHA-256 and byte sizes from existing run_summary.json):

    python3 analysis/proteoform_biophysics/alphafold_server_run/summarize_alphafold_server_run.py \
        --from-committed \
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
from typing import Dict, List, Optional, Tuple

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
# Entries are (label, chain_index, lo_inclusive, hi_inclusive).
REGIONS: Dict[str, List[Tuple[str, int, int, int]]] = {
    "SRL_932_mature_monomer": [
        ("acidic_IDR_mature_1_459", 0, 1, 459),
        ("c_terminal_domain_mature_460_912", 0, 460, 912),
    ],
    "SRL_857_mature_monomer": [
        ("acidic_IDR_mature_1_384", 0, 1, 384),
        ("c_terminal_domain_mature_385_837", 0, 385, 837),
    ],
    "SRL_486_mature_monomer": [
        ("whole_chain_mature_1_466", 0, 1, 466),
        ("n_terminal_ordered_window_mature_1_53", 0, 1, 53),
        ("frameshift_tail_mature_451_466", 0, 451, 466),
    ],
    "SRL_473_mature_monomer": [
        ("whole_chain_mature_1_453", 0, 1, 453),
        ("dynamin_type_G_core_mature_70_311", 0, 70, 311),
    ],
    "SRL_932_mature_plus_SERCA2a": [
        ("SRL_acidic_IDR_mature_1_459", 0, 1, 459),
        ("SRL_c_terminal_domain_mature_460_912", 0, 460, 912),
        ("SERCA2a_whole_chain_1_997", 1, 1, 997),
    ],
    "SRL_857_mature_plus_SERCA2a": [
        ("SRL_acidic_IDR_mature_1_384", 0, 1, 384),
        ("SRL_c_terminal_domain_mature_385_837", 0, 385, 837),
        ("SERCA2a_whole_chain_1_997", 1, 1, 997),
    ],
    "SRL_486_mature_plus_SERCA2a": [
        ("SRL_whole_chain_mature_1_466", 0, 1, 466),
        ("SRL_n_terminal_window_mature_1_53", 0, 1, 53),
        ("SRL_frameshift_tail_mature_451_466", 0, 451, 466),
        ("SERCA2a_whole_chain_1_997", 1, 1, 997),
    ],
    "SRL_473_mature_plus_SERCA2a": [
        ("SRL_whole_chain_mature_1_453", 0, 1, 453),
        ("SRL_dynamin_type_G_core_mature_70_311", 0, 70, 311),
        ("SERCA2a_whole_chain_1_997", 1, 1, 997),
    ],
}

EXPECTED_MATURE_FASTA = {
    "SRL_932": ("SRL_932_intact_DEL.fasta", 912),
    "SRL_857": ("SRL_857_bypass_INS.fasta", 837),
    "SRL_486": ("SRL_486_frameshift_INS.fasta", 466),
    "SRL_473": ("SRL_473_short_canonical.fasta", 453),
}


def gzip_write(path: pathlib.Path, payload: bytes) -> None:
    with open(path, "wb") as raw:
        with gzip.GzipFile(fileobj=raw, mode="wb", mtime=0) as gz:
            gz.write(payload)


def parse_mmcif_ca_plddt(cif_text: str) -> Dict[Tuple[str, int], float]:
    """Header-driven _atom_site.* parser returning Cα pLDDT per (chain, seq_id)."""
    lines = cif_text.splitlines()
    col_names: List[str] = []
    in_atom_loop = False
    out: Dict[Tuple[str, int], float] = {}
    i = 0
    n = len(lines)
    while i < n:
        s = lines[i].strip()
        if s == "loop_":
            j = i + 1
            cols: List[str] = []
            while j < n and lines[j].strip().startswith("_"):
                cols.append(lines[j].strip().split()[0])
                j += 1
            if cols and cols[0].startswith("_atom_site."):
                col_names = cols
                in_atom_loop = True
                i = j
                continue
        if in_atom_loop:
            if not s or s.startswith("#") or s.startswith("loop_") or s.startswith("_") or s.startswith("data_"):
                in_atom_loop = False
                continue
            parts = s.split()
            if len(parts) < len(col_names):
                i += 1
                continue
            idx_group = col_names.index("_atom_site.group_PDB")
            idx_atom = col_names.index("_atom_site.label_atom_id")
            idx_chain = col_names.index("_atom_site.label_asym_id")
            idx_seq = col_names.index("_atom_site.label_seq_id")
            idx_b = col_names.index("_atom_site.B_iso_or_equiv")
            if parts[idx_group] == "ATOM" and parts[idx_atom] == "CA":
                out[(parts[idx_chain], int(parts[idx_seq]))] = float(parts[idx_b])
        i += 1
    if not out:
        raise ValueError("No ATOM CA records parsed from mmCIF _atom_site loop")
    return out


def read_fasta_seq(path: pathlib.Path) -> str:
    return "".join(
        line.strip() for line in path.read_text(encoding="utf-8").splitlines() if line.strip() and not line.startswith(">")
    )


def check_sequences_against_repo(job: str, jr_job: dict, repo_root: pathlib.Path) -> None:
    derived_dir = repo_root / "reference" / "derived"
    if not derived_dir.is_dir():
        return
    prefix = "_".join(job.split("_")[:2])
    if prefix not in EXPECTED_MATURE_FASTA:
        return
    fasta_name, expected_len = EXPECTED_MATURE_FASTA[prefix]
    fasta_path = derived_dir / fasta_name
    if not fasta_path.is_file():
        return
    expected_mature = read_fasta_seq(fasta_path)[20:]
    submitted = jr_job["sequences"][0]["proteinChain"]["sequence"]
    assert len(expected_mature) == expected_len, f"{job}: expected mature len {expected_len}, got {len(expected_mature)}"
    assert submitted == expected_mature, f"{job}: submitted chain A sequence does not match {fasta_name}[20:]"


def build_model_entry(sample_idx: int, sc: dict) -> dict:
    return {
        "sample": sample_idx,
        "ptm": sc.get("ptm"),
        "iptm": sc.get("iptm"),
        "ranking_score": sc.get("ranking_score"),
        "fraction_disordered": sc.get("fraction_disordered"),
        "has_clash": sc.get("has_clash"),
        "chain_ptm": sc.get("chain_ptm"),
        "chain_iptm": sc.get("chain_iptm"),
        "chain_pair_iptm": sc.get("chain_pair_iptm"),
        "chain_pair_pae_min": sc.get("chain_pair_pae_min"),
    }


def compute_sample_spreads(models: List[dict]) -> dict:
    ptms = [m["ptm"] for m in models if m["ptm"] is not None]
    iptms = [m["iptm"] for m in models if m["iptm"] is not None]
    ranks = [m["ranking_score"] for m in models if m["ranking_score"] is not None]
    fdis = [m["fraction_disordered"] for m in models if m["fraction_disordered"] is not None]
    spreads = {
        "ptm_range": [min(ptms), max(ptms)] if ptms else None,
        "iptm_range": [min(iptms), max(iptms)] if iptms else None,
        "ranking_score_range": [min(ranks), max(ranks)] if ranks else None,
        "ranking_score_spread": round(max(ranks) - min(ranks), 4) if ranks else None,
        "fraction_disordered_range": [min(fdis), max(fdis)] if fdis else None,
        "fraction_disordered_spread": round(max(fdis) - min(fdis), 4) if fdis else None,
    }
    cp_iptm = models[0].get("chain_pair_iptm")
    cp_pae = models[0].get("chain_pair_pae_min")
    if cp_iptm and len(cp_iptm) > 1:
        ab_iptm = [m["chain_pair_iptm"][0][1] for m in models]
        spreads["chain_pair_iptm_AB_range"] = [min(ab_iptm), max(ab_iptm)]
    if cp_pae and len(cp_pae) > 1:
        ab_pae = [m["chain_pair_pae_min"][0][1] for m in models]
        ba_pae = [m["chain_pair_pae_min"][1][0] for m in models]
        spreads["chain_pair_pae_min_AB_range"] = [min(ab_pae), max(ab_pae)]
        spreads["chain_pair_pae_min_BA_range"] = [min(ba_pae), max(ba_pae)]
    return spreads


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--archive-dir", help="Directory containing <job>.zip archives")
    ap.add_argument("--from-committed", action="store_true", help="Rebuild run_summary.json from committed files, preserving recorded archive SHA-256/bytes")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--repo-root", help="Optional repository root for reference/derived sequence sanity checks")
    args = ap.parse_args()

    if not args.from_committed and not args.archive_dir:
        ap.error("Specify either --archive-dir or --from-committed")

    odir = pathlib.Path(args.out_dir)
    repo_root: Optional[pathlib.Path] = pathlib.Path(args.repo_root) if args.repo_root else None
    if repo_root is None:
        cand = odir.resolve().parents[2] if len(odir.resolve().parents) >= 3 else None
        if cand and (cand / "reference" / "derived").is_dir():
            repo_root = cand

    existing_archives: Dict[str, Tuple[str, int]] = {}
    existing_summary_path = odir / "run_summary.json"
    if existing_summary_path.is_file():
        prev = json.loads(existing_summary_path.read_text(encoding="utf-8"))
        for j in prev.get("jobs", []):
            if j.get("name") and j.get("archive_sha256") and j.get("archive_bytes") is not None:
                existing_archives[j["name"]] = (j["archive_sha256"], int(j["archive_bytes"]))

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
            "(non-commercial research) and is NOT covered by the repository MIT / CC BY 4.0 licenses. "
            "See terms_of_use.md. Cite Abramson, J et al., "
            "Accurate structure prediction of biomolecular interactions with AlphaFold 3, Nature (2024)."
        ),
        "interpretation_limit": (
            "Exploratory in-silico structural context. Not evidence for Conjecture 281, not a binding "
            "affinity, and not proof that SRL does or does not interact with SERCA2a. The membrane plane "
            "is not modelled; all 4 SRL + SERCA2a complexes make 0 luminal contacts and are topologically "
            "impossible in vivo, so interface scores for SERCA2a are descriptive only."
        ),
        "archives_not_committed": (
            "The eight result archives (~190 MB) are not in this repository. Their SHA-256 values and "
            "byte sizes are recorded below so a holder of the archives can confirm these files came from them. "
            "External archival (e.g., Zenodo DOI) is pending (no DOI assigned yet)."
        ),
        "jobs": [],
    }

    plddt_rows = ["job,chain,residue_index,plddt"]
    terms_written = False

    for job in JOBS:
        if args.from_committed:
            if job not in existing_archives:
                raise RuntimeError(f"Missing recorded archive_sha256/archive_bytes for {job} in existing run_summary.json")
            digest, archive_bytes = existing_archives[job]
            jr = json.loads((odir / "job_requests" / f"{job}.json").read_text(encoding="utf-8"))
            jr_job = jr[0] if isinstance(jr, list) else jr
            models = []
            for i in range(5):
                sc = json.loads((odir / "summary_confidences" / f"{job}_{i}.json").read_text(encoding="utf-8"))
                models.append(build_model_entry(i, sc))
            with gzip.open(odir / "models_rank0" / f"{job}_model_0.cif.gz", "rt", encoding="utf-8") as fh:
                cif_text = fh.read()
        else:
            adir = pathlib.Path(args.archive_dir)
            zpath = adir / f"{job}.zip"
            digest = hashlib.sha256(zpath.read_bytes()).hexdigest()
            archive_bytes = zpath.stat().st_size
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
                    models.append(build_model_entry(i, sc))

                cif_name = next(n for n in names if n.endswith("_model_0.cif"))
                cif_bytes = z.read(cif_name)
                gzip_write(odir / "models_rank0" / f"{job}_model_0.cif.gz", cif_bytes)
                cif_text = cif_bytes.decode("utf-8")

                if not terms_written and "terms_of_use.md" in names:
                    (odir / "terms_of_use.md").write_bytes(z.read("terms_of_use.md"))
                    terms_written = True

        if repo_root is not None:
            check_sequences_against_repo(job, jr_job, repo_root)

        res = parse_mmcif_ca_plddt(cif_text)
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
        for label, chain_idx, lo, hi in REGIONS.get(job, []):
            target_chain = chains[chain_idx]
            vals = [p for (c, s), p in res.items() if c == target_chain and lo <= s <= hi]
            regions[label] = {
                "chain": target_chain,
                "n_residues": len(vals),
                "mean_plddt": round(st.mean(vals), 2),
                "percent_below_50": round(sum(1 for v in vals if v < 50) / len(vals) * 100, 2),
                "percent_ge_70": round(sum(1 for v in vals if v >= 70) / len(vals) * 100, 2),
            }

        summary["jobs"].append(
            {
                "name": job,
                "archive": f"{job}.zip",
                "archive_sha256": digest,
                "archive_bytes": archive_bytes,
                "model_seeds": jr_job.get("modelSeeds"),
                "chain_lengths": [len(c["proteinChain"]["sequence"]) for c in jr_job["sequences"]],
                "rank0": models[0],
                "sample_spreads": compute_sample_spreads(models),
                "all_samples": models,
                "rank0_plddt_by_chain": per_chain,
                "rank0_plddt_by_region": regions,
            }
        )

    (odir / "run_summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    if not args.from_committed:
        gzip_write(odir / "per_residue_plddt_rank0.csv.gz", ("\n".join(plddt_rows) + "\n").encode("utf-8"))
    print(f"Summarised {len(JOBS)} AlphaFold Server jobs -> {odir}")


if __name__ == "__main__":
    main()
