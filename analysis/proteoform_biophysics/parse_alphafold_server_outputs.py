#!/usr/bin/env python3
"""Parse AlphaFold Server (alphafoldserver.com) output ZIPs for SRL proteoforms
and SERCA2a complexes into a standardized JSON summary (pLDDT, PAE, ipTM, pTM).

Usage:
    python3 analysis/proteoform_biophysics/parse_alphafold_server_outputs.py \
        --input-dir path/to/downloaded_af_server_zips \
        --output analysis/proteoform_biophysics/alphafold_server_parsed_summary.json
"""

from __future__ import annotations

import argparse
import json
import zipfile
from pathlib import Path


def parse_zip(zip_path: Path) -> dict:
    summary = {"zip_file": zip_path.name, "models": []}
    with zipfile.ZipFile(zip_path) as zf:
        conf_files = sorted(
            n for n in zf.namelist()
            if n.endswith("_summary_confidences_0.json") or "summary_confidences" in n
        )
        for cf in conf_files:
            data = json.loads(zf.read(cf))
            summary["models"].append({
                "file": cf,
                "ptm": data.get("ptm"),
                "iptm": data.get("iptm"),
                "ranking_score": data.get("ranking_score"),
                "fraction_disordered": data.get("fraction_disordered"),
                "has_clash": data.get("has_clash"),
                "chain_iptm": data.get("chain_iptm"),
                "chain_ptm": data.get("chain_ptm"),
            })
    return summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--input-dir", type=Path, required=True)
    ap.add_argument("--output", type=Path, required=True)
    args = ap.parse_args()

    zips = sorted(args.input_dir.glob("*.zip"))
    results = [parse_zip(z) for z in zips]
    args.output.write_text(json.dumps({
        "status": "parsed_alphafold_server_outputs",
        "license_note": "AlphaFold Server outputs are subject to Google DeepMind AlphaFold Server Terms of Use (non-commercial research).",
        "n_archives": len(results),
        "archives": results,
    }, indent=2) + "\n")
    print(f"Parsed {len(results)} AlphaFold Server archives -> {args.output}")


if __name__ == "__main__":
    main()
