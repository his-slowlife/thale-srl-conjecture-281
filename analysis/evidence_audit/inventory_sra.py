#!/usr/bin/env python3
"""Inventory public RNA-seq projects named by Conjecture 281 without downloading reads."""
import argparse
import csv
import hashlib
import io
import json
from pathlib import Path

import requests

ACCESSIONS = ("SRP602591", "SRP526608", "SRP439857", "SRP614107")
RUNINFO = "https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output-dir", type=Path, required=True)
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    result = {
        "evidence_label": "source_inventory_only",
        "note": "RunInfo verifies project scale, not the conjecture's 140-sample selection or allele-specific estimates.",
        "projects": {},
    }
    for accession in ACCESSIONS:
        response = requests.get(RUNINFO, params={"acc": accession}, timeout=180)
        response.raise_for_status()
        content = response.content
        (args.output_dir / f"{accession}_runinfo.csv").write_bytes(content)
        rows = list(csv.DictReader(io.StringIO(content.decode("utf-8-sig"))))
        assert rows and rows[0]["Run"]
        result["projects"][accession] = {
            "runs": len(rows),
            "samples": len({row["Sample"] for row in rows}),
            "biosamples": len({row["BioSample"] for row in rows}),
            "library_strategies": sorted({row["LibraryStrategy"] for row in rows}),
            "library_sources": sorted({row["LibrarySource"] for row in rows}),
            "organisms": sorted({row["ScientificName"] for row in rows}),
            "size_MB": sum(int(row["size_MB"]) for row in rows),
            "bases": sum(int(row["bases"]) for row in rows),
            "sha256": hashlib.sha256(content).hexdigest(),
        }
    result["total"] = {
        "runs": sum(x["runs"] for x in result["projects"].values()),
        "unique_biosamples_across_projects": len(
            {
                row["BioSample"]
                for accession in ACCESSIONS
                for row in csv.DictReader(
                    (args.output_dir / f"{accession}_runinfo.csv").open()
                )
            }
        ),
        "size_MB": sum(x["size_MB"] for x in result["projects"].values()),
        "bases": sum(x["bases"] for x in result["projects"].values()),
    }
    assert result["total"]["runs"] == 190
    assert result["total"]["unique_biosamples_across_projects"] == 184
    (args.output_dir / "sra_runinfo_summary.json").write_text(
        json.dumps(result, indent=2) + "\n"
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
