#!/usr/bin/env python3
"""Download and checksum-verify the UniProt reference used by the sequence audit."""
import argparse
import gzip
import hashlib
import json
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads((ROOT / "reference/proteome_manifest.json").read_text())
    request = urllib.request.Request(manifest["url"], headers={"User-Agent": "thale-srl-audit/1.2"})
    with urllib.request.urlopen(request, timeout=180) as response:
        data = response.read()
    observed = hashlib.sha256(data).hexdigest()
    if observed != manifest["sha256"]:
        raise ValueError(
            "The current UniProt response differs from the audited snapshot. "
            f"Expected {manifest['sha256']}, observed {observed}. Do not overwrite the audit; version a new snapshot instead."
        )
    text = gzip.decompress(data).decode()
    # Count header LINES, not ">" characters: 21 descriptions contain an arrow.
    records = sum(1 for line in text.splitlines() if line.startswith(">"))
    if records != manifest["records"]:
        raise ValueError(f"Unexpected record count: {records}")
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_bytes(data)
    print(f"Verified {records} records; SHA-256 {observed}; saved to {args.output}")


if __name__ == "__main__":
    main()
