#!/usr/bin/env python3
"""Create sequence-locked OpenFold3/SimpleFold2 queries; no model is run."""
import argparse
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def read_fasta(path):
    lines = path.read_text().splitlines()
    return "".join(line.strip() for line in lines if not line.startswith(">"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", type=Path, default=Path("results/simplefold_inputs"))
    parser.add_argument("--seeds", type=int, nargs="+", default=[42, 43, 44, 45, 46])
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=True)

    serca = read_fasta(ROOT / "reference/snapshots/ATP2A2_SERCA2a_P16615-2.fasta")
    assert len(serca) == 997
    for name in ["SRL_932", "SRL_857", "SRL_486", "SRL_473"]:
        srl = read_fasta(ROOT / f"reference/derived/{name}.fasta")
        query = {
            "seeds": args.seeds,
            "queries": {
                f"{name}_SERCA2a": {
                    "chains": [
                        {"molecule_type": "protein", "chain_ids": ["A"], "sequence": srl},
                        {"molecule_type": "protein", "chain_ids": ["B"], "sequence": serca},
                    ]
                }
            },
        }
        (args.output / f"{name}_SERCA2a.json").write_text(json.dumps(query, indent=2) + "\n")
    metadata = {
        "status": "sequence_locked_inputs_only_no_predictions",
        "serca2a_accession": "P16615-2",
        "serca2a_length": 997,
        "seeds": args.seeds,
        "warning": "Structural predictions do not demonstrate binding, affinity, stability, or physiological function",
    }
    (args.output / "metadata.json").write_text(json.dumps(metadata, indent=2) + "\n")
    print(f"Wrote four exploratory complex queries to {args.output}")


if __name__ == "__main__":
    main()
