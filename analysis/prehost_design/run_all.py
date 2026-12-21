#!/usr/bin/env python3
"""Reproduce all pre-host computational design and synthetic validation outputs."""
import argparse
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import subprocess
import sys

ROOT = Path(__file__).resolve().parents[2]
HERE = ROOT / "analysis/prehost_design"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--proteome", type=Path, default=ROOT / ".cache/uniprot_human_reviewed.fasta.gz")
    parser.add_argument("--skip-r", action="store_true", help="Reuse the committed R output rather than rerunning it")
    args = parser.parse_args()
    env = dict(os.environ, THALE_PROTEOME=str(args.proteome))
    for folder in ("rna", "proteomics", "lcms", "editing", "binder"):
        for path in (HERE / folder).rglob("*"):
            if path.is_file() and path.name != "grch38_chr16_4206300_4207200.fasta":
                # Reference-wide RNA BLAST outputs are preserved by default:
                # their multi-gigabyte source FASTAs are intentionally external.
                # Re-run build_rna_specificity.py explicitly to replace them.
                if "specificity" in path.parts or "offtarget" in path.parts:
                    continue
                path.unlink()
    modules = ["build_rna_assay", "build_proteomics_execution", "synthetic_lcms_benchmark",
               "synthetic_lcms_robustness", "build_editing_inventory", "sequence_epitope_triage"]
    for module in modules:
        subprocess.run([sys.executable, "-m", f"analysis.prehost_design.{module}"], cwd=ROOT, env=env, check=True)
    if not args.skip_r:
        subprocess.run(["Rscript", "analysis/power_calibration_v2/run_lmerTest_validation.R",
                        "analysis/power_calibration_v2/validation_fixture.csv",
                        "analysis/statistical_validation/lmerTest_validation.json"], cwd=ROOT, check=True)
    subprocess.run([sys.executable, "-m", "analysis.statistical_validation.validate_fixture"], cwd=ROOT, check=True)

    code = [HERE / name for name in (
        "build_rna_assay.py", "build_rna_specificity.py", "build_proteomics_execution.py", "synthetic_lcms_benchmark.py",
        "synthetic_lcms_robustness.py", "build_editing_inventory.py", "build_editing_offtarget.py", "editing_reconstruction.py", "sequence_epitope_triage.py", "run_all.py")]
    code.append(ROOT / "analysis/statistical_validation/validate_fixture.py")
    code.append(ROOT / "analysis/power_calibration_v2/run_lmerTest_validation.R")
    sources = [ROOT / "reference/snapshots/ENST00000572111.1.cdna.fasta",
               ROOT / "reference/snapshots/ENST00000572111.1.lookup.json",
               ROOT / "reference/derived/SRL_932.fasta", ROOT / "reference/derived/SRL_857.fasta",
               ROOT / "reference/derived/SRL_486.fasta", ROOT / "reference/derived/SRL_473.fasta",
               HERE / "editing/grch38_chr16_4206300_4207200.fasta",
               ROOT / "analysis/power_calibration_v2/validation_fixture.csv",
               ROOT / "analysis/power_calibration_v2/validation_fixture_statsmodels_normal.json"]
    outputs = []
    for folder in ("rna", "proteomics", "lcms", "editing", "binder"):
        for path in (HERE / folder).rglob("*"):
            if path.is_file() and path.name != "grch38_chr16_4206300_4207200.fasta":
                outputs.append(path)
    outputs += [ROOT / "analysis/statistical_validation/lmerTest_validation.json",
                ROOT / "analysis/statistical_validation/validation_summary.json",
                ROOT / "analysis/statistical_validation/README.md"]
    provenance = {
        "status": "computational_design_and_synthetic_validation_no_laboratory_results",
        "code_sha256": {str(p.relative_to(ROOT)): sha(p) for p in code},
        "source_sha256": {str(p.relative_to(ROOT)): sha(p) for p in sources},
        "output_sha256": {str(p.relative_to(ROOT)): sha(p) for p in sorted(outputs)},
        "environment": {"python": platform.python_version(), "platform": platform.platform(),
                        "primer3_py": importlib.metadata.version("primer3-py"),
                        "pyteomics": importlib.metadata.version("pyteomics"),
                        "metapredict": importlib.metadata.version("metapredict")},
        "proteome_sha256": "96a0fc42f6dbba02386eaae1d0241407eef335876bf0ddc6b1aa91144cb961ae",
        "not_run": ["857-aa experimental/de-novo structural model", "cellular off-target validation & nicking-sgRNA screen", "donor cell-line Sanger/long-read phasing", "all laboratory assays"],
        "interpretation_limit": "Candidates, simulations and fixture checks support preparation only; none is assay validation, editing evidence, binding evidence or a biological result."
    }
    (HERE / "provenance.json").write_text(json.dumps(provenance, indent=2) + "\n")
    print(f"Pre-host computational package reproduced: {len(outputs)} output files")


if __name__ == "__main__":
    main()
