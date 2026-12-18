#!/usr/bin/env python3
"""Cross-artifact consistency tests for the SRL protocol and computational package."""
import argparse
import csv
import hashlib
import importlib.util
import json
import sys
import zipfile
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np
import yaml

ROOT = Path(__file__).resolve().parents[1]


def load_module(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def fasta_sequence(path):
    return "".join(line.strip() for line in path.read_text().splitlines() if not line.startswith(">"))


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--word", type=Path, help="Optional DOCX to check against the current protocol")
    args = parser.parse_args()

    derive = load_module("derive", "analysis/derive_srl_products.py")
    derive.verify_manifest(ROOT / "reference")
    print("PASS reference SHA-256 manifest")

    study = yaml.safe_load((ROOT / "protocol/study.yml").read_text())
    assert study["protocol"]["version"] == "1.2"
    for key, product in study["products"].items():
        assert len(fasta_sequence(ROOT / product["fasta"])) == product["residues"]
    print("PASS YAML product lengths and FASTA lock")

    design = study["model"]
    assert design["minimum_batches_per_background_genotype_cell"] == 6
    assert design["minimum_batches_per_genotype_across_two_backgrounds"] == 12
    assert design["minimum_total_batches_across_four_cells"] == 24
    assert design["minimum_clones_per_background_genotype_cell"] == 3
    print("PASS explicit clone/batch design arithmetic")

    ensembl = json.loads((ROOT / "reference/snapshots/rs58255304.variant_lock.json").read_text())
    ncbi = json.loads((ROOT / "reference/snapshots/rs58255304.ncbi_lock.json").read_text())
    expected_hgvs = study["variant"]["one_base_del_hgvsg"]
    assert ensembl["CCCC"]["hgvsg"] == [expected_hgvs]
    assert ncbi["allele"]["hgvs"] == expected_hgvs
    assert study["variant"]["vcf"] == {"chromosome": "chr16", "position": 4206754,
                                      "reference_bases": "TC", "alternate_bases": "T"}
    print("PASS Ensembl/NCBI/VCF variant consistency")

    products = {p.stem: fasta_sequence(p) for p in (ROOT / "reference/derived").glob("SRL_*.fasta")}
    with open(ROOT / "analysis/diagnostic_peptides.tsv") as handle:
        peptides = list(csv.DictReader(handle, delimiter="\t"))
    for row in peptides:
        sequence = products[row["product"]]
        peptide = row["peptide"]
        assert sequence.find(peptide) + 1 == int(row["start"])
        others = "".join(s for name, s in products.items() if name != row["product"])
        assert peptide not in others
    print("PASS diagnostic-peptide positions and four-product specificity")

    power = json.loads((ROOT / "analysis/power_scenario_results.json").read_text())
    homogeneous = next(x for x in power if x["scenario"] == "homogeneous_20_percent_reduction")
    null = next(x for x in power if x["scenario"] == "null")
    assert homogeneous["valid_fits"] >= 495
    assert round(100 * homogeneous["power_equal_weight_average"]) == 85
    assert null["power_equal_weight_average"] <= 0.10
    assert null["coverage_95_percent"] < 0.95
    for relative in ["README.md", "paper/preregistered_protocol.md", "grant/anthropic_application.md"]:
        text = (ROOT / relative).read_text()
        assert "85%" in text, f"Current hierarchical power summary missing in {relative}"
        assert "approximately 80%" not in text, f"Outdated power wording in {relative}"
    print("PASS current power summaries and null-calibration disclosure")

    splice_root = ROOT / "analysis/model_predictions/splice_triangulation"
    provenance = json.loads((splice_root / "splice_provenance.json").read_text())
    for relative, expected in provenance["sha256"].items():
        actual = hashlib.sha256((splice_root / relative).read_bytes()).hexdigest()
        assert actual == expected, f"Splice artifact checksum mismatch: {relative}"
    with open(splice_root / "splice_prediction_comparison.csv", newline="") as handle:
        splice = list(csv.DictReader(handle))
    assert len(splice) == 14
    sa_target = next(x for x in splice if x["model"] == "SpliceAI" and x["feature"] == "upstream_donor")
    assert sa_target["coordinate"] == "chr16:4206953"
    assert abs(float(sa_target["effect_value"]) + 0.14138683676719666) < 1e-12
    pangolin_target = [x for x in splice if x["model"] == "Pangolin" and x["feature"] == "upstream_donor"]
    assert len(pangolin_target) == 4 and all(float(x["effect_value"]) < 0 for x in pangolin_target)
    mm = next(x for x in splice if x["model"] == "MMSplice")
    assert abs(float(mm["effect_value"])) < 0.03
    assert study["exploratory_models"]["alphagenome"]["status"] == "completed_exploratory"
    assert study["exploratory_models"]["splice_triangulation"]["status"] == "completed_exploratory"
    print("PASS splice checksums, model directions, MMSplice scale, and exploratory statuses")

    power_module = load_module("power", "analysis/power_planning.py")
    scenario = power_module.default_scenarios(.10, .10, .05)[0]
    data = power_module.simulate_experiment(np.random.default_rng(281), scenario, 3, 2, 2)
    assert len(data) == 48
    assert data["clone_id"].nunique() == 12
    assert data["batch_id"].nunique() == 24
    fitted = power_module.fit_primary(data)
    assert np.isfinite(fitted["estimate"]) and fitted["se"] > 0
    print("PASS full hierarchical simulation and mixed-model fit")

    if args.word:
        with zipfile.ZipFile(args.word) as archive:
            xml = archive.read("word/document.xml")
        root = ET.fromstring(xml)
        text = " ".join(node.text or "" for node in root.iter() if node.tag.endswith("}t"))
        assert "1.2" in text and "85%" in text
        assert "approximately 80%" not in text
        for peptide in ["AEEPEEGHQGR", "ESPIIVAQEETEDANEEAPLR", "DPQEAEEPQEGGAPQEGGEPQEEETE"]:
            assert peptide in text
        print("PASS Word/Markdown/YAML key-result consistency")

    print("\nAll consistency checks passed.")


if __name__ == "__main__":
    main()
