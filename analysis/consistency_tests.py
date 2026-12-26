#!/usr/bin/env python3
"""Cross-artifact consistency tests for the SRL protocol and computational package."""
import argparse
import csv
import hashlib
import importlib.util
import json
import re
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
    assert study["protocol"]["version"] == "2.0-pre-host"
    assert study["protocol"]["status"] == "modular_pre_host_protocol_no_results"
    for key, product in study["products"].items():
        if isinstance(product, dict) and "fasta" in product:
            assert len(fasta_sequence(ROOT / product["fasta"])) == product["residues"]
    print("PASS YAML product lengths and FASTA lock")

    design = study["model"]
    assert design["minimum_batches_per_background_genotype_cell"] == 6
    assert design["minimum_batches_per_genotype_across_two_backgrounds"] == 12
    assert design["minimum_total_batches_across_four_cells"] == 24
    assert design["minimum_clones_per_background_genotype_cell"] == 3
    print("PASS explicit clone/batch design arithmetic")

    narrative_path = ROOT / "paper/archive/preregistered_protocol_v1.2.md"
    narrative_bytes = narrative_path.read_bytes()
    narrative_blob = b"blob " + str(len(narrative_bytes)).encode() + b"\0" + narrative_bytes
    assert hashlib.sha1(narrative_blob).hexdigest() == "c7109b913c9294ac8b27ae7d123817f64ae1dd32"
    assert study["protocol"]["archived_baseline"]["path"] == str(narrative_path.relative_to(ROOT))
    assert study["protocol"]["archived_baseline"]["git_blob_sha1"] == hashlib.sha1(narrative_blob).hexdigest()
    addendum = (ROOT / "protocol/statistical_analysis_addendum_v1_0.md").read_text()
    assert "PROPOSED — NOT ACTIVE" in addendum
    assert "PI name and written approval | Pending" in addendum
    assert study["statistical_addendum"]["status"] == "proposed_not_active_pending_prospective_approval"
    assert study["statistical_addendum"]["archived_v1_2_sha1"] == "c7109b913c9294ac8b27ae7d123817f64ae1dd32"
    with open(ROOT / "protocol/batch_manifest_template.csv", newline="") as handle:
        batch_header = next(csv.reader(handle))
    for required in ["clone_code", "batch_id", "plate_id", "shared_batch_group",
                     "randomization_block", "inclusion_status", "metadata_sha256"]:
        assert required in batch_header
    print("PASS archived v1.2 integrity and proposed-not-active statistical addendum")

    readme = (ROOT / "README.md").read_text()
    registered = (ROOT / "paper/archive/registered_report_v1.0.md").read_text()
    grant_text = (ROOT / "grant/anthropic_application.md").read_text()
    assert "Archived pre-host protocol drafts" in readme
    assert "paper/archive/preregistered_protocol_v1.2.md" in readme
    assert "paper/preregistered_protocol.md" not in readme
    assert "Preregistered Experimental Protocol version 1.2" in registered
    assert "Exploratory model triangulation is complete" in grant_text
    assert "H4 is excluded from the base $120,000 critical path" in grant_text
    assert "Planned use of $100,000 Claude credits" in grant_text
    assert "proposed—not active—statistical addendum" in grant_text
    assert "Jiao et al. 2012" in grant_text and "59% increase" in grant_text
    assert "0.4–0.5 FTE" in grant_text
    assert "full H2 proteomics is **not** promised" in grant_text
    assert study["grant_stage_gate"]["status"] == "proposed_planning_envelope_no_prereg_change"
    assert study["operational_clarifications"]["status"] == "proposed_not_active_pending_prospective_approval_no_prereg_change"
    assert "For prospective academic lab partners — start here" in readme
    assert "analysis/figures/srl_locus_proteoforms.svg" in readme
    assert "analysis/figures/power_sensitivity_v3_heatmap.svg" in readme
    assert "power sensitivity v3" in registered
    assert "64-scenario power sensitivity v3" in grant_text
    assert "final-layout H3 paired-design power recalibration using blinded response variances" in grant_text
    brief = (ROOT / "grant/collaboration_brief.md").read_text()
    assert "https://conjectures.claude.com/genome-gazing/281" in brief
    assert "conjectures.claude.com/c/281" not in brief
    assert "## Contact" in brief and "Sergei Goriachev" in brief
    assert "hello@sergeigoriachev.com" in brief
    assert "splice-route proportions match adult myocardium" not in grant_text
    assert "tissue equivalence remains unresolved" in grant_text
    assert "../analysis/figures/srl_locus_proteoforms.svg" in grant_text
    assert "../analysis/figures/power_sensitivity_v3_heatmap.svg" in grant_text
    assert "../docs/project-overview.pdf" in grant_text

    # The built overview page is hand-maintained alongside its Markdown source, so
    # its dateline and snapshot can silently fall behind the narrative and then be
    # carried into the partner-facing PDF. On 24 December 2026 the page still read
    # "Overview, 20 December 2026" four days after the content was refreshed.
    # Lock the page's snapshot tag and dateline to the ones the source declares.
    overview_md = (ROOT / "grant/project_overview.md").read_text()
    overview_html = (ROOT / "docs/index.html").read_text()
    dateline = re.search(
        r"Snapshot `(?P<tag>[^`]+)` · (?P<date>\d{1,2} \w+ \d{4})", overview_md
    )
    assert dateline, "grant/project_overview.md has no 'Snapshot `tag` · date' line"
    byline = re.search(r'<p class="byline">(.*?)</p>', overview_html, re.S)
    assert byline, "docs/index.html has no byline paragraph"
    byline_text = byline[1]
    assert dateline["tag"] in byline_text, (
        f"docs/index.html byline does not carry the snapshot {dateline['tag']} "
        "declared by grant/project_overview.md"
    )
    assert dateline["date"] in byline_text, (
        f"docs/index.html byline dateline differs from grant/project_overview.md "
        f"({dateline['date']}); rebuild the page and the PDF"
    )
    assert 'class="eyebrow"' not in overview_html, (
        "docs/index.html reintroduced the all-caps kicker above the headline"
    )

    # Allele direction. INS is the GRCh38 reference allele: it frameshifts the long
    # exon to 486 aa and forces the upstream bypass that yields 857 aa. DEL is the
    # 1-bp deletion that restores the intact 932-aa frame, and is the ancestral
    # primate state. Stating this backwards inverts the whole hypothesis, and it is
    # easy to do because the reference allele is the *insertion* of a base.
    # grant/reviewer_objections.md shipped the inversion ("the human hypothesis is
    # that DEL reduces intact 932-aa product") while every other document had it
    # right, so a reader comparing two documents met the core claim contradicting
    # itself. Flag the inversion wherever it appears.
    #
    # An allele named only as the comparison baseline ("INS, relative to DEL,
    # reduces 932") is correct house phrasing, so a match counts only when the
    # allele is not preceded by a comparative preposition.
    # The comparative phrase may be separated from the allele by a short noun
    # phrase ("relative to the one-base deletion, reduces ..."), so allow up to
    # three intervening words. Alleles are also named without the word
    # "allele" ("the deletion", "the insertion"), and the inversion can be
    # phrased as DEL decreasing 932 or increasing 857.
    COMPARATIVE = re.compile(
        r"(?:relative to|compared (?:to|with)|versus|vs\.?|against|rather than|than)"
        r"(?:\s+[`\"']?[\w-]+[`\"']?,?){0,3}\s*[`\"']?\s*$",
        re.I,
    )
    inversions = (
        (r"\bDEL\b|\bdeletions?\b", r"(?:reduc|lower|decreas|shift away from)[^.]{0,60}?932",
         "says the DEL allele reduces the 932-aa product"),
        (r"\bDEL\b|\bdeletions?\b", r"(?:increas|rais)[^.]{0,60}?857",
         "says the DEL allele increases the 857-aa product"),
        (r"\bINS\b|\binsertions?\b", r"(?:restor|preserv)[^.]{0,60}?(?:932|frame)",
         "says the INS allele restores the 932-aa frame"),
    )
    direction_sources = sorted(
        q for d in ("grant", "protocol", "analysis", "docs")
        for q in (ROOT / d).rglob("*.md")
        if "archive" not in q.parts
    ) + [ROOT / "docs/index.html", ROOT / "README.md"]  # the page partners read, and the root README
    for path in direction_sources:
        body = path.read_text(encoding="utf-8")
        for allele_pat, claim_pat, complaint in inversions:
            for m in re.finditer(allele_pat, body):
                tail = body[m.end():m.end() + 140]
                claim = re.search(claim_pat, tail)
                if not claim:
                    continue
                if COMPARATIVE.search(body[max(0, m.start() - 40):m.start()]):
                    continue  # the allele is the baseline, not the subject
                sys.exit(
                    f"FAIL allele direction: {path.relative_to(ROOT)} {complaint}: "
                    f"{body[m.start():m.end() + claim.end()][:120]!r}. "
                    "INS frameshifts to 486 and routes to 857; DEL restores 932."
                )
    # Genotype labels on the gnomAD v4.1.1 counts. The reference allele is the
    # insertion, so the hom_reference counts (17,298/75,984 = 22.7653% in
    # genomes, 46,065/152,292 = 30.2478% in exomes) are INS/INS, not DEL/DEL
    # (genomes DEL/DEL is 24,102/75,984). grant/host_review_packet.md and
    # grant/reviewer_objections.md shipped these figures labelled DEL/DEL.
    # Flag a hom_reference figure whose nearest genotype label, within a short
    # window on either side, is DEL/DEL.
    HOM_REF = re.compile(r"22\.7653|30\.2478|\b17,?298\b|\b46,?065\b|\b22\.8 ?%|\b30\.2 ?%")
    GENOTYPE = re.compile(r"\b(INS/INS|DEL/DEL)\b")
    for path in direction_sources:
        body = path.read_text(encoding="utf-8")
        for m in HOM_REF.finditer(body):
            after = GENOTYPE.search(body[m.end():m.end() + 60])
            before = list(GENOTYPE.finditer(body[max(0, m.start() - 40):m.start()]))
            nearest = []
            if after:
                nearest.append(after[1])
            if before:
                nearest.append(before[-1][1])
            if "DEL/DEL" in nearest and "INS/INS" not in nearest:
                sys.exit(
                    f"FAIL genotype label: {path.relative_to(ROOT)} labels the gnomAD "
                    f"hom_reference figure {m[0]!r} as DEL/DEL: "
                    f"{body[max(0, m.start() - 40):m.end() + 60]!r}. "
                    "hom_reference is INS/INS (the reference allele is the insertion)."
                )
    addendum = (ROOT / "protocol/h2_primary_estimand_addendum_v1_0.md").read_text()
    assert "whether INS/INS shifts long-form protein from the full-length route" in addendum, (
        "the canonical INS->857 direction statement is missing from the H2 addendum"
    )
    for relative in (
        "analysis/stage0_feasibility/", "analysis/proteoform_assay/",
        "protocol/stage0_assay_plan_v1_0.md",
        "protocol/proteoform_assay_feasibility_v1_0.md",
        "analysis/evidence_audit/data_request_conjecture_281.md",
        "grant/project_overview.md", "grant/proteomics_technical_brief.md",
        "docs/project-overview.pdf",
    ):
        assert relative in readme, f"README omits current module: {relative}"
    assert study["stage0_feasibility"]["equivalence_claimed"] is False
    assert study["proteoform_assay"]["status"] == "exploratory_in_silico_assay_feasibility_no_prereg_change"
    sequence_audit_text = (ROOT / "analysis/sequence_audit.md").read_text()
    assert "42,560 sequence records" in sequence_audit_text
    assert "42,581 records" not in sequence_audit_text
    workflow = (ROOT / ".github/workflows/consistency.yml").read_text()
    assert "analysis/derive_srl_products.py" in workflow
    assert "analysis/consistency_tests.py" in workflow
    assert (ROOT / "LICENSE").is_file()
    assert not list((ROOT / "reference/snapshots").glob("SRL_*.fasta")), (
        "Derived SRL FASTAs belong only in reference/derived; snapshot copies are forbidden"
    )
    print("PASS version crosswalk, Stage-Gate grant, license, and derived-FASTA consistency")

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
        product_key = "SRL_" + row["product"].removesuffix("_aa")
        sequence = products[product_key]
        peptide = row["peptide"]
        assert sequence.find(peptide) + 1 == int(row["start"])
        others = "".join(s for name, s in products.items() if name != product_key)
        assert peptide not in others
    print("PASS diagnostic-peptide positions and four-product specificity")

    power = json.loads((ROOT / "analysis/power_scenario_results.json").read_text())
    homogeneous = next(x for x in power if x["scenario"] == "homogeneous_20_percent_reduction")
    null = next(x for x in power if x["scenario"] == "null")
    assert homogeneous["valid_fits"] >= 495
    assert round(100 * homogeneous["power_equal_weight_average"]) == 85
    assert null["power_equal_weight_average"] <= 0.10
    assert null["coverage_95_percent"] < 0.95
    for relative in ["README.md", "grant/anthropic_application.md"]:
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

    evidence_root = ROOT / "analysis/evidence_audit"
    evidence_manifest = json.loads((evidence_root / "source_manifest.json").read_text())
    for relative, expected in evidence_manifest["raw_sha256"].items():
        actual = hashlib.sha256((evidence_root / relative).read_bytes()).hexdigest()
        assert actual == expected, f"Evidence artifact checksum mismatch: {relative}"
    # checksums.sha256 covers the narrative report and scripts as well as raw/, and was
    # previously only synchronized by hand. Enforce it so an edited audit document cannot
    # silently diverge from its recorded digest.
    for line in (evidence_root / "checksums.sha256").read_text().splitlines():
        if not line.strip():
            continue
        expected, relative = line.split("  ", 1)
        actual = hashlib.sha256((evidence_root / relative).read_bytes()).hexdigest()
        assert actual == expected, f"Evidence checksums.sha256 mismatch: {relative}"
    with open(evidence_root / "claim_evidence_matrix.csv", newline="") as handle:
        claims = list(csv.DictReader(handle))
    assert len(claims) == 35
    assert len({row["claim_id"] for row in claims}) == 35
    gnomad = json.loads((evidence_root / "raw/gnomad_verification.json").read_text())
    assert gnomad["genomes"]["all"]["hom_reference"] == 17298
    assert abs(gnomad["genomes"]["all"]["hom_reference_percent"] - 22.765319014529375) < 1e-12
    assert gnomad["rs201805957_homozygotes_genomes_plus_exomes"] == 63
    ot = json.loads((evidence_root / "raw/opentargets_2609_verification.json").read_text())
    assert abs(ot["qrs"]["rs58255304_posteriorProbability"] - 0.24006392786424513) < 1e-15
    assert abs(ot["qrs_lv_exon_colocalisation"]["h4"] - 0.9963335329220955) < 1e-15
    assert abs(ot["qrs_lv_exon_colocalisation"]["clpp"] - 0.20378223219875422) < 1e-15
    suhre = json.loads((evidence_root / "raw/suhre_srl_verification.json").read_text())
    assert suhre["ALYADTAPQDK_peptide_association"]["N"] == 1187
    assert suhre["ALYADTAPQDK_peptide_association"]["beta"] == -0.465252
    evidence_text = (evidence_root / "conjecture_281_evidence_audit.md").read_text()
    assert "uploaded review" not in evidence_text.lower()
    assert "attachment" not in evidence_text.lower()
    gwas = json.loads((evidence_root / "raw/gwas_verification.json").read_text())
    assert gwas["initial_sample_size"] == "212,199 European ancestry individuals"
    assert gwas["association"]["beta"] == "0.0267 unit increase"
    assert "young_qrs_supplement_verification.json" in gwas["interpretation"][0]
    assert "distinct and reconciled" in gwas["interpretation"][0]
    young = json.loads((evidence_root / "raw/young_qrs_supplement_verification.json").read_text())
    young_multi = young["multi_ancestry_qrs"]
    assert young_multi["variant_specific_sample_size"] == 142414
    assert young_multi["european_variant_specific_sample_size"] == 172518
    assert young_multi["beta_inverse_normal_transformed_sd"] == 0.0267
    assert young_multi["beta_untransformed_ms"] == 0.2097
    assert young_multi["p_value"] == 2.487e-12
    assert young["european_conditional_table"]["sample_size"] == 171334
    assert young["study_wide_maximum"]["european_sample_size"] == 212199
    assert study["evidence_audit"]["status"] == "completed_computational_reproducibility"
    print("PASS evidence checksums, 35-claim matrix, resolved QRS scales/denominators, and causal-claim limits")

    calibration_root = ROOT / "analysis/power_calibration_v2"
    calibration_prov = json.loads((calibration_root / "provenance.json").read_text())
    for relative, expected in calibration_prov["result_files"].items():
        actual = hashlib.sha256((calibration_root / relative).read_bytes()).hexdigest()
        assert actual == expected, f"Calibration result checksum mismatch: {relative}"
    with open(calibration_root / "calibration_summary.csv", newline="") as handle:
        calibration = list(csv.DictReader(handle))
    assert len(calibration) == 9
    calibration_by_key = {(r["scenario"], r["design"]): r for r in calibration}
    null_c3 = calibration_by_key[("null", "nested_c3")]
    assert float(null_c3["clone_rejection"]) == 0.051
    assert float(null_c3["clone_coverage"]) == 0.949
    assert float(null_c3["mixed_rejection"]) > 0.065
    homogeneous_c3 = calibration_by_key[("homogeneous_20_percent_reduction", "nested_c3")]
    homogeneous_c4 = calibration_by_key[("homogeneous_20_percent_reduction", "nested_c4")]
    assert float(homogeneous_c3["clone_rejection"]) == 0.7784
    assert float(homogeneous_c4["clone_rejection"]) == 0.9023
    shared_null = calibration_by_key[("null", "shared_c3")]
    assert float(shared_null["clone_rejection"]) == 0.1696
    assert float(shared_null["clone_coverage"]) < 0.90
    assert study["power"]["calibration_v2"]["status"] == "completed_exploratory_calibration_no_prereg_change"
    print("PASS calibration-v2 checksums, null calibration, power, and shared-batch limits")

    sensitivity_root = ROOT / "analysis/power_sensitivity_v3"
    sensitivity_prov = json.loads((sensitivity_root / "provenance.json").read_text())
    assert sensitivity_prov["scenario_count"] == 64
    assert sensitivity_prov["simulations_per_scenario"] == 20000
    assert hashlib.sha256((sensitivity_root / "calibrate_sensitivity.py").read_bytes()).hexdigest() == sensitivity_prov["code_sha256"]
    for relative, expected in sensitivity_prov["output_sha256"].items():
        actual = hashlib.sha256((sensitivity_root / relative).read_bytes()).hexdigest()
        assert actual == expected, f"Sensitivity output checksum mismatch: {relative}"
    sensitivity = []
    for filename in ["h1h2_sensitivity.csv", "h3_paired_sensitivity.csv"]:
        with open(sensitivity_root / filename, newline="") as handle:
            sensitivity.extend(csv.DictReader(handle))
    assert sensitivity_prov["status"] == "exploratory_statistical_sensitivity_no_prereg_change"
    assert len(sensitivity) == 64
    assert len({(r["analysis"], r["design"], r["effect"], r["sd_grid_value"]) for r in sensitivity}) == 64
    assert all(r["seed_sequence"] for r in sensitivity)
    for analysis in ["h1h2_nested", "h3_paired"]:
        null_rates = [float(r["rejection_rate"]) for r in sensitivity if r["analysis"] == analysis and r["effect"] == "null"]
        assert len(null_rates) == 8 and all(.04 <= rate <= .06 for rate in null_rates)
        assert all(.94 <= float(r["coverage_95"]) <= .96 for r in sensitivity if r["analysis"] == analysis)
    def sensitivity_point(analysis, design, effect, sd):
        return next(r for r in sensitivity if r["analysis"] == analysis and r["design"] == design
                    and r["effect"] == effect and float(r["sd_grid_value"]) == sd)
    assert float(sensitivity_point("h1h2_nested", "c3", "reduction_20", .20)["rejection_rate"]) == .2827
    assert float(sensitivity_point("h1h2_nested", "c4", "reduction_20", .20)["rejection_rate"]) == .38515
    assert float(sensitivity_point("h3_paired", "c3", "reduction_50", .20)["rejection_rate"]) == .8552
    assert float(sensitivity_point("h3_paired", "c4", "reduction_50", .20)["rejection_rate"]) == .95385
    assert study["power"]["sensitivity_v3"]["status"] == "completed_exploratory_sensitivity_no_prereg_change"
    print("PASS sensitivity-v3 checksums, 64 scenarios, null calibration, and paired-H3 limits")

    stage0_root = ROOT / "analysis/stage0_feasibility"
    stage0_prov = json.loads((stage0_root / "provenance.json").read_text())
    assert stage0_prov["status"] == "exploratory_public_data_analysis_no_prereg_change"
    assert hashlib.sha256((stage0_root / "srl_junction_feasibility.py").read_bytes()).hexdigest() == stage0_prov["code_sha256"]
    for relative, expected in stage0_prov["output_sha256"].items():
        actual = hashlib.sha256((stage0_root / relative).read_bytes()).hexdigest()
        assert actual == expected, f"Stage-0 feasibility output checksum mismatch: {relative}"
    assert "* text=auto eol=lf" in (ROOT / ".gitattributes").read_text()
    for relative in ("depth_distribution.csv", "group_summary.csv", "srl_junction_samples.csv"):
        assert b"\r" not in (stage0_root / relative).read_bytes(), f"Non-LF CSV: {relative}"
    assert 'csv.writer(handle, lineterminator="\\n")' in (stage0_root / "srl_junction_feasibility.py").read_text()
    stage0 = json.loads((stage0_root / "junction_feasibility.json").read_text())
    assert stage0["evidence_label"] == "computational_reproducibility"
    assert {"J_full_exon", "J_bypass", "J_short_form"} == set(stage0["junctions"])
    assert all(j["annotated"] == "1" for j in stage0["junctions"].values())
    primary = stage0["primary_comparison_depth_conditioned"]
    assert primary["depth_threshold"] == 20
    assert primary["unit"] == "sample"
    # This gate checks that the dated snapshot reproduces, NOT that it reached a
    # particular scientific conclusion. An earlier version asserted that the two
    # groups' long-exon shares stayed within a percentage point and that the rank
    # test did not reject, which would have failed the build precisely when new
    # data overturned the favourable reading. Only the snapshot's identity and
    # the honesty of its framing are enforced here.
    assert stage0["query_date"] == stage0_prov["query_date"] == "2026-12-19"
    assert stage0["compilation"] == "srav3h"
    assert stage0["region"] == "chr16:4204000-4209000"
    assert stage0_prov["bootstrap_seed"] == 20261219
    assert primary["equivalence_claimed"] is False
    for metric in ("long_exon_share", "bypass_fraction"):
        entry = primary["per_sample"][metric]
        lo, hi = entry["ci95"]
        assert lo <= entry["difference_of_means"] <= hi, metric
    assert stage0["classification_sensitivity"]["hipsc_cm_reassigned_without_study_title"] > 0
    assert stage0["study_level_comparison"]["unit"] == "study"
    assert stage0["hipsc_cm_depth_reach"]["n_at_depth_ge_100"] > 0, (
        "Some public hiPSC-CM samples do reach high junction depth; the report must "
        "not claim RNA-seq is unusable at any sequencing budget.")
    assert len(stage0["limits"]) >= 6
    # The bypass fraction depends on what it is a fraction of, so both denominators
    # must stay in the report. Their values are not asserted: that would pin a
    # conclusion rather than the snapshot.
    denominators = stage0["denominator_sensitivity"]
    assert {"bypass_of_long_exon_reads", "bypass_of_all_srl_junction_reads"} <= set(denominators)
    # The long-exon row must BE the primary result, not a second estimate of it.
    # Two bootstraps over the same numbers print two intervals for one result.
    assert (denominators["bypass_of_long_exon_reads"]["ci95"]
            == primary["per_sample"]["bypass_fraction"]["ci95"])
    assert (denominators["bypass_of_long_exon_reads"]["source"]
            == "primary analysis, reused rather than re-estimated")
    assert denominators["bypass_of_all_srl_junction_reads"]["source"] == "independent estimate"
    # Each row says which estimand it is, so the two are not read as one.
    assert all("estimand" in e for k, e in denominators.items() if k != "note")
    for name, entry in denominators.items():
        if name == "note":
            continue
        lo, hi = entry["ci95"]
        assert lo <= entry["difference_of_means"] <= hi, name
    # study_key is a surrogate and must never be published as an accession.
    assert stage0["study_identifier"]["accession_available"] is False
    assert stage0_prov["bootstrap_seeding"].startswith("Each analysis seeds its own")
    print("PASS Stage-0 snapshot reproducibility, interval coherence, and stated limits")

    pf_root = ROOT / "analysis/proteoform_assay"
    pf_prov = json.loads((pf_root / "provenance.json").read_text())
    assert pf_prov["status"] == "exploratory_in_silico_assay_feasibility_no_prereg_change"
    assert hashlib.sha256((pf_root / "srl_proteoform_assay.py").read_bytes()).hexdigest() == pf_prov["code_sha256"]
    for relative, expected in pf_prov["output_sha256"].items():
        actual = hashlib.sha256((pf_root / relative).read_bytes()).hexdigest()
        assert actual == expected, f"Proteoform assay output checksum mismatch: {relative}"
    proteome_manifest = json.loads((ROOT / "reference/proteome_manifest.json").read_text())
    assert pf_prov["proteome_sha256"] == proteome_manifest["sha256"]
    # The record count must be a count of sequences, not of ">" characters: 21 UniProt
    # descriptions contain an arrow, and the earlier value double-counted them.
    assert proteome_manifest["records"] == 42560
    assert proteome_manifest["angle_bracket_characters"] == 42581
    pf = json.loads((pf_root / "proteoform_assay_feasibility.json").read_text())
    # Geometry is a fact about the committed sequences, so it is safe to pin.
    geometry = pf["geometry"]
    assert geometry["shared_prefix_aa"] == 404
    assert geometry["shared_suffix_aa"] == 453
    assert geometry["block_932_only_aa"] == 75
    assert geometry["shared_prefix_aa"] + geometry["shared_suffix_aa"] == 857
    assert geometry["block_932_positions"] == [405, 479]
    intact = pf["intact_mass_route"]
    assert intact["difference_932_857_Da"] == 8046.4
    assert intact["mass_convention"] == "unmodified_sequence_only_average_neutral_mass_pyteomics_5_0_2"
    assert intact["sequons_inside_the_block"] == 0
    # The brief tells a facility that one of the four sequons is sequence-dependent,
    # so the positions it rests on are pinned to the snapshot.
    assert intact["n_glycosylation_sequons"]["SRL_932"] == [99, 294, 740, 848]
    assert intact["n_glycosylation_sequons"]["SRL_857"] == [99, 294, 665, 773]
    sequons = intact["n_glycosylation_sequons"]
    assert len(sequons["SRL_932"]) == len(sequons["SRL_857"]) == 4
    # The intact section must keep stating what it does not support: equal sequon
    # count is not equal glycosylation, and separation on paper is not a measurement.
    assert "not" in intact["does_not_support"]
    # The subtraction trap. These are facts about the committed sequences.
    diff = pf["difference_architecture"]
    assert diff["answer"] == "no"
    assert diff["shared_prefix_932_486"] == 470
    assert diff["shared_suffix_857_473"] == 453
    assert diff["regions_unique_to_the_932_857_pair"] == 0
    # The screen must keep declaring its own scope, so a later reader cannot take
    # "not supported" for "impossible".
    assert pf["screen_scope"]["ionisation_mode_assumed"].startswith("positive")
    assert "negative-mode ESI" in pf["screen_scope"]["not_covered"]
    assert "NOT SUPPORTED" in pf["conclusion_857"]
    assert "not a proof" in pf["conclusion_857"]
    # Both sides land in the same bucket, so the report must carry the burden
    # comparison rather than reading one bucket two ways.
    burden = pf["flag_burden"]
    assert set(burden) >= {"932_block", "857_junction"}
    assert pf["counts"]["932_block_viable"] == pf["counts"]["857_junction_viable"] == 0
    # Internal coherence, not a required conclusion: the headline counts must match
    # the candidate list they summarise, whichever way the analysis comes out.
    assert pf["counts"]["857_junction_candidates"] == len(pf["857_junction_candidates"])
    assert pf["counts"]["857_junction_viable"] == sum(
        1 for c in pf["857_junction_candidates"] if c["verdict"] == "viable")
    assert pf["counts"]["857_junction_marginal"] == sum(
        1 for c in pf["857_junction_candidates"] if c["verdict"] == "marginal")
    assert len(pf["limits"]) >= 7
    assert pf_prov["environment"]["rounding"].startswith("decimal ROUND_HALF_UP")
    print("PASS proteoform-assay checksums, 932/857 geometry, intact separation, and count coherence")

    prehost_root = ROOT / "analysis/prehost_design"
    prehost_prov = json.loads((prehost_root / "provenance.json").read_text())
    assert prehost_prov["status"] == "computational_design_and_synthetic_validation_no_laboratory_results"
    for section in ("code_sha256", "source_sha256", "output_sha256"):
        for relative, expected in prehost_prov[section].items():
            actual = hashlib.sha256((ROOT / relative).read_bytes()).hexdigest()
            assert actual == expected, f"Pre-host {section} mismatch: {relative}"
    rna = json.loads((prehost_root / "rna/rna_design_summary.json").read_text())
    assert rna["length_differences_nt"] == {"INS_reference_minus_upstream": 226, "full_exon_DEL_minus_upstream": 225}
    assert rna["translation_lengths_aa"] == {"full_exon_DEL": 932, "upstream_bypass": 857}
    assert "GENCODE v47" in rna["specificity_scope"] and "no laboratory specificity claim" in rna["specificity_scope"]
    assert rna["candidate_architecture_deduplication"]["dpcr"]["unique_exact_binding_architectures"] == 20
    assert rna["short_route_alternatives"]["full_exon_DEL"]["amplicon_bp"] == 168
    assert rna["short_route_alternatives"]["upstream_bypass"]["amplicon_bp"] == 176
    assert "optional expanded-panel work, not blockers" in rna["expanded_panel_status"]
    specificity = json.loads((prehost_root / "rna/specificity/specificity_summary.json").read_text())
    assert specificity["unique_oligos"] == 47 and specificity["assay_pairs"] == 62
    assert specificity["references"]["transcriptome"]["records"] == 385659
    assert specificity["references"]["genome"]["records"] == 194
    assert specificity["references"]["transcriptome"]["compressed_source_sha256"] == "cffa0e4c05569bc7741f8c2f9cf3147ae4962151173ab5ee45abc07c52659060"
    assert specificity["references"]["genome"]["compressed_source_sha256"] == "d8c3af0094a7bba6125763bad779ec18a81483c739c6ed122094bdf86c187b92"
    assert set(specificity["SRL_transcripts_with_oligo_hits"]) == {"ENST00000399609.7", "ENST00000537996.1", "ENST00000572111.1"}
    assert all(r["transcriptome_offtarget_amplicons"] == 0 and r["genome_offtarget_amplicons"] == 0
               for r in specificity["selected_assay_results"])
    assert len(specificity["selected_probe_results"]) == 2
    assert all(r["transcriptome_non_SRL_hits"] == 0 and r["genome_non_SRL_region_hits"] == 0
               for r in specificity["selected_probe_results"])
    bypass_probe = next(r for r in specificity["selected_probe_results"] if r["probe"] == "upstream_bypass_probe")
    assert bypass_probe["hit_subjects"] == "none"

    editing = json.loads((prehost_root / "editing/editing_inventory_summary.json").read_text())
    assert "genome-wide off-target alignment" in editing["not_performed"]
    assert editing["pegrna_extension_rows"] == 171
    assert editing["full_haplotype_reconstruction"]["passed"] == 165
    assert editing["full_haplotype_reconstruction"]["failed_or_ambiguous"] == 6
    editing_module = load_module("editing_reconstruction", "analysis/prehost_design/editing_reconstruction.py")
    assert len(editing_module.run_self_tests()) == 5
    reference_seq = "".join(line.strip() for line in (prehost_root / "editing/grch38_chr16_4206300_4207200.fasta").read_text().splitlines() if not line.startswith(">"))
    deleted_seq = reference_seq[:459] + reference_seq[460:]
    with (prehost_root / "editing/pegrna_algorithmic_candidates.csv").open(newline="") as handle:
        editing_rows = list(csv.DictReader(handle))
    assert len(editing_rows) == 171
    for row in editing_rows:
        target = reference_seq if row["direction"] == "INS_reference_to_DEL" else deleted_seq
        desired = deleted_seq if row["direction"] == "INS_reference_to_DEL" else reference_seq
        if row["strand"] == "minus":
            target, desired = editing_module.rc(target), editing_module.rc(desired)
        rebuilt = editing_module.reconstruct_edited_haplotype(target, int(row["nick_after_0based_base"]), row["PBS_5_3"], row["RT_template_5_3"])
        passed = rebuilt["sequence"] == desired
        assert passed == (row["sequence_reconstruction"] == "passed_full_haplotype"), row["guide_id"]
        if passed:
            assert editing_module.sha256(rebuilt["sequence"]) == row["reconstructed_haplotype_sha256"] == row["desired_haplotype_sha256"]

    with (prehost_root / "proteomics/theoretical_mass_manifest.csv").open(newline="") as handle:
        mass_rows = list(csv.DictReader(handle))
    assert len(mass_rows) == 4 and all(len(r["sequence_sha256"]) == 64 for r in mass_rows)
    assert {r["product"]: round(float(r["average_neutral_mass_Da"]), 1) for r in mass_rows} == intact["average_masses_Da"]
    with (prehost_root / "proteomics/recombinant_mixture_design.csv").open(newline="") as handle:
        mixture_rows = list(csv.DictReader(handle))
    assert len(mixture_rows) == 24
    assert {r["interference_scenario"] for r in mixture_rows} == {"none", "low_0.2x_each", "equimolar_1x_each", "high_5x_each"}
    assert study["operational_clarifications"]["protein_endpoint_lock_status"].startswith("proposed_not_locked")
    assert study["operational_clarifications"]["proposed_primary_normalization_formula"].startswith("fmol_SRL_932")

    lcms = json.loads((prehost_root / "lcms/lcms_benchmark_summary.json").read_text())
    assert lcms["status"] == "synthetic_pipeline_benchmark_not_instrument_validation"
    assert "inverse-crime-prone" in lcms["matched_model_limit"]
    robustness = json.loads((prehost_root / "lcms/lcms_robustness_summary.json").read_text())
    assert robustness["status"] == "synthetic_robustness_model_mismatch_benchmark_not_instrument_validation"
    assert robustness["n_runs"] == 126
    robust_by_scenario = {r["scenario"]: r for r in robustness["scenario_summary"]}
    assert robust_by_scenario["unequal_response"]["max_absolute_fraction_error_nonblank"] > .05
    assert robust_by_scenario["carryover_suppression_coelution"]["null_486_473_only_false_identification_rate"] == 1.0
    assert robust_by_scenario["matched_model"]["null_486_473_only_false_identification_rate"] == 0.0
    binder = json.loads((prehost_root / "binder/binder_triage_summary.json").read_text())
    assert binder["full_length_structure_model_status"].startswith("not_run")
    r_validation = json.loads((ROOT / "analysis/statistical_validation/validation_summary.json").read_text())
    assert r_validation["status"] == "single_fixture_R_implementation_check_completed_not_final_layout_calibration"
    assert abs(r_validation["kenward_roger_denominator_df"] - 8) < 1e-6
    assert study["power"]["calibration_v2"]["kenward_roger"].startswith("single_fixture")
    exp_val = json.loads((ROOT / "analysis/statistical_validation/expanded_validation_summary.json").read_text())
    assert exp_val["status"] == "pre_host_computational_calibration_not_host_approved_final_layout"
    assert exp_val["fixtures_count"] == 8 and exp_val["scenarios_count"] == 10
    exp_hashes = {'run_expanded_kr_validation.R': '61a4524fc95b1029c4e534b105f19c38d8e26160edb6142d55462cb5e5c947fa', 'expanded_fixtures_results.csv': '2c32d0dea0967eb3cb8b9dae3e679403d84846d8e455f72859892faeea476e07', 'expanded_kr_calibration.csv': '283863e30457819f5d09a2c497751a68868ea90d3557e307e9b01ef05a40efe8', 'expanded_validation_summary.json': 'c9b2c1790acf52d3da0e87579e320076f3285c7df33056a9937228ecd70c0897', 'expanded_validation_report.md': '21c7e609bd94992e2053aadee9fe0ec59230366bd47ec224305c87cfe61da047'}
    for fname, expected in exp_hashes.items():
        actual = hashlib.sha256((ROOT / "analysis/statistical_validation" / fname).read_bytes()).hexdigest()
        assert actual == expected, f"Expanded R validation hash mismatch: {fname}"

    donor_summary = json.loads((ROOT / "analysis/donor_haplotype_screening/donor_haplotype_summary.json").read_text())
    assert donor_summary["status"] == "public_reference_haplotype_and_ld_screen_no_donor_genotyping_performed"
    assert donor_summary["ipsc_lines_with_verified_public_rs58255304_genotype"] == 0
    donor_hashes = {'screen_donor_haplotypes.py': '1a53daa9feba42775675c9599f8761d7908f108a2dc653185de6eb78465f7ae8', 'overlapping_variants_all.csv': '729f343091581b99f89ce443c900b9e034da41c8b3c0b83f7e50834f74a4af57', 'common_variants_maf_ge_1pct.csv': 'f66c3f99581b8811e263e2796e9bf01fcb1c68ce415f94ab3a5ef9c6ab4ffab3', 'rs58255304_ld_1000g_r2_ge_05.csv': '9df82a939ff2c4912b5261259a8516c6cd144526f05aa31e109873f16b9f2521', 'public_ipsc_line_screening_checklist.csv': 'e67b6037b7d271d629ea212a7ad843c3478aa9ded971e10229287d339c56b128', 'donor_haplotype_summary.json': '36593717e6537cc6a2e07a670f55638c0f008a113678f38fb81ea04776feedc0', 'donor_haplotype_report.md': '65d518f584c33d4a24680ad82a12d185a465f06cfa01856cec0d758c2be4245a'}
    for fname, expected in donor_hashes.items():
        actual = hashlib.sha256((ROOT / "analysis/donor_haplotype_screening" / fname).read_bytes()).hexdigest()
        assert actual == expected, f"Donor haplotype screening hash mismatch: {fname}"
    binder_struct = json.loads((ROOT / "analysis/binder_structural_triage/binder_structural_triage_summary.json").read_text())
    assert binder_struct["status"] == "optional_computational_structural_triage_no_857aa_structure_or_affinity_claim"
    assert binder_struct["windows_evaluated"] == 144
    binder_struct_hashes = {'triage_857_binders.py': 'a431287796ad25c45496f4bc5490f8248b2a94a7dc7f3ef47c84e43eab4dd5db', 'binder_structural_triage.csv': 'abbd7bca8538731a1923523f60b3bf78f97729a61cc31feff4dfeec6f466110a', 'binder_structural_triage_summary.json': '645106b0539e298d064c1351e6c39f8df38c5d8d276fd4895f79acd703163346', 'binder_structural_triage_report.md': 'bca8f97b9981892be82d1082637415e751104389dcb0723547574851e899d2d7'}
    for fname, expected in binder_struct_hashes.items():
        actual = hashlib.sha256((ROOT / "analysis/binder_structural_triage" / fname).read_bytes()).hexdigest()
        assert actual == expected, f"Binder structural triage hash mismatch: {fname}"
    ed_ot = json.loads((ROOT / "analysis/prehost_design/editing/offtarget/editing_offtarget_summary.json").read_text())
    assert ed_ot["status"] == "computational_offtarget_and_secondary_structure_triage_not_cellular_validation"
    assert ed_ot["counts"]["passing_pegrna_candidates"] == 165
    assert ed_ot["counts"]["unique_spacers_screened"] == 10
    assert ed_ot["counts"]["spacers_with_zero_ngg_le2mm_offtargets"] == 1
    print("PASS pre-host provenance, BLAST specificity, full-haplotype editing reconstruction, mass/RFQ and LC-MS robustness")

    figure_prov = json.loads((ROOT / "analysis/figures/provenance.json").read_text())
    assert figure_prov["status"] == "generated_scientific_display_assets_no_new_results"
    assert hashlib.sha256((ROOT / "analysis/generate_figures.py").read_bytes()).hexdigest() == figure_prov["code_sha256"]
    for relative, expected in figure_prov["source_sha256"].items():
        assert hashlib.sha256((ROOT / relative).read_bytes()).hexdigest() == expected
    for relative, expected in figure_prov["output_sha256"].items():
        path = ROOT / relative
        assert path.is_file() and hashlib.sha256(path.read_bytes()).hexdigest() == expected
        assert path.read_text().startswith("<?xml") and "<svg" in path.read_text()
    figure_code = (ROOT / "analysis/generate_figures.py").read_text()
    assert 'locus.annotate("DEL: full-exon route", xy=(4206727, -.05)' in figure_code
    assert "xytext=(4206100" not in figure_code
    assert "transcription 5′→3′ (minus strand)" in figure_code
    print("PASS partner brief, CI template, and reproducible SVG figure checksums")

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

    # Repository hygiene: no unresolved git merge-conflict markers in tracked text files.
    # Marker strings are built by repetition so this test file cannot match itself.
    import subprocess
    tracked = subprocess.run(
        ["git", "ls-files", "-z"], cwd=ROOT, check=True, capture_output=True
    ).stdout.decode().split("\0")
    conflict_starts = ("<" * 7, ">" * 7, "|" * 7)
    conflict_separator = "=" * 7
    conflict_hits = []
    checked_files = 0
    for relative in filter(None, tracked):
        path = ROOT / relative
        if not path.is_file():
            continue
        data = path.read_bytes()
        if b"\0" in data:
            continue  # binary
        try:
            text = data.decode("utf-8")
        except UnicodeDecodeError:
            continue
        checked_files += 1
        for number, line in enumerate(text.splitlines(), 1):
            if line.startswith(conflict_starts) or line.rstrip() == conflict_separator:
                conflict_hits.append(f"{relative}:{number}")
    assert checked_files > 0
    assert not conflict_hits, f"Unresolved merge-conflict markers: {conflict_hits}"
    print(f"PASS no merge-conflict markers in {checked_files} tracked text files")

    # Every relative Markdown link resolves to an existing path.
    broken_links = []
    checked_links = 0
    for relative in filter(None, tracked):
        if not relative.endswith(".md"):
            continue
        text = (ROOT / relative).read_text(encoding="utf-8")
        for target in re.findall(r"\]\(([^)\s]+)\)", text):
            if re.match(r"^(https?:|mailto:|#)", target):
                continue
            checked_links += 1
            path_part = target.split("#", 1)[0]
            if path_part and not ((ROOT / relative).parent / path_part).exists():
                broken_links.append(f"{relative} -> {target}")
    assert not broken_links, f"Broken relative Markdown links: {broken_links}"
    print(f"PASS {checked_links} relative Markdown links resolve")

    # AlphaFold Server run integrity (offline check of committed AF3 artifacts).
    af3_dir = ROOT / "analysis" / "proteoform_biophysics" / "alphafold_server_run"
    assert (af3_dir / "terms_of_use.md").is_file(), "Missing AF3 terms_of_use.md"
    af3_summary = json.loads((af3_dir / "run_summary.json").read_text(encoding="utf-8"))
    expected_af3_jobs = {
        "SRL_857_mature_monomer": [837],
        "SRL_486_mature_monomer": [466],
        "SRL_932_mature_monomer": [912],
        "SRL_473_mature_monomer": [453],
        "SRL_932_mature_plus_SERCA2a": [912, 997],
        "SRL_473_mature_plus_SERCA2a": [453, 997],
        "SRL_857_mature_plus_SERCA2a": [837, 997],
        "SRL_486_mature_plus_SERCA2a": [466, 997],
    }
    assert len(af3_summary["jobs"]) == 8
    import gzip as _gzip
    import csv as _csv
    import io as _io
    with _gzip.open(af3_dir / "per_residue_plddt_rank0.csv.gz", "rt", encoding="utf-8") as fh:
        plddt_map = {
            (row["job"], row["chain"], int(row["residue_index"])): float(row["plddt"])
            for row in _csv.DictReader(fh)
        }
    assert len(plddt_map) == 9324, f"Expected 9324 AF3 C-alpha residues, got {len(plddt_map)}"
    def _parse_mmcif_ca(cif_text: str) -> dict:
        lines = cif_text.splitlines()
        cols, in_loop, out = [], False, {}
        i, n = 0, len(lines)
        while i < n:
            s = lines[i].strip()
            if s == "loop_":
                j, c = i + 1, []
                while j < n and lines[j].strip().startswith("_"):
                    c.append(lines[j].strip().split()[0])
                    j += 1
                if c and c[0].startswith("_atom_site."):
                    cols, in_loop, i = c, True, j
                    ig, ia = cols.index("_atom_site.group_PDB"), cols.index("_atom_site.label_atom_id")
                    ic, iseq, ib = cols.index("_atom_site.label_asym_id"), cols.index("_atom_site.label_seq_id"), cols.index("_atom_site.B_iso_or_equiv")
                    continue
            if in_loop:
                if not s or s.startswith(("#", "loop_", "_", "data_")):
                    in_loop = False
                    continue
                p = s.split()
                if len(p) >= len(cols) and p[ig] == "ATOM" and p[ia] == "CA":
                    out[(p[ic], int(p[iseq]))] = float(p[ib])
            i += 1
        return out
    for jentry in af3_summary["jobs"]:
        jname = jentry["name"]
        assert jname in expected_af3_jobs
        assert jentry["chain_lengths"] == expected_af3_jobs[jname]
        assert (af3_dir / "job_requests" / f"{jname}.json").is_file()
        cif_path = af3_dir / "models_rank0" / f"{jname}_model_0.cif.gz"
        assert cif_path.is_file()
        for sidx in range(5):
            sc_path = af3_dir / "summary_confidences" / f"{jname}_{sidx}.json"
            assert sc_path.is_file()
            sc = json.loads(sc_path.read_text(encoding="utf-8"))
            m = jentry["all_samples"][sidx]
            for key in ("ptm", "iptm", "ranking_score", "fraction_disordered", "has_clash", "chain_pair_iptm", "chain_pair_pae_min"):
                assert m[key] == sc.get(key), f"AF3 mismatch {jname}_{sidx}.{key}"
        with _gzip.open(cif_path, "rt", encoding="utf-8") as fh:
            ca = _parse_mmcif_ca(fh.read())
        assert len(ca) == sum(expected_af3_jobs[jname])
        for (ch, ridx), bval in ca.items():
            assert abs(plddt_map[(jname, ch, ridx)] - bval) < 1e-6, f"pLDDT mismatch {jname} {ch}:{ridx}"
    print("PASS AlphaFold Server run integrity (8 jobs, 40 confidences, 9,324 mmCIF C-alpha pLDDTs)")

    print("\nAll consistency checks passed.")


if __name__ == "__main__":
    main()
