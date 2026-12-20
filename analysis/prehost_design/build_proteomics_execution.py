#!/usr/bin/env python3
"""Build a standards-first proteomics RFQ package from locked sequences."""
import csv
import hashlib
import json
from pathlib import Path

from pyteomics import mass

from analysis.derive_srl_products import read_fasta

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/proteomics"


def write_csv(name, rows):
    with (OUT / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fasta_write(path, records):
    path.write_text("".join(f">{name}\n" + "\n".join(seq[i:i+60] for i in range(0, len(seq), 60)) + "\n"
                    for name, seq in records))


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    products = {name: read_fasta(ROOT / f"reference/derived/{name}.fasta")[0][1]
                for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473")}
    mass_rows = []
    for name, seq in products.items():
        mass_rows.append({"product": name, "residues": len(seq),
                          "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
                          "average_neutral_mass_Da": round(mass.calculate_mass(sequence=seq, average=True), 4),
                          "monoisotopic_neutral_mass_Da": round(mass.calculate_mass(sequence=seq), 4),
                          "mass_scope": "unmodified_sequence_only_neutral_no_protons_adducts_glycans_or_PTMs",
                          "calculator": "pyteomics 5.0.2 mass.calculate_mass",
                          "use_limit": "Facility must lock average versus monoisotopic deconvolution and Da/ppm acceptance before acquisition."})
    write_csv("theoretical_mass_manifest.csv", mass_rows)
    mass_by_product = {r["product"]: r for r in mass_rows}

    constructs = []
    fasta_records = []
    for name, seq in products.items():
        for construct, tag, note in (
            ("untagged_sequence_matched", "", "Preferred reference material; production feasibility is not asserted."),
            ("N_His8_TEV_G_alternative", "HHHHHHHHENLYFQG", "Alternative only. TEV Q-downarrow-G cleavage leaves an N-terminal Gly scar; cleavage and removal must be measured."),
        ):
            full = tag + seq
            record = f"{name}_{construct}_{len(full)}aa"
            fasta_records.append((record, full))
            constructs.append({"product": name, "construct": construct, "native_length_aa": len(seq),
                               "tag_length_aa": len(tag), "expressed_length_aa": len(full),
                               "native_average_mass_Da": mass_by_product[name]["average_neutral_mass_Da"],
                               "native_monoisotopic_mass_Da": mass_by_product[name]["monoisotopic_neutral_mass_Da"],
                               "expressed_average_mass_Da": round(mass.calculate_mass(sequence=full, average=True), 4),
                               "expressed_monoisotopic_mass_Da": round(mass.calculate_mass(sequence=full), 4),
                               "expressed_sequence_sha256": hashlib.sha256(full.encode()).hexdigest(),
                               "tag_sequence": tag or "none", "expression_host": "facility_to_propose_and_lock_before_production",
                               "signal_peptide_tag_processing": "facility_to_specify_and_measure; native sequence is not silently replaced",
                               "sequence_role": "recombinant_standard_or_interference_control",
                               "validation_note": note})
    write_csv("construct_specifications.csv", constructs)
    fasta_write(OUT / "recombinant_construct_sequences.fasta", fasta_records)

    mixtures = []
    interference_levels = (("none", 0., 0.), ("low_0.2x_each", .2, .2),
                           ("equimolar_1x_each", 1., 1.), ("high_5x_each", 5., 5.))
    for ratio, fraction in (("1:1", .5), ("1:4", .2), ("4:1", .8)):
        for interference, level486, level473 in interference_levels:
            for product in ("SRL_932", "SRL_857"):
                mixtures.append({"mixture": ratio, "interference_scenario": interference, "product": product,
                                 "nominal_fraction_within_932_857": fraction,
                                 "SRL_486_molar_ratio_to_932_plus_857": level486,
                                 "SRL_473_molar_ratio_to_932_plus_857": level473,
                                 "absolute_concentration": "facility_to_propose_in_RFQ_and_lock_before_acquisition",
                                 "independent_preparation_replicates": 3,
                                 "acquisition_replicates_per_preparation": 2,
                                 "replicate_status": "proposed_technical_pilot_minimum_not_power_justified",
                                 "readout": "identity, response, mass error, recovery, LoQ, CV, interference, carryover and suppression"})
    write_csv("recombinant_mixture_design.csv", mixtures)

    controls = [{"control": "process_blank", "products": "none", "purpose": "background and carryover"},
                {"control": "single_product_identity", "products": "SRL_932;SRL_857;SRL_486;SRL_473 separately",
                 "purpose": "mass assignment, response and false-identification controls"},
                {"control": "932_857_only", "products": "SRL_932;SRL_857", "purpose": "mixture recovery without 486/473"},
                {"control": "486_473_only", "products": "SRL_486;SRL_473", "purpose": "false assignment to 932/857"},
                {"control": "deglycosylation_completeness", "products": "each form separately and in mixture",
                 "purpose": "form-specific completeness and residual glycoform distributions"}]
    write_csv("pilot_control_matrix.csv", controls)

    peptide_sources = [
        ("SRL_932", "Trypsin", "AEEPEEGHQGR", "orthogonal_932_anchor"),
        ("SRL_857", "GluC_candidate", "GGAPQEGGEPQEE", "P0a_detection_and_P0b_digestion_gate"),
        ("SRL_486", "Trypsin", "AEEPEEGHQGEGESHHCCPGR", "interference_control"),
        ("SRL_473", "Trypsin", "ALVLLGCLLASLLFSGQAEETEDANEEAPLR", "interference_control"),
    ]
    transitions = []
    for product, protease, peptide, role in peptide_sources:
        assert peptide in products[product]
        for charge in (2, 3, 4):
            precursor = mass.calculate_mass(sequence=peptide, ion_type="M", charge=charge)
            for ion_type in ("b", "y"):
                for length in range(2, len(peptide)):
                    fragment = peptide[:length] if ion_type == "b" else peptide[-length:]
                    for frag_charge in (1, 2):
                        mz = mass.calculate_mass(sequence=fragment, ion_type=ion_type, charge=frag_charge)
                        if 250 <= mz <= 1800:
                            transitions.append({"product": product, "role": role, "protease": protease,
                                                "peptide": peptide, "precursor_charge": charge,
                                                "precursor_mz_theoretical": round(precursor, 5),
                                                "fragment_type": ion_type, "fragment_length_aa": length,
                                                "fragment_sequence": fragment, "fragment_charge": frag_charge,
                                                "fragment_mz_theoretical": round(mz, 5),
                                                "collision_energy": "facility_to_optimize_on_standards",
                                                "cross_interference_status": "not_excluded_theoretical_fragment_only",
                                                "intensity_rank": "not_predicted; experimental selection required"})
    write_csv("theoretical_transition_candidates.csv", transitions)

    schemas = {
        "status": "empty_result_schemas_no_laboratory_data",
        "tables": {
            "p0a_detection": ["run_id", "date", "operator", "instrument", "polarity", "peptide", "concentration", "preparation_replicate", "acquisition_replicate", "retention_time", "mz", "charge", "signal", "noise", "blank_signal", "carryover_percent", "assignment_confirmed", "exclusion_reason"],
            "p0b_digestion": ["run_id", "substrate_lot", "enzyme_lot", "enzyme_to_substrate", "time", "temperature", "preparation_replicate", "acquisition_replicate", "target_peptide_peak_area", "internal_standard_peak_area", "missed_cleavage_fraction", "recovery", "CV_percent", "exclusion_reason"],
            "p1_intact": ["run_id", "product", "construct", "matrix", "mixture", "interference_scenario", "nominal_fraction", "preparation_replicate", "acquisition_replicate", "deglycosylation", "deglycosylation_completeness", "observed_neutral_mass", "theoretical_sequence_mass", "mass_convention", "mass_error_Da", "mass_error_ppm", "charge_state_range", "signal", "response_factor", "ion_suppression_percent", "carryover_percent", "assignment", "interference_flag", "exclusion_reason"],
        },
        "rule": "No empty row is a zero, a non-detection or a validated assay. Acquisition metadata and exclusions are mandatory."
    }
    (OUT / "result_schemas.json").write_text(json.dumps(schemas, indent=2) + "\n")
    for table, columns in schemas["tables"].items():
        with (OUT / f"{table}_template.csv").open("w", newline="") as handle:
            csv.writer(handle, lineterminator="\n").writerow(columns)

    summary = {"status": "in_silico_RFQ_specifications_no_assay_results",
               "construct_rows": len(constructs), "mixture_rows": len(mixtures),
               "theoretical_transition_rows": len(transitions),
               "mass_manifest": "theoretical_mass_manifest.csv",
               "mass_convention_status": "Average and monoisotopic neutral unmodified sequence masses are separate columns; acquisition-specific convention and tolerance remain to be locked with facility.",
               "preferred_standard": "untagged sequence-matched where production permits",
               "expression_status": "Host, construct production, signal-peptide/tag processing and glycosylation strategy require facility proposal and prospective lock.",
               "replicate_status": "Three independent preparations and two acquisitions per preparation are proposed technical-pilot minima, not power-justified.",
               "tag_warning": "Tagged alternatives are method-development materials, not silent surrogates for donor protein.",
               "not_demonstrated": ["expression yield", "solubility", "digestion yield", "ionisation", "matrix performance", "intact resolution", "glycan occupancy", "LoQ", "carryover", "ion suppression"]}
    (OUT / "proteomics_execution_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
