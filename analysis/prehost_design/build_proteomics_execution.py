#!/usr/bin/env python3
"""Build a standards-first proteomics execution package from locked sequences."""
import csv
import json
from pathlib import Path

from pyteomics import mass

from analysis.derive_srl_products import read_fasta

ROOT = Path(__file__).resolve().parents[2]
OUT = ROOT / "analysis/prehost_design/proteomics"


def write_csv(name, rows):
    with (OUT / name).open("w", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    products = {name: read_fasta(ROOT / f"reference/derived/{name}.fasta")[0][1]
                for name in ("SRL_932", "SRL_857", "SRL_486", "SRL_473")}
    constructs = []
    for name, seq in products.items():
        for construct, tag, note in (
            ("untagged_sequence_matched", "", "Preferred reference material; production feasibility is not asserted."),
            ("N_His8_TEV_G_alternative", "HHHHHHHHENLYFQG", "Alternative only. TEV Q-downarrow-G cleavage leaves an N-terminal Gly scar; cleavage and removal must be measured."),
        ):
            full = tag + seq
            constructs.append({"product": name, "construct": construct, "native_length_aa": len(seq),
                               "tag_length_aa": len(tag), "expressed_length_aa": len(full),
                               "native_average_mass_Da": round(mass.calculate_mass(sequence=seq, average=True), 4),
                               "expressed_average_mass_Da": round(mass.calculate_mass(sequence=full, average=True), 4),
                               "tag_sequence": tag or "none", "sequence_role": "recombinant_standard_or_interference_control",
                               "validation_note": note})
    write_csv("construct_specifications.csv", constructs)

    mixtures = []
    for ratio, fraction in (("1:1", .5), ("1:4", .2), ("4:1", .8)):
        for product in ("SRL_932", "SRL_857"):
            mixtures.append({"mixture": ratio, "product": product, "nominal_molar_fraction": fraction,
                             "other_products": "SRL_486 and SRL_473 included as interference controls at a prospectively agreed level",
                             "absolute_concentration": "facility_to_lock_before_acquisition",
                             "replicates": "facility_to_lock_before_acquisition",
                             "readout": "correct identity, response, mass error, resolution, recovery and repeatability"})
    write_csv("recombinant_mixture_design.csv", mixtures)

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
                                                "intensity_rank": "not_predicted; experimental selection required"})
    write_csv("theoretical_transition_candidates.csv", transitions)

    schemas = {
        "status": "empty_result_schemas_no_laboratory_data",
        "tables": {
            "p0a_detection": ["run_id", "date", "operator", "instrument", "polarity", "peptide", "concentration", "replicate", "retention_time", "mz", "charge", "signal", "noise", "blank_signal", "assignment_confirmed", "exclusion_reason"],
            "p0b_digestion": ["run_id", "substrate_lot", "enzyme_lot", "enzyme_to_substrate", "time", "temperature", "replicate", "target_peptide_peak_area", "internal_standard_peak_area", "missed_cleavage_fraction", "recovery", "exclusion_reason"],
            "p1_intact": ["run_id", "product", "construct", "matrix", "mixture", "nominal_fraction", "replicate", "deglycosylation", "observed_neutral_mass", "theoretical_sequence_mass", "mass_error_ppm", "charge_state_range", "signal", "assignment", "interference_flag", "exclusion_reason"],
        },
        "rule": "No empty row is a zero, a non-detection or a validated assay. Acquisition metadata and exclusions are mandatory."
    }
    (OUT / "result_schemas.json").write_text(json.dumps(schemas, indent=2) + "\n")
    for table, columns in schemas["tables"].items():
        with (OUT / f"{table}_template.csv").open("w", newline="") as handle:
            csv.writer(handle, lineterminator="\n").writerow(columns)

    summary = {"status": "in_silico_execution_specifications_no_assay_results",
               "construct_rows": len(constructs), "mixture_rows": len(mixtures),
               "theoretical_transition_rows": len(transitions),
               "preferred_standard": "untagged sequence-matched where production permits",
               "tag_warning": "Tagged alternatives are method-development materials, not silent surrogates for donor protein.",
               "not_demonstrated": ["expression yield", "solubility", "digestion yield", "ionisation", "matrix performance", "intact resolution", "glycan occupancy"]}
    (OUT / "proteomics_execution_summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
