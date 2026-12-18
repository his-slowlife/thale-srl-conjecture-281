#!/usr/bin/env python3
"""Extract the exact SRL rows from Suhre et al. 2025 Supplementary Table workbook."""
import argparse
import json
from pathlib import Path

from openpyxl import load_workbook

EXACT_TERMS = {"SRL", "Q86TD4", "I3L4D6", "rs9924822", "16:4257286:T:C"}


def sheet_hits(workbook, sheet_name):
    rows = workbook[sheet_name].iter_rows(values_only=True)
    next(rows)
    next(rows)
    header = list(next(rows))
    hits = []
    for row_number, row in enumerate(rows, 4):
        values = list(row)
        if any(
            str(value).strip() in EXACT_TERMS for value in values if value is not None
        ):
            hits.append(
                {
                    "row": row_number,
                    **{
                        str(header[index]): values[index]
                        for index in range(min(len(header), len(values)))
                        if header[index] is not None and values[index] is not None
                    },
                }
            )
    return hits


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--xlsx", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    workbook = load_workbook(args.xlsx, read_only=True, data_only=True)
    extracted = {
        sheet: sheet_hits(workbook, sheet)
        for sheet in ("ST1", "ST2", "ST3", "ST14", "ST15")
    }
    assert len(extracted["ST2"]) == 1
    st2 = extracted["ST2"][0]
    assert st2["rsID"] == "rs9924822"
    assert st2["POS38"] == 4207285
    assert st2["Eff alele"] == "T"
    assert st2["N"] == 1200
    assert st2["BETA"] == -0.4502
    assert st2["P"] == 9.526e-31
    assert st2["N QMDiab"] == 303
    assert st2["BETA QMDiab"] == -0.4029
    assert st2["P QMDiab"] == 1.103e-07

    peptide = next(
        row for row in extracted["ST15"] if row.get("association") == "ALYADTAPQDKpc2"
    )
    assert peptide["N NP2"] == 1187
    assert peptide["BETA NP2"] == -0.465252
    assert peptide["P NP2"] == 1.894787e-32

    result = {
        "evidence_label": "primary_supplement_verification",
        "publication": "Suhre et al. 2025, Nature Genetics",
        "doi": "10.1038/s41588-025-02413-w",
        "pmid": "41310232",
        "supplement": "41588_2025_2413_MOESM10_ESM.xlsx",
        "variant": {
            "rsid": "rs9924822",
            "GRCh37": "16:4257286:T:C",
            "GRCh38": "16:4207285:T:C",
            "effect_allele": "T",
            "relation_to_rs58255304": "linked missense marker; not the frameshift itself",
        },
        "protein_association": {
            "N": st2["N"],
            "beta": st2["BETA"],
            "SE": st2.get("SE"),
            "P": st2["P"],
        },
        "ALYADTAPQDK_peptide_association": {
            "N": peptide["N NP2"],
            "beta": peptide["BETA NP2"],
            "P": peptide["P NP2"],
            "conjecture_rounding": "0.47 SD and 2e-32",
        },
        "second_cohort_protein_association": {
            "cohort": "QMDiab",
            "N": st2["N QMDiab"],
            "beta": st2["BETA QMDiab"],
            "SE": st2["SE QMDiab"],
            "P": st2["P QMDiab"],
        },
        "all_detected_SRL_peptides": extracted["ST14"],
        "limitations": [
            "The association is for rs9924822, not a causal test of rs58255304.",
            "ALYADTAPQDK is upstream of the competing splice sites and does not distinguish 932-aa from 857-aa protein.",
            "Plasma abundance is not cardiac proteoform abundance or SERCA2a stability.",
        ],
    }
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, default=str) + "\n")
    print(json.dumps(result, indent=2, default=str))


if __name__ == "__main__":
    main()
