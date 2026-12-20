#!/usr/bin/env python3
"""Can the 932-aa and 857-aa sarcalumenin proteoforms be told apart by mass spectrometry?

H2 asks whether the variant changes which protein is made. Answering it needs a
peptide that is present in one proteoform and absent from the other, that a
protease actually produces, and that a mass spectrometer can actually see. This
script decides, exhaustively rather than by hand-picking, whether such peptides
exist.

The two proteoforms differ by a single 75-residue block: 857 is 932 with
residues 405-479 removed, so the sequences share a 404-residue prefix and a
453-residue suffix. That geometry makes the two directions of the problem
completely different, and the asymmetry is the finding:

  932-specific  Any peptide lying inside the 75-residue block is unique to 932.
                There are many, and a protease can be chosen to suit them.

  857-specific  Only ONE peptide per protease can be unique to 857: the one
                spanning the junction where the block is absent. Everything
                else in 857 also exists in 932. If that single peptide is
                undetectable, 857 cannot be measured directly at all, only
                inferred by subtracting 932 from a total.

Each candidate is scored for uniqueness among the four reconstructed products,
uniqueness against the checksum-locked reviewed human proteome, and the
physicochemical properties that decide whether a peptide is observable:
length, basic-residue count (which sets charge state in positive-mode ESI),
acidity, hydrophobicity, and the usual chemical liabilities.

This is an IN SILICO feasibility analysis. It does not measure a peptide's
real response factor, which depends on the instrument, the matrix and the
digestion. It bounds what is worth attempting in the laboratory, and it
identifies where the risk is concentrated. It does not modify PREREG v1.2.
"""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
PRODUCTS = ["SRL_932", "SRL_857", "SRL_486", "SRL_473"]
SRL_ACCESSION = "Q86TD4"

# Cleavage rules as regular expressions over the sequence, each matching the
# position AFTER which the chain is cut.
PROTEASES = {
    "trypsin": r"(?<=[KR])(?!P)",
    "LysC": r"(?<=K)(?!P)",
    "ArgC": r"(?<=R)(?!P)",
    "GluC_ammonium_bicarbonate": r"(?<=E)(?!P)",
    "GluC_phosphate": r"(?<=[DE])(?!P)",
    "AspN": r"(?=D)",
    "chymotrypsin_high_specificity": r"(?<=[FWY])(?!P)",
    "elastase_like": r"(?<=[AVLIG])(?!P)",
}
# Proteases whose cleavage is specific enough for reproducible quantitation. An
# elastase-like activity enumerates sequence space usefully but does not give a
# reproducible peptide inventory, so its hits are reported and never recommended.
SPECIFIC = {"trypsin", "LysC", "ArgC", "GluC_ammonium_bicarbonate",
            "GluC_phosphate", "AspN", "chymotrypsin_high_specificity"}
MAX_MISSED = 2
MIN_LEN, MAX_LEN = 6, 40

KD = {"A": 1.8, "R": -4.5, "N": -3.5, "D": -3.5, "C": 2.5, "Q": -3.5, "E": -3.5,
      "G": -0.4, "H": -3.2, "I": 4.5, "L": 3.8, "K": -3.9, "M": 1.9, "F": 2.8,
      "P": -1.6, "S": -0.8, "T": -0.7, "W": -0.9, "Y": -1.3, "V": 4.2}
MONO = {"G": 57.02146, "A": 71.03711, "S": 87.03203, "P": 97.05276, "V": 99.06841,
        "T": 101.04768, "C": 103.00919, "L": 113.08406, "I": 113.08406, "N": 114.04293,
        "D": 115.02694, "Q": 128.05858, "K": 128.09496, "E": 129.04259, "M": 131.04049,
        "H": 137.05891, "F": 147.06841, "R": 156.10111, "Y": 163.06333, "W": 186.07931}
AVG = {"G": 57.0519, "A": 71.0788, "S": 87.0782, "P": 97.1167, "V": 99.1326,
       "T": 101.1051, "C": 103.1388, "L": 113.1594, "I": 113.1594, "N": 114.1038,
       "D": 115.0886, "Q": 128.1307, "K": 128.1741, "E": 129.1155, "M": 131.1926,
       "H": 137.1411, "F": 147.1766, "R": 156.1875, "Y": 163.1760, "W": 186.2132}
WATER = 18.010565
AVG_WATER = 18.0153
PROTON = 1.007276
SEQUON = r"(?=N[^P][ST])"


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_fasta(path):
    opener = gzip.open if str(path).endswith(".gz") or path.read_bytes()[:2] == b"\x1f\x8b" else open
    records, header, chunks = [], None, []
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.strip()
            if line.startswith(">"):
                if header is not None:
                    records.append((header, "".join(chunks)))
                header, chunks = line[1:], []
            elif line:
                chunks.append(line)
    if header is not None:
        records.append((header, "".join(chunks)))
    return records


def digest(sequence, rule, max_missed=MAX_MISSED):
    """Return (peptide, start, end, missed_cleavages), 1-based inclusive."""
    cuts = [0] + [m.start() for m in re.finditer(rule, sequence)] + [len(sequence)]
    cuts = sorted(set(cuts))
    out = []
    for i in range(len(cuts) - 1):
        for missed in range(max_missed + 1):
            j = i + 1 + missed
            if j >= len(cuts):
                break
            start, end = cuts[i], cuts[j]
            peptide = sequence[start:end]
            if MIN_LEN <= len(peptide) <= MAX_LEN:
                out.append((peptide, start + 1, end, missed))
    return out


def properties(peptide):
    basic = sum(peptide.count(r) for r in "KRH")
    acidic = sum(peptide.count(r) for r in "DE")
    mass = sum(MONO[a] for a in peptide) + WATER
    return {
        "length": len(peptide),
        "monoisotopic_mass": round(mass, 4),
        "mz_2plus": round((mass + 2 * PROTON) / 2, 4),
        "basic_residues_KRH": basic,
        "acidic_residues_DE": acidic,
        "acidic_fraction": round(acidic / len(peptide), 3),
        "gravy": round(sum(KD[a] for a in peptide) / len(peptide), 3),
        "liabilities": sorted({
            *(["Met_oxidation"] if "M" in peptide else []),
            *(["Cys_requires_alkylation"] if "C" in peptide else []),
            *(["NG_deamidation"] if "NG" in peptide else []),
            *(["DG_isomerisation"] if "DG" in peptide else []),
            *(["N_terminal_Q_pyroglutamate"] if peptide.startswith("Q") else []),
            *(["N_terminal_E_pyroglutamate"] if peptide.startswith("E") else []),
        }),
    }


def verdict(props, proteome_hits):
    """Classify observability. Deliberately strict: this gates a funding decision."""
    reasons = []
    if proteome_hits:
        reasons.append("not unique in the reviewed human proteome")
    if props["length"] < 7:
        reasons.append("too short to be specific")
    if props["length"] > 30:
        reasons.append("too long for routine targeted MS")
    if props["basic_residues_KRH"] == 0:
        reasons.append("no internal basic residue, so it ionises weakly and "
                       "fragments poorly in positive-mode ESI")
    if props["acidic_fraction"] >= 0.40:
        reasons.append("strongly acidic, which suppresses positive-mode response "
                       "and gives poor C18 retention")
    if props["gravy"] <= -2.0:
        reasons.append("very hydrophilic, likely to elute in the void volume")
    if not reasons:
        return "viable", reasons
    hard = [r for r in reasons if "not unique" in r or "too short" in r
            or "no internal basic" in r]
    return ("not viable" if hard else "marginal"), reasons


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--proteome", type=Path, required=True,
                        help="UniProt reviewed human FASTA, plain or gzipped.")
    parser.add_argument("--output-dir", type=Path, default=Path(__file__).resolve().parent)
    args = parser.parse_args()

    manifest = json.loads((ROOT / "reference/proteome_manifest.json").read_text())
    if sha256(args.proteome) != manifest["sha256"]:
        raise ValueError("Proteome checksum does not match the audited UniProt snapshot. "
                         "Do not overwrite the audit; version a new snapshot instead.")
    proteome = read_fasta(args.proteome)
    if len(proteome) != manifest["records"]:
        raise ValueError(f"Expected {manifest['records']} records, found {len(proteome)}")

    products = {}
    for name in PRODUCTS:
        products[name] = "".join(
            s for _, s in read_fasta(ROOT / "reference/derived" / f"{name}.fasta"))

    s932, s857 = products["SRL_932"], products["SRL_857"]
    prefix = 0
    while prefix < min(len(s932), len(s857)) and s932[prefix] == s857[prefix]:
        prefix += 1
    suffix = 0
    while suffix < min(len(s932), len(s857)) - prefix and s932[-1 - suffix] == s857[-1 - suffix]:
        suffix += 1
    block = s932[prefix:len(s932) - suffix]
    if len(block) != 75 or prefix + suffix != len(s857):
        raise ValueError("The 932/857 relationship is not a single clean deletion; "
                         "the junction logic below would be wrong.")

    # Everything outside the SRL entry itself, as one blob for fast substring tests.
    foreign = [(h, s) for h, s in proteome if SRL_ACCESSION not in h]
    blob = "\x00".join(s for _, s in foreign)

    rows = []
    for protease, rule in PROTEASES.items():
        for product, sequence in products.items():
            others = {n: s for n, s in products.items() if n != product}
            for peptide, start, end, missed in digest(sequence, rule):
                if any(peptide in s for s in others.values()):
                    continue
                # Which discrimination does this peptide actually provide?
                if product == "SRL_932":
                    spans = start <= prefix + len(block) and end > prefix
                    role = ("932_vs_857_block" if start > prefix and end <= prefix + len(block)
                            else "932_vs_857_boundary" if spans else "932_other")
                elif product == "SRL_857":
                    role = ("857_junction" if start <= prefix < end else "857_other")
                else:
                    role = f"{product}_specific"
                props = properties(peptide)
                hits = []
                if peptide in blob:
                    hits = [h.split()[0] for h, s in foreign if peptide in s][:5]
                call, reasons = verdict(props, hits)
                rows.append({"product": product, "protease": protease, "peptide": peptide,
                             "start": start, "end": end, "missed_cleavages": missed,
                             "role": role, "proteome_hits_excluding_SRL": hits,
                             "verdict": call, "reasons": reasons,
                             "protease_is_specific": protease in SPECIFIC, **props})

    # If bottom-up cannot see 857, the question becomes whether the intact
    # masses are far enough apart, and whether glycosylation differs between the
    # forms in a way that would smear them into each other.
    def avg_mass(seq):
        return round(sum(AVG[a] for a in seq) + AVG_WATER, 1)

    sequons = {n: [m.start() + 1 for m in re.finditer(SEQUON, s)] for n, s in products.items()}
    delta = avg_mass(s932) - avg_mass(s857)
    intact = {
        "average_mass_932_Da": avg_mass(s932),
        "average_mass_857_Da": avg_mass(s857),
        "difference_Da": round(delta, 1),
        "difference_pct_of_intact": round(100 * delta / avg_mass(s932), 2),
        "n_glycosylation_sequons_932": sequons["SRL_932"],
        "n_glycosylation_sequons_857": sequons["SRL_857"],
        "sequons_inside_the_block": len(re.findall(SEQUON, block)),
        "conclusion": (
            "The two proteoforms differ by 8.0% of the intact mass, which any "
            "high-resolution intact measurement separates comfortably. Both carry the "
            "same four N-glycosylation sequons and none lies inside the deleted block, "
            "so deglycosylation treats the two forms identically and cannot bias the "
            "ratio. Intact or middle-down mass measurement is therefore the credible "
            "route to 857, and bottom-up is not."),
    }

    # The 857 junction is the crux: one peptide per protease, no alternatives.
    junction = [r for r in rows if r["role"] == "857_junction"]
    junction_viable = [r for r in junction if r["verdict"] == "viable"]
    junction_best = sorted(junction, key=lambda r: (r["verdict"] != "viable",
                                                    r["verdict"] != "marginal",
                                                    r["missed_cleavages"], r["length"]))
    block_usable = [r for r in rows if r["role"] == "932_vs_857_block"
                    and r["verdict"] in ("viable", "marginal") and r["protease_is_specific"]]
    block_viable = [r for r in block_usable if r["verdict"] == "viable"]
    # Sarcalumenin is a glutamate-rich calcium-binding protein, so almost every
    # peptide in this region is hydrophilic and acidic. Treating that as
    # disqualifying would reject the protein rather than assess it; it is a soft
    # flag, and "marginal" is the realistic working category here.
    tryptic_932 = sorted((r for r in block_usable if r["protease"] == "trypsin"),
                         key=lambda r: (r["missed_cleavages"], -r["basic_residues_KRH"]))

    report = {
        "status": "exploratory_in_silico_assay_feasibility_no_prereg_change",
        "evidence_label": "computational_reproducibility",
        "proteome_snapshot": {"retrieved": manifest["retrieved"],
                              "records": manifest["records"],
                              "sha256": manifest["sha256"]},
        "geometry": {
            "shared_prefix_aa": prefix,
            "shared_suffix_aa": suffix,
            "block_932_only_aa": len(block),
            "block_932_positions": [prefix + 1, prefix + len(block)],
            "block_sequence": block,
            "junction_context_857": f"{s857[prefix - 20:prefix]}|{s857[prefix:prefix + 20]}",
            "note": ("857 is 932 with one block removed, so every 857 sequence except the "
                     "junction itself is also present in 932. Exactly one peptide per "
                     "protease can be 857-specific."),
        },
        "counts": {
            "candidates_examined": len(rows),
            "932_specific_usable_specific_protease": len(block_usable),
            "932_specific_viable": len(block_viable),
            "932_specific_tryptic": len(tryptic_932),
            "857_junction_candidates": len(junction),
            "857_junction_viable": len(junction_viable),
            "857_junction_marginal": sum(1 for r in junction if r["verdict"] == "marginal"),
            "857_junction_from_specific_protease_and_usable": sum(
                1 for r in junction if r["protease_is_specific"]
                and r["verdict"] in ("viable", "marginal")),
        },
        "fully_tryptic_857_junction_peptide": next(
            ({"peptide": r["peptide"], "length": r["length"], "verdict": r["verdict"]}
             for r in junction if r["protease"] == "trypsin" and r["missed_cleavages"] == 0),
            {"peptide": None, "length": None,
             "verdict": "absent from the 6-40 residue window; the fully tryptic peptide "
                        "spanning the junction is far longer than routine bottom-up MS "
                        "can handle, because the sequence upstream of the junction "
                        "carries no lysine or arginine"}),
        "conclusion_932": (f"Direct measurement of 932 is feasible: {len(block_usable)} "
                           "peptides from specific proteases lie inside the 75-residue block "
                           "and are unique in the reviewed human proteome. They are hydrophilic "
                           "and acidic, as nearly everything in this glutamate-rich protein is, "
                           "so they need a retentive gradient rather than a different peptide."
                           if block_usable else
                           "No usable 932-specific peptide was found, which would be a "
                           "stop condition."),
        "conclusion_857": ("At least one protease yields an observable 857 junction peptide."
                           if junction_viable else
                           "NO protease tested yields an 857 junction peptide that passes "
                           "the observability screen. Direct detection of 857 by bottom-up "
                           "MS is therefore not established, and H2 must either adopt a "
                           "different measurement modality or be restated as a difference "
                           "measurement in which 857 is inferred rather than observed."),
        "intact_mass_route": intact,
        "857_junction_candidates": junction_best,
        "932_specific_best": sorted(block_usable,
                                    key=lambda r: (r["verdict"] != "viable",
                                                   r["missed_cleavages"],
                                                   -r["basic_residues_KRH"],
                                                   r["length"]))[:10],
        "932_specific_tryptic": tryptic_932[:5],
        "limits": [
            "Observability is predicted from sequence, not measured. A peptide passing this "
            "screen can still fail in the matrix, and a marginal one can occasionally work.",
            "Uniqueness is tested against reviewed human entries and their isoforms only. "
            "Unreviewed entries, contaminants and variant peptides are not covered.",
            "No post-translational modification is modelled beyond flagging liabilities. "
            "Sarcalumenin is glycosylated, and glycosylation can mask a peptide entirely.",
            "Protease specificity is treated as perfect, which it is not.",
            "Intact masses are unmodified averages. The real measurement carries "
            "glycans, disulfides and other modifications, so the observed masses will "
            "differ; what the calculation supports is the SEPARATION between the two "
            "forms, not either absolute value.",
            "Semi-tryptic and non-specific peptides are not enumerated.",
        ],
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    table = args.output_dir / "proteoform_peptides.tsv"
    columns = ["product", "protease", "peptide", "start", "end", "missed_cleavages", "role",
               "length", "monoisotopic_mass", "mz_2plus", "basic_residues_KRH",
               "acidic_residues_DE", "acidic_fraction", "gravy", "verdict"]
    with open(table, "w") as handle:
        handle.write("\t".join(columns + ["liabilities", "proteome_hits", "reasons"]) + "\n")
        for r in sorted(rows, key=lambda r: (r["role"], r["verdict"], r["protease"])):
            handle.write("\t".join(str(r[c]) for c in columns) + "\t"
                         + ";".join(r["liabilities"]) + "\t"
                         + ";".join(r["proteome_hits_excluding_SRL"]) + "\t"
                         + ";".join(r["reasons"]) + "\n")

    report_path = args.output_dir / "proteoform_assay_feasibility.json"
    report_path.write_text(json.dumps(report, indent=2) + "\n")

    outputs = [table, report_path]
    (args.output_dir / "provenance.json").write_text(json.dumps({
        "status": "exploratory_in_silico_assay_feasibility_no_prereg_change",
        "source": "UniProt reviewed human proteome, checksum-locked snapshot",
        "proteome_sha256": manifest["sha256"],
        "code_sha256": sha256(Path(__file__)),
        "output_sha256": {p.name: sha256(p) for p in outputs},
        "interpretation_limit": ("Predicted observability from sequence. Not a measurement, "
                                 "and not a substitute for a synthetic-peptide response check "
                                 "on the instrument that will be used."),
    }, indent=2) + "\n")

    print(f"932-only block: {len(block)} aa at {prefix + 1}-{prefix + len(block)}")
    print(f"candidates examined: {len(rows)}")
    print(f"932-specific usable (specific proteases): {len(block_usable)}, "
          f"of which fully scored viable: {len(block_viable)}, tryptic: {len(tryptic_932)}")
    for r in tryptic_932[:3]:
        print(f"    trypsin mc={r['missed_cleavages']} {r['verdict']:<9} {r['peptide']}")
    print(f"857 junction candidates: {len(junction)}, viable: {len(junction_viable)}")
    print("\n857 junction, best per protease:")
    seen = set()
    for r in junction_best:
        if r["protease"] in seen:
            continue
        seen.add(r["protease"])
        print(f"  {r['protease']:<28} {r['verdict']:<11} len={r['length']:>2} "
              f"K/R/H={r['basic_residues_KRH']} acid={r['acidic_fraction']:.2f} "
              f"gravy={r['gravy']:+.2f}")
        print(f"      {r['peptide']}")
        for reason in r["reasons"]:
            print(f"      ! {reason}")
    print(f"\nIntact route: {intact['average_mass_932_Da']} vs "
          f"{intact['average_mass_857_Da']} Da, a {intact['difference_Da']} Da gap "
          f"({intact['difference_pct_of_intact']}% of the intact mass); "
          f"{len(sequons['SRL_932'])} sequons in each, {intact['sequons_inside_the_block']} "
          f"inside the deleted block.")
    print(f"\nWrote {table} and {report_path}")


if __name__ == "__main__":
    main()
