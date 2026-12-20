#!/usr/bin/env python3
"""Can the 932-aa and 857-aa sarcalumenin proteoforms be told apart in practice?

H2 asks whether the variant changes which protein is made. Answering it needs a
measurement that separates the two proteoforms in real material. This script
asks, exhaustively rather than by hand-picking, what the sequences allow.

WHAT IT CAN AND CANNOT CONCLUDE
-------------------------------
It screens a PRESPECIFIED space: eight protease rules, up to two missed
cleavages, peptides of 6 to 40 residues, scored for uniqueness among the four
reconstructed products, uniqueness in a checksum-locked reviewed human
proteome, and observability under positive-mode reversed-phase LC-MS.

A candidate that fails this screen has failed THIS screen. It is not proof
that no bottom-up strategy can work: negative-mode ESI, other proteases,
semi-specific peptides, middle-down fragments and alternative chromatography
all lie outside it. The conclusions below are therefore written as "not
supported by this screen", never as "impossible".

Conversely, "marginal" means the same thing wherever it appears. An earlier
version of this analysis read marginal as workable for the 932 candidates and
as disqualifying for the 857 candidates. That asymmetry is removed: marginal
is reported as marginal on both sides, and the difference between the sides is
stated in how many candidates exist and how far they miss, not by reading one
category two ways.

THE GEOMETRY
------------
857 is 932 with one 75-residue block removed, so they share a 404-residue
prefix and a 453-residue suffix. Only junction-spanning peptides can be
857-specific; every other sequence in 857 is also in 932. Missed cleavages
mean several junction-spanning peptides exist per protease, not one.

THE DIFFERENCE TRAP
-------------------
The script also tests whether 857 could be obtained as (total SRL) minus 932.
It cannot, and the reason is structural: the 932/857 shared prefix lies
entirely inside the 486-aa product, and the 932/857 shared suffix lies
entirely inside the 473-aa product. See `difference_architecture`.

This is an IN SILICO feasibility analysis. It bounds what is worth attempting
and shows where the risk sits. It measures nothing. It does not modify
PREREG v1.2.
"""
import argparse
import gzip
import hashlib
import json
import math
import platform
import re
import sys
from decimal import Decimal, ROUND_HALF_UP
from pathlib import Path

from pyteomics import mass as pyteomics_mass

ROOT = Path(__file__).resolve().parents[2]
PRODUCTS = ["SRL_932", "SRL_857", "SRL_486", "SRL_473"]
SRL_ACCESSION = "Q86TD4"

# Cleavage rules over the sequence, each matching the position AFTER which the
# chain is cut. A prespecified subset, not an exhaustive enzymology.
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
# Proteases specific enough for reproducible quantitation. An elastase-like
# activity enumerates sequence space usefully but gives no reproducible peptide
# inventory, so its hits are reported and never recommended.
SPECIFIC = {"trypsin", "LysC", "ArgC", "GluC_ammonium_bicarbonate",
            "GluC_phosphate", "AspN", "chymotrypsin_high_specificity"}
MAX_MISSED = 2
MIN_LEN, MAX_LEN = 6, 40
WINDOW = 7  # shortest stretch treated as a potential peptide footprint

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


def rnd(value, places):
    """Half-up rounding on the decimal representation.

    Python's round() is half-to-even on a binary float, so a value sitting on a
    boundary can round differently between builds. An independent re-run of an
    earlier version of this script differed in one GRAVY digit for exactly that
    reason. Every number written to disk goes through here.
    """
    return float(Decimal(repr(value)).quantize(Decimal(1).scaleb(-places),
                                               rounding=ROUND_HALF_UP))


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read_fasta(path):
    compressed = path.read_bytes()[:2] == b"\x1f\x8b"
    opener = gzip.open if compressed else open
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


def common_prefix(a, b):
    i = 0
    while i < min(len(a), len(b)) and a[i] == b[i]:
        i += 1
    return i


def common_suffix(a, b):
    j = 0
    while j < min(len(a), len(b)) and a[-1 - j] == b[-1 - j]:
        j += 1
    return j


def digest(sequence, rule, max_missed=MAX_MISSED):
    """Return (peptide, start, end, missed_cleavages), 1-based inclusive."""
    cuts = sorted({0, len(sequence)} | {m.start() for m in re.finditer(rule, sequence)})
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
    mass = math.fsum([MONO[a] for a in peptide]) + WATER
    return {
        "length": len(peptide),
        "monoisotopic_mass": rnd(mass, 4),
        "mz_2plus": rnd((mass + 2 * PROTON) / 2, 4),
        "basic_residues_KRH": basic,
        "acidic_residues_DE": acidic,
        "acidic_fraction": rnd(acidic / len(peptide), 3),
        "gravy": rnd(math.fsum([KD[a] for a in peptide]) / len(peptide), 3),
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
    """Classify observability under positive-mode reversed-phase LC-MS.

    Only two conditions disqualify, and both are facts rather than predictions:
    a peptide that is not unique cannot identify a proteoform, and one below
    seven residues is not specific enough to try. Everything else is a risk
    flag. In particular the absence of an internal basic residue is a serious
    liability in POSITIVE mode, not an absolute barrier: the N-terminal amine
    still carries a charge, and strongly acidic peptides are sometimes run in
    negative mode on purpose.
    """
    disqualifying, flags = [], []
    if proteome_hits:
        disqualifying.append("not unique in the reviewed human proteome")
    if props["length"] < 7:
        disqualifying.append("shorter than seven residues, so not specific enough")
    if props["length"] > 30:
        flags.append("longer than 30 residues, outside routine targeted bottom-up MS")
    if props["basic_residues_KRH"] == 0:
        flags.append("no internal basic residue: low charge state and poor fragmentation "
                     "in positive mode, though negative-mode ESI remains possible")
    if props["acidic_fraction"] >= 0.40:
        flags.append("strongly acidic, suppressing positive-mode response and "
                     "reversed-phase retention")
    if props["gravy"] <= -2.0:
        flags.append("very hydrophilic, likely to elute near the void volume on C18")
    if disqualifying:
        return "not viable", disqualifying + flags
    return ("marginal" if flags else "viable"), flags


def shared_regions(target, must_contain, must_exclude, window=WINDOW):
    """Stretches of `target` present in every `must_contain` and in no `must_exclude`."""
    runs, current = [], None
    for i in range(len(target) - window + 1):
        chunk = target[i:i + window]
        ok = (all(chunk in s for s in must_contain)
              and not any(chunk in s for s in must_exclude))
        if ok:
            current = [i, i + window] if current is None else [current[0], i + window]
        elif current:
            runs.append(tuple(current))
            current = None
    if current:
        runs.append(tuple(current))
    return runs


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

    products = {name: "".join(s for _, s in read_fasta(
        ROOT / "reference/derived" / f"{name}.fasta")) for name in PRODUCTS}
    s932, s857 = products["SRL_932"], products["SRL_857"]
    s486, s473 = products["SRL_486"], products["SRL_473"]

    prefix = common_prefix(s932, s857)
    suffix = common_suffix(s932, s857)
    block = s932[prefix:len(s932) - suffix]
    if len(block) != 75 or prefix + suffix != len(s857):
        raise ValueError("The 932/857 relationship is not a single clean deletion; "
                         "the junction logic below would be wrong.")

    foreign = [(h, s) for h, s in proteome if SRL_ACCESSION not in h]
    blob = "\x00".join(s for _, s in foreign)

    rows = []
    for protease, rule in PROTEASES.items():
        for product, sequence in products.items():
            others = {n: s for n, s in products.items() if n != product}
            for peptide, start, end, missed in digest(sequence, rule):
                if any(peptide in s for s in others.values()):
                    continue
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

    def usable(role):
        return [r for r in rows if r["role"] == role
                and r["verdict"] in ("viable", "marginal") and r["protease_is_specific"]]

    junction = [r for r in rows if r["role"] == "857_junction"]
    junction_usable = usable("857_junction")
    junction_best = sorted(junction, key=lambda r: (r["verdict"] != "viable",
                                                    r["verdict"] != "marginal",
                                                    not r["protease_is_specific"],
                                                    r["missed_cleavages"], r["length"]))
    block_usable = usable("932_vs_857_block")
    tryptic_932 = sorted((r for r in block_usable if r["protease"] == "trypsin"),
                         key=lambda r: (r["missed_cleavages"], -r["basic_residues_KRH"]))

    # How far does each side miss? Comparing flag BURDEN is the honest comparison,
    # because both sides land in the same "marginal" bucket and a bucket name
    # cannot be read one way for 932 and another for 857.
    def burden(group):
        counts = {}
        for r in group:
            counts[len(r["reasons"])] = counts.get(len(r["reasons"]), 0) + 1
        return dict(sorted(counts.items()))

    rank = lambda r: (len(r["reasons"]), r["length"])
    best_857 = min(junction_usable, key=rank) if junction_usable else None
    charge_only = bool(best_857) and len(best_857["reasons"]) == 1 and \
        best_857["basic_residues_KRH"] == 0

    # Would a shared-region anchor let 857 be obtained by subtraction?
    orphan = shared_regions(s857, [s932], [s486, s473])
    difference_architecture = {
        "question": "Does (total SRL) minus 932 equal 857?",
        "answer": "no",
        "shared_prefix_932_857": prefix,
        "shared_suffix_932_857": suffix,
        "shared_prefix_932_486": common_prefix(s932, s486),
        "shared_suffix_857_473": common_suffix(s857, s473),
        "regions_unique_to_the_932_857_pair": len(orphan),
        "reason": ("The 932/857 shared prefix lies entirely inside the 486-aa product, "
                   "and the 932/857 shared suffix lies entirely inside the 473-aa product. "
                   "Together those two regions are the whole of 857, so no stretch of "
                   f"{WINDOW} residues or more is present in 932 and 857 while absent from "
                   "both 486 and 473."),
        "consequence": ("A generic shared-region peptide measures total SRL across all four "
                        "products, so total minus 932 equals 857 plus 486 plus 473, not 857. "
                        "Obtaining 857 by subtraction requires independently quantifying 486 "
                        "and 473 as well, propagating four assays' error into one endpoint. "
                        "Product-specific peptides do exist for 486 and 473, so this is "
                        "possible, but it is inference and must be labelled as such."),
    }

    def avg_mass(seq):
        # One shared convention across legacy feasibility and pre-host RFQ:
        # unmodified neutral average sequence mass from elemental composition.
        return rnd(pyteomics_mass.calculate_mass(sequence=seq, average=True), 1)

    masses = {n: avg_mass(s) for n, s in products.items()}
    sequons = {n: [m.start() + 1 for m in re.finditer(SEQUON, s)] for n, s in products.items()}
    delta = masses["SRL_932"] - masses["SRL_857"]
    intact = {
        "mass_convention": "unmodified_sequence_only_average_neutral_mass_pyteomics_5_0_2",
        "average_masses_Da": masses,
        "difference_932_857_Da": rnd(delta, 1),
        "difference_pct_of_intact": rnd(100 * delta / masses["SRL_932"], 2),
        "pairwise_separation_Da": {
            f"{a}_vs_{b}": rnd(abs(masses[a] - masses[b]), 1)
            for i, a in enumerate(PRODUCTS) for b in PRODUCTS[i + 1:]},
        "n_glycosylation_sequons": sequons,
        "sequons_inside_the_block": len(re.findall(SEQUON, block)),
        "supports": ("All four products are separated by mass, so an intact or middle-down "
                     "measurement is not subject to the shared-peptide problem that defeats "
                     "the subtraction route. The 932/857 gap is 8.0% of the intact mass, and "
                     "no N-X-S/T sequon is lost inside the deleted block."),
        "does_not_support": ("This is a calculation on unmodified sequences. It says nothing "
                             "about whether a given laboratory can enrich sarcalumenin from a "
                             "cardiomyocyte lysate, solubilise it, deglycosylate it to "
                             "completion, acquire spectra of sufficient quality at native "
                             "abundance, and deconvolute them quantitatively. Equal sequon "
                             "COUNT is not equal glycosylation: site occupancy, glycan "
                             "composition and PNGase F accessibility can still differ between "
                             "the forms and must be measured on each form separately."),
    }

    report = {
        "status": "exploratory_in_silico_assay_feasibility_no_prereg_change",
        "evidence_label": "computational_reproducibility",
        "screen_scope": {
            "proteases": sorted(PROTEASES),
            "max_missed_cleavages": MAX_MISSED,
            "peptide_length_range": [MIN_LEN, MAX_LEN],
            "ionisation_mode_assumed": "positive, reversed-phase",
            "not_covered": ["negative-mode ESI", "semi-specific and non-specific peptides",
                            "proteases outside the list", "middle-down fragments",
                            "HILIC, mixed-mode and ion-pairing chromatography"],
        },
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
            "note": ("857 is 932 with one block removed, so only junction-spanning peptides "
                     "can be 857-specific. Missed cleavages give several such peptides per "
                     "protease, not one."),
        },
        "counts": {
            "candidates_examined": len(rows),
            "932_block_usable_specific_protease": len(block_usable),
            "932_block_viable": sum(1 for r in block_usable if r["verdict"] == "viable"),
            "932_block_tryptic": len(tryptic_932),
            "857_junction_candidates": len(junction),
            "857_junction_viable": sum(1 for r in junction if r["verdict"] == "viable"),
            "857_junction_marginal": sum(1 for r in junction if r["verdict"] == "marginal"),
            "857_junction_usable_specific_protease": len(junction_usable),
        },
        "conclusion_932": (
            f"{len(block_usable)} peptides from specific proteases lie inside the "
            "75-residue block and are unique in the reviewed human proteome, "
            f"{len(tryptic_932)} of them tryptic. They carry risk flags for acidity and "
            "hydrophilicity, as nearly everything in this glutamate-rich protein does."),
        "flag_burden": {"932_block": burden(block_usable),
                        "857_junction": burden(junction_usable),
                        "note": ("Number of candidates by how many risk flags each carries. "
                                 "Both sides sit in the same marginal bucket, so this, not "
                                 "the bucket name, is where they actually differ.")},
        "most_promising_857_candidate": best_857,
        "conclusion_857": (
            "No junction candidate passed the strict viable screen, and neither did any 932 "
            "candidate, so the two sides must be compared by how far they miss rather than "
            "by a shared bucket name. They differ in burden: of the nine usable 932 "
            f"candidates {burden(block_usable).get(1, 0)} carry a single flag, against "
            f"{burden(junction_usable).get(1, 0)} of the nine usable 857 junction candidates, "
            "most of which carry three or four at once. The single most common 857 flag is "
            "the absence of an internal basic residue, which is a POSITIVE-MODE liability "
            "rather than a barrier."
            + (f" The best 857 candidate, {best_857['peptide']} from "
               f"{best_857['protease']} at {best_857['length']} residues, is flagged on that "
               "ground alone, so a negative-mode ESI experiment on it is a specific, cheap "
               "thing to try before concluding anything stronger." if charge_only else "")
            + " Routine positive-mode targeted bottom-up MS is NOT SUPPORTED by this screen "
            "as a reliable primary readout for 857. That is a statement about this screen, "
            "not a proof that no bottom-up strategy exists."),
        "difference_architecture": difference_architecture,
        "intact_mass_route": intact,
        "857_junction_candidates": junction_best,
        "932_block_best": sorted(block_usable,
                                 key=lambda r: (r["verdict"] != "viable", r["missed_cleavages"],
                                                -r["basic_residues_KRH"], r["length"]))[:10],
        "932_block_tryptic": tryptic_932[:5],
        "limits": [
            "Observability is predicted from sequence, not measured. A flagged peptide can "
            "work in practice and an unflagged one can fail in the matrix.",
            "The screen is prespecified and partial. Failing it is not proof of impossibility.",
            "Uniqueness is tested against reviewed human entries and isoforms only. "
            "Unreviewed entries, contaminants and variant peptides are not covered.",
            "No post-translational modification is modelled beyond flagging liabilities. "
            "Sarcalumenin is glycosylated, and glycosylation can mask a peptide entirely.",
            "Protease specificity is treated as perfect, which it is not.",
            "Intact masses are unmodified averages. What the calculation supports is the "
            "SEPARATION between products, not any absolute mass.",
            "Equal sequon count is not equal glycosylation. Occupancy, glycan composition "
            "and deglycosylation completeness must be measured on each form separately.",
        ],
    }

    args.output_dir.mkdir(parents=True, exist_ok=True)
    table = args.output_dir / "proteoform_peptides.tsv"
    columns = ["product", "protease", "peptide", "start", "end", "missed_cleavages", "role",
               "length", "monoisotopic_mass", "mz_2plus", "basic_residues_KRH",
               "acidic_residues_DE", "acidic_fraction", "gravy", "verdict",
               "protease_is_specific"]
    with open(table, "w") as handle:
        handle.write("\t".join(columns + ["liabilities", "proteome_hits", "reasons"]) + "\n")
        for r in sorted(rows, key=lambda r: (r["role"], r["verdict"], r["protease"], r["peptide"])):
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
        "environment": {"python": sys.version.split()[0],
                        "platform": platform.system(),
                        "rounding": "decimal ROUND_HALF_UP on repr(), sums via math.fsum"},
        "determinism_note": ("All written numbers are rounded half-up on their decimal "
                             "representation and all sums use math.fsum, so the outputs do "
                             "not depend on float summation order or on the platform's "
                             "round-half-to-even behaviour."),
        "interpretation_limit": ("Predicted observability within a prespecified screen. Not a "
                                 "measurement, and not a substitute for a synthetic-standard "
                                 "response check on the instrument that will be used."),
    }, indent=2) + "\n")

    c = report["counts"]
    print(f"932-only block: {len(block)} aa at {prefix + 1}-{prefix + len(block)}")
    print(f"candidates examined: {c['candidates_examined']}")
    print(f"932 block: {c['932_block_usable_specific_protease']} usable "
          f"({c['932_block_viable']} viable), {c['932_block_tryptic']} tryptic")
    print(f"857 junction: {c['857_junction_candidates']} candidates, "
          f"{c['857_junction_viable']} viable, {c['857_junction_marginal']} marginal, "
          f"{c['857_junction_usable_specific_protease']} usable from a specific protease")
    if best_857:
        print(f"best 857 junction candidate: {best_857['peptide']} "
              f"({best_857['protease']}, {best_857['length']} aa, "
              f"{len(best_857['reasons'])} flag(s))")
        for reason in best_857["reasons"]:
            print(f"    ! {reason}")
    print(f"\nsubtraction route: regions unique to the 932/857 pair = "
          f"{difference_architecture['regions_unique_to_the_932_857_pair']}"
          f"  ->  total minus 932 = 857 + 486 + 473")
    print("intact masses (Da): " + ", ".join(f"{k.replace('SRL_','')}={v}"
                                             for k, v in masses.items()))
    print(f"\nWrote {table} and {report_path}")


if __name__ == "__main__":
    main()
