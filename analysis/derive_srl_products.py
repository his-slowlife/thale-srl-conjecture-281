#!/usr/bin/env python3
"""Derive and check SRL proteoforms relevant to Claude Conjecture 281.

Coordinates are deliberately explicit because the gene is on the minus strand and
rs58255304 lies in a homopolymer run. No biological result is inferred by this
script: it reproduces reference-sequence transformations only.
"""

import argparse
import json
import re
import urllib.request
from pathlib import Path

URLS = {
    "ins_cdna": "https://rest.ensembl.org/sequence/id/ENST00000572111?type=cdna",
    "ins_protein": "https://rest.ensembl.org/sequence/id/ENST00000572111?type=protein",
    "short_protein": "https://rest.ensembl.org/sequence/id/ENST00000399609?type=protein",
    "nm_fasta": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001435440&rettype=fasta&retmode=text",
    "nm_genbank": "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_001435440&rettype=gb&retmode=text",
}

CODON_TABLE = dict(zip(
    "TTT F TTC F TTA L TTG L TCT S TCC S TCA S TCG S TAT Y TAC Y TAA * TAG * TGT C TGC C TGA * TGG W "
    "CTT L CTC L CTA L CTG L CCT P CCC P CCA P CCG P CAT H CAC H CAA Q CAG Q CGT R CGC R CGA R CGG R "
    "ATT I ATC I ATA I ATG M ACT T ACC T ACA T ACG T AAT N AAC N AAA K AAG K AGT S AGC S AGA R AGG R "
    "GTT V GTC V GTA V GTG V GCT A GCC A GCA A GCG A GAT D GAC D GAA E GAG E GGT G GGC G GGA G GGG G".split()[::2],
    "TTT F TTC F TTA L TTG L TCT S TCC S TCA S TCG S TAT Y TAC Y TAA * TAG * TGT C TGC C TGA * TGG W "
    "CTT L CTC L CTA L CTG L CCT P CCC P CCA P CCG P CAT H CAC H CAA Q CAG Q CGT R CGC R CGA R CGG R "
    "ATT I ATC I ATA I ATG M ACT T ACC T ACA T ACG T AAT N AAC N AAA K AAG K AGT S AGC S AGA R AGG R "
    "GTT V GTC V GTA V GTG V GCT A GCC A GCA A GCG A GAT D GAC D GAA E GAG E GGT G GGC G GGA G GGG G".split()[1::2],
))


def fetch(name: str, cache: Path) -> str:
    cache.mkdir(parents=True, exist_ok=True)
    target = cache / f"{name}.txt"
    if target.exists():
        return target.read_text()
    request = urllib.request.Request(URLS[name], headers={"User-Agent": "thale-srl-sequence-audit/1.0"})
    with urllib.request.urlopen(request, timeout=60) as response:
        text = response.read().decode()
    target.write_text(text)
    return text


def fasta_sequence(text: str) -> str:
    return "".join(line.strip() for line in text.splitlines() if not line.startswith(">")).upper()


def clean_sequence(text: str) -> str:
    return re.sub(r"\s+", "", text).upper()


def translate_from_first_atg(cdna: str) -> str:
    start = cdna.find("ATG")
    if start < 0:
        raise ValueError("No ATG found")
    amino_acids = []
    for i in range(start, len(cdna) - 2, 3):
        aa = CODON_TABLE[cdna[i:i + 3]]
        if aa == "*":
            break
        amino_acids.append(aa)
    return "".join(amino_acids)


def refseq_translation(genbank: str) -> str:
    match = re.search(r'/translation="([A-Z\s]+)"', genbank)
    if not match:
        raise ValueError("No RefSeq translation found")
    return re.sub(r"\s+", "", match.group(1))


def common_prefix_suffix(a: str, b: str) -> tuple[int, int]:
    prefix = 0
    while prefix < min(len(a), len(b)) and a[prefix] == b[prefix]:
        prefix += 1
    suffix = 0
    while suffix < min(len(a), len(b)) - prefix and a[-1 - suffix] == b[-1 - suffix]:
        suffix += 1
    return prefix, suffix


def tryptic_peptides(sequence: str, max_missed: int = 1):
    cuts = [0]
    for i, aa in enumerate(sequence[:-1]):
        if aa in "KR" and sequence[i + 1] != "P":
            cuts.append(i + 1)
    cuts.append(len(sequence))
    for missed in range(max_missed + 1):
        for i in range(len(cuts) - missed - 1):
            start, end = cuts[i], cuts[i + missed + 1]
            yield sequence[start:end], start + 1, end, missed


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cache", type=Path, default=Path(".cache/srl"))
    parser.add_argument("--output", type=Path, default=Path("derived"))
    parser.add_argument("--proteome", type=Path, help="Optional local FASTA for exact substring checks")
    args = parser.parse_args()

    cdna = clean_sequence(fetch("ins_cdna", args.cache))
    ins_reference = clean_sequence(fetch("ins_protein", args.cache))
    short = clean_sequence(fetch("short_protein", args.cache))
    nm_cds_translation = refseq_translation(fetch("nm_genbank", args.cache))

    # ENST00000572111.1:c.1411del; ATG begins at cDNA position 9.
    assert cdna[1418] == "G"
    full_932 = translate_from_first_atg(cdna[:1418] + cdna[1419:])
    ins_486 = translate_from_first_atg(cdna)

    # Upstream splice removes cDNA 1221–1446 (226 nt), including the run base.
    upstream_cdna = cdna[:1220] + cdna[1446:]
    upstream_857 = translate_from_first_atg(upstream_cdna)

    assert len(ins_486) == 486 and ins_486 == ins_reference
    assert len(full_932) == 932
    assert len(upstream_857) == 857 and upstream_857 == nm_cds_translation
    assert len(short) == 473
    assert common_prefix_suffix(full_932, upstream_857) == (404, 453)
    assert common_prefix_suffix(full_932, ins_486) == (470, 0)

    products = {"SRL_932": full_932, "SRL_857": upstream_857, "SRL_486": ins_486, "SRL_473": short}
    args.output.mkdir(parents=True, exist_ok=True)
    for name, sequence in products.items():
        (args.output / f"{name}.fasta").write_text(f">{name}\n" + "\n".join(
            sequence[i:i + 60] for i in range(0, len(sequence), 60)
        ) + "\n")

    candidates = [
        ("SRL_932", "Trypsin", "AEEPEEGHQGR"),
        ("SRL_932", "Trypsin", "ESPIIVAQEETEDANEEAPLR"),
        ("SRL_486", "Trypsin", "AEEPEEGHQGEGESHHCCPGR"),
        ("SRL_857", "AspN", "DPQEAEEPQEGGAPQEGGEPQEEETE"),
        ("SRL_473", "Trypsin", "ALVLLGCLLASLLFSGQAEETEDANEEAPLR"),
    ]
    proteome = None
    if args.proteome:
        records = []
        for record in fasta_sequence(args.proteome.read_text()).split(">"):
            pass
        # Parse without removing internal sequence whitespace.
        for record in args.proteome.read_text().split(">"):
            if record:
                records.append(record.splitlines())
        proteome = [(r[0], "".join(r[1:])) for r in records]

    report = {"products": {}, "candidates": []}
    for name, sequence in products.items():
        report["products"][name] = {"length": len(sequence)}
    for product, protease, peptide in candidates:
        others = "".join(s for n, s in products.items() if n != product)
        item = {
            "product": product,
            "protease": protease,
            "peptide": peptide,
            "position": products[product].find(peptide) + 1,
            "unique_among_four_products": peptide not in others,
        }
        if proteome is not None:
            item["proteome_hits"] = [header for header, sequence in proteome if peptide in sequence]
        report["candidates"].append(item)

    (args.output / "sequence_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    print("\nAll sequence assertions passed. This is an in-silico reference audit, not experimental validation.")


if __name__ == "__main__":
    main()
