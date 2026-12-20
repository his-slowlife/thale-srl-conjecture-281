#!/usr/bin/env python3
"""Offline, version-locked SRL reference and proteoform audit.

Uses committed snapshots, verifies SHA-256 manifests and independent Ensembl/NCBI
HGVS records, derives products from the annotated CDS start, and optionally checks
peptide occurrences in a checksum-locked UniProt FASTA. No biological expression
or stability claim is made.
"""
import argparse
import gzip
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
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


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fasta_records(text):
    """Parse by header LINES. Splitting on ">" breaks the 21 UniProt entries whose
    description contains an arrow, such as 'Delta 5-->4-isomerase'."""
    records, header, chunks = [], None, []
    for line in text.splitlines():
        if line.startswith(">"):
            if header is not None:
                records.append((header, re.sub(r"\s+", "", "".join(chunks)).upper()))
            header, chunks = line[1:], []
        elif line.strip():
            chunks.append(line)
    if header is not None:
        records.append((header, re.sub(r"\s+", "", "".join(chunks)).upper()))
    return records


def read_fasta(path):
    # Sniff the gzip magic number: the audited snapshot is stored compressed
    # under a .fasta name, so the suffix does not say how to read it.
    compressed = path.read_bytes()[:2] == b"\x1f\x8b"
    text = gzip.open(path, "rt").read() if compressed else path.read_text()
    return fasta_records(text)


def verify_manifest(reference_dir):
    manifest = json.loads((reference_dir / "manifest.json").read_text())
    for relative, expected in manifest["files"].items():
        path = ROOT / relative
        if not path.exists():
            raise FileNotFoundError(f"Missing locked reference: {relative}")
        observed = sha256(path)
        if observed != expected:
            raise ValueError(f"Checksum mismatch for {relative}: {observed} != {expected}")
    return manifest


def cds_start_cdna(metadata):
    """Return zero-based CDS start in spliced cDNA from exon/translation metadata."""
    translation = metadata["Translation"]
    strand = metadata["strand"]
    genomic_start = translation["end"] if strand == -1 else translation["start"]
    cumulative = 0
    for exon in metadata["Exon"]:
        length = exon["end"] - exon["start"] + 1
        if exon["start"] <= genomic_start <= exon["end"]:
            offset = exon["end"] - genomic_start if strand == -1 else genomic_start - exon["start"]
            return cumulative + offset
        cumulative += length
    raise ValueError("Annotated CDS start is outside transcript exons")


def translate(cdna, cds_start):
    amino_acids = []
    for i in range(cds_start, len(cdna) - 2, 3):
        aa = CODON_TABLE[cdna[i:i + 3]]
        if aa == "*":
            break
        amino_acids.append(aa)
    return "".join(amino_acids)


def common_prefix_suffix(a, b):
    prefix = 0
    while prefix < min(len(a), len(b)) and a[prefix] == b[prefix]:
        prefix += 1
    suffix = 0
    while suffix < min(len(a), len(b)) - prefix and a[-1 - suffix] == b[-1 - suffix]:
        suffix += 1
    return prefix, suffix


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-dir", type=Path, default=ROOT / "reference")
    parser.add_argument("--output", type=Path, default=Path("derived"))
    parser.add_argument("--proteome", type=Path, help="Optional FASTA/FASTA.GZ matching proteome_manifest.json")
    args = parser.parse_args()
    manifest = verify_manifest(args.reference_dir)
    snap = args.reference_dir / "snapshots"

    long_meta = json.loads((snap / "ENST00000572111.1.lookup.json").read_text())
    short_meta = json.loads((snap / "ENST00000399609.7.lookup.json").read_text())
    assert long_meta["version"] == 1 and long_meta["assembly_name"] == "GRCh38"
    assert short_meta["version"] == 7 and short_meta["assembly_name"] == "GRCh38"
    cds_start = cds_start_cdna(long_meta)
    assert cds_start == 8
    assert cds_start_cdna(short_meta) == 13

    cdna = read_fasta(snap / "ENST00000572111.1.cdna.fasta")[0][1]
    ins_reference = read_fasta(snap / "ENST00000572111.1.protein.fasta")[0][1]
    short = read_fasta(snap / "ENST00000399609.7.protein.fasta")[0][1]
    refseq_857 = read_fasta(snap / "NP_001422369.1.protein.fasta")[0][1]
    assert cdna[cds_start:cds_start + 3] == "ATG"
    assert cdna[1418] == "G"

    full_932 = translate(cdna[:1418] + cdna[1419:], cds_start)
    ins_486 = translate(cdna, cds_start)
    upstream_cdna = cdna[:1220] + cdna[1446:]
    upstream_857 = translate(upstream_cdna, cds_start)
    assert len(ins_486) == 486 and ins_486 == ins_reference
    assert len(full_932) == 932
    assert len(upstream_857) == 857 and upstream_857 == refseq_857
    assert len(short) == 473
    assert common_prefix_suffix(full_932, upstream_857) == (404, 453)
    assert common_prefix_suffix(full_932, ins_486) == (470, 0)

    ensembl_lock = json.loads((snap / "rs58255304.variant_lock.json").read_text())
    ncbi_lock = json.loads((snap / "rs58255304.ncbi_lock.json").read_text())
    assert ensembl_lock["CCCC"]["hgvsg"] == ["NC_000016.10:g.4206759del"]
    assert "ENST00000572111.1:c.1411del" in ensembl_lock["CCCC"]["hgvsc"]
    assert ncbi_lock["allele"]["hgvs"] == "NC_000016.10:g.4206759del"
    assert ncbi_lock["allele"]["allele"]["spdi"]["inserted_sequence"] == "CCCC"

    products = {"SRL_932": full_932, "SRL_857": upstream_857, "SRL_486": ins_486, "SRL_473": short}
    for name, sequence in products.items():
        committed = read_fasta(ROOT / "reference" / "derived" / f"{name}.fasta")[0][1]
        assert sequence == committed, f"Derived {name} differs from committed sequence"

    candidates = [
        ("SRL_932", "Trypsin", "AEEPEEGHQGR"),
        ("SRL_932", "Trypsin", "ESPIIVAQEETEDANEEAPLR"),
        ("SRL_486", "Trypsin", "AEEPEEGHQGEGESHHCCPGR"),
        ("SRL_857", "AspN", "DPQEAEEPQEGGAPQEGGEPQEEETE"),
        ("SRL_473", "Trypsin", "ALVLLGCLLASLLFSGQAEETEDANEEAPLR"),
    ]
    report = {"manifest_version": manifest["version"], "products": {}, "candidates": [],
              "hgvs_independently_cross_checked": True}
    for name, sequence in products.items():
        report["products"][name] = {"length": len(sequence)}
    for product, protease, peptide in candidates:
        others = "".join(s for n, s in products.items() if n != product)
        item = {"product": product, "protease": protease, "peptide": peptide,
                "position": products[product].find(peptide) + 1,
                "unique_among_four_products": peptide not in others}
        assert item["position"] > 0 and item["unique_among_four_products"]
        report["candidates"].append(item)

    if args.proteome:
        proteome_manifest = json.loads((args.reference_dir / "proteome_manifest.json").read_text())
        if sha256(args.proteome) != proteome_manifest["sha256"]:
            raise ValueError("Proteome checksum does not match the audited UniProt snapshot")
        proteome = read_fasta(args.proteome)
        assert len(proteome) == proteome_manifest["records"]
        for item in report["candidates"]:
            item["proteome_hits"] = [h for h, sequence in proteome if item["peptide"] in sequence]

    args.output.mkdir(parents=True, exist_ok=True)
    for name, sequence in products.items():
        (args.output / f"{name}.fasta").write_text(f">{name}\n" + "\n".join(
            sequence[i:i + 60] for i in range(0, len(sequence), 60)) + "\n")
    (args.output / "sequence_audit.json").write_text(json.dumps(report, indent=2) + "\n")
    print(json.dumps(report, indent=2))
    print("\nAll offline sequence, checksum, CDS, HGVS, and peptide assertions passed.")


if __name__ == "__main__":
    main()
